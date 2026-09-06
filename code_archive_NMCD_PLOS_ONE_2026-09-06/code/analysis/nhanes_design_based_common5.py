#!/usr/bin/env python3
"""NHANES common-five survey-design Cox sensitivity using public DEMO fields.

The analysis is restricted to 2001-2016 (cycles B-I), the manuscript's
common-five primary NHANES component. This avoids applying an unverified
multi-cycle 1999-2000 weighting rule to the exploratory full6 analysis.
"""

from __future__ import annotations

import json
import math
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path

import lifelines
import numpy as np
import pandas as pd
import scipy
from scipy.stats import t as student_t

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
RAW_DEMO = DATA / "raw_public" / "nhanes_demographics"
PROCESSED = DATA / "processed_nhanes_design"
DOCS = ROOT / "docs"
OUT_JSON = DATA / "nhanes_design_based_common5_2026-08-27.json"
OUT_MD = DOCS / "NHANES_DESIGN_BASED_COMMON5_2026-08-27.md"
OUT_LOG = DOCS / "nhanes_design_based_common5_execution_2026-08-27.log"
PLAN = DOCS / "NHANES_DESIGN_BASED_COMMON5_ANALYSIS_PLAN_2026-08-27.yaml"
RECORD = DOCS / "nhanes_design_based_common5_execution_record_2026-08-27.yaml"

CYCLES = [("B", "DEMO_B.XPT", 2), ("C", "DEMO_C.XPT", 3), ("D", "DEMO_D.XPT", 4),
          ("E", "DEMO_E.XPT", 5), ("F", "DEMO_F.XPT", 6), ("G", "DEMO_G.XPT", 7),
          ("H", "DEMO_H.XPT", 8), ("I", "DEMO_I.XPT", 9)]
FIELDS = ["SEQN", "SDMVPSU", "SDMVSTRA", "SDDSRVYR", "WTMEC2YR"]
MODEL_COLUMNS = ["DM_common5_z", "age", "male"]


def write_plan() -> None:
    PLAN.write_text(
        """research_question: Does the primary NHANES common-five mortality association persist when its variance is estimated using public NHANES masked survey-design variables?
estimand: Age- and sex-adjusted, per-1-SD common-five distance association with all-cause mortality in the 2001-2016 NHANES analytic subpopulation.
sample_unit: NHANES participant; Taylor linearization is aggregated at masked PSU within masked stratum.
groups_or_exposures: [DM_common5_z]
outcomes: [all-cause mortality (died), follow-up time (fu_years)]
repeated_or_hierarchical_structure: Survey participants clustered in SDMVPSU and stratified by SDMVSTRA; baseline hazard stratified by survey wave.
missing_data_plan: Complete cases for the original five score markers and model variables, matching the manuscript common-five component; no imputation.
models_or_tests: [Sampling-weighted Breslow Cox model with Taylor-linearized masked-PSU variance and t inference using design degrees of freedom.]
effect_estimates: [hazard ratio per 1-SD common-five distance]
uncertainty_intervals: [95% t-based confidence interval]
multiplicity_control: Not applicable to this single primary sensitivity.
diagnostics: [SEQN linkage completeness, design-field availability, point-estimate comparison with prior weighted Cox, score-equation convergence, PSU/stratum degrees of freedom.]
sensitivity_analyses: [Prior lifelines sampling-weighted robust-variance model retained as a non-design-based comparator.]
planned_software: [Python 3.12, NumPy, pandas, SciPy, lifelines]
execution_status: NOT_EXECUTED
""",
        encoding="utf-8",
    )


def load_design() -> pd.DataFrame:
    pieces = []
    for wave, filename, code in CYCLES:
        frame = pd.read_sas(RAW_DEMO / filename, format="xport", encoding="utf-8")[FIELDS].copy()
        for field in FIELDS:
            frame[field] = pd.to_numeric(frame[field], errors="coerce")
        if set(frame["SDDSRVYR"].dropna().unique()) != {float(code)}:
            raise ValueError(f"Unexpected SDDSRVYR in {filename}.")
        if frame["SEQN"].isna().any() or frame["SEQN"].duplicated().any():
            raise ValueError(f"Invalid SEQN key in {filename}.")
        frame["wave"] = wave
        # PSU labels are only unique within strata. Keep a nested public-use key.
        frame["design_cluster"] = frame["SDMVSTRA"].astype("Int64").astype(str) + "_" + frame["SDMVPSU"].astype("Int64").astype(str)
        pieces.append(frame)
    design = pd.concat(pieces, ignore_index=True)
    if design["SEQN"].duplicated().any():
        raise ValueError("SEQN duplicated across demographic files.")
    return design


def weighted_breslow_cox(frame: pd.DataFrame, covariates: list[str], wave_col: str, time_col: str, event_col: str, weight_col: str):
    """Solve weighted, wave-stratified Breslow Cox score equations and return individual scores."""
    work = frame[[*covariates, wave_col, time_col, event_col, weight_col]].copy()
    work = work.dropna().reset_index(names="analytic_row")
    X = work[covariates].to_numpy(dtype=float)
    beta = np.zeros(X.shape[1])
    convergence = []
    final = None
    for iteration in range(100):
        eta = np.clip(X @ beta, -50, 50)
        exp_eta = np.exp(eta)
        score = np.zeros(X.shape[1])
        information = np.zeros((X.shape[1], X.shape[1]))
        event_cache: list[tuple[np.ndarray, int, float, np.ndarray, np.ndarray]] = []
        for _, group in work.groupby(wave_col, sort=True):
            positions = group.index.to_numpy()
            order = np.argsort(-group[time_col].to_numpy(dtype=float), kind="stable")
            pos = positions[order]
            x = X[pos]
            time = work.loc[pos, time_col].to_numpy(dtype=float)
            event = work.loc[pos, event_col].to_numpy(dtype=int)
            weight = work.loc[pos, weight_col].to_numpy(dtype=float)
            re = weight * exp_eta[pos]
            risk0 = np.cumsum(re)
            risk1 = np.cumsum(re[:, None] * x, axis=0)
            risk2 = np.cumsum(np.einsum("i,ij,ik->ijk", re, x, x), axis=0)
            starts = np.r_[0, np.flatnonzero(np.diff(time) != 0) + 1]
            ends = np.r_[starts[1:] - 1, len(time) - 1]
            for start, end in zip(starts, ends):
                ev = event[start:end + 1].astype(bool)
                if not ev.any():
                    continue
                d_weight = float(weight[start:end + 1][ev].sum())
                s0 = float(risk0[end])
                xbar = risk1[end] / s0
                vbar = risk2[end] / s0 - np.outer(xbar, xbar)
                score += (weight[start:end + 1][ev, None] * x[start:end + 1][ev]).sum(axis=0) - d_weight * xbar
                information += d_weight * vbar
                event_cache.append((pos, end, d_weight, xbar, time))
        step = np.linalg.solve(information, score)
        beta_next = beta + step
        convergence.append({"iteration": iteration + 1, "max_abs_step": float(np.abs(step).max()), "score_norm": float(np.linalg.norm(score))})
        beta = beta_next
        final = (work, X, beta, information, event_cache)
        if np.abs(step).max() < 1e-10:
            break
    else:
        raise RuntimeError("Weighted Breslow Cox model did not converge within 100 iterations.")

    # Recalculate score contributions at the converged coefficient. Contributions
    # sum to the Cox estimating equation under Breslow ties.
    work, X, beta, information, _ = final
    eta = np.clip(X @ beta, -50, 50)
    exp_eta = np.exp(eta)
    individual_scores = np.zeros_like(X)
    for _, group in work.groupby(wave_col, sort=True):
        positions = group.index.to_numpy()
        order = np.argsort(-group[time_col].to_numpy(dtype=float), kind="stable")
        pos = positions[order]
        x = X[pos]
        time = work.loc[pos, time_col].to_numpy(dtype=float)
        event = work.loc[pos, event_col].to_numpy(dtype=int)
        weight = work.loc[pos, weight_col].to_numpy(dtype=float)
        re = weight * exp_eta[pos]
        risk0 = np.cumsum(re)
        risk1 = np.cumsum(re[:, None] * x, axis=0)
        starts = np.r_[0, np.flatnonzero(np.diff(time) != 0) + 1]
        ends = np.r_[starts[1:] - 1, len(time) - 1]
        factor = np.zeros(len(pos))
        factor_xbar = np.zeros_like(x)
        event_xbar = np.zeros_like(x)
        for start, end in zip(starts, ends):
            ev = event[start:end + 1].astype(bool)
            if not ev.any():
                continue
            d_weight = float(weight[start:end + 1][ev].sum())
            xbar = risk1[end] / float(risk0[end])
            factor[end] += d_weight / float(risk0[end])
            factor_xbar[end] += factor[end] * xbar
            event_rows = np.arange(start, end + 1)[ev]
            event_xbar[event_rows] = xbar
        suffix_factor = np.cumsum(factor[::-1])[::-1]
        suffix_factor_xbar = np.cumsum(factor_xbar[::-1], axis=0)[::-1]
        scores = weight[:, None] * event[:, None] * (x - event_xbar)
        scores -= re[:, None] * (suffix_factor[:, None] * x - suffix_factor_xbar)
        individual_scores[pos] = scores
    score_check = individual_scores.sum(axis=0)
    return work, beta, information, individual_scores, convergence, score_check


def design_variance(work: pd.DataFrame, individual_scores: np.ndarray, information: np.ndarray, full_design: pd.DataFrame) -> tuple[np.ndarray, dict]:
    scores = pd.DataFrame(individual_scores, columns=MODEL_COLUMNS, index=work.index)
    keyed = work[["analytic_row"]].copy()
    keyed[MODEL_COLUMNS] = scores
    source = work[["analytic_row"]].copy()
    # work's analytic_row is the index of its linked source frame. Design variables
    # are added before the Cox frame is created, so they travel in a side table.
    source["design_cluster"] = work["design_cluster"].to_numpy()
    source["SDMVSTRA"] = work["SDMVSTRA"].to_numpy()
    joined = source.join(scores)
    psu_scores = joined.groupby(["SDMVSTRA", "design_cluster"], dropna=False)[MODEL_COLUMNS].sum()
    all_psu = full_design[["SDMVSTRA", "design_cluster"]].drop_duplicates().set_index(["SDMVSTRA", "design_cluster"])
    psu_scores = all_psu.join(psu_scores, how="left").fillna(0.0).reset_index()
    meat = np.zeros((len(MODEL_COLUMNS), len(MODEL_COLUMNS)))
    strata_counts = {}
    for stratum, block in psu_scores.groupby("SDMVSTRA", sort=True):
        values = block[MODEL_COLUMNS].to_numpy(dtype=float)
        m = len(values)
        strata_counts[str(int(stratum))] = m
        if m < 2:
            raise RuntimeError(f"Lonely PSU after linkage in public stratum {stratum}.")
        centered = values - values.mean(axis=0, keepdims=True)
        meat += (m / (m - 1)) * centered.T @ centered
    inverse_information = np.linalg.inv(information)
    variance = inverse_information @ meat @ inverse_information
    details = {
        "strata_n": int(len(strata_counts)),
        "psu_n": int(len(psu_scores)),
        "design_df": int(len(psu_scores) - len(strata_counts)),
        "min_psu_per_stratum": int(min(strata_counts.values())),
        "max_psu_per_stratum": int(max(strata_counts.values())),
    }
    return variance, details


def main() -> None:
    write_plan()
    PROCESSED.mkdir(parents=True, exist_ok=True)
    design = load_design()
    design.to_csv(PROCESSED / "nhanes_demographics_design_fields_BI_2026-08-27.csv", index=False)

    sys.path.insert(0, str(ROOT / "code" / "analysis"))
    import harmonized_common5_crosscohort as source  # local project module

    scored, references = source.score_within_reference(source.nhanes_cohort(), stratifier="wave")
    linked = scored.merge(design, on=["SEQN", "wave"], how="left", validate="one_to_one", indicator=True)
    if not (linked["_merge"] == "both").all():
        raise RuntimeError("Not all manuscript common-five records linked to DEMO design fields.")
    if not np.allclose(linked["svy_weight"], linked["WTMEC2YR"], rtol=0, atol=1e-6):
        raise RuntimeError("Supplied analytic weights do not match DEMO WTMEC2YR.")
    linked["analysis_weight"] = linked["WTMEC2YR"] / len(CYCLES)
    linked.to_csv(PROCESSED / "nhanes_common5_design_linked_2026-08-27.csv", index=False)

    frame = linked[["DM_common5_z", "age", "male", "fu_years", "died", "wave", "analysis_weight", "design_cluster", "SDMVSTRA"]].dropna().copy()
    work, beta, information, scores, convergence, score_check = weighted_breslow_cox(
        frame, MODEL_COLUMNS, "wave", "fu_years", "died", "analysis_weight"
    )
    # Reattach design labels to the exact Cox-row order, then use all sampled PSUs
    # in the B-I source population for the subpopulation variance calculation.
    work["design_cluster"] = frame.loc[work["analytic_row"], "design_cluster"].to_numpy()
    work["SDMVSTRA"] = frame.loc[work["analytic_row"], "SDMVSTRA"].to_numpy()
    variance, design_info = design_variance(work, scores, information, design)
    se = np.sqrt(np.diag(variance))
    exposure_index = MODEL_COLUMNS.index("DM_common5_z")
    df = design_info["design_df"]
    crit = float(student_t.ppf(0.975, df))
    beta_exposure = float(beta[exposure_index])
    hr = math.exp(beta_exposure)
    ci_low = math.exp(beta_exposure - crit * se[exposure_index])
    ci_high = math.exp(beta_exposure + crit * se[exposure_index])
    t_statistic = beta_exposure / se[exposure_index]
    p_value = float(2 * student_t.sf(abs(t_statistic), df))

    payload = {
        "analysis_id": "nhanes_design_based_common5_2026-08-27",
        "analysis_scope": "NHANES 2001-2016 (cycles B-I) manuscript common-five primary component only",
        "inputs": [
            "data/nhanes_raw.csv",
            "data/raw_public/nhanes_demographics/DEMO_B.XPT through DEMO_I.XPT",
        ],
        "processing_outputs": [
            "data/processed_nhanes_design/nhanes_demographics_design_fields_BI_2026-08-27.csv",
            "data/processed_nhanes_design/nhanes_common5_design_linked_2026-08-27.csv",
        ],
        "linkage": {
            "analytic_records": int(len(frame)),
            "deaths": int(frame["died"].sum()),
            "matched_design_records": int((linked["_merge"] == "both").sum()),
            "unmatched_design_records": int((linked["_merge"] != "both").sum()),
            "analytic_weight_matches_official_wtmec2yr": True,
            "combined_weight": "WTMEC2YR / 8 for cycles B-I (2001-2016)",
        },
        "model": {
            "method": "Sampling-weighted Breslow Cox model; baseline hazard stratified by survey wave; Taylor linearization of Cox score contributions at nested masked PSU within masked stratum.",
            "covariates": MODEL_COLUMNS,
            "exposure": "DM_common5_z, per 1 SD",
            "ties": "Breslow",
            "point_estimate_hr": hr,
            "ci_low": ci_low,
            "ci_high": ci_high,
            "p_value_t": p_value,
            "t_statistic": t_statistic,
            "standard_error": float(se[exposure_index]),
            "ci_distribution": "t distribution using public masked design degrees of freedom",
        },
        "design": {
            "psu": "SDMVPSU nested in SDMVSTRA",
            "strata": "SDMVSTRA",
            "subpopulation_variance": "All B-I public demographic PSUs are retained in the linearization variance; non-analytic records contribute zero score.",
            **design_info,
        },
        "diagnostics": {
            "score_sum_max_abs": float(np.abs(score_check).max()),
            "iterations": len(convergence),
            "final_max_abs_step": convergence[-1]["max_abs_step"],
            "reference_n_by_wave": references,
        },
        "limitations": [
            "The public SDMVPSU and SDMVSTRA variables are masked variance units, not true sampling units; they are intended for public-use variance approximation.",
            "This is an observational association, not causal or clinical-prediction evidence.",
            "The exploratory full6 three-cycle model is not re-estimated here because it includes 1999-2000, whose multi-cycle weighting requires a different official construction than simple division of WTMEC2YR by the number of cycles.",
            "Breslow tie handling was selected for transparent local Taylor linearization; it should be reported as a sensitivity implementation rather than substituted silently for the original Efron-based robust model.",
        ],
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    OUT_MD.write_text(
        "# NHANES design-based common-five sensitivity\n\n"
        "## Scope\n\n"
        "This executed sensitivity is limited to the manuscript's primary NHANES common-five component (2001–2016; cycles B–I). It does not re-label the exploratory three-cycle full6 analysis as design-based.\n\n"
        "## Design and model\n\n"
        "The eight cycle-specific MEC weights were divided by eight. Cox baseline hazards were stratified by survey wave. Variance was estimated by Taylor linearization of weighted Breslow Cox score contributions, aggregated at masked PSU nested in masked stratum, with t inference using the public design degrees of freedom. The analytic subpopulation remained defined by the original common-five eligibility criteria; all source B–I design PSUs were retained for variance calculation.\n\n"
        "## Result\n\n"
        f"- Analytic N={payload['linkage']['analytic_records']:,}; deaths={payload['linkage']['deaths']:,}.\n"
        f"- Per-1-SD common-five distance: HR {hr:.3f} ({ci_low:.3f}–{ci_high:.3f}); t={t_statistic:.3f}; P={p_value:.4g}.\n"
        f"- Public design: {design_info['strata_n']} strata, {design_info['psu_n']} nested PSUs, design df={df}; each stratum had {design_info['min_psu_per_stratum']}–{design_info['max_psu_per_stratum']} PSUs.\n\n"
        "## Interpretation boundary\n\n"
        "This result addresses the missing PSU/strata variance component for the primary NHANES association. It does not resolve cross-cohort heterogeneity, residual confounding, marker/proxy differences, or the sparse-event exploratory high-DM full6 contrast.\n",
        encoding="utf-8",
    )
    OUT_LOG.write_text(
        "\n".join([
            f"executed_utc={datetime.now(timezone.utc).replace(microsecond=0).isoformat()}",
            f"python={sys.version}", f"platform={platform.platform()}", f"pandas={pd.__version__}",
            f"numpy={np.__version__}", f"scipy={scipy.__version__}", f"lifelines={lifelines.__version__}",
            f"output_json={OUT_JSON}", f"output_markdown={OUT_MD}",
        ]) + "\n",
        encoding="utf-8",
    )
    RECORD.write_text(
        "\n".join([
            'contract_version: "1.0"', 'execution_status: EXECUTED_LOCAL',
            'sample_unit: "NHANES participant; variance clustered at masked PSU within masked stratum"',
            'input_files:', '  - data/nhanes_raw.csv', '  - data/raw_public/nhanes_demographics/DEMO_B.XPT through DEMO_I.XPT',
            'analysis_source:', '  - code/analysis/nhanes_design_based_common5.py',
            f'software_version: "Python {sys.version.split()[0]}; pandas {pd.__version__}; NumPy {np.__version__}; SciPy {scipy.__version__}; lifelines {lifelines.__version__}"',
            'environment_notes:', '  - "No external API or package installation used."', 'random_seed: null',
            'execution_log:', '  - docs/nhanes_design_based_common5_execution_2026-08-27.log',
            'output_files:', '  - data/nhanes_design_based_common5_2026-08-27.json', '  - docs/NHANES_DESIGN_BASED_COMMON5_2026-08-27.md',
            'assumptions_checked:', '  - "All analytic SEQN values matched official demographic design fields."', '  - "WTMEC2YR matched the supplied analytic weight."',
            'deviations_from_plan:', '  - "Executed with transparent local Breslow/Taylor implementation because a survey-capable R environment was unavailable."',
            f'executed_on: "{datetime.now(timezone.utc).replace(microsecond=0).isoformat()}"',
        ]) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
