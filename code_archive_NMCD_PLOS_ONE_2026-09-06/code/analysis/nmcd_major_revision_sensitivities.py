#!/usr/bin/env python3
"""Executed sensitivity analyses added for the NMCD major-revision package.

This script deliberately distinguishes analyses that can be done from the
available participant-level inputs from a full NHANES complex-survey analysis,
which cannot be done because the locally supplied files have no PSU or strata
variables.  It therefore reports a sampling-weighted, robust-variance Cox
sensitivity as such, rather than labelling it design based.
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
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
DOCS = ROOT / "docs"
OUT_JSON = DATA / "nmcd_major_revision_sensitivities_2026-08-27.json"
OUT_MD = DOCS / "NMCD_MAJOR_REVISION_STATISTICS_2026-08-27.md"
OUT_LOG = DOCS / "nmcd_major_revision_sensitivities_execution_2026-08-27.log"

# Import the two current source-controlled cohort builders.  The source CHARLS
# builder is used only with the official modules passed via --charls-root.
sys.path.insert(0, str(ROOT / "code" / "analysis"))
import charls_raw_source_reconstruction as charls  # noqa: E402
import harmonized_common5_crosscohort as nhanes_component  # noqa: E402


def ci_se(result: dict) -> float:
    return float((math.log(result["ci_high"]) - math.log(result["ci_low"])) / (2 * 1.96))


def score_charls_common5(frame: pd.DataFrame) -> tuple[pd.DataFrame, int]:
    """Recreate the current raw-source CHARLS common-five score exactly."""
    data = frame.dropna(subset=["tc", "hdl", "sbp", "dbp", "bmi", "glu"]).copy()
    data["ln_tc"] = np.log(data["tc"])
    data["ln_hdl"] = np.log(data["hdl"])
    reference = data[
        data["age"].between(45, 55) & data["bmi"].ge(18.5) & data["bmi"].lt(25) & data["glu"].lt(126)
    ][charls.MARKERS].dropna()
    estimator = charls.LedoitWolf().fit(reference.to_numpy())
    delta = data[charls.MARKERS].to_numpy() - reference.mean().to_numpy()
    data["DM_common5"] = np.sqrt(np.einsum("ij,jk,ik->i", delta, np.linalg.inv(estimator.covariance_), delta))
    data["DM_common5_z"] = (data["DM_common5"] - data["DM_common5"].mean()) / data["DM_common5"].std(ddof=1)
    return data, int(len(reference))


def charls_missing_category_model(data: pd.DataFrame) -> dict:
    """Expanded adjustment retaining score-complete persons via missing levels."""
    covariates = ["age", "male", "education_group", "smoking", "alcohol"]
    frame = data[["DM_common5_z", *covariates, "fu_years", "died"]].dropna(
        subset=["DM_common5_z", "age", "male", "fu_years", "died"]
    ).copy()
    missingness = {}
    for column in ["education_group", "smoking", "alcohol"]:
        missingness[column] = int(frame[column].isna().sum())
        frame[column] = frame[column].astype("string").fillna("missing")
    frame = pd.get_dummies(frame, columns=["education_group", "smoking", "alcohol"], drop_first=True, dtype=float)
    model = CoxPHFitter().fit(frame, duration_col="fu_years", event_col="died")
    ci = np.exp(model.confidence_intervals_.loc["DM_common5_z"].to_numpy())
    ph = proportional_hazard_test(model, frame, time_transform="rank").summary.loc["DM_common5_z", "p"]
    return {
        "label": "CHARLS common-five, age/sex/education/smoking/alcohol with explicit missing categories",
        "n": int(len(frame)),
        "deaths": int(frame["died"].sum()),
        "hr": float(np.exp(model.params_["DM_common5_z"])),
        "ci_low": float(ci[0]),
        "ci_high": float(ci[1]),
        "p": float(model.summary.loc["DM_common5_z", "p"]),
        "ph_test_p_rank": float(ph),
        "covariates": "age, sex, grouped education, smoking, alcohol; missing category for each non-demographic covariate",
        "missing_values_retained": missingness,
        "interpretation": "Sensitivity to complete-case selection only; a missing category is not multiple imputation and does not by itself remove residual confounding.",
    }


def nhanes_weighted_robust_model(data: pd.DataFrame) -> dict:
    """Fit a sampling-weighted Cox sensitivity without claiming full survey design."""
    fields = ["DM_common5_z", "age", "male", "fu_years", "died", "wave", "svy_weight"]
    frame = data[fields].dropna().copy()
    model = CoxPHFitter().fit(
        frame, duration_col="fu_years", event_col="died", weights_col="svy_weight", strata="wave", robust=True
    )
    ci = np.exp(model.confidence_intervals_.loc["DM_common5_z"].to_numpy())
    ph = proportional_hazard_test(model, frame, time_transform="rank").summary.loc["DM_common5_z", "p"]
    return {
        "label": "NHANES common-five, sampling-weighted robust-variance age/sex model, wave-stratified",
        "n": int(len(frame)),
        "deaths": int(frame["died"].sum()),
        "hr": float(np.exp(model.params_["DM_common5_z"])),
        "ci_low": float(ci[0]),
        "ci_high": float(ci[1]),
        "p": float(model.summary.loc["DM_common5_z", "p"]),
        "ph_test_p_rank": float(ph),
        "weight_field": "svy_weight",
        "weight_sum": float(frame["svy_weight"].sum()),
        "weight_median": float(frame["svy_weight"].median()),
        "weight_min": float(frame["svy_weight"].min()),
        "weight_max": float(frame["svy_weight"].max()),
        "variance_method": "Cox sandwich/robust variance as implemented by lifelines",
        "design_boundary": "Not a complete NHANES design-based variance analysis: the local analytic input contains no primary sampling-unit or strata variables.",
    }


def effect_difference(charls_result: dict, nhanes_result: dict, label: str) -> dict:
    """Two-independent-cohort test of equality of log hazard ratios."""
    difference = math.log(nhanes_result["hr"]) - math.log(charls_result["hr"])
    se = math.sqrt(ci_se(charls_result) ** 2 + ci_se(nhanes_result) ** 2)
    z = difference / se
    return {
        "label": label,
        "charls_hr": charls_result["hr"],
        "nhanes_hr": nhanes_result["hr"],
        "log_hr_difference_nhanes_minus_charls": difference,
        "se": se,
        "z": z,
        "p": float(2 * norm.sf(abs(z))),
        "interpretation": "A two-cohort difference test; it quantifies heterogeneity but cannot identify its cause (population, measurement, follow-up, or modelling differences).",
    }


def benjamini_hochberg(items: list[dict]) -> list[dict]:
    """Benjamini--Hochberg q values for the prespecified reported exploratory family."""
    ordered = sorted(enumerate(items), key=lambda pair: pair[1]["p"])
    m = len(items)
    q_sorted = [0.0] * m
    running = 1.0
    for rank in range(m, 0, -1):
        _, item = ordered[rank - 1]
        running = min(running, item["p"] * m / rank)
        q_sorted[rank - 1] = running
    results = [dict(item) for item in items]
    for rank, (original_index, _) in enumerate(ordered):
        results[original_index]["bh_fdr_q"] = float(min(1.0, q_sorted[rank]))
    return results


def round_tree(value):
    if isinstance(value, float):
        return value if abs(value) < 1e-4 else round(value, 6)
    if isinstance(value, dict):
        return {key: round_tree(item) for key, item in value.items()}
    if isinstance(value, list):
        return [round_tree(item) for item in value]
    return value


def main(source_root: Path) -> None:
    # Current source-rebuilt CHARLS analysis, using individual interview-dated
    # observation time and source-defined CVD/cancer exclusions.
    source, _, _ = charls.build_source_cohort(source_root)
    charls_base_data = charls.eligible(source, "fu_years_interview_observed", apply_disease_exclusions=True)
    charls_scored, reference_n = score_charls_common5(charls_base_data)
    charls_missing = charls_missing_category_model(charls_scored)

    # Current NHANES common-five score, reconstructed with wave-specific
    # references exactly as in the manuscript's NHANES component.
    nhanes_scored, references = nhanes_component.score_within_reference(
        nhanes_component.nhanes_cohort(), stratifier="wave"
    )
    nhanes_weighted = nhanes_weighted_robust_model(nhanes_scored)

    charls_snapshot = json.loads((DATA / "charls_raw_source_reconstruction_2026-08-27.json").read_text(encoding="utf-8"))
    nhanes_snapshot = json.loads((DATA / "nhanes_common5_results_2026-08-27.json").read_text(encoding="utf-8"))
    charls_primary = charls_snapshot["results"]["source_excluded_interview_dated"]
    nhanes_primary = nhanes_snapshot["results"]["nhanes_primary"]

    exploratory = benjamini_hochberg([
        {"row": "Pooled lab-only (CRP+TC+HDL)", "p": 0.0051},
        {"row": "Pooled no-CRP (TC+HDL)", "p": 0.00091},
        {"row": "Three-cycle full6", "p": 0.000497},
        {"row": "Cycle I/J pooled lab3", "p": 0.1188},
        {"row": "Cycle I/J pooled full6", "p": 0.0002888598549651592},
        {"row": "Cycle I/J full6 no-CRP", "p": 0.0008},
        {"row": "Cycle I/J full8", "p": 0.002},
        {"row": "Cycle I full6", "p": 0.0012},
        {"row": "CHARLS 9-marker", "p": 0.131599},
    ])

    payload = round_tree({
        "analysis_id": "nmcd_major_revision_sensitivities_2026-08-27",
        "inputs": [
            "official CHARLS modules supplied via --charls-root",
            "data/nhanes_raw.csv",
            "data/charls_raw_source_reconstruction_2026-08-27.json",
            "data/nhanes_common5_results_2026-08-27.json",
            "data/full6_threecycle_results_2026-08-26.json",
            "data/expanded_analysis_results_2026-08-26.json",
        ],
        "charls_missing_category_sensitivity": {
            "healthy_reference_n": reference_n,
            "result": charls_missing,
        },
        "nhanes_sampling_weighted_robust_sensitivity": {
            "reference_n_by_wave": references,
            "result": nhanes_weighted,
        },
        "cross_cohort_effect_difference": {
            "unweighted_nhanes_primary": effect_difference(
                charls_primary, nhanes_primary, "CHARLS versus manuscript NHANES common-five primary"
            ),
            "weighted_robust_nhanes_sensitivity": effect_difference(
                charls_primary, nhanes_weighted, "CHARLS versus NHANES sampling-weighted robust sensitivity"
            ),
        },
        "exploratory_high_dm_family_bh_fdr": {
            "family_definition": "The nine high-DM versus low-DM contrasts in manuscript Table 3; overlapping cohorts and marker sets mean this is a transparency sensitivity, not independent confirmatory testing.",
            "method": "Benjamini-Hochberg false-discovery-rate adjustment across all nine displayed Table 3 contrasts.",
            "results": exploratory,
        },
        "unresolved_design_gap": {
            "status": "INSUFFICIENT_FOR_DESIGN_BASED_NHANES_VARIANCE",
            "critical_fields_absent_from_local_inputs": ["NHANES PSU", "NHANES strata"],
            "why_not_recoverable": "Neither field can be derived from WTMEC2YR/svy_weight, biomarkers, mortality linkage, or survey wave.",
            "current_handling": "Sampling-weighted robust-variance sensitivity is reported with an explicit non-design-based boundary.",
            "required_supplement": "Official NHANES DEMO files containing SDMVPSU and SDMVSTRA for every analysed cycle, linked to the retained SEQN records before a survey-design Cox analysis.",
        },
        "interpretation_boundary": [
            "All estimates are observational associations, not causal effects or clinical prediction validation.",
            "The weighted Cox sensitivity does not solve the full complex-survey variance problem.",
            "FDR adjustment does not make post hoc, overlapping subgroup contrasts confirmatory.",
            "The formal effect-difference test confirms that cross-cohort heterogeneity must remain explicit rather than pooled away.",
        ],
    })
    OUT_JSON.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    cm = payload["charls_missing_category_sensitivity"]["result"]
    nw = payload["nhanes_sampling_weighted_robust_sensitivity"]["result"]
    diff = payload["cross_cohort_effect_difference"]
    fdr_rows = payload["exploratory_high_dm_family_bh_fdr"]["results"]
    OUT_MD.write_text(
        "# NMCD major-revision statistical sensitivities\n\n"
        "## Executed analyses and boundary\n\n"
        "This report adds analyses that are executable from the current source files. It does **not** represent a complete NHANES complex-survey analysis because the local analytic inputs do not contain PSU or strata fields.\n\n"
        "## CHARLS covariate-missingness sensitivity\n\n"
        "The source-rebuilt, interview-dated CHARLS common-five model was re-fit after retaining score-complete participants and coding education, smoking, and alcohol missingness as explicit categories. This tests sensitivity to the restricted complete-case expanded model; it is not multiple imputation.\n\n"
        f"- N={cm['n']:,}; deaths={cm['deaths']:,}; per-1-SD HR {cm['hr']:.3f} ({cm['ci_low']:.3f}--{cm['ci_high']:.3f}); P={cm['p']:.3g}; PH-test P={cm['ph_test_p_rank']:.3g}.\n"
        f"- Missing values retained: education={cm['missing_values_retained']['education_group']:,}, smoking={cm['missing_values_retained']['smoking']:,}, alcohol={cm['missing_values_retained']['alcohol']:,}.\n\n"
        "## NHANES sampling-weighted robust-variance sensitivity\n\n"
        f"- N={nw['n']:,}; deaths={nw['deaths']:,}; per-1-SD HR {nw['hr']:.3f} ({nw['ci_low']:.3f}--{nw['ci_high']:.3f}); P={nw['p']:.3g}; PH-test P={nw['ph_test_p_rank']:.3g}.\n"
        f"- The median supplied sampling weight was {nw['weight_median']:.1f} (range {nw['weight_min']:.1f}--{nw['weight_max']:.1f}).\n"
        "- This is a sampling-weighted robust Cox sensitivity, **not** a design-based NHANES variance analysis; SDMVPSU and SDMVSTRA are absent.\n\n"
        "## Cross-cohort effect difference\n\n"
        "| Comparison | CHARLS HR | NHANES HR | P for log-HR difference |\n|---|---:|---:|---:|\n"
        + "\n".join(
            f"| {item['label']} | {item['charls_hr']:.3f} | {item['nhanes_hr']:.3f} | {item['p']:.3g} |"
            for item in diff.values()
        )
        + "\n\nThe two-cohort test quantifies heterogeneity but cannot determine whether it arises from populations, marker measurement, follow-up, or modelling. Therefore no combined participant-level or pooled effect should be presented as transportable.\n\n"
        "## Exploratory high-DM contrasts: FDR transparency analysis\n\n"
        "The Benjamini--Hochberg procedure was applied to all nine high-DM versus low-DM contrasts displayed in Table 3. These contrasts overlap in participants and marker sets, so q values are descriptive safeguards rather than confirmatory evidence.\n\n"
        "| Table 3 row | Nominal P | BH-FDR q |\n|---|---:|---:|\n"
        + "\n".join(f"| {item['row']} | {item['p']:.3g} | {item['bh_fdr_q']:.3g} |" for item in fdr_rows)
        + "\n\n## Required data supplement for the unresolved design gap\n\n"
        "Download the official NHANES DEMO file for every analysed cycle and retain `SEQN`, `SDMVPSU`, and `SDMVSTRA`. Preserve the raw XPT files and a download/provenance log. After a field-level audit, merge these fields to the existing cohorts and re-fit the relevant models with a survey-design-capable survival procedure.\n",
        encoding="utf-8",
    )
    OUT_LOG.write_text(
        "\n".join([
            f"executed_utc={datetime.now(timezone.utc).replace(microsecond=0).isoformat()}",
            f"python={sys.version}", f"platform={platform.platform()}", f"pandas={pd.__version__}",
            f"lifelines={lifelines.__version__}", f"scipy={scipy.__version__}",
            f"charls_source_root={source_root}", f"output_json={OUT_JSON}", f"output_markdown={OUT_MD}",
        ]) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(payload, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--charls-root", type=Path, required=True, help="Folder containing official CHARLS modules")
    args = parser.parse_args()
    main(args.charls_root)
