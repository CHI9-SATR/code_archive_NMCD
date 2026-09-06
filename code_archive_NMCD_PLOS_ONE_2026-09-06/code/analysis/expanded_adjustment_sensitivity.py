#!/usr/bin/env python3
"""Expanded, reproducible sensitivity analyses for the NHANES I/J full6 result.

This script intentionally uses only variables present in the reproducibility
dataset.  It does not treat score components as confounders, and it does not
claim a design-based survey analysis because survey strata/PSU are absent.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test
from sklearn.covariance import LedoitWolf

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "crp_cohort_raw.csv"
OUT_JSON = ROOT / "data" / "expanded_analysis_results_2026-08-26.json"
OUT_MD = ROOT / "docs" / "expanded_analysis_results_2026-08-26.md"
MARKERS = ["ln_crp", "ln_tc", "ln_hdl", "sbp", "dbp", "bmi"]


def construct_score(cohort: pd.DataFrame, complete_markers: bool) -> pd.DataFrame:
    """Construct per-cycle DM, then form the prespecified low-risk contrast."""
    x = cohort.copy().reset_index(drop=True)
    if complete_markers:
        x = x.dropna(subset=["crp", "tc", "hdl", "sbp", "dbp", "bmi"]).reset_index(drop=True)
    for raw, logged in [("crp", "ln_crp"), ("tc", "ln_tc"), ("hdl", "ln_hdl")]:
        values = x[raw] if complete_markers else x[raw].fillna(x[raw].median())
        x[logged] = np.log(values + 1) if raw == "crp" else np.log(values)
    scores = np.full(len(x), np.nan)
    for _, sub in x.groupby("cycle"):
        ref = sub[(sub["age"] >= 45) & (sub["age"] <= 55)]
        ref_matrix = ref[MARKERS].dropna().to_numpy()
        if len(ref_matrix) < 3:
            ref_matrix = sub[MARKERS].dropna().to_numpy()
        fitted = LedoitWolf().fit(ref_matrix)
        inv_cov = np.linalg.inv(fitted.covariance_)
        center = ref[MARKERS].dropna().mean().to_numpy()
        values = sub[MARKERS].to_numpy()
        scores[sub.index] = np.sqrt(np.einsum("ij,jk,ik->i", values - center, inv_cov, values - center))
    x["DM"] = scores
    x["DM_z"] = (x["DM"] - x["DM"].mean()) / x["DM"].std(ddof=1)
    ratio = x["tc"] / x["hdl"].replace(0, np.nan)
    high_ratio = ratio.quantile(0.8)
    x["low_proxy_risk"] = ((x["age"] < 65) & (x["sbp"] < 140) & (ratio < high_ratio))
    high_dm = x["DM_z"].quantile(0.67)
    x["high_dm"] = (x["DM_z"] >= high_dm)
    x = x[x["low_proxy_risk"] & (x["high_dm"] | ~x["high_dm"])].copy()
    x["high_dm"] = x["high_dm"].astype(int)
    return x


def fit_model(contrast: pd.DataFrame, covariates: list[str], label: str,
              stratify_cycle: bool = False) -> dict:
    """Fit a Cox model with categorical covariates expanded to dummies."""
    d = contrast.copy()
    d.loc[d["DMDEDUC2"].isin([7, 9]), "DMDEDUC2"] = np.nan
    required = ["high_dm", "fu_years", "died", *covariates] + (["cycle"] if stratify_cycle else [])
    d = d.dropna(subset=required).copy()
    frame_columns = ["high_dm", "fu_years", "died", *covariates] + (["cycle"] if stratify_cycle else [])
    model = pd.get_dummies(d[frame_columns],
                           columns=[v for v in ["RIDRETH1", "DMDEDUC2"] if v in covariates],
                           drop_first=True, dtype=float)
    cph = CoxPHFitter()
    cph.fit(model, duration_col="fu_years", event_col="died", strata="cycle" if stratify_cycle else None)
    ci = np.exp(cph.confidence_intervals_.loc["high_dm"].to_numpy())
    ph_p = proportional_hazard_test(cph, model, time_transform="rank").summary.loc["high_dm", "p"]
    return {
        "label": label,
        "n": int(len(d)),
        "deaths": int(d["died"].sum()),
        "high_dm_n": int(d["high_dm"].sum()),
        "high_dm_deaths": int(d.loc[d["high_dm"] == 1, "died"].sum()),
        "low_dm_n": int((d["high_dm"] == 0).sum()),
        "low_dm_deaths": int(d.loc[d["high_dm"] == 0, "died"].sum()),
        "hr": round(float(np.exp(cph.params_["high_dm"])), 3),
        "ci_low": round(float(ci[0]), 3),
        "ci_high": round(float(ci[1]), 3),
        "p": float(cph.summary.loc["high_dm", "p"]),
        "ph_test_high_dm_p_rank": float(ph_p),
        "covariates": covariates,
        "stratified_by_cycle": stratify_cycle,
    }


def main() -> None:
    source = pd.read_csv(DATA, low_memory=False)
    cohort = source[source["cycle"].isin(["I", "J"])].copy()
    cohort = cohort.dropna(subset=["bmi", "sbp", "dbp"]).copy()
    imputed = construct_score(cohort, complete_markers=False)
    complete = construct_score(cohort, complete_markers=True)
    results = [
        fit_model(imputed, ["age", "male"], "Reproduction: age and sex"),
        fit_model(imputed, ["age", "male", "RIDRETH1", "DMDEDUC2"],
                  "Expanded adjustment: age, sex, race/ethnicity, education"),
        fit_model(imputed, ["age", "male", "RIDRETH1", "DMDEDUC2"],
                  "Expanded adjustment, stratified by cycle", stratify_cycle=True),
        fit_model(complete, ["age", "male", "RIDRETH1", "DMDEDUC2"],
                  "Complete-marker score: no biomarker median imputation"),
    ]
    payload = {
        "analysis_id": "nhanes_cycle_IJ_full6_expanded_adjustment",
        "source": str(DATA.relative_to(ROOT)),
        "cohort_n_before_bmi_bp_requirement": int(len(source[source["cycle"].isin(["I", "J"])])),
        "cohort_n_after_bmi_bp_requirement": int(len(cohort)),
        "complete_marker_cohort_n_before_low_proxy_contrast": int(len(cohort.dropna(subset=["crp", "tc", "hdl", "sbp", "dbp", "bmi"]))),
        "notes": [
            "Exploratory all-cause mortality analysis only; high-DM subgroup events are sparse.",
            "Race/ethnicity and education are categorical complete-case covariates.",
            "Education codes 7 (refused) and 9 (unknown) were excluded.",
            "Score components were not included as covariates.",
            "Baseline CVD and cancer flags are structurally zero after the pre-existing exclusions and were therefore not fit as covariates.",
            "No design-based survey variance estimation was attempted because the dataset lacks survey strata and PSU variables.",
        ],
        "results": results,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    rows = []
    for r in results:
        rows.append(
            f"| {r['label']} | {r['n']} | {r['high_dm_n']}/{r['low_dm_n']} "
            f"({r['high_dm_deaths']}/{r['low_dm_deaths']} deaths) | "
            f"{r['hr']:.3f} ({r['ci_low']:.3f}--{r['ci_high']:.3f}) | {r['p']:.4g} |"
        )
    OUT_MD.write_text(
        "# Expanded adjustment and complete-marker sensitivity analysis\n\n"
        "Pre-execution plan: `docs/expanded_analysis_plan_2026-08-26.yaml`. "
        "This is an exploratory Cox analysis of all-cause mortality in the NHANES "
        "cycle I/J full6 subgroup contrast.\n\n"
        "| Model | N | High-DM/low-DM (deaths) | HR (95% CI) | P |\n"
        "|---|---:|---:|---:|---:|\n" + "\n".join(rows) +
        "\n\n## Interpretation boundary\n\n"
        "The high-DM group has few deaths. These estimates assess robustness to a limited "
        "set of available non-score covariates and to biomarker imputation; they do not "
        "validate a clinical reclassification method, establish causality, or replace a "
        "complex-survey design-based analysis. Rank-transformed Schoenfeld test P values "
        "for high DM are saved in the machine-readable JSON.\n",
        encoding="utf-8",
    )
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
