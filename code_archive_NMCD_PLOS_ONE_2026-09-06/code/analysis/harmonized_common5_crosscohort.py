#!/usr/bin/env python3
"""NHANES component of the harmonized five-marker mortality analysis.

The current manuscript rebuilds the CHARLS component from official source
modules in ``charls_raw_source_reconstruction.py``.  This companion script
recomputes only the NHANES component from its prepared analytic input, thereby
preventing the obsolete prepared-CHARLS result from entering the release path.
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
import sklearn
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test
from sklearn.covariance import LedoitWolf

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
OUT_JSON = DATA / "nhanes_common5_results_2026-08-27.json"
OUT_MD = ROOT / "docs" / "nhanes_common5_results_2026-08-27.md"
LOG = ROOT / "docs" / "nhanes_common5_execution_2026-08-27.log"

RAW_MARKERS = ["tc", "hdl", "sbp", "dbp", "bmi"]
SCORE_MARKERS = ["ln_tc", "ln_hdl", "sbp", "dbp", "bmi"]


def numeric(frame: pd.DataFrame) -> pd.DataFrame:
    data = frame.copy()
    for column in data.columns:
        # NHANES wave labels are alphabetic and define the Cox strata; preserve
        # them rather than coercing them to missing values.
        if column not in {"ID", "wave"}:
            data[column] = pd.to_numeric(data[column], errors="coerce")
    return data


def charls_cohort() -> pd.DataFrame:
    data = numeric(pd.read_csv(DATA / "charls_raw.csv", low_memory=False))
    baseline_biomarkers = ["crp", "glu", "hba1c", "tc", "tg", "hdl", "ldl", "sbp", "dbp", "bmi"]
    data["n_biomarker_missing"] = data[baseline_biomarkers].isna().sum(axis=1)
    data = data[
        (data["age"] >= 45)
        & (data["egfr"].fillna(100) >= 15)
        & (data["n_biomarker_missing"] < 3)
        & (data["cvd_bl"].fillna(0) == 0)
        & (data["cancer_bl"].fillna(0) == 0)
    ].copy()
    data = data.dropna(subset=[*RAW_MARKERS, "age", "male", "fu_years", "died"]).copy()
    data["cohort"] = "CHARLS"
    return data.reset_index(drop=True)


def nhanes_cohort() -> pd.DataFrame:
    data = numeric(pd.read_csv(DATA / "nhanes_raw.csv", low_memory=False))
    data = data[
        (data["eligible"].fillna(0) == 1)
        & (data["age"] >= 45)
        & (data["cvd_bl"].fillna(0) == 0)
        & (data["cancer_bl"].fillna(0) == 0)
        & data["bmi"].between(15, 60)
        & data["sbp"].between(70, 250)
        & data["dbp"].between(30, 150)
    ].copy()
    data = data.dropna(subset=[*RAW_MARKERS, "age", "male", "fu_years", "died", "wave"]).copy()
    data["cohort"] = "NHANES"
    return data.reset_index(drop=True)


def available_unique_values(data: pd.DataFrame, fields: list[str]) -> dict[str, int]:
    return {field: int(data[field].nunique(dropna=True)) for field in fields if field in data.columns}


def score_within_reference(data: pd.DataFrame, stratifier: str | None) -> tuple[pd.DataFrame, dict]:
    out = data.copy()
    out["ln_tc"] = np.log(out["tc"])
    out["ln_hdl"] = np.log(out["hdl"])
    values = np.full(len(out), np.nan)
    groups = [("all", out)] if stratifier is None else list(out.groupby(stratifier, sort=True))
    reference_counts: dict[str, int] = {}
    for label, subset in groups:
        reference = subset[
            subset["age"].between(45, 55)
            & subset["bmi"].ge(18.5)
            & subset["bmi"].lt(25)
            & subset["glu"].lt(126)
        ][SCORE_MARKERS].dropna()
        if len(reference) < 30:
            raise ValueError(f"Healthy reference for {label} has only {len(reference)} participants.")
        estimator = LedoitWolf().fit(reference.to_numpy())
        inverse = np.linalg.inv(estimator.covariance_)
        centre = reference.mean().to_numpy()
        matrix = subset[SCORE_MARKERS].to_numpy()
        values[subset.index] = np.sqrt(np.einsum("ij,jk,ik->i", matrix - centre, inverse, matrix - centre))
        reference_counts[str(label)] = int(len(reference))
    out["DM_common5"] = values
    out["DM_common5_z"] = (out["DM_common5"] - out["DM_common5"].mean()) / out["DM_common5"].std(ddof=1)
    out["DM_common5_tertile"] = pd.qcut(out["DM_common5_z"], 3, labels=["T1", "T2", "T3"])
    return out, reference_counts


def dummy_frame(data: pd.DataFrame, exposure: str, covariates: list[str], strata: str | None) -> pd.DataFrame:
    required = [exposure, "fu_years", "died", *covariates] + ([strata] if strata else [])
    frame = data[required].dropna().copy()
    categoricals = [name for name in ["edu_level", "smoke_code"] if name in covariates]
    if categoricals:
        frame = pd.get_dummies(frame, columns=categoricals, drop_first=True, dtype=float)
    return frame


def cox_result(data: pd.DataFrame, exposure: str, covariates: list[str], strata: str | None, label: str) -> dict:
    frame = dummy_frame(data, exposure, covariates, strata)
    model = CoxPHFitter()
    model.fit(frame, duration_col="fu_years", event_col="died", strata=strata)
    ci = np.exp(model.confidence_intervals_.loc[exposure].to_numpy())
    ph = proportional_hazard_test(model, frame, time_transform="rank").summary.loc[exposure, "p"]
    return {
        "label": label,
        "n": int(len(frame)),
        "deaths": int(frame["died"].sum()),
        "hr": float(np.exp(model.params_[exposure])),
        "ci_low": float(ci[0]),
        "ci_high": float(ci[1]),
        "p": float(model.summary.loc[exposure, "p"]),
        "ph_test_p_rank": float(ph),
        "covariates": covariates,
        "stratified_by": strata,
    }


def tertile_result(data: pd.DataFrame, covariates: list[str], strata: str | None, label: str) -> dict:
    out = data.copy()
    out["DM_T3_vs_T1"] = np.where(out["DM_common5_tertile"].eq("T3"), 1, np.where(out["DM_common5_tertile"].eq("T1"), 0, np.nan))
    return cox_result(out.dropna(subset=["DM_T3_vs_T1"]), "DM_T3_vs_T1", covariates, strata, label)


def meta_random_effects(results: list[dict]) -> dict:
    logs = np.array([np.log(item["hr"]) for item in results])
    ses = np.array([(np.log(item["ci_high"]) - np.log(item["ci_low"])) / (2 * 1.96) for item in results])
    variances = ses ** 2
    fixed_weights = 1 / variances
    fixed_mean = float(np.sum(fixed_weights * logs) / np.sum(fixed_weights))
    q = float(np.sum(fixed_weights * (logs - fixed_mean) ** 2))
    k = len(results)
    denominator = float(np.sum(fixed_weights) - np.sum(fixed_weights ** 2) / np.sum(fixed_weights))
    tau2 = float(max(0.0, (q - (k - 1)) / denominator)) if denominator > 0 else 0.0
    weights = 1 / (variances + tau2)
    pooled = float(np.sum(weights * logs) / np.sum(weights))
    se = float(np.sqrt(1 / np.sum(weights)))
    z = pooled / se
    p = float(math.erfc(abs(z) / np.sqrt(2)))
    return {
        "k": k,
        "method": "DerSimonian-Laird random effects",
        "hr": float(np.exp(pooled)),
        "ci_low": float(np.exp(pooled - 1.96 * se)),
        "ci_high": float(np.exp(pooled + 1.96 * se)),
        "p": p,
        "tau2": tau2,
        "q": q,
        "i2_percent": float(max(0.0, (q - (k - 1)) / q) * 100) if q > 0 else 0.0,
        "caution": "Only two cohorts contribute; heterogeneity statistics and pooled result are descriptive."
    }


def round_tree(value):
    if isinstance(value, float):
        return value if abs(value) < 0.0001 else round(value, 6)
    if isinstance(value, dict):
        return {key: round_tree(item) for key, item in value.items()}
    if isinstance(value, list):
        return [round_tree(item) for item in value]
    return value


def main() -> None:
    nhanes, nhanes_refs = score_within_reference(nhanes_cohort(), stratifier="wave")
    age_sex = ["age", "male"]
    nhanes_primary = cox_result(nhanes, "DM_common5_z", age_sex, "wave", "NHANES common-five, age/sex, wave-stratified")
    nhanes_expanded = cox_result(
        nhanes, "DM_common5_z", ["age", "male", "edu_level", "smoke_code"], "wave",
        "NHANES common-five, age/sex/education/smoking, wave-stratified",
    )
    nhanes_tertile = tertile_result(nhanes, age_sex, "wave", "NHANES T3 versus T1, wave-stratified")
    payload = {
        "analysis_id": "nhanes_common5_component_2026-08-27",
        "inputs": ["data/nhanes_raw.csv"],
        "score": {
            "markers": ["log total cholesterol", "log HDL cholesterol", "systolic BP", "diastolic BP", "BMI"],
            "reference": "Within-NHANES-wave age 45-55, BMI 18.5-<25, glucose <126 mg/dL participants; Ledoit-Wolf covariance.",
            "missingness": "Complete cases for all five score markers; no imputation."
        },
        "cohort_audits": {
            "NHANES": {"n": int(len(nhanes)), "deaths": int(nhanes.died.sum()), "reference_n_by_wave": nhanes_refs},
        },
        "results": {
            "nhanes_primary": nhanes_primary,
            "nhanes_expanded_sensitivity": nhanes_expanded,
            "nhanes_tertile_sensitivity": nhanes_tertile,
        },
        "limitations": [
            "This script deliberately does not analyse the legacy prepared CHARLS file; the current CHARLS estimates are generated from official modules by charls_raw_source_reconstruction.py.",
            "The NHANES score has wave-specific centroids and covariance matrices and is an association measure, not a transported clinical prediction score.",
            "No clinical risk-score comparison, survey-design variance estimation, or causal interpretation is performed.",
        ],
    }
    payload = round_tree(payload)
    OUT_JSON.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    a = payload["results"]
    OUT_MD.write_text(
        "# NHANES component of the harmonized common-five-marker analysis\n\n"
        "## Analysis boundary\n\n"
        "This complete-case analysis estimates an association with all-cause mortality, not clinical risk prediction or reclassification. The source-rebuilt CHARLS component is generated separately by ``charls_raw_source_reconstruction.py``.\n\n"
        "## Score and samples\n\n"
        "Score: Ledoit--Wolf Mahalanobis distance from cohort-specific healthy references using log total cholesterol, log HDL cholesterol, systolic BP, diastolic BP and BMI. NHANES scores use a separate reference by survey wave.\n\n"
        f"- NHANES: N={payload['cohort_audits']['NHANES']['n']:,}; deaths={payload['cohort_audits']['NHANES']['deaths']:,}.\n\n"
        "## Per-1-SD all-cause mortality associations\n\n"
        "| Cohort/model | N | Deaths | HR (95% CI) | P | PH test P |\n|---|---:|---:|---:|---:|---:|\n"
        + "\n".join(
            f"| {x['label']} | {x['n']:,} | {x['deaths']:,} | {x['hr']:.3f} ({x['ci_low']:.3f}--{x['ci_high']:.3f}) | {x['p']:.3g} | {x['ph_test_p_rank']:.3g} |"
            for x in [a['nhanes_primary'], a['nhanes_expanded_sensitivity']]
        )
        + "\n\n"
        "## Reproduction boundary\n\n"
        "The executable release pairs these NHANES estimates with separately rebuilt CHARLS estimates. It does not use the legacy prepared CHARLS file for any reported result.\n",
        encoding="utf-8",
    )
    LOG.write_text(
        "\n".join([
            f"executed_utc={datetime.now(timezone.utc).replace(microsecond=0).isoformat()}",
            f"python={sys.version}",
            f"platform={platform.platform()}",
            f"pandas={pd.__version__}",
            f"lifelines={lifelines.__version__}",
            f"scikit_learn={sklearn.__version__}",
            f"output_json={OUT_JSON}",
            f"output_markdown={OUT_MD}",
        ]) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(payload, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
