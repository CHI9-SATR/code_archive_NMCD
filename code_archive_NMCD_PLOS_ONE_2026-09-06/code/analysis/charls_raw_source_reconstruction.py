#!/usr/bin/env python3
"""Rebuild the CHARLS 2015 common-five mortality cohort from official modules.

This script is deliberately independent of the prepared ``charls_raw.csv``
for cohort construction.  When that legacy file is present, it is used only as
an audit target for field and outcome concordance.  No participant-level source
records are written to the project.
"""
from __future__ import annotations

import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test
from sklearn.covariance import LedoitWolf

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
DEFAULT_SOURCE = DATA / "raw_private" / "CHARLS"
OUT_JSON = DATA / "charls_raw_source_reconstruction_2026-08-27.json"
OUT_MD = ROOT / "docs" / "charls_raw_source_reconstruction_2026-08-27.md"
OUT_LOG = ROOT / "docs" / "charls_raw_source_reconstruction_2026-08-27.log"
MARKERS = ["ln_tc", "ln_hdl", "sbp", "dbp", "bmi"]
CORE = ["crp", "glu", "hba1c", "tc", "tg", "hdl", "ldl", "sbp", "dbp", "bmi"]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def source_paths(source_root: Path) -> dict[str, Path]:
    paths = {
        "2015_blood": source_root / "CHARLS_2015" / "Blood.dta",
        "2015_biomarker": source_root / "CHARLS_2015" / "Biomarker.dta",
        "2015_demographic": source_root / "CHARLS_2015" / "Demographic_Background.dta",
        "2013_demographic": source_root / "CHARLS_2013" / "Demographic_Background.dta",
        "2015_health": source_root / "CHARLS_2015" / "Health_Status_and_Functioning.dta",
        "2015_sample_information": source_root / "CHARLS_2015" / "Sample_Infor.dta",
        "2018_sample_information": source_root / "CHARLS_2018" / "Sample_Infor.dta",
        "2020_sample_information": source_root / "CHARLS_2020" / "Sample_Infor.dta",
    }
    missing = [str(path) for path in paths.values() if not path.is_file()]
    if missing:
        raise FileNotFoundError("Official CHARLS source file(s) missing:\n" + "\n".join(missing))
    return paths


def standardise_id(frame: pd.DataFrame) -> pd.DataFrame:
    frame = frame.copy()
    frame["ID"] = pd.to_numeric(frame["ID"], errors="coerce").astype("Int64")
    return frame


def any_disease(frame: pd.DataFrame, indices: list[int]) -> pd.Series:
    """Use carried-forward and incident 2015 disease responses, positive=1."""
    terms = []
    for index in indices:
        terms.append(frame[f"zda007_{index}_"].eq(1))
        terms.append(frame[f"da007_{index}_"].eq(1))
    return pd.concat(terms, axis=1).any(axis=1).astype(int)


def egfr_2009(creatinine: pd.Series, age: pd.Series, male: pd.Series) -> pd.Series:
    """2009 CKD-EPI creatinine equation, race-free implementation."""
    kappa = np.where(male.eq(1), 0.9, 0.7)
    alpha = np.where(male.eq(1), -0.411, -0.329)
    ratio = creatinine.to_numpy(dtype=float) / kappa
    return pd.Series(
        141 * np.minimum(ratio, 1) ** alpha * np.maximum(ratio, 1) ** -1.209
        * 0.993 ** age.to_numpy(dtype=float) * np.where(male.eq(1), 1.0, 1.018),
        index=creatinine.index,
    )


def build_source_cohort(source_root: Path) -> tuple[pd.DataFrame, dict[str, str], dict[str, int]]:
    paths = source_paths(source_root)
    blood = standardise_id(pd.read_stata(paths["2015_blood"], convert_categoricals=False))
    biomarker = standardise_id(pd.read_stata(
        paths["2015_biomarker"],
        columns=["ID", "qa003", "qa004", "qa007", "qa008", "qa011", "qa012", "qi002", "ql002", "qm002"],
        convert_categoricals=False,
    ))
    demographic = standardise_id(pd.read_stata(
        paths["2015_demographic"], columns=["ID", "ba000_w2_3", "ba004_w3_1", "bd001_w2_4"], convert_categoricals=False
    ))
    demographic_2013 = standardise_id(pd.read_stata(
        paths["2013_demographic"], columns=["ID", "zbd001"], convert_categoricals=False
    ))
    health_columns = ["ID", "da061", "da061_w3", "da067"] + [f"{prefix}da007_{index}_" for prefix in ("z", "") for index in range(1, 15)]
    health = standardise_id(pd.read_stata(paths["2015_health"], columns=health_columns, convert_categoricals=False))

    sample_frames = {}
    for wave in (2015, 2018, 2020):
        key = f"{wave}_sample_information"
        sample = standardise_id(pd.read_stata(paths[key], columns=["ID", "died", "iyear", "imonth"], convert_categoricals=False))
        sample_frames[wave] = sample.rename(columns={column: f"{column}_{wave}" for column in sample.columns if column != "ID"})

    cohort = blood.merge(biomarker, on="ID", how="left", validate="one_to_one")
    cohort = cohort.merge(demographic, on="ID", how="left", validate="one_to_one")
    cohort = cohort.merge(demographic_2013, on="ID", how="left", validate="one_to_one")
    cohort = cohort.merge(health, on="ID", how="left", validate="one_to_one")
    for wave in (2015, 2018, 2020):
        cohort = cohort.merge(sample_frames[wave], on="ID", how="left", validate="one_to_one")

    cohort = cohort.rename(columns={
        "bl_crp": "crp", "bl_glu": "glu", "bl_hbalc": "hba1c", "bl_cho": "tc", "bl_tg": "tg",
        "bl_hdl": "hdl", "bl_ldl": "ldl", "bl_crea": "creat", "bl_ua": "ua", "bl_wbc": "wbc",
        "bl_hgb": "hb", "bl_plt": "plt", "qm002": "waist", "Blood_weight": "svy_weight",
    })
    cohort["age"] = 2015 - pd.to_numeric(cohort["ba004_w3_1"], errors="coerce")
    cohort["male"] = cohort["ba000_w2_3"].eq(1).astype(float).where(cohort["ba000_w2_3"].notna())
    cohort["education"] = cohort["bd001_w2_4"].where(cohort["bd001_w2_4"].between(1, 11)).combine_first(
        cohort["zbd001"].where(cohort["zbd001"].between(1, 11))
    )
    # Sparse detailed education codes are collapsed before Cox modelling to
    # prevent empty event cells: 1--3 basic/lower, 4--5 secondary, 6--11 postsecondary.
    cohort["education_group"] = pd.cut(cohort["education"], bins=[0, 3, 5, 11], labels=[1, 2, 3]).astype(float)
    cohort["smoking"] = cohort["da061"].where(cohort["da061"].between(1, 3)).combine_first(
        cohort["da061_w3"].where(cohort["da061_w3"].between(1, 3))
    )
    cohort["alcohol"] = cohort["da067"].where(cohort["da067"].between(1, 3))
    cohort["sbp"] = cohort[["qa003", "qa007", "qa011"]].apply(pd.to_numeric, errors="coerce").mean(axis=1)
    cohort["dbp"] = cohort[["qa004", "qa008", "qa012"]].apply(pd.to_numeric, errors="coerce").mean(axis=1)
    height_cm = pd.to_numeric(cohort["qi002"], errors="coerce")
    weight_kg = pd.to_numeric(cohort["ql002"], errors="coerce")
    bmi = weight_kg / (height_cm / 100) ** 2
    cohort["bmi"] = bmi.where(height_cm.between(100, 250) & weight_kg.between(20, 250) & bmi.between(10, 60))
    cohort["egfr"] = egfr_2009(pd.to_numeric(cohort["creat"], errors="coerce"), cohort["age"], cohort["male"])
    cohort["cvd_bl"] = any_disease(cohort, [7, 8])
    cohort["cancer_bl"] = any_disease(cohort, [4])
    cohort["htn_bl"] = any_disease(cohort, [1])
    cohort["dm_bl"] = any_disease(cohort, [3])

    died_2018 = cohort["died_2018"].eq(1)
    died_2020 = cohort["died_2020"].eq(1)
    cohort["died"] = (died_2018 | died_2020).astype(int)
    # iyear/imonth are labelled "Interview Year" and "Interview Month" in
    # the official files. They establish each person's observed follow-up
    # interval, never a date of death. A death flag is attached to the first
    # follow-up interview at which the death was known, hence an upper bound.
    interview_dates = {}
    for wave in (2015, 2018, 2020):
        year = pd.to_numeric(cohort[f"iyear_{wave}"], errors="coerce")
        month = pd.to_numeric(cohort[f"imonth_{wave}"], errors="coerce")
        interview_dates[wave] = pd.to_datetime(
            {"year": year, "month": month, "day": pd.Series(15, index=cohort.index)}, errors="coerce"
        )
        cohort[f"interview_date_{wave}"] = interview_dates[wave]
    cohort["event_observed_date"] = interview_dates[2018].where(died_2018, interview_dates[2020].where(died_2020))
    cohort["last_alive_date"] = interview_dates[2020].where(
        cohort["died_2020"].eq(0), interview_dates[2018].where(cohort["died_2018"].eq(0))
    )
    cohort["followup_observed_date"] = cohort["event_observed_date"].where(
        cohort["died"].eq(1), cohort["last_alive_date"]
    )
    cohort["fu_years_interview_observed"] = (
        (cohort["followup_observed_date"] - interview_dates[2015]).dt.days / 365.25
    ).where(lambda values: values.gt(0))
    cohort["fu_years_legacy"] = np.select([died_2018, died_2020], [3.0, 5.0], default=5.5)
    has_2018 = cohort["died_2018"].notna()
    has_2020 = cohort["died_2020"].notna()
    cohort["fu_years_wave_aware"] = np.select(
        [died_2018, died_2020, has_2020, has_2018], [3.0, 5.0, 5.0, 3.0], default=np.nan
    )
    cohort["wave_aware_observed"] = cohort["fu_years_wave_aware"].notna().astype(int)
    cohort["n_core_missing"] = cohort[CORE].isna().sum(axis=1)
    hashes = {name: sha256(path) for name, path in paths.items()}
    age_eligible = cohort[cohort["age"].ge(45)].copy()
    no_disease = age_eligible[age_eligible["cvd_bl"].eq(0) & age_eligible["cancer_bl"].eq(0)].copy()
    egfr_eligible = no_disease[no_disease["egfr"].ge(15)].copy()
    core_complete = egfr_eligible[egfr_eligible["n_core_missing"].lt(3)].copy()
    counts = {
        "blood_file_n": int(len(blood)),
        "age_45_or_older": int(len(age_eligible)),
        "age_excluded": int(len(cohort) - len(age_eligible)),
        "source_cvd_positive": int(cohort["cvd_bl"].sum()),
        "source_cancer_positive": int(cohort["cancer_bl"].sum()),
        "disease_excluded_after_age": int(len(age_eligible) - len(no_disease)),
        "no_disease_after_age": int(len(no_disease)),
        "egfr_excluded_after_disease": int(len(no_disease) - len(egfr_eligible)),
        "core_missing_excluded_after_egfr": int(len(egfr_eligible) - len(core_complete)),
        "source_primary_eligible": int(len(core_complete)),
        "wave_aware_observed": int(cohort["wave_aware_observed"].sum()),
        "interview_dated_observed": int(cohort["fu_years_interview_observed"].notna().sum()),
        "education_nonmissing": int(cohort["education"].notna().sum()),
        "smoking_nonmissing": int(cohort["smoking"].notna().sum()),
        "alcohol_nonmissing": int(cohort["alcohol"].notna().sum()),
    }
    return cohort, hashes, counts


def eligible(frame: pd.DataFrame, follow_up: str, apply_disease_exclusions: bool, apply_egfr_exclusion: bool = True) -> pd.DataFrame:
    data = frame.copy()
    data = data[data["age"].ge(45) & data["n_core_missing"].lt(3)].copy()
    if apply_egfr_exclusion:
        data = data[data["egfr"].ge(15)].copy()
    if apply_disease_exclusions:
        data = data[data["cvd_bl"].eq(0) & data["cancer_bl"].eq(0)].copy()
    data["fu_years"] = data[follow_up]
    return data.dropna(subset=["fu_years", "died", "age", "male"])


def score_and_model(frame: pd.DataFrame, label: str, covariates: list[str] | None = None) -> dict[str, object]:
    data = frame.dropna(subset=["tc", "hdl", "sbp", "dbp", "bmi", "glu"]).copy()
    data["ln_tc"] = np.log(data["tc"])
    data["ln_hdl"] = np.log(data["hdl"])
    reference = data[
        data["age"].between(45, 55) & data["bmi"].ge(18.5) & data["bmi"].lt(25) & data["glu"].lt(126)
    ][MARKERS].dropna()
    estimator = LedoitWolf().fit(reference.to_numpy())
    inverse = np.linalg.inv(estimator.covariance_)
    delta = data[MARKERS].to_numpy() - reference.mean().to_numpy()
    data["DM_common5"] = np.sqrt(np.einsum("ij,jk,ik->i", delta, inverse, delta))
    data["DM_common5_z"] = (data["DM_common5"] - data["DM_common5"].mean()) / data["DM_common5"].std(ddof=1)
    covariates = covariates or ["age", "male"]
    model_data = data[["DM_common5_z", *covariates, "fu_years", "died"]].dropna().copy()
    categorical = [column for column in ["education_group", "smoking", "alcohol"] if column in covariates]
    model_data = pd.get_dummies(model_data, columns=categorical, drop_first=True, dtype=float)
    constant_columns = [column for column in model_data.columns if column not in {"fu_years", "died"} and model_data[column].nunique(dropna=False) <= 1]
    if constant_columns:
        model_data = model_data.drop(columns=constant_columns)
    model = CoxPHFitter().fit(model_data, duration_col="fu_years", event_col="died")
    ci = np.exp(model.confidence_intervals_.loc["DM_common5_z"].to_numpy())
    ph_p = proportional_hazard_test(model, model_data, time_transform="rank").summary.loc["DM_common5_z", "p"]
    return {
        "label": label,
        "eligible_n_before_common5_complete_case": int(len(frame)),
        "n": int(len(model_data)),
        "deaths": int(model_data["died"].sum()),
        "healthy_reference_n": int(len(reference)),
        "hr": float(np.exp(model.params_["DM_common5_z"])),
        "ci_low": float(ci[0]),
        "ci_high": float(ci[1]),
        "p": float(model.summary.loc["DM_common5_z", "p"]),
        "ph_test_p_rank": float(ph_p),
        "covariates": covariates,
    }


def main9_model(frame: pd.DataFrame, label: str) -> dict[str, object]:
    """Reproduce the documented 9-marker score recipe from source-built data."""
    data = frame.copy()
    for column in CORE:
        data[column] = pd.to_numeric(data[column], errors="coerce").fillna(data[column].median())
    data["ln_crp"] = np.log(data["crp"] + 1)
    data["sqrt_glu"] = np.sqrt(data["glu"])
    data["ln_tc"] = np.log(data["tc"])
    data["ln_hdl"] = np.log(data["hdl"])
    data["ln_tg"] = np.log(data["tg"])
    markers = ["ln_crp", "sqrt_glu", "hba1c", "ln_tc", "ln_hdl", "ln_tg", "sbp", "dbp", "bmi"]
    reference = data[
        data["age"].between(45, 55) & data["bmi"].ge(18.5) & data["bmi"].lt(25) & data["egfr"].ge(60)
    ][markers].dropna()
    estimator = LedoitWolf().fit(reference.to_numpy())
    inverse = np.linalg.inv(estimator.covariance_)
    delta = data[markers].to_numpy() - reference.mean().to_numpy()
    data["DM9"] = np.sqrt(np.einsum("ij,jk,ik->i", delta, inverse, delta))
    data["DM9_z"] = (data["DM9"] - data["DM9"].mean()) / data["DM9"].std(ddof=1)
    model_data = data[["DM9_z", "age", "male", "fu_years", "died"]].dropna().copy()
    model = CoxPHFitter().fit(model_data, duration_col="fu_years", event_col="died")
    ci = np.exp(model.confidence_intervals_.loc["DM9_z"].to_numpy())
    ph_p = proportional_hazard_test(model, model_data, time_transform="rank").summary.loc["DM9_z", "p"]
    descriptive_columns = ["age", "bmi", "sbp", "dbp", "tc", "hdl", "crp", "glu", "creat", "DM9_z"]
    descriptives = {
        column: {
            "median": float(data[column].median()),
            "q25": float(data[column].quantile(0.25)),
            "q75": float(data[column].quantile(0.75)),
        }
        for column in descriptive_columns
    }
    descriptives["male_percent"] = float(100 * data["male"].mean())

    # This exploratory contrast now uses source-defined hypertension and diabetes
    # rather than the zero-filled legacy placeholders.  Only the lower and upper
    # DM tertiles in the low-proxy-risk stratum enter the comparison.
    data["traditional_high_risk"] = (
        data["age"].ge(65) | data["htn_bl"].eq(1) | data["dm_bl"].eq(1) | data["sbp"].ge(140)
    )
    lower_cut, upper_cut = data["DM9_z"].quantile([1 / 3, 2 / 3]).to_numpy()
    subgroup = data.loc[
        ~data["traditional_high_risk"] & ((data["DM9_z"] <= lower_cut) | (data["DM9_z"] > upper_cut)),
        ["DM9_z", "age", "male", "fu_years", "died"],
    ].copy()
    subgroup["high_dm"] = subgroup["DM9_z"].gt(upper_cut).astype(int)
    subgroup_model = CoxPHFitter().fit(
        subgroup[["high_dm", "age", "male", "fu_years", "died"]], duration_col="fu_years", event_col="died"
    )
    subgroup_ci = np.exp(subgroup_model.confidence_intervals_.loc["high_dm"].to_numpy())
    subgroup_result = {
        "low_dm_n": int(subgroup["high_dm"].eq(0).sum()),
        "low_dm_deaths": int(subgroup.loc[subgroup["high_dm"].eq(0), "died"].sum()),
        "high_dm_n": int(subgroup["high_dm"].eq(1).sum()),
        "high_dm_deaths": int(subgroup.loc[subgroup["high_dm"].eq(1), "died"].sum()),
        "hr": float(np.exp(subgroup_model.params_["high_dm"])),
        "ci_low": float(subgroup_ci[0]),
        "ci_high": float(subgroup_ci[1]),
        "p": float(subgroup_model.summary.loc["high_dm", "p"]),
        "low_risk_definition": "age <65 years, source-defined no hypertension/diabetes, and SBP <140 mmHg",
    }
    return {
        "label": label, "eligible_n_before_common5_complete_case": int(len(frame)),
        "n": int(len(model_data)), "deaths": int(model_data["died"].sum()), "healthy_reference_n": int(len(reference)),
        "hr": float(np.exp(model.params_["DM9_z"])), "ci_low": float(ci[0]), "ci_high": float(ci[1]),
        "p": float(model.summary.loc["DM9_z", "p"]), "ph_test_p_rank": float(ph_p),
        "markers": markers,
        "descriptives": descriptives,
        "exploratory_discordance": subgroup_result,
    }


def two_study_random_effects(first: dict[str, object], second: dict[str, object]) -> dict[str, float]:
    """Descriptive DerSimonian--Laird synthesis for the Figure 2 note only."""
    effects = np.log([float(first["hr"]), float(second["hr"])])
    variances = np.array([
        ((np.log(float(first["ci_high"])) - np.log(float(first["ci_low"]))) / (2 * 1.96)) ** 2,
        ((np.log(float(second["ci_high"])) - np.log(float(second["ci_low"]))) / (2 * 1.96)) ** 2,
    ])
    weights = 1 / variances
    fixed = float(np.sum(weights * effects) / np.sum(weights))
    q = float(np.sum(weights * (effects - fixed) ** 2))
    c = float(np.sum(weights) - np.sum(weights ** 2) / np.sum(weights))
    tau2 = max(0.0, (q - 1) / c)
    random_weights = 1 / (variances + tau2)
    pooled = float(np.sum(random_weights * effects) / np.sum(random_weights))
    se = float(np.sqrt(1 / np.sum(random_weights)))
    return {
        "hr": float(np.exp(pooled)), "ci_low": float(np.exp(pooled - 1.96 * se)),
        "ci_high": float(np.exp(pooled + 1.96 * se)), "q": q,
        "i2_percent": float(max(0.0, (q - 1) / q) * 100 if q else 0.0), "tau2": tau2,
    }


def legacy_audit(source: pd.DataFrame) -> dict[str, object]:
    legacy_path = DATA / "charls_raw.csv"
    if not legacy_path.is_file():
        return {"status": "not_available"}
    legacy = pd.read_csv(legacy_path, low_memory=False)
    legacy = standardise_id(legacy)
    comparison = legacy.merge(source, on="ID", how="inner", suffixes=("_legacy", "_source"), validate="one_to_one")
    map_pairs = {
        "age": "age", "male": "male", "crp": "crp", "glu": "glu", "hba1c": "hba1c", "tc": "tc",
        "tg": "tg", "hdl": "hdl", "ldl": "ldl", "creat": "creat", "ua": "ua", "wbc": "wbc",
        "hb": "hb", "plt": "plt", "waist": "waist", "sbp": "sbp", "dbp": "dbp",
    }
    agreement = {}
    for legacy_name, source_name in map_pairs.items():
        left = pd.to_numeric(comparison[f"{legacy_name}_legacy"], errors="coerce")
        right = pd.to_numeric(comparison[f"{source_name}_source"], errors="coerce")
        observed = left.notna() & right.notna()
        agreement[legacy_name] = {
            "paired_n": int(observed.sum()),
            "within_float_tolerance": float(np.isclose(left[observed], right[observed], rtol=1e-5, atol=1e-5).mean()),
        }
    death_match = comparison["died_legacy"].eq(comparison["died_source"])
    followup_match = np.isclose(
        pd.to_numeric(comparison["fu_years"], errors="coerce"), comparison["fu_years_legacy"], equal_nan=True
    )
    return {
        "status": "available",
        "linked_n": int(len(comparison)),
        "field_agreement": agreement,
        "outcome_agreement": {"death": float(death_match.mean()), "legacy_follow_up": float(followup_match.mean())},
        "legacy_placeholder_disease_flags": {
            "cvd_sum": float(pd.to_numeric(comparison["cvd_bl_legacy"], errors="coerce").fillna(0).sum()),
            "cancer_sum": float(pd.to_numeric(comparison["cancer_bl_legacy"], errors="coerce").fillna(0).sum()),
        },
    }


def main(source_root: Path = DEFAULT_SOURCE) -> None:
    source, hashes, counts = build_source_cohort(source_root)
    interview_dated = score_and_model(
        eligible(source, "fu_years_interview_observed", apply_disease_exclusions=True),
        "Source-rebuilt, source disease exclusions, interview-dated follow-up upper bound",
    )
    interview_dated_expanded = score_and_model(
        eligible(source, "fu_years_interview_observed", apply_disease_exclusions=True),
        "Source-rebuilt, source disease exclusions, interview-dated follow-up upper bound, expanded covariates",
        ["age", "male", "education_group", "smoking", "alcohol"],
    )
    legacy_compatible = score_and_model(
        eligible(source, "fu_years_legacy", apply_disease_exclusions=True),
        "Source-rebuilt, source disease exclusions, legacy-compatible follow-up",
    )
    wave_aware = score_and_model(
        eligible(source, "fu_years_wave_aware", apply_disease_exclusions=True),
        "Source-rebuilt, source disease exclusions, wave-aware censoring",
    )
    no_disease = score_and_model(
        eligible(source, "fu_years_legacy", apply_disease_exclusions=False),
        "Source-rebuilt audit, no source disease exclusions, legacy-compatible follow-up",
    )
    legacy_compatible_expanded = score_and_model(
        eligible(source, "fu_years_legacy", apply_disease_exclusions=True),
        "Source-rebuilt, source disease exclusions, legacy-compatible follow-up, expanded covariates",
        ["age", "male", "education_group", "smoking", "alcohol"],
    )
    wave_aware_expanded = score_and_model(
        eligible(source, "fu_years_wave_aware", apply_disease_exclusions=True),
        "Source-rebuilt, source disease exclusions, wave-aware censoring, expanded covariates",
        ["age", "male", "education_group", "smoking", "alcohol"],
    )
    main9_legacy = main9_model(
        eligible(source, "fu_years_legacy", apply_disease_exclusions=True),
        "Source-rebuilt 9-marker model, source disease exclusions, legacy-compatible follow-up",
    )
    main9_interview_dated = main9_model(
        eligible(source, "fu_years_interview_observed", apply_disease_exclusions=True),
        "Source-rebuilt 9-marker model, source disease exclusions, interview-dated follow-up upper bound",
    )
    main9_wave_aware = main9_model(
        eligible(source, "fu_years_wave_aware", apply_disease_exclusions=True),
        "Source-rebuilt 9-marker model, source disease exclusions, wave-aware censoring",
    )
    main9_no_egfr = main9_model(
        eligible(source, "fu_years_legacy", apply_disease_exclusions=True, apply_egfr_exclusion=False),
        "Source-rebuilt 9-marker model, source disease exclusions, no eGFR threshold sensitivity",
    )
    harmonized_path = DATA / "nhanes_common5_results_2026-08-27.json"
    if not harmonized_path.is_file():
        raise FileNotFoundError(f"Required NHANES harmonized result snapshot is missing: {harmonized_path}")
    nhanes_common5 = json.loads(harmonized_path.read_text(encoding="utf-8"))["results"]["nhanes_primary"]
    descriptive_meta = two_study_random_effects(interview_dated, nhanes_common5)
    payload = {
        "analysis_id": "charls_raw_source_reconstruction_2026-08-27",
        "source_files": {"location": "external official CHARLS modules; not redistributed", "sha256": hashes},
        "field_mapping": {
            "baseline_labs": "2015 Blood.dta", "blood_pressure": "2015 Biomarker.dta, mean of three readings",
            "BMI": "2015 Biomarker.dta weight/(height/100)^2 with prespecified physical plausibility bounds",
            "age_sex": "2015 Demographic_Background.dta",
            "education": "2015 Demographic_Background.bd001_w2_4 when 1--11, otherwise 2013 Demographic_Background.zbd001",
            "smoking_alcohol": "2015 Health_Status_and_Functioning.da061/da061_w3 and da067",
            "baseline_cvd": "2015 Health_Status_and_Functioning.dta: prior/current heart disease or stroke",
            "baseline_cancer": "2015 Health_Status_and_Functioning.dta: prior/current cancer",
            "mortality": "2018 and 2020 Sample_Infor.dta death flags; iyear/imonth are interview dates",
        },
        "source_counts": counts,
        "results": {
            "source_excluded_interview_dated": interview_dated,
            "source_excluded_interview_dated_expanded": interview_dated_expanded,
            "source_excluded_legacy_compatible": legacy_compatible,
            "source_excluded_wave_aware": wave_aware,
            "no_disease_exclusion_audit": no_disease,
            "source_excluded_legacy_compatible_expanded": legacy_compatible_expanded,
            "source_excluded_wave_aware_expanded": wave_aware_expanded,
            "source_excluded_9marker_legacy_compatible": main9_legacy,
            "source_excluded_9marker_interview_dated": main9_interview_dated,
            "source_excluded_9marker_wave_aware": main9_wave_aware,
            "source_excluded_9marker_no_egfr_threshold": main9_no_egfr,
        },
        "common5_two_cohort_descriptive_meta_analysis": descriptive_meta,
        "legacy_audit": legacy_audit(source),
        "interpretation_boundary": [
            "The primary source-rebuilt analysis uses individual baseline-to-observed-follow-up interview intervals. Death is known only at a follow-up interview, so its timing is an upper bound rather than an exact death date.",
            "The legacy-compatible follow-up convention is audited because it censors all non-events at 5.5 years.",
            "The wave-aware sensitivity censors at the last confirmed post-baseline wave and excludes participants with no post-baseline record.",
            "The disease mapping uses carried-forward and incident 2015 conditions; it must be reported as a source-defined reconstruction rather than assumed equivalent to the legacy placeholder fields.",
        ],
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    flow_path = DATA / "study_flow_2026-08-26.json"
    if flow_path.is_file():
        flow = json.loads(flow_path.read_text(encoding="utf-8"))
        flow.update({
            "charls_source_n": counts["blood_file_n"],
            "charls_age_excluded_n": counts["age_excluded"],
            "charls_age_eligible_n": counts["age_45_or_older"],
            "charls_disease_excluded_n": counts["disease_excluded_after_age"],
            "charls_no_disease_n": counts["no_disease_after_age"],
            "charls_egfr_excluded_n": counts["egfr_excluded_after_disease"],
            "charls_missing_excluded_n": counts["core_missing_excluded_after_egfr"],
            "charls_final_n": main9_interview_dated["n"],
            "charls_deaths": main9_interview_dated["deaths"],
            "charls_followup_years": "individual interview-dated follow-up",
        })
        flow_path.write_text(json.dumps(flow, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    rows = payload["results"]
    OUT_MD.write_text(
        "# CHARLS raw-source cohort reconstruction\n\n"
        "This executed reconstruction uses official CHARLS modules to build the cohort and outcome without using the prepared analytic CSV for construction. The legacy CSV was consulted only for the audit reported below.\n\n"
        "| Analysis | Eligible before score completion | N | Deaths | HR (95% CI) | P | PH-test P |\n|---|---:|---:|---:|---:|---:|---:|\n"
        + "\n".join(
            f"| {item['label']} | {item['eligible_n_before_common5_complete_case']:,} | {item['n']:,} | {item['deaths']:,} | {item['hr']:.3f} ({item['ci_low']:.3f}--{item['ci_high']:.3f}) | {item['p']:.3g} | {item['ph_test_p_rank']:.3g} |"
            for item in rows.values()
        )
        + "\n\n## Reporting boundary\n\nThe manuscript uses source-defined disease exclusions and individual interview-dated follow-up intervals as the primary convention. A death flag is observed at the follow-up interview rather than with an exact death date, so event times are upper bounds; the legacy-compatible and wave-aware conventions are sensitivity analyses. The legacy CSV is retained only as an audit comparator because its baseline CVD and cancer fields are zero-filled placeholders.\n",
        encoding="utf-8",
    )
    OUT_LOG.write_text(
        f"executed_utc={datetime.now(timezone.utc).replace(microsecond=0).isoformat()}\npython={sys.version}\nsource_root=external official CHARLS modules (not redistributed)\nsource_script={Path(__file__).name}\noutput_json={OUT_JSON}\noutput_markdown={OUT_MD}\n",
        encoding="utf-8",
    )
    print(json.dumps(payload, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_SOURCE)
