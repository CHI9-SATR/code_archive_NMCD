#!/usr/bin/env python3
"""Extend the exploratory NHANES full6 analysis to 1999--2000.

The existing CRP cohort already contains the 1999--2000 analytic records and
public linked-mortality fields, but its local source mirror lacked the official
Body Measures (BMX) and Blood Pressure (BPX) files.  This script preserves
those official XPT files unchanged, merges BMI and the first three valid blood
pressure readings by ``SEQN``, and executes a three-cycle full6 analysis.

The extension is exploratory and is reported separately from the original I/J
analysis.  It does not alter the original input cohort or claim a
design-based survey analysis.
"""
from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test
from sklearn.covariance import LedoitWolf

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "data" / "crp_cohort_raw.csv"
RAW_DIR = ROOT / "data" / "raw_public" / "nhanes_1999_2000"
BMX = RAW_DIR / "BMX.xpt"
BPX = RAW_DIR / "BPX.xpt"
COHORT_OUT = ROOT / "data" / "full6_threecycle_analytic_2026-08-26.csv"
RESULT_OUT = ROOT / "data" / "full6_threecycle_results_2026-08-26.json"
REPORT_OUT = ROOT / "docs" / "full6_threecycle_extension_2026-08-26.md"
PROVENANCE_OUT = ROOT / "docs" / "nhanes_1999_2000_full6_provenance_2026-08-26.md"

MARKERS = ["ln_crp", "ln_tc", "ln_hdl", "sbp", "dbp", "bmi"]
RAW_URLS = {
    "BMX.xpt": "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/1999/DataFiles/BMX.xpt",
    "BPX.xpt": "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/1999/DataFiles/BPX.xpt",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def first_existing(frame: pd.DataFrame, columns: list[str]) -> list[str]:
    return [column for column in columns if column in frame.columns]


def add_1999_measurements(source: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Merge official 1999--2000 BMI and BP into the pre-existing CRP records."""
    missing = [path for path in [BMX, BPX] if not path.is_file()]
    if missing:
        raise FileNotFoundError("Missing official raw file(s): " + ", ".join(map(str, missing)))
    bmi = pd.read_sas(BMX, format="xport")
    bp = pd.read_sas(BPX, format="xport")
    for frame in [source, bmi, bp]:
        frame["SEQN"] = pd.to_numeric(frame["SEQN"], errors="coerce")

    old = source[source["cycle"].eq("late90s")].copy()
    bpx_systolic = first_existing(bp, ["BPXSY1", "BPXSY2", "BPXSY3"])
    bpx_diastolic = first_existing(bp, ["BPXDI1", "BPXDI2", "BPXDI3"])
    if "BMXBMI" not in bmi.columns or len(bpx_systolic) != 3 or len(bpx_diastolic) != 3:
        raise ValueError("The official files do not contain the expected BMI and first three BP readings.")
    # The pre-existing local frame contains empty placeholder columns with the
    # same NHANES names.  Rename the official fields before merging so the
    # analysis cannot accidentally read a placeholder rather than the download.
    official_bmi = bmi[["SEQN", "BMXBMI"]].rename(columns={"BMXBMI": "official_BMXBMI"})
    bp_columns = [*bpx_systolic, *bpx_diastolic]
    official_bp_names = {column: f"official_{column}" for column in bp_columns}
    official_bp = bp[["SEQN", *bp_columns]].rename(columns=official_bp_names)
    attached = old.merge(official_bmi, on="SEQN", how="left", validate="one_to_one").merge(
        official_bp, on="SEQN", how="left", validate="one_to_one"
    )
    attached["bmi"] = pd.to_numeric(attached["official_BMXBMI"], errors="coerce")
    attached["sbp"] = attached[[official_bp_names[column] for column in bpx_systolic]].apply(
        pd.to_numeric, errors="coerce"
    ).mean(axis=1, skipna=True)
    attached["dbp"] = attached[[official_bp_names[column] for column in bpx_diastolic]].apply(
        pd.to_numeric, errors="coerce"
    ).mean(axis=1, skipna=True)
    complete = attached.dropna(subset=["bmi", "sbp", "dbp"]).copy()
    audit = {
        "source_records": int(len(old)),
        "bmx_rows": int(len(bmi)),
        "bpx_rows": int(len(bp)),
        "matched_bmi": int(attached["bmi"].notna().sum()),
        "matched_sbp": int(attached["sbp"].notna().sum()),
        "matched_dbp": int(attached["dbp"].notna().sum()),
        "complete_full6_n": int(len(complete)),
        "complete_full6_deaths": int(complete["died"].sum()),
        "complete_full6_cvd_deaths": int(complete["cvd_death"].sum()),
        "bpx_readings": {"systolic": bpx_systolic, "diastolic": bpx_diastolic},
    }
    return complete, audit


def prepare_threecycle(source: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    old, audit = add_1999_measurements(source)
    recent = source[source["cycle"].isin(["I", "J"])].copy()
    recent = recent.dropna(subset=["bmi", "sbp", "dbp"]).copy()
    cohort = pd.concat([old, recent], ignore_index=True, sort=False)
    for raw, logged in [("crp", "ln_crp"), ("tc", "ln_tc"), ("hdl", "ln_hdl")]:
        if raw == "crp":
            cohort[logged] = np.log(pd.to_numeric(cohort[raw], errors="coerce") + 1)
        else:
            cohort[logged] = np.log(pd.to_numeric(cohort[raw], errors="coerce"))
    # Existing DM convention: retain participants with complete BMI/BP, and
    # median-impute occasional laboratory-marker gaps within each cycle.
    for marker in MARKERS:
        cohort[marker] = cohort.groupby("cycle")[marker].transform(lambda series: series.fillna(series.median()))
    required = ["age", "male", "fu_years", "died", *MARKERS]
    cohort = cohort.dropna(subset=required).copy().reset_index(drop=True)
    audit["threecycle_n"] = int(len(cohort))
    audit["threecycle_deaths"] = int(cohort["died"].sum())
    audit["threecycle_cvd_deaths"] = int(cohort["cvd_death"].sum())
    audit["by_cycle"] = (
        cohort.groupby("cycle").agg(n=("SEQN", "size"), deaths=("died", "sum"), cvd_deaths=("cvd_death", "sum")).to_dict("index")
    )
    return cohort, audit


def add_score_and_contrast(cohort: pd.DataFrame) -> pd.DataFrame:
    data = cohort.copy().reset_index(drop=True)
    score = np.full(len(data), np.nan)
    for _, sub in data.groupby("cycle", sort=True):
        reference = sub[(sub["age"] >= 45) & (sub["age"] <= 55)][MARKERS].dropna()
        if len(reference) < 3:
            reference = sub[MARKERS].dropna()
        estimator = LedoitWolf().fit(reference.to_numpy())
        inverse = np.linalg.inv(estimator.covariance_)
        center = reference.mean().to_numpy()
        values = sub[MARKERS].to_numpy()
        score[sub.index] = np.sqrt(np.einsum("ij,jk,ik->i", values - center, inverse, values - center))
    data["DM"] = score
    data["DM_z"] = (data["DM"] - data["DM"].mean()) / data["DM"].std(ddof=1)
    ratio = data["tc"] / data["hdl"].replace(0, np.nan)
    ratio_80 = float(ratio.quantile(0.8))
    data["tc_hdl_ratio"] = ratio
    data["low_proxy_risk"] = ((data["age"] < 65) & (data["sbp"] < 140) & (ratio < ratio_80))
    high_dm_cutpoint = float(data["DM_z"].quantile(0.67))
    data["high_dm"] = (data["DM_z"] >= high_dm_cutpoint).astype(int)
    return data


def model_frame(data: pd.DataFrame, exposure: str, stratified: bool) -> pd.DataFrame:
    columns = [exposure, "fu_years", "died", "age", "male"] + (["cycle"] if stratified else [])
    return data[columns].dropna().copy()


def fit_cox(data: pd.DataFrame, exposure: str, stratified: bool = False, penalizer: float | None = None) -> dict:
    frame = model_frame(data, exposure, stratified)
    fitter = CoxPHFitter(penalizer=penalizer or 0.0)
    fitter.fit(frame, duration_col="fu_years", event_col="died", strata="cycle" if stratified else None)
    ci = np.exp(fitter.confidence_intervals_.loc[exposure].to_numpy())
    ph_p = float(proportional_hazard_test(fitter, frame, time_transform="rank").summary.loc[exposure, "p"])
    return {
        "n": int(len(frame)),
        "deaths": int(frame["died"].sum()),
        "hr": float(np.exp(fitter.params_[exposure])),
        "ci_low": float(ci[0]),
        "ci_high": float(ci[1]),
        "p": float(fitter.summary.loc[exposure, "p"]),
        "ph_test_p_rank": ph_p,
        "stratified_by_cycle": stratified,
        "penalizer": penalizer,
    }


def fit_expanded_contrast(contrast: pd.DataFrame, include_education: bool, stratified: bool = True) -> dict:
    """Demographic sensitivity; score components are never adjustment covariates."""
    frame = contrast.copy()
    frame.loc[frame["DMDEDUC2"].isin([7, 9]), "DMDEDUC2"] = np.nan
    covariates = ["age", "male", "RIDRETH1"] + (["DMDEDUC2"] if include_education else [])
    columns = ["high_dm", "fu_years", "died", *covariates]
    if stratified:
        columns.append("cycle")
    frame = frame[columns].dropna().copy()
    categoricals = ["RIDRETH1"] + (["DMDEDUC2"] if include_education else [])
    model = pd.get_dummies(frame, columns=categoricals, drop_first=True, dtype=float)
    fitter = CoxPHFitter()
    fitter.fit(model, duration_col="fu_years", event_col="died", strata="cycle" if stratified else None)
    ci = np.exp(fitter.confidence_intervals_.loc["high_dm"].to_numpy())
    ph_p = float(proportional_hazard_test(fitter, model, time_transform="rank").summary.loc["high_dm", "p"])
    return {
        "n": int(len(frame)),
        "deaths": int(frame["died"].sum()),
        "high_dm_n": int(frame["high_dm"].sum()),
        "high_dm_deaths": int(frame.loc[frame["high_dm"] == 1, "died"].sum()),
        "low_dm_n": int((frame["high_dm"] == 0).sum()),
        "low_dm_deaths": int(frame.loc[frame["high_dm"] == 0, "died"].sum()),
        "hr": float(np.exp(fitter.params_["high_dm"])),
        "ci_low": float(ci[0]),
        "ci_high": float(ci[1]),
        "p": float(fitter.summary.loc["high_dm", "p"]),
        "ph_test_p_rank": ph_p,
        "stratified_by_cycle": stratified,
        "covariates": covariates,
    }


def contrast_subset(data: pd.DataFrame) -> pd.DataFrame:
    contrast = data[data["low_proxy_risk"]].copy()
    contrast["high_dm"] = contrast["high_dm"].astype(int)
    return contrast.reset_index(drop=True)


def leave_one_exposed_event_out(contrast: pd.DataFrame) -> dict:
    event_rows = contrast.index[(contrast["high_dm"] == 1) & (contrast["died"] == 1)].tolist()
    estimates = []
    for row in event_rows:
        fitted = fit_cox(contrast.drop(index=row).reset_index(drop=True), "high_dm", stratified=True)
        estimates.append(fitted["hr"])
    return {
        "exposed_events_examined": int(len(event_rows)),
        "hr_min": float(min(estimates)),
        "hr_max": float(max(estimates)),
        "hr_median": float(np.median(estimates)),
    }


def bootstrap_contrast(contrast: pd.DataFrame, draws: int = 500, seed: int = 20260826) -> dict:
    """Participant bootstrap within cycle; score labels remain fixed from the observed cohort."""
    rng = np.random.default_rng(seed)
    estimates: list[float] = []
    groups = [group.reset_index(drop=True) for _, group in contrast.groupby("cycle", sort=True)]
    for _ in range(draws):
        sample = pd.concat(
            [group.iloc[rng.integers(0, len(group), size=len(group))] for group in groups], ignore_index=True
        )
        try:
            estimates.append(fit_cox(sample, "high_dm", stratified=True)["hr"])
        except (np.linalg.LinAlgError, ValueError):
            continue
    values = np.asarray(estimates)
    return {
        "draws_requested": draws,
        "draws_successful": int(len(values)),
        "seed": seed,
        "hr_median": float(np.median(values)),
        "ci_2_5": float(np.quantile(values, 0.025)),
        "ci_97_5": float(np.quantile(values, 0.975)),
    }


def rounded(value: object) -> object:
    if isinstance(value, float):
        # Do not turn valid small P values into an apparent zero.
        return value if abs(value) < 0.0001 else round(value, 6)
    if isinstance(value, dict):
        return {key: rounded(item) for key, item in value.items()}
    if isinstance(value, list):
        return [rounded(item) for item in value]
    return value


def write_reports(audit: dict, results: dict) -> None:
    hashes = {name: sha256(RAW_DIR / name) for name in RAW_URLS}
    stamp = datetime.now(timezone.utc).replace(microsecond=0).isoformat()
    PROVENANCE_OUT.write_text(
        "# NHANES 1999--2000 full6 extension: data provenance\n\n"
        f"Acquired at {stamp} from the official public-use endpoints below. Raw XPT files are retained unchanged under `data/raw_public/` and are excluded from GitHub/code-archive release.\n\n"
        "| File | Official URL | SHA-256 |\n|---|---|---|\n"
        + "\n".join(f"| `{name}` | {url} | `{hashes[name]}` |" for name, url in RAW_URLS.items())
        + "\n\n## Pilot and merge audit\n\n"
        f"- Official BMX rows: {audit['bmx_rows']}; BPX rows: {audit['bpx_rows']}.\n"
        f"- Existing eligible 1999--2000 CRP records: {audit['source_records']}.\n"
        f"- Matched complete full6 records: {audit['complete_full6_n']}; all-cause deaths: {audit['complete_full6_deaths']}; CVD deaths: {audit['complete_full6_cvd_deaths']}.\n"
        f"- BP was the participant-level mean of the first three available official readings: {audit['bpx_readings']}.\n"
        "\n## Boundary\n\nThis extension is exploratory. It uses the existing local CRP cohort and public linked-mortality fields; it does not redistribute participant-level data or perform design-based survey variance estimation.\n",
        encoding="utf-8",
    )
    contrast = results["contrast_counts"]
    base = results["high_dm_vs_low_dm_age_sex_cycle_stratified"]
    race_adjusted = results["high_dm_vs_low_dm_age_sex_race_cycle_stratified"]
    expanded = results["high_dm_vs_low_dm_age_sex_race_education_cycle_stratified"]
    per_sd = results["per_1sd_dm_age_sex_cycle_stratified"]
    loo = results["leave_one_exposed_event_out"]
    boot = results["bootstrap_fixed_score_labels"]
    REPORT_OUT.write_text(
        "# Three-cycle NHANES full6 extension\n\n"
        "## Design\n\n"
        "Exploratory extension of the original I/J full6 analysis. The 1999--2000 cycle was added after merging official public BMX and BPX data to the pre-existing CRP cohort. DM was estimated with a per-cycle healthy reference and Ledoit--Wolf covariance. The original operational low-proxy-risk rule and upper-tertile high-DM contrast were retained; the TC/HDL and DM cut points were recalculated within the expanded three-cycle cohort.\n\n"
        "## Cohort\n\n"
        f"Three-cycle full6 cohort: N={audit['threecycle_n']:,}; {audit['threecycle_deaths']:,} all-cause deaths. The low-proxy-risk contrast contains {contrast['n']:,} participants: high DM {contrast['high_dm_n']:,} ({contrast['high_dm_deaths']:,} deaths) and low DM {contrast['low_dm_n']:,} ({contrast['low_dm_deaths']:,} deaths).\n\n"
        "## Estimates\n\n"
        f"- Per-1-SD DM, age/sex-adjusted Cox stratified by cycle: HR {per_sd['hr']:.3f} (95% CI {per_sd['ci_low']:.3f}--{per_sd['ci_high']:.3f}); P={per_sd['p']:.3g}.\n"
        f"- Proportional-hazards diagnostic: the continuous per-1-SD estimate had rank-based P={per_sd['ph_test_p_rank']:.3g} and is therefore descriptive only; the primary high-DM contrast had rank-based P={base['ph_test_p_rank']:.3g}.\n"
        f"- High DM versus low DM within low-proxy-risk participants, age/sex-adjusted Cox stratified by cycle: HR {base['hr']:.3f} (95% CI {base['ci_low']:.3f}--{base['ci_high']:.3f}); P={base['p']:.3g}.\n"
        f"- Age, sex and race/ethnicity adjustment, stratified by cycle: N={race_adjusted['n']:,}; high-DM/low-DM deaths {race_adjusted['high_dm_deaths']}/{race_adjusted['low_dm_deaths']}; HR {race_adjusted['hr']:.3f} (95% CI {race_adjusted['ci_low']:.3f}--{race_adjusted['ci_high']:.3f}); P={race_adjusted['p']:.3g}.\n"
        f"- Education-adjusted complete-case sensitivity: N={expanded['n']:,}; high-DM/low-DM deaths {expanded['high_dm_deaths']}/{expanded['low_dm_deaths']}; HR {expanded['hr']:.3f} (95% CI {expanded['ci_low']:.3f}--{expanded['ci_high']:.3f}); P={expanded['p']:.3g}. This restricted analysis has fewer exposed events and is not the primary estimate.\n"
        f"- Leave-one-exposed-event-out HR range: {loo['hr_min']:.3f}--{loo['hr_max']:.3f} across {loo['exposed_events_examined']} exposed deaths.\n"
        f"- Participant bootstrap (fixed score labels, {boot['draws_successful']}/{boot['draws_requested']} successful draws): median HR {boot['hr_median']:.3f}; percentile interval {boot['ci_2_5']:.3f}--{boot['ci_97_5']:.3f}.\n\n"
        "## Interpretation boundary\n\n"
        "The expanded analysis improves event information but remains exploratory, uses an operational low-risk proxy rather than a validated clinical risk score, and lacks design-based survey variance estimation. It must not be presented as clinical reclassification validation.\n",
        encoding="utf-8",
    )


def main() -> None:
    source = pd.read_csv(SOURCE, low_memory=False)
    cohort, audit = prepare_threecycle(source)
    scored = add_score_and_contrast(cohort)
    scored.to_csv(COHORT_OUT, index=False)
    contrast = contrast_subset(scored)
    contrast_counts = {
        "n": int(len(contrast)),
        "deaths": int(contrast["died"].sum()),
        "high_dm_n": int((contrast["high_dm"] == 1).sum()),
        "high_dm_deaths": int(contrast.loc[contrast["high_dm"] == 1, "died"].sum()),
        "low_dm_n": int((contrast["high_dm"] == 0).sum()),
        "low_dm_deaths": int(contrast.loc[contrast["high_dm"] == 0, "died"].sum()),
    }
    results = {
        "analysis_id": "nhanes_full6_threecycle_1999_2000_extension",
        "source": str(SOURCE.relative_to(ROOT)),
        "raw_official_files": {name: {"url": url, "sha256": sha256(RAW_DIR / name)} for name, url in RAW_URLS.items()},
        "cohort_audit": audit,
        "contrast_counts": contrast_counts,
        "per_1sd_dm_age_sex": fit_cox(scored, "DM_z"),
        "per_1sd_dm_age_sex_cycle_stratified": fit_cox(scored, "DM_z", stratified=True),
        "high_dm_vs_low_dm_age_sex": fit_cox(contrast, "high_dm"),
        "high_dm_vs_low_dm_age_sex_cycle_stratified": fit_cox(contrast, "high_dm", stratified=True),
        "high_dm_vs_low_dm_age_sex_race_cycle_stratified": fit_expanded_contrast(contrast, include_education=False, stratified=True),
        "high_dm_vs_low_dm_age_sex_race_education_cycle_stratified": fit_expanded_contrast(contrast, include_education=True, stratified=True),
        "high_dm_vs_low_dm_ridge_0_1_cycle_stratified": fit_cox(contrast, "high_dm", stratified=True, penalizer=0.1),
        "leave_one_exposed_event_out": leave_one_exposed_event_out(contrast),
        "bootstrap_fixed_score_labels": bootstrap_contrast(contrast, draws=200),
        "notes": [
            "This is an exploratory three-cycle extension; it does not replace the original I/J analysis without transparent reporting.",
            "The ridge-penalized Cox fit is not a Firth correction and is reported only as a shrinkage sensitivity analysis.",
            "No survey strata/PSU variables are available in the prepared local cohort; no design-based variance analysis was performed.",
        ],
    }
    results = rounded(results)
    RESULT_OUT.write_text(json.dumps(results, indent=2, ensure_ascii=False), encoding="utf-8")
    write_reports(audit, results)
    print(json.dumps(results, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
