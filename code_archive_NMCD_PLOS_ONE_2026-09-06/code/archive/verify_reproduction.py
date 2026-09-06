#!/usr/bin/env python3
"""Pre-flight verification for the PLOS ONE reproducibility release.

The check validates bundled snapshots and reporting assets. It intentionally
does not claim to reanalyse restricted participant-level data.
"""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ASSETS = [
    "data/expanded_analysis_results_2026-08-26.json", "data/full6_threecycle_results_2026-08-26.json",
    "data/nhanes_common5_results_2026-08-27.json", "data/charls_raw_source_reconstruction_2026-08-27.json",
    "data/nmcd_major_revision_sensitivities_2026-08-27.json", "data/nhanes_design_based_common5_2026-08-27.json",
    "data/study_flow_2026-08-26.json", "data/validated_numbers.json", "figures/Fig1.eps", "figures/Fig2.eps",
    "figures/S1_Fig.pdf", "manuscript/PLOS_ONE_manuscript.tex", "manuscript/PLOS_ONE_manuscript.pdf",
    "manuscript/S1_Appendix.tex", "manuscript/S1_Appendix.pdf",
]


def assert_close(label: str, observed: float, expected: float, tolerance: float = 0.005) -> None:
    if abs(float(observed) - expected) > tolerance:
        raise AssertionError(f"{label}: expected {expected}, observed {observed}")
    print(f"verified {label}: {observed}")


def main() -> None:
    missing = [asset for asset in ASSETS if not (ROOT / asset).is_file()]
    if missing:
        raise FileNotFoundError("Missing PLOS release asset(s):\\n" + "\\n".join(missing))
    extension = json.loads((ROOT / "data/full6_threecycle_results_2026-08-26.json").read_text(encoding="utf-8"))
    assert_close("three-cycle high-DM HR (appendix sensitivity)", extension["high_dm_vs_low_dm_age_sex_cycle_stratified"]["hr"], 2.08)
    if int(extension["contrast_counts"]["high_dm_deaths"]) != 28:
        raise AssertionError("three-cycle high-DM death count mismatch")
    print("verified three-cycle high-DM deaths: 28")
    harmonized = json.loads((ROOT / "data/nhanes_common5_results_2026-08-27.json").read_text(encoding="utf-8"))
    assert_close("harmonized NHANES common-five HR", harmonized["results"]["nhanes_primary"]["hr"], 1.134)
    assert_close("harmonized NHANES common-five expanded HR", harmonized["results"]["nhanes_expanded_sensitivity"]["hr"], 1.148)
    source_rebuild = json.loads((ROOT / "data/charls_raw_source_reconstruction_2026-08-27.json").read_text(encoding="utf-8"))["results"]
    for key, label, expected_n, expected_deaths, expected_hr in (
        ("source_excluded_interview_dated", "CHARLS common-five", 10307, 622, 1.040),
        ("source_excluded_9marker_interview_dated", "CHARLS nine-marker main", 10470, 651, 1.060),
        ("source_excluded_interview_dated_expanded", "CHARLS common-five expanded", 3623, 339, 1.040),
    ):
        result = source_rebuild[key]
        if int(result["n"]) != expected_n or int(result["deaths"]) != expected_deaths:
            raise AssertionError(f"{label} sample mismatch: {result['n']} / {result['deaths']}")
        assert_close(f"{label} HR", result["hr"], expected_hr)
    validated = json.loads((ROOT / "data/validated_numbers.json").read_text(encoding="utf-8"))
    assert_close("PLOS main-table NHANES six-marker all-cause HR", validated["nhanes6"]["perSD_acm"][0], 1.095)
    assert_close("PLOS main-table NHANES six-marker cardiovascular HR", validated["nhanes6"]["perSD_cvd"][0], 1.230)
    study_flow = json.loads((ROOT / "data/study_flow_2026-08-26.json").read_text(encoding="utf-8"))
    for key, expected in (("nhanes_final_n", 17804), ("nhanes_deaths", 3446), ("nhanes_cvd_deaths", 1010)):
        if int(study_flow[key]) != expected:
            raise AssertionError(f"study-flow {key}: expected {expected}, observed {study_flow[key]}")
    print("verified PLOS Table 1 NHANES analytic counts")
    design = json.loads((ROOT / "data/nhanes_design_based_common5_2026-08-27.json").read_text(encoding="utf-8"))
    if design["linkage"]["analytic_records"] != 15339 or design["linkage"]["deaths"] != 2648:
        raise AssertionError("design-based NHANES linkage sample mismatch")
    assert_close("design-based NHANES common-five HR", design["model"]["point_estimate_hr"], 1.193)
    if int(design["design"]["design_df"]) != 124:
        raise AssertionError("design-based NHANES degrees-of-freedom mismatch")
    manuscript = (ROOT / "manuscript/PLOS_ONE_manuscript.tex").read_text(encoding="utf-8")
    if "Cohort-specific associations" not in manuscript or "do not establish a transportable common score" not in manuscript:
        raise AssertionError("PLOS manuscript framing text is missing")
    print(f"verified {len(ASSETS)} packaged PLOS assets and reporting checks")
    print("Note: this is a snapshot-and-asset pre-flight check, not a raw-data rerun.")


if __name__ == "__main__":
    main()
