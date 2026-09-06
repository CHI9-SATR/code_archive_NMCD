#!/usr/bin/env python3
"""Run the current PLOS ONE analyses from authorised local inputs.

This runner reproduces the reported analyses from the prepared NHANES inputs,
official CHARLS modules and 1999--2000 NHANES XPT files described in
docs/ANALYTIC_INPUTS_AND_PROVENANCE.md. It never downloads or redistributes
participant-level source data. The obsolete prepared CHARLS file is not a
required input and is not used for reported estimates.

The PLOS Figure 1 and Figure 2 EPS files are frozen submission assets. Figure
2 is maintained as the audited TeX source ``figures/fig2_forest.tex``; compare
any regenerated source with the frozen asset before replacing it.
"""
from __future__ import annotations

import subprocess
import sys
import argparse
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PYTHON = sys.executable
REQUIRED_INPUTS = [
    "data/nhanes_raw.csv",
    "data/crp_cohort_analytic.csv",
    "data/crp_cohort_raw.csv",
    "data/raw_public/nhanes_1999_2000/BMX.xpt",
    "data/raw_public/nhanes_1999_2000/BPX.xpt",
    "data/raw_public/nhanes_demographics/DEMO_B.XPT",
    "data/raw_public/nhanes_demographics/DEMO_C.XPT",
    "data/raw_public/nhanes_demographics/DEMO_D.XPT",
    "data/raw_public/nhanes_demographics/DEMO_E.XPT",
    "data/raw_public/nhanes_demographics/DEMO_F.XPT",
    "data/raw_public/nhanes_demographics/DEMO_G.XPT",
    "data/raw_public/nhanes_demographics/DEMO_H.XPT",
    "data/raw_public/nhanes_demographics/DEMO_I.XPT",
    "data/raw_private/CHARLS/CHARLS_2015/Blood.dta",
    "data/raw_private/CHARLS/CHARLS_2015/Biomarker.dta",
    "data/raw_private/CHARLS/CHARLS_2015/Demographic_Background.dta",
    "data/raw_private/CHARLS/CHARLS_2015/Health_Status_and_Functioning.dta",
    "data/raw_private/CHARLS/CHARLS_2015/Sample_Infor.dta",
    "data/raw_private/CHARLS/CHARLS_2013/Demographic_Background.dta",
    "data/raw_private/CHARLS/CHARLS_2018/Sample_Infor.dta",
    "data/raw_private/CHARLS/CHARLS_2020/Sample_Infor.dta",
]
STEPS = [
    "code/analysis/rerun_cycle_IJ_full6.py",
    "code/analysis/table1_baseline.py",
    "code/analysis/expanded_adjustment_sensitivity.py",
    "code/analysis/extend_full6_threecycle_1999_2000.py",
    "code/analysis/harmonized_common5_crosscohort.py",
    "code/analysis/charls_raw_source_reconstruction.py",
    "code/analysis/nmcd_major_revision_sensitivities.py",
    "code/analysis/nhanes_design_based_common5.py",
    "code/figure_render/render_fig1_study_flow.py",
    "code/archive/verify_reproduction.py",
]


def main() -> None:
    parser = argparse.ArgumentParser(description="Reproduce the current PLOS ONE manuscript analyses.")
    parser.add_argument(
        "--charls-root", type=Path, default=ROOT / "data" / "raw_private" / "CHARLS",
        help="Official CHARLS module directory (default: data/raw_private/CHARLS).",
    )
    args = parser.parse_args()
    charls_default = ROOT / "data" / "raw_private" / "CHARLS"
    missing = []
    for item in REQUIRED_INPUTS:
        candidate = ROOT / item
        if str(candidate).startswith(str(charls_default)):
            candidate = args.charls_root / candidate.relative_to(charls_default)
        if not candidate.is_file():
            missing.append(str(candidate))
    if missing:
        raise FileNotFoundError(
            "Prepared analytic inputs are missing. See docs/ANALYTIC_INPUTS_AND_PROVENANCE.md:\n"
            + "\n".join(missing)
        )
    for relative in STEPS:
        script = ROOT / relative
        print(f"\n=== Running {relative} ===")
        command = [PYTHON, str(script)]
        if relative in {"code/analysis/charls_raw_source_reconstruction.py", "code/analysis/table1_baseline.py"}:
            command.append(str(args.charls_root))
        if relative == "code/analysis/nmcd_major_revision_sensitivities.py":
            command.extend(["--charls-root", str(args.charls_root)])
        subprocess.run(command, cwd=ROOT, check=True)
    print("\nReproduction completed and key outputs were verified.")


if __name__ == "__main__":
    main()
