#!/usr/bin/env python3
"""Build a data-free, checksummed reproducibility archive for this submission.

The archive intentionally excludes CHARLS and NHANES source/derived person-level
data.  Users must obtain those data from the respective custodians, honour their
terms, and then place the expected input files under ``data/`` before rerunning.
"""
from __future__ import annotations

import hashlib
import shutil
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ARCHIVE = ROOT / "code_archive_NMCD_2026-08-27"
ZIP = ROOT / "code_archive_NMCD_2026-08-27.zip"
ZIP_SHA = ROOT / "code_archive_NMCD_2026-08-27.zip.sha256"

INCLUDE = [
    "code/archive/build_ejpc_code_archive.py",
    "code/archive/run_reproduction.py",
    "code/archive/verify_reproduction.py",
    "code/analysis/rerun_cycle_IJ_full6.py",
    "code/analysis/table1_baseline.py",
    "code/analysis/expanded_adjustment_sensitivity.py",
    "code/analysis/extend_full6_threecycle_1999_2000.py",
    "code/analysis/harmonized_common5_crosscohort.py",
    "code/analysis/charls_raw_source_reconstruction.py",
    "code/analysis/nmcd_major_revision_sensitivities.py",
    "code/analysis/nhanes_design_based_common5.py",
    "code/figure_render/render_fig1_study_flow.py",
    "code/figure_render/fig1_strobe.template.tex",
    "code/figure_render/render_fig3_systemsweep.py",
    "code/figure_render/create_ejpc_graphical_abstract.py",
    "docs/expanded_analysis_plan_2026-08-26.yaml",
    "docs/nhanes_common5_results_2026-08-27.md",
    "docs/nhanes_common5_execution_2026-08-27.log",
    "docs/charls_raw_source_reconstruction_plan_2026-08-27.yaml",
    "docs/charls_raw_source_reconstruction_2026-08-27.md",
    "docs/charls_raw_source_reconstruction_2026-08-27.log",
    "docs/NMCD_MAJOR_REVISION_STATISTICS_2026-08-27.md",
    "docs/nmcd_major_revision_sensitivities_execution_2026-08-27.log",
    "docs/nhanes_survey_design_field_collection_plan_2026-08-27.yaml",
    "docs/NHANES_DESIGN_BASED_COMMON5_ANALYSIS_PLAN_2026-08-27.yaml",
    "docs/NHANES_DESIGN_BASED_COMMON5_2026-08-27.md",
    "docs/nhanes_design_based_common5_execution_2026-08-27.log",
    "docs/nhanes_design_based_common5_execution_record_2026-08-27.yaml",
    "docs/data_audit/NHANES_DEMOGRAPHICS_FULL_COLLECTION_AUDIT_2026-08-27.md",
    "docs/data_audit/nhanes_demographics_collection_log_2026-08-27.json",
    "docs/nhanes_1999_2000_full6_extension_plan_2026-08-26.yaml",
    "docs/nhanes_1999_2000_full6_provenance_2026-08-26.md",
    "docs/full6_threecycle_extension_2026-08-26.md",
    "docs/ANALYTIC_INPUTS_AND_PROVENANCE.md",
    "docs/NMCD_REPRODUCIBILITY_AUDIT_2026-08-27.md",
    ".gitignore",
    "data/expanded_analysis_results_2026-08-26.json",
    "data/table1_reproduced_rows_2026-08-26.tex",
    "data/study_flow_2026-08-26.json",
    "data/full6_threecycle_results_2026-08-26.json",
    "data/nhanes_common5_results_2026-08-27.json",
    "data/charls_raw_source_reconstruction_2026-08-27.json",
    "data/nmcd_major_revision_sensitivities_2026-08-27.json",
    "data/nhanes_design_based_common5_2026-08-27.json",
    "manuscript/manuscript_v2.tex",
    "manuscript/supplementary_materials.tex",
    "manuscript/references_verified.bib",
    "figures/fig2_forest.tex",
]

README = """# NMCD reproducibility archive

This archive contains the canonical analysis and figure-rendering code for
the manuscript *Cardiometabolic biomarker network distance and mortality in
Chinese and US population cohorts* (NMCD-targeted candidate, 27 August 2026).

## What is included

- Exact analysis plans and machine-readable result snapshots.
- Canonical scripts for the reported analyses and figure sources, including the
  source-rebuilt CHARLS component, the NHANES common-five component and final
  Figure 2 TeX source.
- LaTeX manuscript sources and verified bibliography.
- A SHA-256 manifest generated at archive build time.

## What is deliberately excluded

No participant-level CHARLS or NHANES files are redistributed. Obtain CHARLS
from https://charls.pku.edu.cn/ and NHANES/linked mortality files from
https://wwwn.cdc.gov/nchs/nhanes/ and the NCHS Data Linkage Program, subject to
their current terms. The user is responsible for data-use compliance.

## Reproduction environment

Python 3.12.10; numpy 1.26.4; pandas 2.3.3; scipy 1.17.1; lifelines 0.30.3;
scikit-learn 1.9.0; matplotlib 3.11.1. Install `requirements.lock.txt`.

## Expected private inputs

Place the three prepared NHANES project inputs under `data/`, the official
1999--2000 `BMX.xpt` and `BPX.xpt` files under
`data/raw_public/nhanes_1999_2000/`, and the official demographic XPT files
`DEMO_B.XPT` through `DEMO_I.XPT` under
`data/raw_public/nhanes_demographics/`, as described in
`docs/ANALYTIC_INPUTS_AND_PROVENANCE.md`, and the official CHARLS modules
under `data/raw_private/CHARLS/`. The source reconstruction requires 2015 Blood,
Biomarker, Demographic Background, Health Status and Functioning, and Sample
Information modules; 2013 Demographic Background; and 2018/2020 Sample
Information modules. These files are not included here.
The official XPT hashes and field mapping are documented in
`docs/nhanes_1999_2000_full6_provenance_2026-08-26.md`. The CHARLS module
fields and hashes are recorded in the raw-source reconstruction result
snapshot. The obsolete prepared CHARLS analytic file is neither required nor
used by the current release. Run
`python code/archive/run_reproduction.py` to rerun every reported analysis,
render all manuscript figures, and verify selected published estimates.

## Release status

This is a local, versioned archive, not a public repository deposit and not a
DOI. Before journal submission, deposit this exact release in a public
repository/archive, verify the selected licence and add the resulting permanent
URL/persistent identifier to the manuscript Data Availability Statement.
"""

REPRO = """# Reproduction sequence

1. Create a Python 3.12 environment and install `requirements.lock.txt`.
2. Obtain the prepared analytic inputs and the two official 1999--2000 NHANES
   XPT files under the data custodians' terms, as
   documented in `docs/ANALYTIC_INPUTS_AND_PROVENANCE.md`.
3. Place them in `data/` (not supplied in this archive) and validate their
   identities against `data/analytic_input_manifest_2026-08-26.json`.
4. From the project root, run:

```text
python code/archive/run_reproduction.py
```

The expanded analysis script reproduces the pre-specified demographic-adjustment,
cycle-stratified and complete-marker sensitivity checks. The harmonized
common-five script recomputes the NHANES cross-cohort component, and the
raw-source reconstruction script regenerates all reported CHARLS primary,
common-five and expanded-covariate estimates. Their
plans and exact result snapshots are included in `docs/` and `data/`. Figure 2
can be regenerated from `figures/fig2_forest.tex` with a TeX distribution after
the analysis output has been verified. The major-revision sensitivity script
then regenerates the current CHARLS missing-category model, the NHANES
sampling-weighted robust-variance sensitivity, the masked-design common-five
Taylor-linearized sensitivity, the cross-cohort difference tests and the Table
3 FDR transparency analysis. The official demographic XPT files are needed
for the masked PSU/strata analysis and are not redistributed.

## Integrity check

After extraction, calculate SHA-256 hashes and compare them with
`MANIFEST.sha256`. The ZIP-file checksum is supplied alongside the archive as
`code_archive_NMCD_2026-08-27.zip.sha256`.
"""

REQUIREMENTS = """numpy==1.26.4
pandas==2.3.3
scipy==1.17.1
lifelines==0.30.3
scikit-learn==1.9.0
matplotlib==3.11.1
requests==2.32.5
"""


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def copy_included_files() -> None:
    for relative in INCLUDE:
        source = ROOT / relative
        if not source.is_file():
            raise FileNotFoundError(f"Required archive input is missing: {source}")
        destination = ARCHIVE / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, destination)


def main() -> None:
    if ARCHIVE.exists():
        shutil.rmtree(ARCHIVE)
    if ZIP.exists():
        ZIP.unlink()
    if ZIP_SHA.exists():
        ZIP_SHA.unlink()
    ARCHIVE.mkdir(parents=True)
    copy_included_files()
    (ARCHIVE / "README.md").write_text(README, encoding="utf-8")
    (ARCHIVE / "REPRODUCIBILITY.md").write_text(REPRO, encoding="utf-8")
    (ARCHIVE / "requirements.lock.txt").write_text(REQUIREMENTS, encoding="utf-8")
    (ARCHIVE / "LICENSE_STATUS.md").write_text(
        "No licence is assigned in this local archive. The authors must choose and verify a licence before public deposit.\n",
        encoding="utf-8",
    )
    manifest_lines = []
    for item in sorted(path for path in ARCHIVE.rglob("*") if path.is_file()):
        manifest_lines.append(f"{sha256(item)}  {item.relative_to(ARCHIVE).as_posix()}")
    (ARCHIVE / "MANIFEST.sha256").write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")
    with zipfile.ZipFile(ZIP, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as zf:
        for item in sorted(path for path in ARCHIVE.rglob("*") if path.is_file()):
            zf.write(item, item.relative_to(ARCHIVE.parent))
    ZIP_SHA.write_text(f"{sha256(ZIP)}  {ZIP.name}\n", encoding="utf-8")
    print(f"Created {ARCHIVE}")
    print(f"Created {ZIP}")
    print(f"Archive SHA-256: {sha256(ZIP)}")


if __name__ == "__main__":
    main()
