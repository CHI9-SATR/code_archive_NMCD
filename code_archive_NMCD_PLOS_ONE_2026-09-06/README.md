# PLOS ONE reproducibility archive

This archive supports the PLOS ONE initial-submission manuscript *Cohort-specific associations between cardiometabolic biomarker network distance and mortality in Chinese and US population cohorts*. It is a derived 6 September 2026 release of the earlier NMCD/EJPC working archive; that earlier archive is not overwritten.

## Included

- Analysis scripts, analysis plans and machine-readable result snapshots.
- PLOS ONE main manuscript and S1 Appendix sources/PDFs in `manuscript/`.
- Separate initial-submission figure files in `figures/` (`Fig1.eps`, `Fig2.eps` and `S1_Fig.pdf`).
- A PLOS claim-to-output map and an upload checklist in `docs/`.
- A SHA-256 inventory in `MANIFEST.sha256`.

`manuscript/manuscript_v2.tex` and legacy figure-rendering scripts are retained only as historical working materials. They are not the current PLOS submission files.

## Reporting boundary

The PLOS manuscript reports cohort-specific, exploratory associations. It does not claim causality, a transported common score, or clinical prediction. The PLOS main manuscript omits the former Figure 3 and graphical abstract; scripts for those historical assets are intentionally not called by the PLOS runner.

## What can be verified without restricted data

Run `python code/archive/verify_reproduction.py` from the archive root. This pre-flight check validates the packaged result snapshots, key reported numbers, PLOS manuscript/appendix files and separate figure assets. It is an integrity and reporting-consistency check, not a fresh participant-level data analysis.

For the NHANES six-marker row in the PLOS main table, the frozen values are in `data/validated_numbers.json`. The retained `code/analysis/legacy_nhanes6_validated_pipeline.py` may be used only to regenerate that NHANES component with the documented private input; its older CHARLS branch is not a source for any PLOS CHARLS result.

## Full rerun with authorised inputs

No participant-level CHARLS or NHANES analytic files are redistributed. Obtain CHARLS from https://charls.pku.edu.cn/ and NHANES/linked mortality files from https://wwwn.cdc.gov/nchs/nhanes/ and the NCHS Data Linkage Program, subject to their terms. Place the authorised inputs as described in `docs/ANALYTIC_INPUTS_AND_PROVENANCE.md`, install `requirements.lock.txt`, then run `python code/archive/run_reproduction.py`.

## Public-release status

This folder is ready for a repository upload, but it has not been uploaded by this update. The existing GitHub repository currently contains empty placeholder files and must be replaced with this release's real files before the PLOS Data Availability Statement can be treated as fulfilled. See `docs/PLOS_ONE_REPOSITORY_UPLOAD_CHECKLIST.md`.
