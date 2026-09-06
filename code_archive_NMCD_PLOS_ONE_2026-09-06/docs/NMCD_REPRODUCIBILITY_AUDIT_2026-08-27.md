# NMCD reproducibility audit — 2026-08-27

## Scope and finding

The NMCD-targeted release is a data-free analytic-reproduction package. It regenerates the current manuscript's CHARLS source-rebuilt estimates, NHANES common-five estimates, NHANES sensitivity analyses, Table 1 rows, and figure sources when the documented authorised inputs are supplied. It does not redistribute participant-level data.

## Repair completed

The former release path executed a prepared-CHARLS analysis that returned a superseded per-SD HR of 1.076. The current manuscript instead uses official-module CHARLS reconstruction: 9-marker HR 1.060 (N=10,470; 651 deaths) and interview-dated common-five HR 1.040 (N=10,307; 622 deaths). The obsolete prepared-CHARLS file, its result snapshot, and its old verifier assertion are removed from the NMCD release path.

## Current executable chain

1. `harmonized_common5_crosscohort.py` recomputes the NHANES common-five component.
2. `charls_raw_source_reconstruction.py` rebuilds CHARLS directly from official modules and then combines the current CHARLS and NHANES components only for the descriptive two-study summary.
3. `table1_baseline.py` builds the CHARLS Table 1 row from the raw-source reconstruction and the NHANES rows from the documented NHANES inputs.
4. The remaining analysis and figure scripts regenerate the reported NHANES sensitivity outputs and figures.
5. `verify_reproduction.py` checks the current values and required regenerated assets.

## Verified release boundary

The code is suitable for a public analytic-reproduction repository once the authors choose a licence and deposit the generated `code_archive_NMCD_2026-08-27.zip`. Before submission, replace the local-archive wording in the manuscript with the public repository URL and persistent release identifier. Do not claim a fully automated end-to-end source-download pipeline for NHANES until the exact upstream harmonisation code and permitted source mappings are deposited.
