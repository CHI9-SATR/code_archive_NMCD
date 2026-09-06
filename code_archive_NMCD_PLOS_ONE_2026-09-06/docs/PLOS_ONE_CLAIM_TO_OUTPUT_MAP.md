# PLOS ONE claim-to-output map

This map identifies the analytical source for each PLOS-facing value. Values labelled “snapshot” are packaged numerical outputs; they can be integrity checked without restricted data but cannot substitute for a fresh raw-data rerun.

| PLOS-facing content | Packaged evidence | Regeneration source | Status |
| --- | --- | --- | --- |
| Table 1 NHANES analytic sample: 17,804 participants, 3,446 deaths, 1,010 cardiovascular deaths | `data/study_flow_2026-08-26.json` | `code/analysis/table1_baseline.py` with authorised inputs | Snapshot |
| Table 2 CHARLS nine-marker all-cause estimate: 10,470 participants, 651 deaths, HR 1.060 | `data/charls_raw_source_reconstruction_2026-08-27.json`, key `source_excluded_9marker_interview_dated` | `code/analysis/charls_raw_source_reconstruction.py` | Snapshot plus rerunnable with authorised CHARLS modules |
| Table 2 CHARLS common-five all-cause estimate: 10,307 participants, 622 deaths, HR 1.040 | Same CHARLS snapshot, key `source_excluded_interview_dated` | Same source-reconstruction script | Snapshot plus rerunnable with authorised CHARLS modules |
| Table 2 NHANES six-marker all-cause / cardiovascular estimates: HR 1.095 / 1.230 | `data/validated_numbers.json`, keys `nhanes6.perSD_acm` and `nhanes6.perSD_cvd` | `code/analysis/legacy_nhanes6_validated_pipeline.py` with `data/nhanes_raw.csv` | Frozen validated output; raw input excluded |
| Harmonised NHANES common-five estimates: HR 1.134 / 1.148 | `data/nhanes_common5_results_2026-08-27.json` | `code/analysis/harmonized_common5_crosscohort.py` | Snapshot plus rerunnable with authorised inputs |
| Design-based NHANES common-five sensitivity: 15,339 records, 2,648 deaths, HR 1.193, df 124 | `data/nhanes_design_based_common5_2026-08-27.json` | `code/analysis/nhanes_design_based_common5.py` | Snapshot plus rerunnable with authorised inputs |
| Appendix high-DM sensitivity: HR 2.08; 28 deaths | `data/full6_threecycle_results_2026-08-26.json` | `code/analysis/extend_full6_threecycle_1999_2000.py` | Snapshot plus rerunnable with authorised inputs |
| Figure 1 | `figures/Fig1.eps` | `code/figure_render/render_fig1_study_flow.py` produces historical source PDF; compare/export before replacing EPS | Frozen PLOS upload asset |
| Figure 2 | `figures/Fig2.eps`, source `figures/fig2_forest.tex` | Compile TeX after confirming analysis output | Frozen PLOS upload asset |
| S1 Figure | `figures/S1_Fig.pdf` | Packaged supplementary asset | Frozen PLOS upload asset |

## Important boundary for the legacy six-marker script

`legacy_nhanes6_validated_pipeline.py` was retained to document and regenerate only the NHANES six-marker values in the PLOS main table. It contains an older CHARLS analysis branch whose inputs, analysis population and result are not the PLOS CHARLS analysis. Do not use that branch to substantiate any PLOS CHARLS claim; use `charls_raw_source_reconstruction.py` instead.

## PLOS submission scope

`manuscript/PLOS_ONE_manuscript.tex` and its PDF are the current main submission files. `manuscript/S1_Appendix.tex` and its PDF are the current supplement. The PLOS initial submission uses the three separate figure files above. Former Figure 3 and EJPC graphical-abstract materials remain only as legacy working files and are outside the PLOS submission.

## Inputs deliberately excluded

Participant-level and prepared analytic datasets are not included: CHARLS modules, NHANES analytic CSVs, and source XPT files. They must be obtained and used under their custodians' terms, following `docs/ANALYTIC_INPUTS_AND_PROVENANCE.md`. Therefore, the packaged verifier is a pre-flight consistency check rather than evidence of an independent full rerun.
