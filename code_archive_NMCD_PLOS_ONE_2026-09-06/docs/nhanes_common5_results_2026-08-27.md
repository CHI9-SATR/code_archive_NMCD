# NHANES component of the harmonized common-five-marker analysis

## Analysis boundary

This complete-case analysis estimates an association with all-cause mortality, not clinical risk prediction or reclassification. The source-rebuilt CHARLS component is generated separately by ``charls_raw_source_reconstruction.py``.

## Score and samples

Score: Ledoit--Wolf Mahalanobis distance from cohort-specific healthy references using log total cholesterol, log HDL cholesterol, systolic BP, diastolic BP and BMI. NHANES scores use a separate reference by survey wave.

- NHANES: N=15,339; deaths=2,648.

## Per-1-SD all-cause mortality associations

| Cohort/model | N | Deaths | HR (95% CI) | P | PH test P |
|---|---:|---:|---:|---:|---:|
| NHANES common-five, age/sex, wave-stratified | 15,339 | 2,648 | 1.134 (1.088--1.182) | 2.79e-09 | 0.911 |
| NHANES common-five, age/sex/education/smoking, wave-stratified | 15,323 | 2,643 | 1.148 (1.101--1.197) | 8.21e-11 | 0.954 |

## Reproduction boundary

The executable release pairs these NHANES estimates with separately rebuilt CHARLS estimates. It does not use the legacy prepared CHARLS file for any reported result.
