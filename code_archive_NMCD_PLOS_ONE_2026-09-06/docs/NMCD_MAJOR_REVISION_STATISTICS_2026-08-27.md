# NMCD major-revision statistical sensitivities

## Executed analyses and boundary

This report adds analyses that are executable from the current source files. It does **not** represent a complete NHANES complex-survey analysis because the local analytic inputs do not contain PSU or strata fields.

## CHARLS covariate-missingness sensitivity

The source-rebuilt, interview-dated CHARLS common-five model was re-fit after retaining score-complete participants and coding education, smoking, and alcohol missingness as explicit categories. This tests sensitivity to the restricted complete-case expanded model; it is not multiple imputation.

- N=10,307; deaths=622; per-1-SD HR 1.038 (0.986--1.093); P=0.155; PH-test P=0.428.
- Missing values retained: education=2,153, smoking=5,812, alcohol=12.

## NHANES sampling-weighted robust-variance sensitivity

- N=15,339; deaths=2,648; per-1-SD HR 1.193 (1.129--1.260); P=2.79e-10; PH-test P=1.
- The median supplied sampling weight was 24548.1 (range 1881.5--242386.7).
- This is a sampling-weighted robust Cox sensitivity, **not** a design-based NHANES variance analysis; SDMVPSU and SDMVSTRA are absent.

## Cross-cohort effect difference

| Comparison | CHARLS HR | NHANES HR | P for log-HR difference |
|---|---:|---:|---:|
| CHARLS versus manuscript NHANES common-five primary | 1.040 | 1.134 | 0.0108 |
| CHARLS versus NHANES sampling-weighted robust sensitivity | 1.040 | 1.193 | 0.000371 |

The two-cohort test quantifies heterogeneity but cannot determine whether it arises from populations, marker measurement, follow-up, or modelling. Therefore no combined participant-level or pooled effect should be presented as transportable.

## Exploratory high-DM contrasts: FDR transparency analysis

The Benjamini--Hochberg procedure was applied to all nine high-DM versus low-DM contrasts displayed in Table 3. These contrasts overlap in participants and marker sets, so q values are descriptive safeguards rather than confirmatory evidence.

| Table 3 row | Nominal P | BH-FDR q |
|---|---:|---:|
| Pooled lab-only (CRP+TC+HDL) | 0.0051 | 0.00656 |
| Pooled no-CRP (TC+HDL) | 0.00091 | 0.00205 |
| Three-cycle full6 | 0.000497 | 0.00205 |
| Cycle I/J pooled lab3 | 0.119 | 0.132 |
| Cycle I/J pooled full6 | 0.000289 | 0.00205 |
| Cycle I/J full6 no-CRP | 0.0008 | 0.00205 |
| Cycle I/J full8 | 0.002 | 0.003 |
| Cycle I full6 | 0.0012 | 0.00216 |
| CHARLS 9-marker | 0.132 | 0.132 |

## Required data supplement for the unresolved design gap

Download the official NHANES DEMO file for every analysed cycle and retain `SEQN`, `SDMVPSU`, and `SDMVSTRA`. Preserve the raw XPT files and a download/provenance log. After a field-level audit, merge these fields to the existing cohorts and re-fit the relevant models with a survey-design-capable survival procedure.
