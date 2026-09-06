# CHARLS raw-source cohort reconstruction

This executed reconstruction uses official CHARLS modules to build the cohort and outcome without using the prepared analytic CSV for construction. The legacy CSV was consulted only for the audit reported below.

| Analysis | Eligible before score completion | N | Deaths | HR (95% CI) | P | PH-test P |
|---|---:|---:|---:|---:|---:|---:|
| Source-rebuilt, source disease exclusions, interview-dated follow-up upper bound | 10,470 | 10,307 | 622 | 1.040 (0.987--1.095) | 0.143 | 0.436 |
| Source-rebuilt, source disease exclusions, interview-dated follow-up upper bound, expanded covariates | 10,470 | 3,623 | 339 | 1.040 (0.962--1.123) | 0.324 | 0.248 |
| Source-rebuilt, source disease exclusions, legacy-compatible follow-up | 10,662 | 10,496 | 622 | 1.048 (0.999--1.099) | 0.0549 | 0.313 |
| Source-rebuilt, source disease exclusions, wave-aware censoring | 10,470 | 10,307 | 622 | 1.043 (0.994--1.095) | 0.0875 | 0.3 |
| Source-rebuilt audit, no source disease exclusions, legacy-compatible follow-up | 12,424 | 12,188 | 799 | 1.072 (1.035--1.111) | 0.000134 | 0.722 |
| Source-rebuilt, source disease exclusions, legacy-compatible follow-up, expanded covariates | 10,662 | 3,677 | 339 | 1.055 (0.979--1.137) | 0.157 | 0.189 |
| Source-rebuilt, source disease exclusions, wave-aware censoring, expanded covariates | 10,470 | 3,623 | 339 | 1.051 (0.975--1.133) | 0.196 | 0.182 |
| Source-rebuilt 9-marker model, source disease exclusions, legacy-compatible follow-up | 10,662 | 10,662 | 651 | 1.059 (1.014--1.105) | 0.00956 | 0.225 |
| Source-rebuilt 9-marker model, source disease exclusions, interview-dated follow-up upper bound | 10,470 | 10,470 | 651 | 1.060 (1.014--1.107) | 0.0101 | 0.329 |
| Source-rebuilt 9-marker model, source disease exclusions, wave-aware censoring | 10,470 | 10,470 | 651 | 1.060 (1.015--1.107) | 0.00872 | 0.268 |
| Source-rebuilt 9-marker model, source disease exclusions, no eGFR threshold sensitivity | 10,671 | 10,671 | 655 | 1.058 (1.013--1.104) | 0.0107 | 0.234 |

## Reporting boundary

The manuscript uses source-defined disease exclusions and individual interview-dated follow-up intervals as the primary convention. A death flag is observed at the follow-up interview rather than with an exact death date, so event times are upper bounds; the legacy-compatible and wave-aware conventions are sensitivity analyses. The legacy CSV is retained only as an audit comparator because its baseline CVD and cancer fields are zero-filled placeholders.
