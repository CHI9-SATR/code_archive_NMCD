# NHANES demographics full-collection audit

## Scope

Read-only audit of the ten official NHANES public demographics XPT files used only to supply design variables for the existing analytic cohorts. No raw file was changed; no merge, recoding, exclusion, imputation, or survival analysis was performed.

## Data dictionary

| Field | Intended use |
| --- | --- |
| `SEQN` | Respondent sequence number used to link public NHANES components. |
| `SDMVPSU` | Masked variance pseudo-primary sampling unit for public-use variance estimation. |
| `SDMVSTRA` | Masked variance pseudo-stratum for public-use variance estimation. |
| `SDDSRVYR` | NHANES survey-cycle code. |
| `WTMEC2YR` | Two-year MEC examination sample weight; suitability is confirmed after linkage to the analytic cohort. |

## File-level audit

| Cycle | File | Records | Required fields | SEQN duplicates | SDDSRVYR | PSU / strata levels | Positive MEC weights | Pass |
| --- | --- | ---: | --- | ---: | --- | --- | ---: | --- |
| 1999-2000 | `DEMO.XPT` | 9,965 | complete | 0 | [1.0] | 3 / 13 | 9,965 | yes |
| 2001-2002 | `DEMO_B.XPT` | 11,039 | complete | 0 | [2.0] | 2 / 15 | 11,039 | yes |
| 2003-2004 | `DEMO_C.XPT` | 10,122 | complete | 0 | [3.0] | 2 / 15 | 10,122 | yes |
| 2005-2006 | `DEMO_D.XPT` | 10,348 | complete | 0 | [4.0] | 2 / 15 | 10,348 | yes |
| 2007-2008 | `DEMO_E.XPT` | 10,149 | complete | 0 | [5.0] | 2 / 16 | 10,149 | yes |
| 2009-2010 | `DEMO_F.XPT` | 10,537 | complete | 0 | [6.0] | 3 / 15 | 10,537 | yes |
| 2011-2012 | `DEMO_G.XPT` | 9,756 | complete | 0 | [7.0] | 3 / 14 | 9,756 | yes |
| 2013-2014 | `DEMO_H.XPT` | 10,175 | complete | 0 | [8.0] | 2 / 15 | 10,175 | yes |
| 2015-2016 | `DEMO_I.XPT` | 9,971 | complete | 0 | [9.0] | 2 / 15 | 9,971 | yes |
| 2017-2018 | `DEMO_J.XPT` | 9,254 | complete | 0 | [10.0] | 2 / 15 | 9,254 | yes |

## Audit outcome

- Total raw records across the ten files: 101,316.
- Duplicate `SEQN` records across cycles: 0.
- Documentation pages retained: 10.
- Conclusion: `PASS_FOR_LINKAGE_PREPARATION`.

The design fields have passed availability and identity checks. The next step, if the author approves, is a processing copy that links only the five listed fields to the existing analytic inputs. Cycle-specific public-use masked variance units will be treated as design variables; all models and limitations will retain that qualification.
