# Analytic inputs and provenance

## Reproduction scope

This release reproduces the current manuscript's reported analyses from three prepared NHANES analytic inputs, two official NHANES XPT files, and official CHARLS modules. Participant-level files are deliberately excluded because they remain subject to the custodians' access and data-use terms.

The release is an analytic-reproduction package. It does not automate source-data download or redistribute linked mortality data. The current CHARLS estimates are rebuilt directly from official CHARLS modules; the prior prepared CHARLS file is not required and is not used by the runner.

## Required inputs

| File or directory | Role | Access route |
|---|---|---|
| `data/nhanes_raw.csv` | Prepared pooled NHANES 6-marker and common-five input | Derive locally from authorised public NHANES components and linked mortality files. |
| `data/crp_cohort_analytic.csv` | Prepared CRP-inclusive NHANES cohort | Derive locally from authorised NHANES files. |
| `data/crp_cohort_raw.csv` | Prepared CRP cohort with I/J full6 variables | Derive locally from authorised NHANES files. |
| `data/raw_public/nhanes_1999_2000/BMX.xpt` | Official 1999--2000 Body Measures file | Download unchanged from NCHS. |
| `data/raw_public/nhanes_1999_2000/BPX.xpt` | Official 1999--2000 Blood Pressure file | Download unchanged from NCHS. |
| `data/raw_private/CHARLS/` | Official CHARLS 2015 Blood, Biomarker, Demographic Background, Health Status and Functioning, Sample Information; 2013 Demographic Background; 2018/2020 Sample Information modules | Obtain unchanged through authorised CHARLS access. |

Do not commit participant-level data to GitHub. The XPT checksums and field mapping are in `docs/nhanes_1999_2000_full6_provenance_2026-08-26.md`; the exact CHARLS module checksums and fields are in `data/charls_raw_source_reconstruction_2026-08-27.json`.

## Reproduction command

```text
python code/archive/run_reproduction.py
```

The runner checks all required inputs, regenerates all reported analysis snapshots, Table 1 rows, Figure 1 and Figure 3, and verifies selected current manuscript estimates. Figure 2 is maintained as audited TeX source and should be compiled after the runner completes.

## Explicit boundary

The current public release does not include a fully automated upstream NHANES harmonisation pipeline because the prepared NHANES inputs contain linked mortality variables. It does include a raw-source CHARLS reconstruction path. No result in the current manuscript should be reproduced from the obsolete prepared CHARLS input or historic scripts outside this release.
