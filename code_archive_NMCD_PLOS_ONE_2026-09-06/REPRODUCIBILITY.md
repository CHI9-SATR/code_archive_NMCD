# Reproducibility sequence for the PLOS ONE release

## 1. Verify the packaged PLOS release

From the archive root, with Python 3.12 available, run:

```text
python code/archive/verify_reproduction.py
```

This does not require participant-level data. It checks the packaged analysis snapshots, selected PLOS main-text and appendix values, manuscript/appendix files, and the three separate figure assets. It does **not** constitute a raw-data rerun.

## 2. Prepare authorised inputs for a full rerun

Create a Python 3.12 environment and install `requirements.lock.txt`. Obtain the prepared NHANES inputs, the official 1999--2000 NHANES XPT files, demographic XPT files, and the authorised CHARLS modules described in `docs/ANALYTIC_INPUTS_AND_PROVENANCE.md`. Do not add these participant-level or restricted files to a public repository.

Place them below `data/` using the locations expected by `code/archive/run_reproduction.py`. The source reconstruction uses CHARLS 2015 Blood, Biomarker, Demographic Background, Health Status and Functioning, and Sample Information modules; 2013 Demographic Background; and 2018/2020 Sample Information modules. Official NHANES source hashes and field mappings are in `docs/nhanes_1999_2000_full6_provenance_2026-08-26.md`.

## 3. Rerun the current PLOS analyses

```text
python code/archive/run_reproduction.py
```

The runner regenerates the stored analytical outputs and the historical Figure 1 source PDF, then runs the pre-flight verifier. The PLOS Figure 1 and Figure 2 EPS files are frozen upload assets; after a raw-data rerun, compare regenerated source output with these assets before creating a replacement. Figure 2's TeX source remains `figures/fig2_forest.tex`.

For exact mapping of every PLOS-facing claim to source data, scripts and frozen outputs, read `docs/PLOS_ONE_CLAIM_TO_OUTPUT_MAP.md`.

## 4. Release integrity

After changes, regenerate `MANIFEST.sha256`, create a ZIP archive, and record the ZIP SHA-256 alongside it. Before asserting public code availability in the submission, follow `docs/PLOS_ONE_REPOSITORY_UPLOAD_CHECKLIST.md` and verify a fresh clone of the deposited commit.
