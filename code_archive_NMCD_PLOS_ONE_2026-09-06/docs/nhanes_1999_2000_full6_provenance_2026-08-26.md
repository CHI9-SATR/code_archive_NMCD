# NHANES 1999--2000 full6 extension: data provenance

Acquired at 2026-08-27T09:29:31+00:00 from the official public-use endpoints below. Raw XPT files are retained unchanged under `data/raw_public/` and are excluded from GitHub/code-archive release.

| File | Official URL | SHA-256 |
|---|---|---|
| `BMX.xpt` | https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/1999/DataFiles/BMX.xpt | `6b9bc4d998c0004fc42b213cc7f5bf347df937707f46d6d25fab926723a60500` |
| `BPX.xpt` | https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/1999/DataFiles/BPX.xpt | `ab99dc870f4d5fbec80642ad4b72bde73cb50d0ae630f01c9e74de5a309759f4` |

## Pilot and merge audit

- Official BMX rows: 9282; BPX rows: 9282.
- Existing eligible 1999--2000 CRP records: 2304.
- Matched complete full6 records: 2208; all-cause deaths: 1163; CVD deaths: 391.
- BP was the participant-level mean of the first three available official readings: {'systolic': ['BPXSY1', 'BPXSY2', 'BPXSY3'], 'diastolic': ['BPXDI1', 'BPXDI2', 'BPXDI3']}.

## Boundary

This extension is exploratory. It uses the existing local CRP cohort and public linked-mortality fields; it does not redistribute participant-level data or perform design-based survey variance estimation.
