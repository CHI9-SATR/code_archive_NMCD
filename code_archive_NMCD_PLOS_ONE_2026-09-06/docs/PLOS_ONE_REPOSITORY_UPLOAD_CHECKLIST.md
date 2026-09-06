# PLOS ONE repository-upload checklist

1. Upload the contents of this PLOS ONE archive to the root of `https://github.com/CHI9-SATR/code_archive_NMCD`. Do not upload the repository's existing empty placeholder files as the release.
2. Exclude participant-level or access-controlled CHARLS files, prepared analytic CSVs, restricted mortality linkage files, and any credentials.
3. Keep `LICENSE_STATUS.md` unchanged until the authors choose and confirm a licence compatible with the included code and third-party materials.
4. Make the repository public, create a tagged release or otherwise record the exact public commit, and update the manuscript Data Availability Statement only after confirming that real files are visible at the cited URL.
5. Clone that exact public commit into a clean directory and run `python code/archive/verify_reproduction.py`. Retain the successful output with the submission records.
6. If a DOI is minted, add it to the PLOS Data Availability Statement and cite the specific tagged release; otherwise cite the stable repository URL and commit/tag.

The current PLOS manuscript correctly asks the authors to verify repository availability. Do not replace that cautious wording with an assertion of public archiving until steps 1--5 are complete.
