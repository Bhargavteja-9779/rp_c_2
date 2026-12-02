# Handoff: GENETICS revision (GENETICS-2026-310117)

Branch: `claude/serene-allen-xw9uqp`. Status on 2026-12-02 21:31 UTC.

## Done (committed)
- Code: Bayesian GBLUP via BGLR (`code/src/kincp/models/bayes.py`, `code/scripts/R/bglr_gblup.R`),
  KinCP-LCP / RLCP (`code/src/kincp/conformal/methods.py`), dataset-specific deployment groups
  (`code/src/kincp/data/groups.py`), runner regime `R2g` (displayed as R2; old k=5 shown as R2k5),
  BGLR limited to seed 1 for maize and seeds 1-3 for barley and pig. 15 tests pass.
- Scripts: `aggregate.py`, `secondary_analyses.py` (group analysis), `make_figures.py` (Fig2 workflow, FigS1),
  `make_tables.py` (Table1 groups, Table2 calibration, Table3 paired tests, TableS_*),
  `key_numbers_rev.py` -> `results/key_numbers_rev.json`,
  `build_revision.py` -> clean DOCX (pandoc, native equations, line numbers),
  `build_letters.py` -> marked DOCX, response with line numbers resolved from a LibreOffice PDF render, cover letter,
  `package_supplement.py` -> File S1 PDF, S2 xlsx, S3 zip.
- Manuscript sources in `manuscript/src_rev/`: 01_front, 02_intro, 03_methods, 04_results, 05_discussion, 06_end,
  tables.json, figures.json, text_tokens.json (abstract, article summary), response.md, cover_letter.md.
  Supplement sources: `supplementary/S_revision_supplement.md` and `supplementary/S9_deviations.md` (D8 added).

## Not done
The full experiment run (603 jobs) was interrupted at the start. No new results exist yet.

## Steps to finish (run from `Target_Journal_Submission/code`)
1. Install the environment.
   - `pip install markdown`
   - `apt-get install -y libreoffice-math`, needed so LibreOffice renders the equations.
   - R needs BGLR from cran.r-project.org.
   - pandoc, soffice and pdftotext are required.
2. Prepare the data and run the experiments.
   - `PYTHONPATH=src python3 scripts/prepare_data.py`. It downloads from Zenodo.
   - `PYTHONPATH=src nohup python3 experiments/run_experiments.py --mode full --n-jobs 4 &`. This takes about 3-4 h. Jobs whose results already exist are skipped.
3. Build the results.
   - `PYTHONPATH=src python3 scripts/aggregate.py full`
   - `secondary_analyses.py`
   - `make_figures.py`
   - `make_tables.py`
   - `key_numbers_rev.py`
4. Check the wording of `04_results.md` and `05_discussion.md` against `results/key_numbers_rev.json`. Several sentences were written from expected directions. Check in particular:
   - the R2k5 conclusions;
   - the pine small clusters;
   - the group heterogeneity;
   - that KinCP has the lowest conditional error;
   - the comparison against the Bayesian intervals.

   Then check that the abstract is at most 250 words.
5. Build the documents.
   - `python3 scripts/build_revision.py`
   - `python3 scripts/build_letters.py`
   - `python3 scripts/package_supplement.py`

   Then inspect the DOCX and PDF renders.
6. Copy Fig1–Fig8 (PDF/PNG) as separate figure files, then commit and push.

## Authors must check
- DOIs of the 7 new references (`supplementary/citations/manual_refs.json`).
- Author details, the funding statement and the AI disclosure.
