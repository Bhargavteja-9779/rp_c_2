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

## Completed 2026-12-03 (revision run and documents)
- Full run: 603/603 jobs, no errors (BGLR 1.1.4; network: zenodo.org, cran.r-project.org). One simulation job hit a
  race on the genotype cache (X.npy); `load_X` now writes atomically and the job was re-run.
- Results rebuilt (aggregate, secondary analyses, figures, tables, `results/key_numbers_rev.json`).
- Text checked against the numbers. Changes made where the results did not support the draft wording:
  * paired tests vs CV+/SCP under R2 are not significant after Holm (P = 0.082 / 0.104): Results, Abstract and
    response (R1 point 5) now say the mean difference is large but varies between traits;
  * CalPred-style on pool A ties KinCP under R2 (0.037): "lowest error" claims qualified;
  * KinCP is ~nominal in the least-related quintile on average (0.898); only the per-unit worst quintile is below
    nominal: Results, Discussion and Limitations corrected;
  * ablation: removing normalisation slightly lowered the R2 error; text now says B and C are partly
    interchangeable once pool A is present;
  * CalPred-style random pool not significantly worse (P = 0.220); LightGBM vs CV+ not significant (P = 0.651);
  * pine small clusters reported from the data (1, 2 and 14 trees); group contrast described per dataset;
  * BGLR timing taken from R1 (no cached draws); n_bayes_fits = distinct training sets fitted (782);
  * Table 3 caption: Holm adjustment is over 9 alternatives x 2 regimes (18 tests).
  * Abstract 249 words.
- Built: `manuscript/Revised_Manuscript_clean.docx` (+ PDF render), `Revised_Manuscript_marked.docx`,
  `Response_to_Reviewers.docx/.md` (35 line references), `Cover_Letter_Revision.docx/.md`,
  `supplementary/File_S1.pdf`, `File_S2_supplementary_tables.xlsx`, `File_S3_code.zip`,
  `manuscript/revision_figures/Figure1-8 (PDF, PNG)`.

## Pre-submission pass (2026-12-03, after independent review)
- Interval-score, KinCP-LCP guarantee (now "approximate"), comparator list, mass-floor, ablation (why B is kept),
  Bayes-vs-PEV P-value, simulation by QTL, k = 10 boundary in 5 datasets, inner k = 5 rationale, pre-specification
  wording, group CV+ P and over-coverage, LightGBM units, abstract ranges/regime: all revised in the text.
- Supplementary figures renumbered S1-S7 in order of first citation; main figures/tables cited in order.
- References: page ranges, LNCS volume, Ahlinder volume, Sun et al. empty author, "Pinus taeda L.", "Genetics".
- 7 new DOIs verified on Crossref. Response: timing sentence removed; signatures as in the original cover letter.
- build_letters: bare page numbers no longer break anchor matching (33 anchors).

## GENETICS style pass (2026-12-03, against the author instructions supplied by the authors)
- US spelling; numerals for numbers (title now "across 10 plant and animal species"); abbreviations defined at
  first use (GBLUP, RKHS, CV+, SD, CI, QTL, CE, IS, LR, BGLR); article summary 103 words, third person, no acronyms;
  affiliation with postal code; panel labels a/b on all multi-panel figures and lower-case panel references in
  legends; alt text under every legend; Discussion no longer repeats Results numbers; LLM use described in
  Materials and methods (model name/version placeholder for the authors); journal name "GENETICS" in references.
- Figures embedded (200 dpi) after the tables; separate 600-dpi PDF/PNG files in manuscript/revision_figures.

## Authors must check
- Replace "[AUTHORS: INSERT MODEL NAME AND VERSION]" in Materials and methods (Use of a large language model).
- DOIs of the 7 new references (`supplementary/citations/manual_refs.json`).
- Author details, the funding statement and the AI disclosure.
