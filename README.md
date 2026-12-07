# ORCHID compound-thermochemistry models

This repository contains the code and derived tables for Fig. 11 of the [ORCHID paper](https://arxiv.org/abs/2610.41164). It predicts formation enthalpies and entropies at 298.15 K relative to the standard element reference (SER), using CALPHAD values from ORCHID-Hulls. These targets are model values. The method was designed by Dongwon Shin; this code re-implements it on ORCHID-Hulls v2026.10.1 and adds an evaluation in which whole binary systems are withheld. A comparison with his original analysis was made; its data are not included.

## Inputs

Use release v2026.10.1 of [ORCHID-Hulls](https://doi.org/10.5281/zenodo.24909109), corresponding to orchid-data tag `v2026.10.1` (commit `ff1a39f9bc08b169635696e2530d09854b9f55f5`). Place its `calphad-sgte/` directory under `data/hulls/`, including `catalog.json` and the assessment JSON files.

The matching SGTE binary TDB files are the supplementary archive `1-s2.0-S0364591625000367-mmc3.zip` of [Hallstedt, The SGTE collection of binary datasets, Calphad 89 (2025) 102833](https://doi.org/10.1016/j.calphad.2025.102833), released under CC BY 4.0 (SHA-256 `6a0d53de8a1141fc77ae2a1636794bfe90d6c8bb74b144c70eae960ff976747d`). Unzip its TDB files into `databases/sgte-binary/`. The hull documents identify the required filenames and SHA-256 hashes in `provenance.source_path` and `provenance.source_sha256`. Cite Hallstedt and the original assessment named in each TDB header.

The corrected TiS-17Hir hull additionally requires `derived/databases/sgte-binary/TiS-17Hir.tdb` under `TDB_ROOT`, with SHA-256 `b8e704cc876f0b9c183285aa41e9422e98253f8eacff9d6fb5ac03b8611a8d75`. The original supplementary archive alone does not supply these corrected bytes.

Raw inputs are not bundled. `HULLS` overrides the hull root (default: `data/hulls/` relative to this repository); `TDB_ROOT` overrides the root containing `databases/sgte-binary/` (default: this repository). `extract_cohort.py --hulls` also accepts the hull root. Set overrides to directories containing the same release files.

## Run

The original environment used Python 3.13.15. Package versions are pinned in `requirements.txt`.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
PY=.venv/bin/python sh scripts/run_all.sh
```

`PY` selects the interpreter (default: `python3`). The pipeline writes the CSV and JSON outputs at the repository root and both parity figures under `figures/`. Run in a separate copy to retain the bundled reference outputs. To redraw only Fig. 11 from those outputs:

```sh
.venv/bin/python scripts/fig_imc_parity_paper.py
```

The bundled `scripts/style.py` supplies the paper settings. The paper figure uses Arial; Matplotlib can discover an installed copy, or `ORCHID_FONT_DIR` can identify a directory containing the font files. Fonts are not bundled. Without Arial, the renderer may substitute another font, which changes the appearance.

## Outputs and Fig. 11

`data_all_assessments.csv` contains the extracted compound records. `nk_reference.csv` and `tdb_entropy_terms.csv` supply the Neumann–Kopp entropy screen. `cohort.csv` retains identifiers, flags and cohort membership. `oof_predictions.csv` and `metrics.json` contain predictions and evaluation results.

The main enthalpy cohort has 2,533 records in 636 systems, and the entropy cohort has 2,490 records in 630 systems after the convention-fixed labels are excluded. The enthalpy model uses 69 features and histogram gradient boosting; the entropy model adds the weighted SER entropy and uses a random forest. The Bartel descriptors use the source implementation's approximate reduced mass. The cohort rules, fallbacks and hyperparameters are retained in the scripts.

`figures/fig_imc_parity.pdf` and `.png` reproduce the four-panel layout of Fig. 11. Panels a/b show enthalpy and c/d entropy; a/c show the full fit and b/d show out-of-fold predictions for seed 0. The displayed held-out metrics are means over seeds 0, 1 and 2 using five folds grouped by binary system. The figure JSON records panel counts and displayed metrics. Entropy points outside the plotting window are drawn at its edge. `metrics.json` also includes random-record splits, released deterministic folds, baselines and the all-assessment sensitivity run.

For v1.0.0, a rerun from the public inputs in a clean copy reproduced both PNG figures and the figure data byte for byte; the metrics agreed to within 1e-15 (floating-point round-off), and the PDFs differed only in their creation date.

## Changes in 1.1.0

The analysis has been rerun on the published [ORCHID-Hulls v2026.10.1](https://doi.org/10.5281/zenodo.24909109) inputs, which change 106 of the 2,695 CALPHAD hull documents used by this pipeline. All analysis scripts, package pins, model settings and seeds are unchanged from v1.0.0. The input `calphad-sgte/catalog.json` has SHA-256 `54e583dde67fbe379e269cb5cd31defa59e4d42aba9951f4897f6deb30a88557`; its entries bind the hull documents to their hashes. The grouped enthalpy MAE changes from 6.816731924536246 to 6.855754176920459 kJ/mol-atom (6.8 to 6.9 at one decimal), while the grouped entropy MAE changes from 3.960924185750571 to 3.966545405571768 J/(mol-atom K).

The main cohort sizes remain 2,533 enthalpy records in 636 systems and 2,490 entropy records in 630 systems. Membership changes: at the recorded system/assessment/phase-instance keys, eight rows enter and eight leave both main cohorts. The all-assessment sensitivity cohorts increase from 5,819 to 5,846 enthalpy records and from 5,683 to 5,710 entropy records. Updated tables, metrics and both figures are included.

## Licence and citation

Code is MIT-licensed (see `LICENSE`). The derived tables retain the CC BY 4.0 attribution of ORCHID and the SGTE source data; cite the linked datasets, Hallstedt and the original assessments. `CITATION.cff` gives the preferred paper citation.
