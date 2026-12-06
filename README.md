# ORCHID compound-thermochemistry models

This repository contains the code and derived tables for Fig. 11 of the [ORCHID paper](https://arxiv.org/abs/2610.41164). It predicts formation enthalpies and entropies at 298.15 K relative to the standard element reference (SER), using CALPHAD values from ORCHID-Hulls. These targets are model values. A comparison with an independent analysis was made; its data are not included.

## Inputs

Use release v2026.10 of [ORCHID-Hulls](https://doi.org/10.5281/zenodo.23735891), part of the [ORCHID data release](https://doi.org/10.5281/zenodo.23736065). Place its `calphad-sgte/` directory under `data/hulls/`, including `catalog.json` and the assessment JSON files.

The matching SGTE binary TDB files are available through the ORCHID data site's [`databases/sgte-binary/`](https://data.orchid-project.org/databases/sgte-binary/) paths. Preserve those paths under the repository root. The hull documents identify the required filenames and SHA-256 hashes in `provenance.source_path` and `provenance.source_sha256`. Cite [Hallstedt's SGTE collection](https://doi.org/10.1016/j.calphad.2025.102833) and the original assessment in each TDB header. The paper identifies [ORCHID-Diagrams](https://doi.org/10.5281/zenodo.23735859), but that deposit's file manifest does not include the TDB files; a separate TDB dataset DOI remains unestablished.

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

No numerical reproduction allowance has been established. Exact comparisons and any observed differences must be reported separately from acceptance within a tolerance.

## Licence and citation

Code is MIT-licensed (see `LICENSE`). The derived tables retain the CC BY 4.0 attribution of ORCHID and the SGTE source data; cite the linked datasets, Hallstedt and the original assessments. `CITATION.cff` gives the preferred paper citation. `.zenodo.json` is draft deposit metadata.
