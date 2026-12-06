#!/bin/sh
# Reproduce everything from ORCHID-Hulls v2026.10 (read-only) and the SGTE TDBs.
set -e
cd "$(dirname "$0")/.."
PY=${PY:-python3}
"$PY" scripts/extract_cohort.py --out data_all_assessments.csv
"$PY" scripts/nk_reference.py data_all_assessments.csv nk_reference.csv
"$PY" scripts/tdb_entropy_term.py data_all_assessments.csv tdb_entropy_terms.csv
"$PY" scripts/build_cohort.py data_all_assessments.csv nk_reference.csv tdb_entropy_terms.csv
"$PY" scripts/run_ml.py
mkdir -p figures
"$PY" scripts/make_figure.py
"$PY" scripts/fig_imc_parity_paper.py
