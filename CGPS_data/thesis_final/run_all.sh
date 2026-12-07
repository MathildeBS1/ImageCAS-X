#!/usr/bin/env bash
# Rerun the thesis_final pipeline on the server, in order, stopping at the first error.
#
#   bash CGPS_data/thesis_final/run_all.sh             # checks, cohort, labels, profiles, figures, Medis
#   bash CGPS_data/thesis_final/run_all.sh --models    # the same, then the association models (reads the outcome)
#
# Run from the repository root. Individual rows and figures go to $R (server only); the .md reports go to
# CGPS_data/thesis_final/results/. Written 2026-12-07 (user: "do option 1", one command instead of six), after the
# split() rule on the left labels made every count stale. The models are left out by default: they read the outcome,
# and the FU outcome was found mislabelled on 2026-12-06.

set -euo pipefail

R=/home/s254124/thesis/data_exploration/results
S=CGPS_data/thesis_final

step() { echo; echo "== $*"; }

step "checks (no data)"
python $S/s01_extraction.py --check
python $S/s05_curvature_profile.py --check
python $S/s06_association_prediction.py --check

step "s04 cohort: feature rows and cohort tables (slow)"
python $S/s04_statistical_model.py cohort --workers 8 --rows $R/cohort_tables

step "s01 label_counts"
python $S/s01_extraction.py label_counts --ct-rows $R/cohort_tables

step "s05 profiles: pLAD, mLAD and dLAD curves and their lengths"
python $S/s05_curvature_profile.py profiles --rows $R/profile_grids --ct-rows $R/cohort_tables

step "s05 extremes: nine figures (ids printed here only)"
python $S/s05_curvature_profile.py extremes --rows $R/cohort_tables --profiles $R/profile_grids

step "s03 medis: CoronaryExplorer against Medis"
python $S/s03_reliability.py medis --rows $R/medis_compare

if [[ "${1:-}" == "--models" ]]; then
    step "s06 models: association models and cross-validation (reads the outcome)"
    python $S/s06_association_prediction.py models --rows $R/cohort_tables --profiles $R/profile_grids \
        --folds 10 --repeats 50
fi

step "done; reports in $S/results/, rows and figures in $R/"
