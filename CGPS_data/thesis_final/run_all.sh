#!/usr/bin/env bash
# Rerun the thesis_final pipeline on the server, in order, stopping at the first error.
#
#   bash CGPS_data/thesis_final/run_all.sh
#
# Checks, both cohorts (rows, profiles), labels, figures, Medis, then the association models and cross-validation of
# both cohorts, combined in results/models_report.md. Run from the repository root. Individual rows and figures go to
# $R (server only); the .md reports go to CGPS_data/thesis_final/results/. Written 2026-12-07 (user: "do option 1",
# one command instead of six), after the split() rule on the left labels made every count stale. Same day (user):
# the models run by default, for the plaque-free cohort and the secondary cohort (plaque at baseline, no segment
# moderate or worse), "use the current outcomes ... just for use of a skeleton": the FU outcome was found
# mislabelled on 2026-12-06, so models_report.md is a skeleton, not results. Same day (user:
# "add all variants to run all and the forrest plots"): the exploratory variants of s06 models (--adjust prevent,
# --outcome mild, both) run after the main models, each with its report and forest plot (forest*.pdf/png in
# $S/results/), and their reports are added to models_report.md.

set -euo pipefail

R=/home/s254124/thesis/data_exploration/results
S=CGPS_data/thesis_final

step() { echo; echo "== $*"; }

step "checks (no data)"
python $S/s01_extraction.py --check
python $S/s05_curvature_profile.py --check
python $S/s04_statistical_model.py --check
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

step "s04 cohort, secondary cohort (plaque at baseline, no segment moderate or worse; slow)"
python $S/s04_statistical_model.py cohort --cohort plaque --workers 8 --rows $R/cohort_tables_plaque

step "s05 profiles, secondary cohort"
python $S/s05_curvature_profile.py profiles --cohort plaque --rows $R/profile_grids_plaque \
    --ct-rows $R/cohort_tables_plaque

step "s06 models: association models and cross-validation of both cohorts (reads the outcome)"
python $S/s06_association_prediction.py models --rows $R/cohort_tables --profiles $R/profile_grids \
    --rows-plaque $R/cohort_tables_plaque --profiles-plaque $R/profile_grids_plaque --folds 10 --repeats 50

for v in "--adjust prevent" "--outcome mild" "--adjust prevent --outcome mild"; do
    step "s06 models, exploratory variant $v (both cohorts; own report and forest plot)"
    python $S/s06_association_prediction.py models --rows $R/cohort_tables --profiles $R/profile_grids \
        --rows-plaque $R/cohort_tables_plaque --profiles-plaque $R/profile_grids_plaque --folds 10 --repeats 50 $v
done

step "models_report.md: the models of both cohorts, the exploratory variants, then the two cohort reports"
{
    echo "<!-- run_all.sh, $(date +%F). Skeleton: the FU outcome is mislabelled (2026-12-06). -->"
    echo
    cat $S/results/association_models.md
    echo
    echo "Forest plots of the geometry ORs: forest.pdf (main), forest_prevent.pdf, forest_mild.pdf, forest_prevent_mild.pdf."
    echo
    for f in prevent mild prevent_mild; do
        echo "# Exploratory variant: $f"
        echo
        sed 's/^#/##/' $S/results/association_models_$f.md
        echo
    done
    echo "# Appendix: the two cohorts"
    echo
    sed 's/^#/##/' $S/results/cohort_tables.md
    echo
    sed 's/^#/##/' $S/results/cohort_tables_plaque.md
} > $S/results/models_report.md

step "done; reports in $S/results/, rows and figures in $R/"
