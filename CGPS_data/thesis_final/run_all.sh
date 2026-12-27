#!/usr/bin/env bash
# Rerun everything the thesis reports, in order, stopping at the first error.
#
#   bash CGPS_data/thesis_final/run_all.sh
#
# Run from the repository root on the server. Each run writes to folders named by the date it starts:
#   $S/results/<date>/   the .md reports and the aggregate figures (forest, severity, cross-sectional, beta(t),
#                        profile extremes, Sankey) that may leave the server after the data rules are checked;
#   $R/<date>/           the individual rows and the plots with one dot per participant (server only); the thesis plots
#                        among them (Medis and known groups, allowed off the server, user 2026-11-25) are copied to
#                        $S/results/<date>/ at the end, so that folder holds every report and every thesis figure.
# Written 2026-12-07 (user: "do option 1", one command instead of six). 2026-12-10 (user: any plaque is the only
# outcome; secondary analyses severity and cross-sectional; the plaque-at-baseline cohort and the s06 variants
# removed). 2026-12-10 (user: "place the results in a new folder with todays date", "only computes what is needed for
# the thesis, so no old experiments"): dated folders; s01 label_counts dropped (a probe); s03 Medis examples, known
# groups and data_chapter outcome_counts (the segment Sankey of Results) added; s05 extremes only the figures of the
# thesis (component 1; pLAD and mLAD, 3 options x every view since 2026-12-10, user); s05 profiles the LAD only; s06 without the interaction model.
# 2026-12-16 (user: everything the appendix needs in run_all): s05 profiles the grids of all nine segments, s06 models
# beta(t) of all nine in profile_beta.pdf, and bifurcation_window.py (sec:results-missing counts; its refit left the appendix 2026-12-16). 2026-12-16 (user: "make sure
# that the numbers needed to be filled out in all chapters and the appendix is in the run all"): data_chapter.py
# sheet_coverage (Data sec:data-cohort, fig:results-flow), lad_boundary_rules.py (Discussion sec:disc-profile) and
# profile_pfr.py (app:secondary-pfr).
# What each step feeds is named in its step line.

set -euo pipefail

DATE=$(date +%F)
S=CGPS_data/thesis_final
D=$S/results/$DATE                                    # reports and aggregate figures
R=/home/s254124/thesis/data_exploration/results/$DATE  # individual rows (server only)
mkdir -p "$D" "$R"

step() { echo; echo "== $*"; }

step "checks (no data)"
python $S/s01_extraction.py --check
python $S/s02_features.py --check
python $S/s03_reliability.py --check
python $S/s04_statistical_model.py --check
python $S/s05_curvature_profile.py --check
python $S/s06_association_prediction.py --check
python $S/s07_secondary_plaque.py severity --check
python $S/s07_secondary_plaque.py cross --check
python $S/data_chapter.py outcome_counts --check
python $S/data_chapter.py data_counts --check
python $S/data_chapter.py sheet_coverage --check
python $S/bifurcation_window.py --check
python $S/lad_boundary_rules.py --check
python $S/profile_pfr.py --check

step "medis_fractions: segment boundaries of Medis as fractions (sec:app-split; the constants in helpers.py are set from it by hand)"
python $S/s01_extraction.py medis_fractions --workers 8 --out $D/medis_fractions.md

step "data_counts: CCTA volumes and Medis trees and contours (Data chapter tab:data-overview, sec:data-medis)"
python $S/data_chapter.py data_counts --out $D/data_counts.md

step "sheet_coverage: centerlines in and outside the visual-analysis sheets (Data sec:data-cohort, fig:results-flow)"
python $S/data_chapter.py sheet_coverage --out $D/sheet_coverage.md

step "s04 cohort: feature rows and the cohort tables (Results sec:results-cohort, sec:results-missing; slow)"
python $S/s04_statistical_model.py cohort --workers 8 --rows $R/cohort_tables --out $D/cohort_tables.md

step "outcome_counts: who developed plaque and where, segment Sankey (Results sec:results-location)"
python $S/data_chapter.py outcome_counts --ct-rows $R/cohort_tables --out $D/outcome_counts.md --figures $D \
    --rows $R/outcome_counts_rows

step "s05 profiles: all nine segments (sec:method-fpca)"
python $S/s05_curvature_profile.py profiles --rows $R/profile_grids --ct-rows $R/cohort_tables --out $D/profile_grids.md

step "s05 extremes: component 1 near +2 and -2 SD, pLAD and mLAD, 3 options x every view to choose from (fig:results-fpca-extremes; ids printed here only)"
python $S/s05_curvature_profile.py extremes --rows $R/cohort_tables --profiles $R/profile_grids \
    --segment plad mlad --component 1 --options 3 --views all --out $D/profile_extremes

step "s05 extremes --chosen: the chosen high and low view of component 1, pLAD and mLAD (fig:results-fpca-extremes)"
python $S/s05_curvature_profile.py extremes --rows $R/cohort_tables --profiles $R/profile_grids \
    --chosen --out $D/profile_extremes

step "s03 medis: CoronaryExplorer against Medis, Bland-Altman plots (tab:results-medis, fig:results-medis-ba)"
python $S/s03_reliability.py medis --rows $R/medis_compare --out $D/medis_compare.md

step "s03 examples: largest difference and closest agreement per feature (app:medis-examples)"
python $S/s03_reliability.py curvature_view --examples --rows $R/medis_compare
python $S/s03_reliability.py bifurcation_view --examples --rows $R/medis_compare
python $S/s03_reliability.py asymmetry_view --examples --rows $R/medis_compare
python $S/s03_reliability.py medis_figures --rows $R/medis_compare

step "s03 known groups: curvature by hypertension, asymmetry by dominance (sec:results-known-groups)"
python $S/s03_reliability.py hypertension --rows $R/hypertension_curvature --out $D/hypertension_curvature.md
python $S/s03_reliability.py dominance --cohort clean --workers 8 --rows $R/dominance_check --out $D/dominance_check.md

step "s06 models: the main models, Appendix analyses (incl. beta(t) of the other seven segments) and cross-validation (reads the outcome)"
python $S/s06_association_prediction.py models --rows $R/cohort_tables --profiles $R/profile_grids --folds 10 \
    --repeats 50 --out $D/association_models.md

step "lad_boundary_rules: which rule set the LAD segment boundaries in the profile models (Discussion sec:disc-profile)"
python $S/lad_boundary_rules.py --workers 8 --out $D/lad_boundary_rules.md

step "profile_pfr: penalised functional regression of the pLAD and mLAD profile (app:secondary-pfr; reads the outcome)"
python $S/profile_pfr.py --folds 10 --repeats 50 --out $D

step "bifurcation_window: angle and asymmetry within the proximal segment (sec:results-missing counts; reads the outcome; slow)"
python $S/bifurcation_window.py --ct-rows $R/cohort_tables --rows $R/bifurcation_window --workers 8 \
    --out $D/bifurcation_window.md

step "s07 severity: proportional odds on the FU grade (sec:method-severity; reads the outcome)"
python $S/s07_secondary_plaque.py severity --ct-rows $R/cohort_tables --out $D/severity.md

step "s07 cross: cross-sectional beside longitudinal (sec:method-cross; BL features of every scan; slow)"
python $S/s07_secondary_plaque.py cross --workers 8 --rows $R/cross_sectional --ct-rows $R/cohort_tables \
    --out $D/cross_sectional.md

step "models_report.md: every report of this run in one file (the one to paste back)"
{
    echo "<!-- run_all.sh, $DATE. Outcome: any plaque (minimal or worse). -->"
    echo
    cat $D/association_models.md
    echo
    echo "Forest plots: association_forest.pdf (main models), cross_sectional.pdf; severity.pdf, cross_sectional_severity.pdf."
    for f in severity cross_sectional bifurcation_window pfr lad_boundary_rules data_counts sheet_coverage outcome_counts plaque_location profile_extremes medis_compare \
             hypertension_curvature dominance_check profile_grids medis_fractions cohort_tables; do
        echo
        sed 's/^#/##/' $D/$f.md
    done
} > $D/models_report.md

step "thesis figures with one dot per participant, copied beside the reports (allowed off the server, user 2026-11-25)"
cp $R/medis_compare/bland_altman.{pdf,png} \
   $R/medis_compare/bland_altman_slide_{angle,asymmetry,LAD,LCx,RCA}.png \
   $R/medis_compare/examples_{curvature,angle,asymmetry}.png \
   $R/hypertension_curvature/hypertension_curvature_{combined,arteries}.{pdf,png} \
   $R/dominance_check/dominance_scatter_clean.{pdf,png} "$D/"

step "done"
echo "Reports and every thesis figure: $D/"
echo "Rows (server only): $R/"
echo "Thesis figures to copy after the data rules are checked:"
echo "  $D/association_forest.pdf, profile_beta.pdf, profile_components.pdf, severity.pdf, cross_sectional.pdf, cross_sectional_severity.pdf, pfr_beta.pdf"
echo "    -> results/figures/models/"
echo "  $D/segment_grades_plaque_free.pdf -> results/figures/cohort/"
echo "  $D/segment_grades_all_plaque_free.pdf -> results/figures/cohort/ (all 17 segments; not yet in the thesis)"
echo "  $D/chosen_extreme/profile_extremes_LAD_{proximal,mid}_pc1.png -> results/figures/fpca/"
echo "  $D/bland_altman.pdf, examples_*.png, hypertension_curvature_*.pdf, dominance_scatter_clean.pdf"
echo "    -> results/figures/reliability/"
