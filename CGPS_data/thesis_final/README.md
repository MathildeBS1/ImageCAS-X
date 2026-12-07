# thesis_final

All code of the thesis (2026-12-06): one script per section of the Methods chapter
(`Thesis_coronary/content/methodology/`), one for the Data chapter, and `helpers.py` with every function that
more than one of them, or a thesis figure script, uses. Each script that existed before is now a command of its
section script and keeps its options; its docstring is `DOC_<COMMAND>` in that script. The old scripts are in
`outdated/CGPS_data_retired/`.

    python CGPS_data/thesis_final/<script> <command> [options]   # <command> --help for the options
    python CGPS_data/thesis_final/<script> --check               # every check of the section, needs no data

| Script | Methods section | Commands (old script) |
|---|---|---|
| `helpers.py` | shared | – (readers, disclosure rules, segment division, the three features, cohort and feature rows, GLM fit, FPCA) |
| `s01_extraction.py` | `sec:method-tracer`, `sec:method-split` | `labels` (`tracer_io.py --labels`), `split` (`split_trunks.py`), `split_check`, `tracer_probe`, `lumen_probe`, `trace_origin`, `bifurcation_point` (`bifurcation_point_probe.py`), `label_counts` (new 2026-12-07) |
| `s02_features.py` | `sec:method-features` | `angle`, `asymmetry`, `curvature` (the `--check` of `bifurcation_angle.py`, `daughter_ratio.py`, `curvature_feature.py`) |
| `s03_reliability.py` | `sec:method-validity` | `medis` (`medis_compare.py`), `curvature_view`, `bifurcation_view`, `asymmetry_view`, `medis_figures`, `hypertension` (`hypertension_curvature.py`), `dominance` (`dominance_check.py`) |
| `s04_statistical_model.py` | `sec:method-models` | `cohort` (`cohort_tables.py`) |
| `s05_curvature_profile.py` | `sec:method-fpca` | `registration`, `fpca_options`, `covariates` (`curvature_covariates.py`), `profiles` (new 2026-12-06; pLAD, mLAD and dLAD curves, curve lengths), `extremes` (moved from `figures_exploratory.py` 2026-12-07: the thesis figure) |
| `s06_association_prediction.py` | `sec:method-test`, `sec:method-added-value`, App. `app:secondary` | `models` (`association_models.py`) |
| `s07_secondary_plaque.py` | `sec:method-secondary` | `baseline` (`baseline_plaque_geometry.py`), `interval` (`baseline_interval_scan.py`); the refit of the section is `s06 models --rows-plaque` (2026-12-07) |
| `figures_exploratory.py` | – (figures not in the thesis) | `extremes` (`profile_extremes_3d.py`; exploratory variants, the thesis figure is `s05 extremes`), `registration_explained`, `split_figure` (`split_example_figure.py`) |
| `data_chapter.py` | Data chapter | `hoe10y_qc`, `centerline_qc`, `stats` (`cgps_stats.py`), `clean_count`, `clean_location`, `medis_match`, `medis_missing`, `contour_coverage`, `sheets_probe`, `outcome_counts` |

The output files keep their names (`cohort_tables.md`, `medis_compare.md`, `association_models.md`, ...) and are
written to `results/` by default (the `.md` reports and the figures copied down from the server; no script reads them).
`progression_who_pooled.py` was retired, superseded by `s06_association_prediction.py models`.

Server runs: `bash CGPS_data/thesis_final/run_all.sh` runs the steps below in order, stopping at the first error,
for the plaque-free cohort and the secondary cohort (`--cohort plaque`: plaque at baseline, no segment moderate or
worse; 2026-12-07), and combines the models of both with the two cohort reports in `results/models_report.md` (a
skeleton while the FU outcome is mislabelled). One at a time, e.g.:

    python CGPS_data/thesis_final/s04_statistical_model.py cohort --workers 8 --rows DIR
    python CGPS_data/thesis_final/s01_extraction.py label_counts --ct-rows DIR
    python CGPS_data/thesis_final/s05_curvature_profile.py profiles --rows PDIR --ct-rows DIR
    python CGPS_data/thesis_final/s05_curvature_profile.py extremes --rows DIR --profiles PDIR [--options 3]
    python CGPS_data/thesis_final/s06_association_prediction.py models --rows DIR --folds 10 --repeats 50 --profiles PDIR
    python CGPS_data/thesis_final/s03_reliability.py medis --rows DIR
    python CGPS_data/thesis_final/s04_statistical_model.py cohort --cohort plaque --workers 8 --rows DIR2
    python CGPS_data/thesis_final/s05_curvature_profile.py profiles --cohort plaque --rows PDIR2 --ct-rows DIR2
    python CGPS_data/thesis_final/s06_association_prediction.py models --rows DIR --profiles PDIR --rows-plaque DIR2 --profiles-plaque PDIR2
