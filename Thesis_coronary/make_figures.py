"""Regenerate every scripted thesis figure in one colour scheme (setup/figure_colours.py).

    python Thesis_coronary/make_figures.py                   # the ACTIVE scheme
    python Thesis_coronary/make_figures.py --scheme original
    python Thesis_coronary/make_figures.py --list

A new figure script joins by reading its colours from figure_colours and being added to SCRIPTS.
"""
import argparse
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "setup"))
import figure_colours  # noqa: E402

SCRIPTS = (
    "content/introduction/figures/intro_design_figure.py",
    "content/methodology/figures/turning_angle_3d.py",
    "content/methodology/figures/turning_feature_schematic.py",
    "content/methodology/figures/curvature_shape_figure.py",
    "content/methodology/figures/model_design_figure.py",
    "content/methodology/figures/model_evaluation_figure.py",
    "content/methodology/figures/method_overview_figure.py",
    "content/technical/figures/fpca_figures.py",
    "content/technical/figures/mixed_model_figures.py",
    "content/technical/figures/mixed_model_illustrations.py",
    "content/technical/figures/illus_distribution_residual.py",
    "content/technical/figures/illus_link_function.py",
    "content/technical/figures/illus_hazard.py",
    "content/technical/figures/illus_random_intercept.py",
    "content/technical/figures/illus_random_intercept_integration.py",
    "content/technical/figures/illus_likelihood_averaging.py",
    "content/technical/figures/illus_variance_estimation.py",
    "content/technical/figures/illus_random_intercept_pair.py",
    "content/appendix/figures/link_ratios.py",
    "content/appendix/figures/segment_landmarks_figure.py",
    "content/results/figures/mock_results_figures.py",
)

ap = argparse.ArgumentParser()
ap.add_argument("--scheme", default=figure_colours.ACTIVE, choices=sorted(figure_colours.SCHEMES))
ap.add_argument("--list", action="store_true", help="print the schemes and exit")
args = ap.parse_args()
if args.list:
    for name, s in figure_colours.SCHEMES.items():
        print(f"{name:10s}{' (active)' if name == figure_colours.ACTIVE else '':10s} series {', '.join(s['series'])}")
    sys.exit()

env = dict(os.environ, THESIS_FIG_SCHEME=args.scheme)
for script in SCRIPTS:
    print(f"[{args.scheme}] {script}")
    subprocess.run([sys.executable, str(HERE / script)], env=env, check=True)
