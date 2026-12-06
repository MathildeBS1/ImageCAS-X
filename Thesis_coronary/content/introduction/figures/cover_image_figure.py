"""Cover image of the thesis: one coronary tree of the public ImageCAS-X data set (COVER_SCAN), the LAD, LCx and RCA
in DTU red (#990000, dtured in setup/dtustyle.tex), stronger where the artery bends (curvature_colours of the
curvature model), every other vessel grey, without labels and on a transparent background. Written to
Thesis_coronary/figures/coverimage.png, the file named by \\coverimagefile in setup/project.tex.

2026-12-06 (user): first the curvature tree of the Introduction design figure (scan 195) in the thesis colours; then
DTU red; then "a prettier coronary artery tree with no knots at the end": COVER_SCAN chosen by eye from a contact
sheet of 48 random scans (smooth arteries, clean ends). The design figure keeps scan 195.
--scan ID --out PATH renders another scan, to compare candidates."""
import argparse
import sys
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgb
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parent))
import intro_question_figures as iqf  # noqa: E402
from intro_question_figures import Scan, draw_curvature  # noqa: E402

COVER_SCAN = "977"
DTU_RED = np.array(to_rgb("#990000"))
OUT = Path(__file__).resolve().parents[3] / "figures" / "coverimage.png"

W, H = 3.6, 3.6


def cover(sid=COVER_SCAN, out=OUT):
    iqf.PMD = (DTU_RED,) * 3  # every segment the same red, read by curvature_colours
    fig = plt.figure(figsize=(W, H))
    draw_curvature(fig, (0.02, 0.96, 0.02, 0.96), H, Scan(sid))
    for ax in fig.axes:  # the artery names belong to the design figure, not the cover
        for t in list(ax.texts):
            t.remove()
    fig.savefig(out, dpi=400, transparent=True, bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)
    im = Image.open(out)
    im.crop(im.getbbox()).save(out)  # cut the transparent margin, so the cover sizes the tree itself
    print(f"wrote {out}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--scan", default=COVER_SCAN)
    ap.add_argument("--out", type=Path, default=OUT)
    args = ap.parse_args()
    cover(args.scan, args.out)
