"""How many outcomes the bifurcation and curvature models have with obstructive plaque and with any plaque.

    python CGPS_data/thesis_final/outcome_events.py [--ct-rows DIR] [--out MD]
    python CGPS_data/thesis_final/outcome_events.py --check   # synthetic sheets, needs no data

Written 2026-12-09 (user: "make me code that make a plot that side by side tells me, how many outcomes I will have
for the bifurcation and curvature models if I use obstruction plaque and how many outcomes if I use any plaque
progression"). Exploratory: counts only, no model is fitted and no association is read.

Rows: the plaque-free cohort and the model rows of s06 (helpers.cohort, s06.analysis_rows) on the s04 cohort rows
(--ct-rows, default cohort_tables), once per outcome:
    obstructive   a segment graded moderate or worse at follow-up (the thesis outcome, helpers.MODERATE)
    any plaque    a segment graded minimal or worse at follow-up; in the plaque-free cohort any plaque at follow-up
                  is plaque progression
Bifurcation model: participants (one row each) and those with the outcome in the proximal LAD or proximal LCx.
Curvature model: segment rows and those with the outcome, and participants with the outcome in at least one of their
segments. The rows are the same for both outcomes (the grade that counts changes, not who is graded).

Plot (outcome_events.pdf and .png beside the report): bifurcation model (left) and curvature model (right), one bar
per outcome, obstructive dark purple (plaque, as in every thesis figure) and any plaque light purple; the counts on
the bars, exact. Report (outcome_events.md): the same counts and the curvature model's events per segment.
"""

import argparse
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

import helpers
import s06_association_prediction as s06

OUTCOMES = {"obstructive": ("Obstructive (moderate or worse)", helpers.MODERATE),
            "any": ("Any plaque (minimal or worse)", 1)}


def counts(bl, fu, have, F):
    """{outcome: counts} of the two models of the plaque-free cohort."""
    out = {}
    for key, (_, rank) in OUTCOMES.items():
        _, P, S = helpers.cohort(bl, fu, have, F, "plaque_free", min_rank=rank)
        C, B, _ = s06.analysis_rows(P, S)
        out[key] = {"bif n": len(B), "bif events": int(B["bif_y"].sum()),
                    "curv participants": int(C["id"].nunique()), "curv rows": len(C),
                    "curv events": int(C["y"].sum()), "curv people": int(C.groupby("id")["y"].max().sum()),
                    "by segment": {sg: int(C.loc[C["seg"] == sg, "y"].sum()) for sg in helpers.SEGS}}
    return out


def plot(n, path):
    """Bifurcation (left) and curvature (right): one bar per outcome; path.pdf and path.png."""
    helpers.setup_mpl()
    import matplotlib.pyplot as plt
    from helpers import darken, tint
    from figure_colours import INK, INK2, SERIES
    fill = {"obstructive": darken(SERIES[2], 0.15), "any": tint(SERIES[2], 0.55)}
    panels = [("Bifurcation model", [("Participants with\nthe outcome", "bif events", "bif n")]),
              ("Curvature model", [("Segments with\nthe outcome", "curv events", "curv rows"),
                                   ("Participants with\nthe outcome", "curv people", "curv participants")])]
    fig, axes = plt.subplots(1, 2, figsize=(6.3, 2.9), gridspec_kw={"width_ratios": [1, 2]}, sharey=True,
                             constrained_layout=True)
    top = max(n[o][k] for o in OUTCOMES for _, bars in panels for _, k, _ in bars)
    bw = 0.36
    for ax, (title, bars) in zip(axes, panels):
        for i, (lab, k, of) in enumerate(bars):
            for j, o in enumerate(OUTCOMES):
                x = i + (j - 0.5) * bw
                ax.bar(x, n[o][k], bw * 0.92, color=fill[o], edgecolor=darken(fill[o], 0.3), lw=0.5,
                       label=OUTCOMES[o][0] if i == 0 else None)
                ax.text(x, n[o][k] + top * 0.02, f"{n[o][k]}\nof {n[o][of]}", ha="center", va="bottom",
                        fontsize=7.5, color=INK if o == "obstructive" else INK2, linespacing=1.1)
        ax.set_xticks(range(len(bars)))
        ax.set_xticklabels([lab for lab, _, _ in bars], fontsize=8)
        ax.set_xlim(-0.6, len(bars) - 0.4)
        ax.set_title(title, fontsize=9, color=INK)
        ax.tick_params(axis="x", length=0)
        helpers.style(ax)
    axes[0].set_ylim(0, top * 1.3)
    axes[0].set_ylabel("Outcomes (count)", fontsize=8.5, color=INK2)
    fig.legend(*axes[0].get_legend_handles_labels(), fontsize=7.5, frameon=False, ncol=2, loc="outside lower center")
    files = [Path(f"{path}.pdf"), Path(f"{path}.png")]
    fig.savefig(files[0])
    fig.savefig(files[1], dpi=200)
    plt.close(fig)
    return files


def report(n):
    L = ["# Outcomes of the bifurcation and curvature models: obstructive plaque and any plaque\n",
         "Plaque-free cohort, model rows of s06 (helpers.cohort, s06.analysis_rows); exact counts. Exploratory "
         "(2026-12-09), no model fitted. Plot: outcome_events.pdf (and .png).\n"]
    L += helpers.md_table(["", *(OUTCOMES[o][0] for o in OUTCOMES)],
                          [("bifurcation: participants with the outcome (pLAD or pLCx)",
                            *(f"{n[o]['bif events']} of {n[o]['bif n']}" for o in OUTCOMES)),
                           ("curvature: segment rows with the outcome",
                            *(f"{n[o]['curv events']} of {n[o]['curv rows']}" for o in OUTCOMES)),
                           ("curvature: participants with the outcome",
                            *(f"{n[o]['curv people']} of {n[o]['curv participants']}" for o in OUTCOMES))])
    L += ["Curvature model, segment rows with the outcome per segment:\n"]
    L += helpers.md_table(["segment", *(OUTCOMES[o][0] for o in OUTCOMES)],
                          [(helpers.SEG_LABEL[sg], *(n[o]["by segment"][sg] for o in OUTCOMES))
                           for sg in helpers.SEGS])
    return "\n".join(L)


def check():
    bl, fu, have, F = helpers.synthetic()
    fu = fu.copy()
    ids = [i for i in fu.index if i in set(bl.index[bl["ct_cag_sis"] == 0])]
    fu.loc[ids[20:30], "ct_cag_dlad_stenosis"] = "minimal"  # plaque below moderate: any plaque only
    n = counts(bl, fu, have, F)
    o, a = n["obstructive"], n["any"]
    assert o["curv rows"] == a["curv rows"] and o["bif n"] == a["bif n"], "the same rows for both outcomes"
    assert a["curv events"] >= o["curv events"] and a["curv people"] >= o["curv people"]
    assert a["by segment"]["dlad"] > o["by segment"]["dlad"], n
    assert a["bif events"] >= o["bif events"]
    text = report(n)
    assert "of" in text and "Proximal LAD" in text
    with tempfile.TemporaryDirectory() as d:
        assert all(f.stat().st_size > 0 for f in plot(n, Path(d) / "outcome_events"))
    print(text)
    print("all checks passed")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="synthetic sheets, no data")
    ap.add_argument("--ct-rows", default=None, help="folder of the s04 cohort rows (cohort --rows)")
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "results" / "outcome_events.md"))
    args = ap.parse_args()
    if args.check:
        check()
        return
    have, F = helpers.load_rows(args.ct_rows or Path(helpers.OUT_DIR) / "cohort_tables")
    bl, fu = helpers.cohort_sheets()
    n = counts(bl, fu, have, F)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(report(n), encoding="utf-8")
    files = plot(n, out.with_suffix(""))
    print(report(n))
    print(f"written to {out}; figures: {', '.join(str(f) for f in files)}")


if __name__ == "__main__":
    sys.exit(main())
