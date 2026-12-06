"""What do you get for N genes? A budget curve for panel design.

Asked what gene budget Foli-seq should design against, the honest answer was "I don't know". That is
a question the data can answer rather than guess at, and the pieces are already here:

  * random gene sets at 70, 110, 130, 330, 535, 1000, 3200 and 4700 genes on human gut epithelium
    -- the accuracy you get for a given budget with NO curation
  * 14 real panels spanning 101 to 6032 measured genes, each with its accuracy on the same
    reference -- what curation actually achieved at that budget
  * the CosMx whole-transcriptome panel -- the ceiling any panel on this platform could reach

Three things come out of putting them together:

  1. the random curve, which is the floor as a function of budget
  2. the curated frontier -- the best accuracy any real panel achieved at or below each budget
  3. the marginal return, how much accuracy the next hundred genes buys, separately for random
     selection and for the frontier

The decision this supports is not "bigger is better". It is: below some size you are starved, above
some size you are paying for genes that add almost nothing, and curation moves that whole trade-off.

Caveat stated up front: this is ONE reference (human gut epithelium, 12 cell types) and ONE metric
(cell-type identifiability). A budget chosen for state detection or for a different compartment
could differ. The shape is the useful part, not the exact crossover.
"""
import os, sys, glob, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import PROJ

import numpy as np, pandas as pd, scanpy as sc
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import panel_sets

O, E, D = PROJ + "results/v2/", PROJ + "external/expr/", PROJ + "data/"
REF, FN = "GUT_HEALTHY_EPI", "gut_healthy_epi.h5ad"
INK, RED, BLUE, GREY, GREEN = "#23221f", "#b4442e", "#2f6d8c", "#b8b6b0", "#4a7c59"
MUTED_C = "#6f6e6a"


def main():
    S = panel_sets()
    M = pd.read_csv(D + "gene_by_panel.csv", index_col=0)
    measured = set(sc.read_h5ad(E + FN).var_names.astype(str))

    acc, rand = {}, {}
    for f in glob.glob(O + f"q4_confusion_{REF}__*.csv"):
        if "_sd" in f:
            continue
        p = re.search(r"__(.+)\.csv", os.path.basename(f)).group(1)
        v = float(np.mean(np.diag(pd.read_csv(f, index_col=0).values)) * 100)
        m = re.match(r"RANDOM_(\d+)_\d+", p)
        if m:
            rand.setdefault(int(m.group(1)), []).append(v)
        else:
            acc[p] = v
    rand = {k: float(np.mean(v)) for k, v in sorted(rand.items())}
    ceiling = max(v for p, v in acc.items() if p in S["whole_transcriptome"])

    rows = []
    for p, v in acc.items():
        if p in S["whole_transcriptome"]:
            continue
        n = len(set(M.index[M[p] == 1]) & measured)
        if n >= 10:
            rows.append(dict(panel_id=p, genes=n, accuracy=v,
                             is_foliseq=p.startswith("FOLI")))
    P = pd.DataFrame(rows).sort_values("genes")

    # The curated frontier: the best any real panel achieved at or below each budget. A panel that
    # is beaten by a smaller panel is off the frontier -- its extra genes bought nothing.
    P["frontier"] = P.accuracy.cummax()
    P["on_frontier"] = P.accuracy == P.frontier

    xs = np.array(sorted(rand))
    ys = np.array([rand[k] for k in xs])

    # Accuracy points gained per 100 additional genes, between consecutive measured sizes.
    mr = np.array([[(xs[i] + xs[i - 1]) / 2, 100 * (ys[i] - ys[i - 1]) / (xs[i] - xs[i - 1])]
                   for i in range(1, len(xs))]).T
    fx = P.genes.values
    fy = P.frontier.values
    mf = np.array([[(fx[i] + fx[i - 1]) / 2, 100 * (fy[i] - fy[i - 1]) / (fx[i] - fx[i - 1])]
                   for i in range(1, len(fx)) if fx[i] > fx[i - 1]]).T

    # ---- what a given budget buys
    out = []
    for b in (150, 300, 500, 750, 1000, 2000, 5000):
        r = np.interp(b, xs, ys)
        best = P[P.genes <= b]
        bp = best.loc[best.accuracy.idxmax()] if len(best) else None
        out.append(dict(budget=b, random_acc=round(r, 1),
                        best_panel=(bp.panel_id if bp is not None else "-"),
                        best_panel_genes=(int(bp.genes) if bp is not None else 0),
                        best_acc=(round(bp.accuracy, 1) if bp is not None else np.nan),
                        curation_gain=(round(bp.accuracy - r, 1) if bp is not None else np.nan),
                        pct_of_ceiling=(round(100 * (bp.accuracy - r) / (ceiling - r), 1)
                                        if bp is not None else np.nan)))
    B = pd.DataFrame(out)
    B.to_csv(O + "q18_budget_table.csv", index=False)
    P.to_csv(O + "q18_panel_frontier.csv", index=False)
    print(f"ceiling (whole transcriptome) = {ceiling:.1f}%\n")
    print("=== what a gene budget buys on human gut epithelium ===")
    print(B.to_string(index=False))
    print("\n=== panels on the curated frontier ===")
    print(P[P.on_frontier][["panel_id", "genes", "accuracy"]].round(1).to_string(index=False))

    # ---- figure
    fig, ax = plt.subplots(1, 2, figsize=(13.5, 5.4))
    a = ax[0]
    a.axhline(ceiling, color=MUTED_C, lw=1, ls="--")
    a.text(110, ceiling + .6, f"whole transcriptome, {ceiling:.1f}%", fontsize=7.5, color=MUTED_C)
    a.plot(xs, ys, "o-", color=GREY, lw=1.8, ms=4, label="random genes (no curation)")
    a.step(P.genes, P.frontier, where="post", color=BLUE, lw=1.6, label="best real panel at or below this size")
    for _, r in P.iterrows():
        c = RED if r.is_foliseq else (GREEN if r.on_frontier else MUTED_C)
        a.plot(r.genes, r.accuracy, "o", ms=7 if r.is_foliseq else 4.5, color=c,
               zorder=5 if r.is_foliseq else 3)
        if r.is_foliseq or r.on_frontier:
            a.annotate(r.panel_id.replace("FOLI_", "").replace("COSMX_", "").replace("XEN_", ""),
                       (r.genes, r.accuracy), fontsize=6.4, color=c,
                       xytext=(4, -8 if r.is_foliseq else 4), textcoords="offset points")
    a.set_xscale("log")
    a.set_xlabel("panel size (genes measured on this reference, log scale)", fontsize=8.5)
    a.set_ylabel("mean per-cell-type accuracy (%)", fontsize=8.5)
    a.set_title("a  What a gene budget buys\nred = Foli-seq   green = on the curated frontier",
                fontsize=9.5, loc="left", color=INK)
    a.legend(fontsize=7.5, frameon=False, loc="lower right")

    b = ax[1]
    b.axhline(0, color=INK, lw=.8)
    b.plot(mr[0], mr[1], "o-", color=GREY, lw=1.8, ms=5, label="random selection (8 sizes, evenly spaced)")
    # The curated frontier is NOT plotted here. It has five points with gaps of 368 and 5529 genes,
    # so its finite differences are governed by where panels happen to exist rather than by any
    # property of panel size: the 124->492 gap alone produces a spike of 63 points per 100 genes,
    # which is an artifact of the collection, not a marginal return. Panel (a) shows the frontier
    # as a step function, which is the honest way to display sparse, unevenly spaced points.
    for x, y, lab in ((mr[0][-3], mr[1][-3] + 2.5, "1.1"), (mr[0][-2], mr[1][-2] + 2.5, "0.43"),
                      (mr[0][-1], mr[1][-1] + 2.5, "0.21")):
        b.annotate(lab, (x, y), fontsize=7, color=MUTED_C, ha="center")
    b.set_xscale("log")
    b.set_xlabel("panel size (genes, log scale)", fontsize=8.5)
    b.set_ylabel("accuracy points gained per +100 genes", fontsize=8.5)
    b.set_title("b  Marginal return on the next hundred random genes\n"
                "16 pts/100 at 100 genes, 1.1 by 500-1000, 0.2 by 5000\n"
                "the curated frontier is omitted here: five points with 368- and 5529-gene gaps\n"
                "give differences that reflect the panel collection, not panel size",
                fontsize=8.6, loc="left", color=INK)
    b.legend(fontsize=7.5, frameon=False)
    for x in ax:
        for s in ("top", "right"):
            x.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(PROJ + "figures/v3/v3_fig13_budget_curve.png", dpi=190)
    print("\nwrote figures/v3/v3_fig13_budget_curve.png")


if __name__ == "__main__":
    main()
