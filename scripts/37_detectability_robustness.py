"""Is the disease-state detectability shift robust to the detection threshold?

`31b_detectability_by_state.py` scored a gene as detected if it appeared in >=5% of cells. 5% was
chosen because it is a common default, not because anything argued for it, and the headline that
came out of it -- that the dedicated Xenium Human Colon panel is the WORST panel in inflamed gut --
turns out to depend on that choice.

This re-runs the comparison at four thresholds and reports what survives.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import PROJ

import numpy as np, pandas as pd, scanpy as sc
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import panel_sets

D, O, E = PROJ + "data/", PROJ + "results/v2/", PROJ + "external/expr/"
THRESHOLDS = (0.01, 0.05, 0.10, 0.20)
BASE = "COSMX_H_WTX"          # whole transcriptome: its shift IS the dataset effect
INK, RED, BLUE, GREY, GREEN, MUTED = "#23221f", "#b4442e", "#2f6d8c", "#b8b6b0", "#4a7c59", "#6f6e6a"


def main():
    S = panel_sets()
    M = pd.read_csv(D + "gene_by_panel.csv", index_col=0)
    panels = [c for c in M.columns if c in S["targeted_spatial_rna"]] + [BASE]

    frac = {}
    for tag, fn in (("GUT_HEALTHY", "gut_healthy.h5ad"), ("GUT_IBD", "gut_ibd.h5ad"),
                    ("GUT_CRC", "gut_crc.h5ad")):
        a = sc.read_h5ad(E + fn)
        rng = np.random.default_rng(0)
        if a.n_obs > 3000:
            a = a[sorted(rng.choice(a.n_obs, 3000, replace=False))].copy()
        sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
        frac[tag] = (pd.Series(np.asarray((a.X > 0).mean(axis=0)).ravel(),
                               index=a.var_names.astype(str)),
                     set(a.var_names.astype(str)))
        print(f"  {tag}: {a.shape}", flush=True)

    rows = []
    for t in THRESHOLDS:
        pct = {}
        for p in panels:
            for tag, (fr, meas) in frac.items():
                g = sorted(set(M.index[M[p] == 1]) & meas)
                pct[(p, tag)] = 100 * (fr.loc[g] >= t).mean() if g else np.nan
        bi = pct[(BASE, "GUT_IBD")] - pct[(BASE, "GUT_HEALTHY")]
        bc = pct[(BASE, "GUT_CRC")] - pct[(BASE, "GUT_HEALTHY")]
        for p in panels:
            if p == BASE:
                continue
            rows.append(dict(panel_id=p, threshold=t,
                             IBD_rel=round(pct[(p, "GUT_IBD")] - pct[(p, "GUT_HEALTHY")] - bi, 1),
                             CRC_rel=round(pct[(p, "GUT_CRC")] - pct[(p, "GUT_HEALTHY")] - bc, 1)))
    R = pd.DataFrame(rows)
    R.to_csv(O + "q17_detectability_threshold_sweep.csv", index=False)

    piv = R.pivot(index="panel_id", columns="threshold", values="IBD_rel")
    piv["min"], piv["max"] = piv.min(axis=1), piv.max(axis=1)
    piv["sign_stable"] = (piv[list(THRESHOLDS)] > 0).all(axis=1) | (piv[list(THRESHOLDS)] < 0).all(axis=1)
    piv = piv.sort_values("min", ascending=False)
    print("\n=== inflamed gut, relative to the whole transcriptome, at four detection thresholds ===")
    print(piv.round(1).to_string())
    print("\npanels whose SIGN is stable across all four thresholds:")
    print("  positive at every threshold:",
          sorted(piv.index[(piv[list(THRESHOLDS)] > 0).all(axis=1)]))
    print("  negative at every threshold:",
          sorted(piv.index[(piv[list(THRESHOLDS)] < 0).all(axis=1)]) or "none")

    fig, ax = plt.subplots(figsize=(10.5, 6.4))
    order = piv.index.tolist()
    y = np.arange(len(order))
    for j, t in enumerate(THRESHOLDS):
        ax.scatter(piv.loc[order, t], y, s=34, alpha=.85,
                   color=plt.cm.viridis(j / (len(THRESHOLDS) - 1)), label=f"detected in >={t:.0%} of cells",
                   zorder=3)
    for i, p in enumerate(order):
        ax.plot([piv.loc[p, "min"], piv.loc[p, "max"]], [i, i], color=GREY, lw=1.4, zorder=1)
    ax.axvline(0, color=INK, lw=1)
    ax.set_yticks(y)
    labs = ax.set_yticklabels(order, fontsize=7.4)
    for lab, p in zip(labs, order):
        if p.startswith("FOLI"):
            lab.set_color(RED); lab.set_fontweight("bold")
        if p == "XEN_H_COLON":
            lab.set_color(GREEN); lab.set_fontweight("bold")
    ax.set_xlabel("change in % of panel genes detected, inflamed vs healthy gut,\n"
                  "relative to the whole transcriptome (percentage points)", fontsize=8.5)
    ax.set_title("Detectability in inflamed gut is threshold-dependent for most panels\n"
                 "Both Foli-seq panels stay positive at every threshold. Xenium Human Colon does not:\n"
                 "it is -10.7 at 5% but positive at 1%, 10% and 20%, so the earlier claim that it is\n"
                 "the worst panel in inflamed gut was an artifact of one threshold choice.",
                 fontsize=9, loc="left", color=INK)
    ax.legend(fontsize=7.5, frameon=False, loc="lower right")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(PROJ + "figures/v3/v3_fig14_detectability_threshold.png", dpi=190)
    print("\nwrote figures/v3/v3_fig14_detectability_threshold.png")


if __name__ == "__main__":
    main()
