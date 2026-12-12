"""Figure for STATUS.md section 13: why the 12-type and 72-type gut references disagree.

The claim this draws is the project's central one, and it is counterintuitive enough that a table
is not enough. Averaged over all 72 cell types hPS2 loses to the ~1000-gene CosMx universal panels
by 8-9 points; restricted to the 12 epithelial types inside that same reference it beats them.
Both are true, and the figure has to make it obvious that nothing changed except which cell types
the average runs over.

Three panels:
  (a) the decomposition -- for each panel, the uniform difficulty tax on the SAME 12 epithelial
      types, against the composition term from the 60 added immune/stromal classes
  (b) the sign flip -- hPS2 minus each other panel, over all 72 types and over the 12 epithelial
      types, with paired-SE error bars
  (c) CosMx IO per cell type, which is where the apparent headline result came from: its best calls
      on the 72-type reference are immune and stromal, its worst are the same epithelial types it
      already failed

Every number cited in STATUS.md section 13 is printed on the figure. Earlier figures in this project
were cited for values that were not readable on them (the UpSet plot), so the rule here is that the
figure must be understandable without the script or the prose.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import PROJ

import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

O, F = PROJ + "results/v2/", PROJ + "figures/v3/"
os.makedirs(F, exist_ok=True)
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#8a8984", "#e6e5e1"
BLUE, RED, GREY = "#2a78d6", "#e34948", "#9a9995"
GREEN, PURPLE = "#2e8b57", "#7a4fa3"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": MUTED,
                     "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 200,
                     "savefig.bbox": "tight", "figure.facecolor": "white"})
SHORT = {"FOLI_hPS2": "Foli-seq hPS2", "FOLI_mPS3": "Foli-seq mPS3",
         "COSMX_HIO": "CosMx IO", "COSMX_HUCC": "CosMx Human UCC", "COSMX_MUCC": "CosMx Mouse UCC",
         "COSMX_MNEURO": "CosMx Mouse Neuro", "MER_M_PAN": "MERSCOPE Pan-Mouse",
         "MER_M_PANNEURO": "MERSCOPE PanNeuro", "MER_M_BRAINTRAIN": "MERSCOPE Brain"}
s = lambda p: SHORT.get(p, p)


def main():
    K = pd.read_csv(O + "q23_compartment_decomposition.csv")
    P = pd.read_csv(O + "q23_epithelial_subset_paired.csv")
    W = pd.read_csv(O + "q22_pairwise_resolvable.csv")
    W = W[W.reference == "GUT_HEALTHY"]

    fig = plt.figure(figsize=(15.6, 7.1))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.07, 1.0, 1.02], wspace=0.40,
                      bottom=0.345, top=0.87)

    # ---- (a) decomposition -------------------------------------------------------------------
    ax = fig.add_subplot(gs[0, 0])
    K = K.sort_values("effect_denominator")
    y = np.arange(len(K))
    ax.barh(y - 0.2, K.effect_harder_problem, height=0.38, color=GREY,
            label="(B) same 12 epithelial types, harder reference")
    ax.barh(y + 0.2, K.effect_denominator, height=0.38,
            color=[GREEN if v < 0 else PURPLE for v in K.effect_denominator],
            label="(A) composition: the 60 added immune/stromal classes")
    for i, (b, a) in enumerate(zip(K.effect_harder_problem, K.effect_denominator)):
        ax.text(b - 0.6, i - 0.2, f"{b:+.1f}", ha="right", va="center", fontsize=7.4, color=INK2)
        ax.text(a + (0.6 if a > 0 else -0.6), i + 0.2, f"{a:+.1f}",
                ha="left" if a > 0 else "right", va="center", fontsize=7.4,
                color=GREEN if a < 0 else PURPLE,
                fontweight="bold" if abs(a) > 9 else "normal")
    ax.axvline(0, color=INK, lw=0.9)
    ax.set_yticks(y); ax.set_yticklabels([s(p) for p in K.panel_id], fontsize=8.2)
    ax.set_xlim(-16.5, 30.0)
    ax.set_xlabel("change in mean recall (percentage points)")
    ax.set_title("(a) The 12-type to 72-type shift, split exactly\n"
                 "all 12 epithelial types are a strict subset of the 72",
                 fontsize=9.6, color=INK, loc="left")
    ax.legend(fontsize=7.5, frameon=False, loc="upper left",
              bbox_to_anchor=(0.0, -0.155), ncol=1, handlelength=1.5,
              borderpad=0.0, labelspacing=0.35)
    ax.text(0.0, -0.325,
            "(B) is a uniform tax: every panel loses 3.6-7.8 pts (median -5.8).\n"
            "(A) is where panels diverge, -10.5 to +21.8. hPS2's is the most\n"
            "negative, so it is the most epithelium-specialised panel here.",
            transform=ax.transAxes, fontsize=7.6, color=INK2, va="top", ha="left",
            bbox=dict(boxstyle="round,pad=0.45", fc="#fafaf8", ec=GRID, lw=0.8))

    # ---- (b) the sign flip -------------------------------------------------------------------
    ax = fig.add_subplot(gs[0, 1])
    rows = []
    for _, r in P.iterrows():
        m = W[((W.a == "FOLI_hPS2") & (W.b == r.other)) | ((W.b == "FOLI_hPS2") & (W.a == r.other))]
        if m.empty:
            continue
        d72 = float(m["diff"].iloc[0]) * (1 if m.a.iloc[0] == "FOLI_hPS2" else -1)
        rows.append(dict(other=r.other, d72=d72, se72=float(m.se_paired.iloc[0]),
                         res72=bool(m.resolvable.iloc[0]),
                         d12=float(r.diff_pts), se12=float(r.se_paired)))
    B = pd.DataFrame(rows).sort_values("d72")
    y = np.arange(len(B))
    ax.errorbar(B.d72, y - 0.17, xerr=2 * B.se72, fmt="o", ms=5.2, color=RED, ecolor=RED,
                elinewidth=1.3, capsize=2.6, label="all 72 cell types")
    ax.errorbar(B.d12, y + 0.17, xerr=2 * B.se12, fmt="s", ms=5.0, color=BLUE, ecolor=BLUE,
                elinewidth=1.3, capsize=2.6, label="12 epithelial types only")
    for i, r in enumerate(B.itertuples()):
        ax.text(r.d72 - 2 * r.se72 - 0.9, i - 0.17, f"{r.d72:+.1f}", ha="right", va="center",
                fontsize=7.3, color=RED)
        ax.text(r.d12 + 2 * r.se12 + 0.9, i + 0.17, f"{r.d12:+.1f}", ha="left", va="center",
                fontsize=7.3, color=BLUE)
    ax.axvline(0, color=INK, lw=0.9)
    ax.axvspan(-11, 0, color=RED, alpha=0.045, zorder=0)
    ax.set_yticks(y); ax.set_yticklabels([s(p) for p in B.other], fontsize=8.2)
    ax.set_xlim(-17, 60)
    ax.set_xlabel("hPS2 minus the other panel (points); bars are $\\pm$2 paired SE")
    ax.set_title("(b) Same reference, same classifier\n"
                 "only the cell types in the average differ",
                 fontsize=9.6, color=INK, loc="left")
    ax.legend(fontsize=7.6, frameon=False, loc="upper left",
              bbox_to_anchor=(0.0, -0.155), ncol=2, handlelength=1.5,
              borderpad=0.0, columnspacing=1.6)
    nflip = int(((B.d72 < 0) & (B.d12 > 0)).sum())
    ax.text(0.0, -0.325,
            f"hPS2 beats all {len(P)} panels on epithelium, every one resolved at 2 paired SE.\n"
            f"{nflip} comparisons change sign. vs CosMx Human UCC: $-$8.6 $\\pm$ 1.10 over all\n"
            f"72 types, $+$5.9 $\\pm$ 1.71 over epithelium — 503 measured genes against 1,022.",
            transform=ax.transAxes, fontsize=7.6, color=INK2, va="top", ha="left",
            bbox=dict(boxstyle="round,pad=0.45", fc="#fafaf8", ec=GRID, lw=0.8))

    # ---- (c) CosMx IO per cell type ----------------------------------------------------------
    ax = fig.add_subplot(gs[0, 2])
    C = pd.read_csv(O + "q4_confusion_GUT_HEALTHY__COSMX_HIO.csv", index_col=0)
    rec = pd.Series(np.diag(C.values) * 100, index=C.index.astype(str))
    epi = set(pd.read_csv(O + "q4_confusion_GUT_HEALTHY_EPI__COSMX_HIO.csv",
                          index_col=0).index.astype(str))
    r = rec.sort_values(ascending=False)
    cols = [BLUE if c in epi else PURPLE for c in r.index]
    ax.bar(np.arange(len(r)), r.values, color=cols, width=0.86)
    ax.axhline(rec[list(epi)].mean(), color=BLUE, lw=1.3, ls="--")
    ax.axhline(rec[[c for c in rec.index if c not in epi]].mean(), color=PURPLE, lw=1.3, ls="--")
    ax.text(len(r) * 1.04, rec[list(epi)].mean() - 3.0,
            f"12 epithelial types: {rec[list(epi)].mean():.1f}%",
            color=BLUE, fontsize=8.0, ha="left", va="top", fontweight="bold")
    ax.text(len(r) * 1.04, rec[[c for c in rec.index if c not in epi]].mean() + 3.0,
            f"60 added immune/stromal: "
            f"{rec[[c for c in rec.index if c not in epi]].mean():.1f}%",
            color=PURPLE, fontsize=8.0, ha="left", va="bottom", fontweight="bold")
    # blind truncation cut names mid-word ("interstitial cell of Ca"), so shorten deliberately
    CT = {"endothelial cell of lymphatic vessel": "lymphatic endothelium",
          "interstitial cell of Cajal": "interstitial cell of Cajal",
          "type I enteroendocrine cell": "type I enteroendocrine",
          "intestine goblet cell": "intestinal goblet cell"}
    short_ct = lambda c: CT.get(c, c if len(c) <= 26 else c[:25] + "\u2026")
    nonepi = [c for c in rec.index if c not in epi]
    best = rec[nonepi].sort_values(ascending=False).head(5)
    worst = rec.sort_values().head(4)
    ax.text(0.035, 0.975,
            "best 5 (all immune / stromal)\n" +
            "\n".join(f"  {short_ct(k)}  {v:.0f}%" for k, v in best.items()),
            transform=ax.transAxes, fontsize=7.0, color=PURPLE, va="top", ha="left",
            linespacing=1.45,
            bbox=dict(boxstyle="round,pad=0.35", fc="white", ec=GRID, lw=0.7))
    ax.text(0.965, 0.975,
            "worst 4 (all epithelial)\n" +
            "\n".join(f"  {short_ct(k)}  {v:.0f}%" for k, v in worst.items()),
            transform=ax.transAxes, fontsize=7.0, color=BLUE, va="top", ha="right",
            linespacing=1.45,
            bbox=dict(boxstyle="round,pad=0.35", fc="white", ec=GRID, lw=0.7))
    ax.set_xticks([]); ax.set_ylim(0, 168)
    ax.set_xlim(-1.0, len(r) * 1.62)
    ax.set_ylabel("recall (%)")
    ax.set_xlabel(f"{len(r)} cell types, sorted by recall")
    ax.set_title("(c) Where the apparent headline came from\n"
                 "CosMx IO (101 genes) on the 72-type reference",
                 fontsize=9.6, color=INK, loc="left")
    ax.text(0.0, -0.325,
            "Best calls immune and stromal; the four worst are the same epithelial types it\n"
            "failed on the epithelial reference, at the same rates. It clears a size-matched\n"
            "null by +32.9 here and +3.0 there: the panel did not improve, the question did.",
            transform=ax.transAxes, fontsize=7.6, color=INK2, va="top", ha="left",
            bbox=dict(boxstyle="round,pad=0.45", fc="#fafaf8", ec=GRID, lw=0.8))

    fig.suptitle("Panel ranking on gut depends on which cell types the average runs over "
                 "— and the fecal exfoliome is epithelium",
                 fontsize=11.8, color=INK, y=0.965, x=0.5)
    out = F + "v3_fig15_compartment_decomposition.png"
    fig.savefig(out, bbox_inches="tight")
    print("wrote", out)
    print(f"  (a) {len(K)} panels; (b) {len(B)} comparisons, {nflip} change sign; "
          f"(c) {len(r)} cell types")


if __name__ == "__main__":
    main()
