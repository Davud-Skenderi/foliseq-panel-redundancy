"""How many cell types does a reference need before panel comparisons are resolvable?

docs/STATUS.md section 7 retracted the claim that hPS2 beats the 5K panels in raw accuracy, because
on GUT_HEALTHY_EPI -- 12 cell types -- the standard error of the mean per-cell-type accuracy is
2.1-2.9 points per panel and the differences are 0.6-2.5. More seeds do not help: hPS2 is 85.20% at
one seed and 85.45% at five. The uncertainty is ACROSS CELL TYPES, and it shrinks as 1/sqrt(n_types).

So the fix is a reference with more cell types, and the repo already has three: GUT_HEALTHY (72),
GUT_IBD (54), GUT_CRC (45). Nine panels have been run on each. This quantifies how much power that
buys and reports which comparisons are resolvable where -- rather than running more compute, which
does not fit this environment's limits for a 72-class problem.

Two things come out:
  1. the empirical SE against cell-type count, against the 1/sqrt(n) prediction
  2. for every pair of panels on every reference, whether the difference exceeds 2 pooled SEs
"""
import os, sys, glob, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import PROJ

import numpy as np, pandas as pd
from itertools import combinations

O = PROJ + "results/v2/"
REFS = ["GUT_HEALTHY_EPI", "HABER_GUT", "GUT_CRC", "GUT_IBD", "GUT_HEALTHY"]


def load(ref):
    out = {}
    for f in glob.glob(O + f"q4_confusion_{ref}__*.csv"):
        if "_sd" in f:
            continue
        p = re.search(r"__(.+)\.csv", os.path.basename(f)).group(1)
        out[p] = np.diag(pd.read_csv(f, index_col=0).values) * 100
    return out


def main():
    rows, pairs = [], []
    for ref in REFS:
        acc = load(ref)
        if not acc:
            continue
        panels = {p: v for p, v in acc.items() if not p.startswith("RANDOM")}
        n_ct = len(next(iter(acc.values())))
        for p, v in panels.items():
            rows.append(dict(reference=ref, n_celltypes=len(v), panel_id=p,
                             acc=v.mean(), sd_across_ct=v.std(ddof=1),
                             se=v.std(ddof=1) / np.sqrt(len(v))))
        for a, b in combinations(sorted(panels), 2):
            va, vb = panels[a], panels[b]
            if len(va) != len(vb):
                continue
            # Paired: the same cell types are scored by both panels, so the paired SE is the right
            # one and is smaller than the pooled independent SE used in section 7. That earlier,
            # unpaired calculation was conservative -- correct in its conclusion but not tight.
            d = va - vb
            se_paired = d.std(ddof=1) / np.sqrt(len(d))
            pairs.append(dict(reference=ref, n_celltypes=len(va), a=a, b=b,
                              diff=d.mean(), se_paired=se_paired,
                              t=d.mean() / max(se_paired, 1e-9),
                              resolvable=bool(abs(d.mean()) > 2 * se_paired)))
    R = pd.DataFrame(rows); P = pd.DataFrame(pairs)
    R.to_csv(O + "q22_panel_se_by_reference.csv", index=False)
    P.to_csv(O + "q22_pairwise_resolvable.csv", index=False)

    print("=== median SE of mean per-cell-type accuracy, by reference ===")
    g = R.groupby(["reference", "n_celltypes"]).se.median().reset_index().sort_values("n_celltypes")
    g["predicted_vs_12ct"] = g.se.iloc[0] * np.sqrt(g.n_celltypes.iloc[0] / g.n_celltypes)
    print(g.round(2).to_string(index=False))
    print("\n(predicted column scales the 12-type SE by 1/sqrt(n) -- if the observed column tracks")
    print(" it, the uncertainty really is cell-type sampling and more types is the only fix)")

    print("\n=== fraction of panel pairs resolvable at 2 paired SE ===")
    s = P.groupby(["reference", "n_celltypes"]).resolvable.agg(["mean", "size"]).reset_index()
    s = s.sort_values("n_celltypes").rename(columns={"mean": "frac_resolvable", "size": "n_pairs"})
    print(s.round(3).to_string(index=False))

    print("\n=== Foli-seq hPS2 vs the other panels on the 72-type reference ===")
    h = P[(P.reference == "GUT_HEALTHY") & ((P.a == "FOLI_hPS2") | (P.b == "FOLI_hPS2"))].copy()
    h["other"] = np.where(h.a == "FOLI_hPS2", h.b, h.a)
    h["hPS2_minus_other"] = np.where(h.a == "FOLI_hPS2", h["diff"], -h["diff"])
    print(h[["other", "hPS2_minus_other", "se_paired", "resolvable"]]
          .sort_values("hPS2_minus_other", ascending=False).round(2).to_string(index=False))

    print("\n=== the same comparison on the 12-type reference, for contrast ===")
    h2 = P[(P.reference == "GUT_HEALTHY_EPI") & ((P.a == "FOLI_hPS2") | (P.b == "FOLI_hPS2"))].copy()
    h2["other"] = np.where(h2.a == "FOLI_hPS2", h2.b, h2.a)
    h2["hPS2_minus_other"] = np.where(h2.a == "FOLI_hPS2", h2["diff"], -h2["diff"])
    keep = ["COSMX_H6K", "XEN_H5K", "XEN_M5K", "COSMX_HUCC", "COSMX_MUCC"]
    print(h2[h2.other.isin(keep)][["other", "hPS2_minus_other", "se_paired", "resolvable"]]
          .round(2).to_string(index=False))


if __name__ == "__main__":
    main()
