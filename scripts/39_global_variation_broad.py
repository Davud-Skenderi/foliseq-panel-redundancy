"""Global variation capture on a BROAD reference — the second half of Yiming's metric list.

Two gaps this closes.

**The reference.** 31_unsupervised_metrics.py ran on GUT_HEALTHY, the Gut Cell Atlas. Yiming asked
for broad references rather than tissue-specific ones where a dataset is unavoidable, and these
metrics are the clearest case for it: they ask whether a panel preserves the global structure of
expression, and measured on one tissue "global" means "global within the gut", which flatters a gut
panel by construction. This runs on `broad_human.h5ad` — Tabula Sapiens sampled across 30 tissues
and 169 cell types.

**The metric.** `cluster_similarity` was named in 31_'s docstring and never computed; only
knn_overlap was. Spapros defines global variation capture as both:

  knn_overlap          Build a kNN graph on the full transcriptome and another on the panel genes,
                       and ask how much of each cell's neighbourhood survives. Local structure.
  cluster_similarity   Leiden-cluster both over a range of resolutions and compare partitions by
                       NMI. Global structure, and it does not read a cell-type label either.

Neither uses annotations, so the annotation-granularity confound that deprioritised the classifier
metrics does not apply to them.

A caution carried over from 31_: knn_AUC ranks almost perfectly by panel size. More genes preserve
more structure, which is true and uninteresting. The size-residual is the comparable number and is
what gets reported.
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import PROJ

import numpy as np, pandas as pd, scanpy as sc
import spapros.evaluation.metrics as spm
from common import panel_sets

D, O, E = PROJ + "data/", PROJ + "results/v2/", PROJ + "external/expr/"
N_CELLS = int(os.environ.get("N_CELLS", "4000"))
MIN_DET = 0.005                       # drop genes seen in under 0.5% of cells
KS = [5, 10, 15, 20, 25, 30]
NS = [5, 30]                          # Spapros wants [min, max] cluster count, not a list
TAG = "BROAD_HUMAN"


def main():
    a = sc.read_h5ad(E + "broad_human.h5ad")
    rng = np.random.default_rng(0)
    if a.n_obs > N_CELLS:
        a = a[sorted(rng.choice(a.n_obs, N_CELLS, replace=False))].copy()
    det = np.asarray((a.X > 0).mean(axis=0)).ravel()
    a = a[:, det >= MIN_DET].copy()
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    print(f"{TAG}: {a.n_obs:,} cells x {a.n_vars:,} genes, "
          f"{a.obs.tissue_general.nunique()} tissues", flush=True)

    S = panel_sets()
    M = pd.read_csv(D + "gene_by_panel.csv", index_col=0)
    measured = set(a.var_names.astype(str))
    panels = [c for c in M.columns if c in S["targeted_spatial_rna"]]

    ref_knn = spm.knns(a, genes=list(a.var_names), ks=KS)
    ref_cl = spm.leiden_clusterings(a, ns=NS, verbosity=0)
    print("reference graph and clusterings built", flush=True)

    rows = []
    for p in panels:
        g = sorted(set(M.index[M[p] == 1]) & measured)
        if len(g) < 10:
            continue
        t0 = time.time()
        r = dict(panel_id=p, reference=TAG, n_measured=len(g))
        try:
            ov = spm.mean_overlaps(spm.knns(a, genes=g, ks=KS), ref_knn, ks=KS)
            r["knn_AUC"] = float(spm.summary_knn_AUC(ov))
        except Exception as e:                                  # noqa: BLE001
            print(f"  {p}: knn failed ({e})", flush=True); r["knn_AUC"] = np.nan
        try:
            cl = spm.leiden_clusterings(a[:, g].copy(), ns=NS, verbosity=0)
            nmi = spm.clustering_nmis(cl, ref_cl, ns=NS)
            auc = spm.summary_nmi_AUCs(nmi, AUC_borders=[NS])
            r["nmi_AUC"] = float(list(auc.values())[0]) if auc else np.nan
        except Exception as e:                                  # noqa: BLE001
            print(f"  {p}: nmi failed ({e})", flush=True); r["nmi_AUC"] = np.nan
        rows.append(r)
        print(f"  {p:28s} n={len(g):5d}  knn {r['knn_AUC']:.3f}  nmi {r['nmi_AUC']:.3f}  "
              f"({time.time()-t0:.0f}s)", flush=True)

    R = pd.DataFrame(rows)
    # Both metrics track panel size. Report the residual after regressing on log10 size, which is
    # the quantity that is comparable between a 100-gene panel and a 6000-gene one.
    x = np.log10(R.n_measured.values)
    for m in ("knn_AUC", "nmi_AUC"):
        ok = R[m].notna().values
        if ok.sum() >= 4:
            b = np.polyfit(x[ok], R.loc[ok, m].values, 1)
            R[m + "_resid"] = R[m] - np.polyval(b, x)
            R[m + "_vs_size_rho"] = pd.Series(x[ok]).corr(
                pd.Series(R.loc[ok, m].values), method="spearman")
    R.sort_values("knn_AUC", ascending=False).to_csv(O + f"q19_global_variation_{TAG}.csv", index=False)
    print(f"\nwrote results/v2/q19_global_variation_{TAG}.csv")
    for m in ("knn_AUC", "nmi_AUC"):
        if m + "_resid" not in R:
            continue
        rho = R[m + "_vs_size_rho"].dropna().iloc[0]
        d = R.sort_values(m + "_resid", ascending=False)
        print(f"\n=== {m}: residual after removing panel size (raw rho vs log size = {rho:+.2f}) ===")
        print(d[["panel_id", "n_measured", m, m + "_resid"]].head(10).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
