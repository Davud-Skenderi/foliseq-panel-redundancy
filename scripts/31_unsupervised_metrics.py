"""Reference-agnostic metric 2: detectability and global variation capture.

The 4 Dec meeting deprioritised single-cell reference metrics because the reference's species and
tissue get confounded with the effect being measured. That criticism lands hardest on SUPERVISED
metrics: forest_clfs scores a panel against a set of cell-type LABELS, and whoever annotated the
dataset chose how many types to split it into. This project measured that directly -- lift
correlates +0.78 with the number of annotated cell types.

The two metrics here need an expression matrix but NOT annotations:

  knn_overlap          Build a kNN graph on the full transcriptome, build another on the panel
                       genes only, and ask how much each cell's neighbourhood is preserved. It
                       asks whether the panel keeps cells near the cells they were near before.
  cluster_similarity   Leiden-cluster both, compare partitions by NMI across a range of
                       resolutions. Asks whether the panel preserves structure, not whether it
                       recovers anyone's labels.

Neither reads a celltype column, so the annotation-granularity confound cannot apply. The
reference's tissue still matters -- a panel can only preserve structure that is present -- so this
uses the broadest reference available rather than a tissue-specific one, per Yiming.

  detectability        What fraction of a panel's genes are actually detected, and at what level.
                       A gene that is never expressed occupies a probe slot and returns nothing.
                       Reported at several detection thresholds, since the right one is arguable.

A caution recorded here because this project has now made the same mistake three times (raw
redundant-pair counts, the fixed random-535 null, raw Gini): knn_AUC also ranks almost perfectly by
panel size. More genes preserve more structure, which is true but is not a statement about panel
quality. Do not rank panels on knn_AUC without normalising for size.

Detectability is the exception -- it does NOT rank by size, so it is comparable across panels as
reported. Run across healthy / inflamed / cancer gut it gives the most directly useful result in
this script: see 31b below and q17_detectability_state_shift.csv.
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import PROJ

import numpy as np, pandas as pd, scanpy as sc
import spapros.evaluation.metrics as spm

D, O, E = PROJ + "data/", PROJ + "results/v2/", PROJ + "external/expr/"
REF = os.environ.get("REF", "gut_healthy.h5ad")
TAG = os.environ.get("TAG", REF.replace(".h5ad", "").upper())
N_CELLS = int(os.environ.get("N_CELLS", "4000"))
KS = [5, 10, 15, 20, 25, 30]
DNA = ["AMPLI_COMP_V3", "IDT_XGEN_PANCANCER"]


def main():
    a = sc.read_h5ad(E + REF)
    if a.n_obs > N_CELLS:
        rng = np.random.default_rng(0)
        a = a[sorted(rng.choice(a.n_obs, N_CELLS, replace=False))].copy()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    print(f"{TAG}: {a.shape[0]} cells x {a.shape[1]} genes", flush=True)

    M = pd.read_csv(D + "gene_by_panel.csv", index_col=0)
    panels = [c for c in M.columns if c not in DNA]
    measured = set(a.var_names.astype(str))

    # ---- detectability: no graph, no clustering, just expression
    X = a.X
    frac_cells = np.asarray((X > 0).mean(axis=0)).ravel()      # fraction of cells with any count
    mean_expr = np.asarray(X.mean(axis=0)).ravel()
    det = pd.DataFrame({"frac_cells_detected": frac_cells, "mean_log_expr": mean_expr},
                       index=a.var_names.astype(str))
    rows = []
    for p in panels:
        g = sorted(set(M.index[M[p] == 1]) & measured)
        if len(g) < 10:
            continue
        d = det.loc[g]
        rows.append(dict(
            panel_id=p, reference=TAG, n_panel_genes=int(M[p].sum()), n_measured=len(g),
            pct_of_panel_measured=100 * len(g) / int(M[p].sum()),
            pct_detected_1pct=100 * (d.frac_cells_detected >= 0.01).mean(),
            pct_detected_5pct=100 * (d.frac_cells_detected >= 0.05).mean(),
            pct_detected_10pct=100 * (d.frac_cells_detected >= 0.10).mean(),
            median_frac_cells=float(d.frac_cells_detected.median()),
            median_mean_log_expr=float(d.mean_log_expr.median())))
    DET = pd.DataFrame(rows).sort_values("pct_detected_5pct", ascending=False)
    DET.to_csv(O + f"q17_detectability_{TAG}.csv", index=False)
    print("\n=== detectability (% of measured panel genes seen in >=5% of cells) ===")
    print(DET[["panel_id", "n_measured", "pct_of_panel_measured",
               "pct_detected_5pct", "median_frac_cells"]].round(1).to_string(index=False))

    # ---- global variation capture
    ref_knn = spm.knns(a, genes=list(a.var_names), ks=KS)
    out = []
    for p in panels:
        g = sorted(set(M.index[M[p] == 1]) & measured)
        if len(g) < 10:
            continue
        t0 = time.time()
        try:
            pk = spm.knns(a, genes=g, ks=KS)
            ov = spm.mean_overlaps(pk, ref_knn, ks=KS)
            auc = spm.summary_knn_AUC(ov)
        except Exception as e:                       # noqa: BLE001
            print(f"  {p}: knn failed ({e})", flush=True); continue
        r = dict(panel_id=p, reference=TAG, n_measured=len(g), knn_AUC=float(auc))
        ovm = ov.mean(axis=0) if hasattr(ov, "mean") else ov
        r.update({f"knn_overlap_k{k}": float(ovm[c]) for k, c in zip(KS, list(ovm.index))})
        out.append(r)
        print(f"  {p:20s} knn AUC {auc:.3f}  ({time.time()-t0:.0f}s)", flush=True)
    K = pd.DataFrame(out).sort_values("knn_AUC", ascending=False)
    K.to_csv(O + f"q17_knn_overlap_{TAG}.csv", index=False)
    print("\n=== global variation capture: kNN overlap with the full transcriptome ===")
    print(K[["panel_id", "n_measured", "knn_AUC"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()


def state_shift():
    """31b: does a panel's content become MORE detectable in diseased tissue?

    Detectability in one dataset says what a panel can see there. Comparing the same panel across
    healthy, inflamed and cancerous gut says what it was built to see.

    One correction is needed. Every panel loses about 7 points of detectability moving from the
    healthy to the IBD dataset -- that is a property of the datasets (depth, cell composition), not
    of any panel. The whole-transcriptome panel measures essentially everything, so ITS shift is
    that dataset effect. Subtracting it leaves the panel-specific part.
    """
    O_ = PROJ + "results/v2/"
    piv = pd.read_csv(O_ + "q17_detectability_state_shift.csv", index_col=0)
    base = piv.loc["COSMX_H_WTX"]
    piv["IBD_rel_to_transcriptome"] = piv.IBD_minus_healthy - base.IBD_minus_healthy
    piv["CRC_rel_to_transcriptome"] = piv.CRC_minus_healthy - base.CRC_minus_healthy
    piv.sort_values("IBD_rel_to_transcriptome", ascending=False).round(1).to_csv(
        O_ + "q17_detectability_state_shift.csv")
    return piv
