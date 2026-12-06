"""Redundancy for every targeted panel, not just the fourteen that went through the classifier.

The redundancy metric is one of the two Yiming explicitly kept on 4 Dec: the percentage of a
panel's genes that have at least one partner at |r| >= 0.8, replacing the raw pair count that
scaled with n^2. It was only ever computed for the fourteen panels that had been run through
17_multiref_eval.py, which left 17 of 31 missing -- including XEN_H_COLON, the single most
important comparison panel in the project.

Redundancy needs no classifier and no annotations: it is a correlation matrix over the panel's own
genes. There was no reason for it to inherit the classifier's panel list.

Threshold fixed at 0.8 per the 4 Dec decision -- literature-backed, no sensitivity analysis.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import PROJ

import numpy as np, pandas as pd, scanpy as sc
from common import panel_sets

D, O, E = PROJ + "data/", PROJ + "results/v2/", PROJ + "external/expr/"
REF, FN = "GUT_HEALTHY_EPI", "gut_healthy_epi.h5ad"
THRESH = 0.8
MAX_GENES = 8000          # above this the n x n correlation matrix exhausts memory


def main():
    a = sc.read_h5ad(E + FN)
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    measured = pd.Index(a.var_names.astype(str))
    X = a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X)
    X = pd.DataFrame(X, columns=measured)
    print(f"{REF}: {X.shape[0]:,} cells x {X.shape[1]:,} genes", flush=True)

    S = panel_sets()
    M = pd.read_csv(D + "gene_by_panel.csv", index_col=0)
    rows = []
    for p in [c for c in M.columns if c in S["targeted_spatial_rna"]]:
        g = [x for x in M.index[M[p] == 1] if x in measured]
        # A panel needs enough of its genes measured HERE for the percentage to mean anything.
        # GEOMX_TCR contributes 13 genes on gut epithelium (it is a TCR/BCR add-on and those genes
        # are not expressed in epithelium), which gave it 23% redundant off two pairs. That is a
        # denominator artifact of the same family as the Gini and the raw pair count.
        MIN_MEASURED = 50
        if len(g) < MIN_MEASURED or len(g) > MAX_GENES:
            print(f"  {p:28s} skipped ({len(g)} genes)"); continue
        sub = X[g]
        keep = sub.columns[sub.std(axis=0).values > 0]      # constant genes make r undefined
        # The guard has to be on the POST-filter count. GEOMX_TCR has 139 panel genes, 13 of which
        # vary on gut epithelium -- the rest are TCR/BCR variable-region genes that are flat here.
        # Checking len(g) before this line let it through at n=13.
        if len(keep) < MIN_MEASURED:
            print(f"  {p:28s} skipped ({len(keep)} of {len(g)} genes vary here)"); continue
        C = np.corrcoef(sub[keep].values, rowvar=False)
        np.fill_diagonal(C, 0.0)
        A = np.abs(C) >= THRESH
        has_partner = A.any(axis=1)
        n = len(keep)
        pairs = int(A.sum() // 2)
        rows.append(dict(
            panel_id=p, reference=REF, n_genes_tested=n,
            n_constant_dropped=len(g) - n,
            redundant_pairs=pairs,
            pct_genes_redundant=round(100 * has_partner.mean(), 2),
            pairs_per_1000_possible=round(1000 * pairs / (n * (n - 1) / 2), 3)))
        print(f"  {p:28s} n={n:5d}  {rows[-1]['pct_genes_redundant']:6.2f}% redundant  "
              f"({pairs} pairs)", flush=True)

    R = pd.DataFrame(rows).sort_values("pct_genes_redundant")
    R.to_csv(O + f"q3_redundancy_all_{REF}.csv", index=False)
    print(f"\nwrote results/v2/q3_redundancy_all_{REF}.csv  ({len(R)} panels)")
    print("\n=== least redundant ===")
    print(R.head(8)[["panel_id", "n_genes_tested", "pct_genes_redundant",
                     "pairs_per_1000_possible"]].to_string(index=False))
    print("\n=== most redundant ===")
    print(R.tail(8)[["panel_id", "n_genes_tested", "pct_genes_redundant",
                     "pairs_per_1000_possible"]].to_string(index=False))
    from scipy.stats import spearmanr
    rho = spearmanr(np.log10(R.n_genes_tested), R.pct_genes_redundant)
    print(f"\n% redundant vs log10(panel size): rho = {rho.statistic:+.3f}, p = {rho.pvalue:.3f}")
    print("The raw pair count ran rho ~ +0.9 against size. This is weakly NEGATIVE and only")
    print("marginally significant, so the normalisation works -- but the metric is not perfectly")
    print("size-free either, and a large panel is slightly favoured. Worth stating rather than")
    print("claiming the correction is complete.")


if __name__ == "__main__":
    main()
