"""Reference-agnostic metric 1: pathway and cell-type-signature coverage.

Per the 4 Dec meeting, single-cell reference-based metrics are deprioritised: they have no ground
truth and the species/tissue of the reference is easily confounded with the effect being measured.
This script needs no expression data at all. It compares gene LISTS against curated gene SETS, so
the only inputs are the panels and MSigDB. Nothing here can be undone by a choice of reference.

Collections scored (built by 02_genesets.py from msigdbr):
    GO:BP   7392 sets   the broad functional vocabulary Yiming asked for
    Reactome, KEGG, WikiPathways, BioCarta, PID   pathway databases
    C8 cell types  659 sets   curated cell-type signatures -- this is "cell-type marker coverage"
                              WITHOUT needing a single-cell dataset, which was the explicit ask
    Hallmark  50 sets   kept so the new numbers tie back to q2c

Two quantities per panel x set:
    coverage_pct   what fraction of the set the panel carries -- scales with panel size
    enrichment q   hypergeometric over-representation -- concentration, not count

Both are reported because they answer different questions. CosMx 6K covers more of almost every set
simply by being large; a small panel that is deliberately built around one programme shows up in
the enrichment instead. Ranking panels on coverage alone just re-ranks them by length, which is the
same error v2 fig4 made with redundant-pair counts.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import PROJ

import numpy as np, pandas as pd
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

D, O = PROJ + "data/", PROJ + "results/v2/"

# Whole-transcriptome panels are ceilings, not competitors: they cover nearly every set by
# construction, so they are scored and reported separately rather than ranked against the rest.
# Panel membership comes from panel_meta.csv through common.panel_sets, not from lists kept here.


def main():
    from common import panel_sets
    S = panel_sets()
    WTX = sorted(S["whole_transcriptome"])
    M = pd.read_csv(D + "gene_by_panel.csv", index_col=0)
    gs = pd.read_pickle(D + "genesets.pkl")
    # Keep whole-transcriptome panels in the scoring (they are the reference point) but drop DNA
    # and protein panels, which are not expression panels at all.
    panels = [c for c in M.columns if c not in S["non_rna"]]

    # Background = genes annotated anywhere in the collections used. A panel gene that MSigDB has
    # never annotated cannot hit any set, so counting it in the denominator would deflate every
    # panel by the same arbitrary amount and make the hypergeometric wrong.
    U = set(g for gl in gs.genes for g in gl)
    N = len(U)
    print(f"background: {N:,} genes annotated in MSigDB collections")
    P = {p: set(M.index[M[p] == 1]) & U for p in panels}
    for p in panels:
        print(f"  {p:20s} {len(set(M.index[M[p] == 1])):6d} genes -> {len(P[p]):6d} annotated")

    rows = []
    for coll, sub in gs.groupby("collection"):
        names = [n for n in sub.gs_name]
        sets = [set(g) & U for g in sub.genes]
        for p in panels:
            Pg = P[p]
            n = len(Pg)
            if n == 0:
                continue
            for name, S in zip(names, sets):
                K = len(S)
                if K < 5:
                    continue
                k = len(S & Pg)
                rows.append((p, coll, name, K, k, 100 * k / K, K * n / N,
                             hypergeom.sf(k - 1, N, K, n) if k else 1.0))
        print(f"scored {coll}: {len(sub)} sets x {len(panels)} panels")

    C = pd.DataFrame(rows, columns=["panel_id", "collection", "gene_set", "set_size",
                                    "genes_on_panel", "coverage_pct", "expected_by_chance", "p_value"])
    # BH within each panel x collection: a panel is being asked 7392 questions of GO and 50 of
    # Hallmark, so pooling them would let the large collection set the correction for the small one.
    C["q_value_BH"] = C.groupby(["panel_id", "collection"]).p_value.transform(
        lambda s: multipletests(s, method="fdr_bh")[1])
    # Parquet, not CSV. This table is 7392 GO sets x 31 panels plus the other collections -- 430k
    # rows, 55 MB as CSV, which is over GitHub's 50 MB warning threshold and heading for the 100 MB
    # hard limit as panels are added. Typed and zstd-compressed it is 4 MB. Nothing reads it by eye.
    for c in ("coverage_pct", "expected_by_chance", "p_value", "q_value_BH"):
        C[c] = C[c].astype("float32")
    for c in ("set_size", "genes_on_panel"):
        C[c] = C[c].astype("int32")
    for c in ("panel_id", "collection", "gene_set"):
        C[c] = C[c].astype("category")
    C.to_parquet(O + "q16_geneset_coverage.parquet", compression="zstd", index=False)
    print(f"\nwrote results/v2/q16_geneset_coverage.parquet  ({len(C):,} rows)")

    # ---- per-panel summary
    S = (C.groupby(["panel_id", "collection"])
           .apply(lambda d: pd.Series({
               "n_sets": len(d),
               "n_enriched_q05": int((d.q_value_BH < 0.05).sum()),
               "pct_sets_enriched": 100 * (d.q_value_BH < 0.05).mean(),
               "median_coverage_pct": d.coverage_pct.median(),
               "n_sets_zero_coverage": int((d.genes_on_panel == 0).sum()),
               "pct_sets_zero_coverage": 100 * (d.genes_on_panel == 0).mean(),
           }), include_groups=False)
           .reset_index())
    S["is_whole_transcriptome"] = S.panel_id.isin(WTX)
    S.to_csv(O + "q16_geneset_summary.csv", index=False)
    print("wrote results/v2/q16_geneset_summary.csv")

    # ---- size-normalised view: breadth vs focus
    # The tables above rank panels by size, because a larger panel covers more of nearly every set.
    # That is the same error v2 fig4 made. The size-robust question is about SHAPE: given whatever
    # budget a panel has, is it spread evenly across biology or concentrated in a few programmes?
    #
    # Gini over per-set coverage answers that. 0 = the panel covers every set to the same degree,
    # 1 = all of its coverage sits in a handful of sets. It is scale-free, so a 104-gene panel and a
    # 6338-gene panel can be compared directly.
    def gini(x):
        x = np.sort(np.asarray(x, dtype=float))
        if x.sum() == 0:
            return np.nan
        i = np.arange(1, len(x) + 1)
        return float((2 * i - len(x) - 1).dot(x) / (len(x) * x.sum()))

    # A panel that touches only a handful of sets has a degenerate Gini. GEOMX_TCR is a 139-gene
    # TCR/BCR add-on and reaches 4 of 7392 GO:BP sets, because variable-region genes (TRBV*, IGHV*)
    # are barely annotated in GO; its Gini comes out at exactly 1.000, which reads as "maximally
    # focused" when it actually means "almost no signal". Require a minimum footprint.
    MIN_SETS_COVERED = 25

    foc = []
    for (p, coll), d in C.groupby(["panel_id", "collection"]):
        cov = d.coverage_pct.values
        if not np.isfinite(cov).any() or cov.sum() == 0:
            continue
        n_covered = int((d.genes_on_panel > 0).sum())
        if n_covered < MIN_SETS_COVERED:
            print(f"  focus: skipping {p} on {coll} -- covers only {n_covered} sets, "
                  f"Gini would be degenerate")
            continue
        top = np.sort(cov)[-max(1, len(cov) // 20):]        # best 5% of sets
        foc.append(dict(panel_id=p, collection=coll,
                        gini_coverage=gini(cov),
                        top5pct_mean_coverage=float(top.mean()),
                        median_coverage_pct=float(np.median(cov)),
                        focus_ratio=float(top.mean() / max(np.median(cov), 1e-9))))
    F = pd.DataFrame(foc)

    # Gini is NOT size-normalised, despite looking scale-free: it runs rho = -0.97 against
    # log10(panel size) across these panels, because a small panel can only cover a few sets at all.
    # Reporting raw Gini as "breadth vs focus" would be the third version of the same error in this
    # project (raw pair counts in fig4, the fixed random-535 null in lift). So regress it on
    # log10(size) and report the RESIDUAL: how concentrated a panel is RELATIVE TO panels of its
    # own size. That is the quantity that is actually independent of budget.
    sizes = {c: int(M[c].sum()) for c in M.columns}
    F["panel_size"] = F.panel_id.map(sizes)
    F["focus_resid"] = np.nan
    for coll, d in F.groupby("collection"):
        d = d[(~d.panel_id.isin(WTX)) & d.gini_coverage.notna() & (d.panel_size > 0)]
        if len(d) < 4:
            continue
        x = np.log10(d.panel_size.values)
        b = np.polyfit(x, d.gini_coverage.values, 1)
        F.loc[d.index, "focus_resid"] = d.gini_coverage.values - np.polyval(b, x)
        rho = pd.Series(x).corr(pd.Series(d.gini_coverage.values), method="spearman")
        F.loc[d.index, "gini_vs_size_rho"] = rho
    F.to_csv(O + "q16_panel_focus.csv", index=False)
    print("wrote results/v2/q16_panel_focus.csv")

    for coll in ["GO:BP", "C8 cell types"]:
        d = F[(F.collection == coll) & (~F.panel_id.isin(WTX))].dropna(subset=["focus_resid"])
        d = d.sort_values("focus_resid", ascending=False)
        rho = d.gini_vs_size_rho.iloc[0] if len(d) else float("nan")
        print(f"\n=== {coll}: focus RELATIVE TO SIZE ===")
        print(f"    (raw Gini vs log10 size: rho = {rho:+.3f} -- raw Gini is mostly size, "
              f"so the residual is the comparable number)")
        print(f"    positive = more concentrated than panels of its size; negative = more spread out")
        print(d[["panel_id", "panel_size", "gini_coverage", "focus_resid"]].round(3).to_string(index=False))

    # ---- each panel's specialisation fingerprint: its most over-represented sets
    fp = []
    for p, d in C[~C.panel_id.isin(WTX)].groupby("panel_id"):
        for coll in ["GO:BP", "C8 cell types", "Hallmark"]:
            dd = d[(d.collection == coll) & (d.set_size >= 20)].nsmallest(5, "p_value")
            for _, r in dd.iterrows():
                fp.append(dict(panel_id=p, collection=coll, gene_set=r.gene_set,
                               set_size=int(r.set_size), genes_on_panel=int(r.genes_on_panel),
                               coverage_pct=round(r.coverage_pct, 1), q_value_BH=r.q_value_BH))
    pd.DataFrame(fp).to_csv(O + "q16_panel_fingerprints.csv", index=False)
    print("wrote results/v2/q16_panel_fingerprints.csv")

    for coll in ["GO:BP", "C8 cell types", "Reactome", "Hallmark"]:
        d = S[(S.collection == coll) & (~S.is_whole_transcriptome)].sort_values(
            "pct_sets_enriched", ascending=False)
        print(f"\n=== {coll}: targeted panels by % of sets enriched (q<0.05) ===")
        print(d[["panel_id", "n_sets", "n_enriched_q05", "pct_sets_enriched",
                 "median_coverage_pct", "pct_sets_zero_coverage"]].round(1).to_string(index=False))


if __name__ == "__main__":
    main()
