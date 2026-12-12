"""Re-derive every checkable number in docs/STATUS.md from the result files.

Written because this project has now produced eight size-or-baseline artifacts and several numbers
that drifted between the docs and the data (the shrinkage quoted as "about a third" when the figure
computed 23%, a left-tail quoted at 34.6% when the figure printed 38%, gene counts parsed from the
wrong reference's logs). Prose and data diverge silently; a script does not.

Every assertion below names the file it reads. Run it before quoting anything.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import PROJ

import numpy as np, pandas as pd

O, D = PROJ + "results/v2/", PROJ + "data/"
FAIL = []


def chk(label, got, want, tol=0.05, src=""):
    ok = (got == want) if isinstance(want, (str, int, bool, np.bool_)) else abs(got - want) <= tol
    print(f"{'PASS' if ok else 'FAIL'}  {label:52s} got {got!r:>22}  want {want!r:>22}  {src}")
    if not ok:
        FAIL.append(label)


def main():
    sys.path.insert(0, PROJ + "scripts")
    from common import panel_sets
    S = panel_sets()
    M = pd.read_csv(D + "gene_by_panel.csv", index_col=0)

    print("--- panel inventory ---")
    chk("targeted spatial RNA panels", len(S["targeted_spatial_rna"]), 31, src="panel_meta.csv")
    chk("whole-transcriptome panels", len(S["whole_transcriptome"]), 5, src="panel_meta.csv")
    chk("gene universe size", M.shape[0], 21337, tol=0, src="gene_by_panel.csv")
    meta = pd.read_csv(D + "panel_meta.csv")
    chk("every matrix column has metadata", len(set(M.columns) - set(meta.panel_id)), 0, tol=0)

    print("\n--- interface, hand-built set (q11) ---")
    I = pd.read_csv(O + "q11_interface_coverage.csv").set_index("panel_id")
    chk("hPS2 % of budget", I.loc["FOLI_hPS2", "pct_of_panel_budget"], 7.73, 0.01, "q11")
    chk("mPS3 % of budget", I.loc["FOLI_mPS3", "pct_of_panel_budget"], 5.42, 0.01, "q11")
    chk("XEN_H_COLON % of budget", I.loc["XEN_H_COLON", "pct_of_panel_budget"], 2.80, 0.01, "q11")
    chk("panels scored", len(I), 31, tol=0, src="q11")
    rank = I.pct_of_panel_budget.rank(ascending=False)
    chk("hPS2 rank by budget", int(rank["FOLI_hPS2"]), 1, tol=0, src="q11")
    chk("mPS3 rank by budget", int(rank["FOLI_mPS3"]), 2, tol=0, src="q11")

    print("\n--- interface inference (q20) ---")
    R = pd.read_csv(O + "q20_interface_inference.csv").set_index("panel_id")
    chk("hPS2 z", R.loc["FOLI_hPS2", "full_z"], 18.20, 0.05, "q20")
    chk("mPS3 z", R.loc["FOLI_mPS3", "full_z"], 12.15, 0.05, "q20")
    chk("null share %", R.loc["FOLI_hPS2", "full_null_mean_pct"], 0.824, 0.01, "q20")
    chk("hPS2 q < 1e-20", bool(R.loc["FOLI_hPS2", "full_q_BH"] < 1e-20), True, src="q20")
    chk("panels enriched q<0.05", int((R.full_q_BH < 0.05).sum()), 10, tol=0, src="q20")
    chk("hPS2 and mPS3 CIs OVERLAP",
        bool(R.loc["FOLI_hPS2", "full_ci_lo"] < R.loc["FOLI_mPS3", "full_ci_hi"]), True, src="q20")
    chk("hPS2 and COSMX_MUCC CIs DISJOINT",
        bool(R.loc["FOLI_hPS2", "full_ci_lo"] > R.loc["COSMX_MUCC", "full_ci_hi"]), True, src="q20")

    print("\n--- interface, external sets (q21) ---")
    A = pd.read_csv(O + "q21_external_interface_inference.csv")
    nar = A[A.set_name == "EXTERNAL_NARROW"].sort_values("obs_pct", ascending=False).reset_index(drop=True)
    bro = A[A.set_name == "EXTERNAL_BROAD"].sort_values("obs_pct", ascending=False).reset_index(drop=True)
    chk("NARROW set size", int(nar.set_size.iloc[0]), 366, tol=0, src="q21")
    chk("BROAD set size", int(bro.set_size.iloc[0]), 984, tol=0, src="q21")
    chk("NARROW hPS2 rank by obs%", int(nar.index[nar.panel_id == "FOLI_hPS2"][0]) + 1, 1, tol=0, src="q21")
    chk("NARROW hPS2 obs%", nar[nar.panel_id == "FOLI_hPS2"].obs_pct.iloc[0], 13.594, 0.01, "q21")
    chk("BROAD hPS2 rank by obs%", int(bro.index[bro.panel_id == "FOLI_hPS2"][0]) + 1, 2, tol=0, src="q21")
    top = bro.iloc[0]; h = bro[bro.panel_id == "FOLI_hPS2"].iloc[0]
    chk("BROAD top is COSMX_HIO", top.panel_id, "COSMX_HIO", src="q21")
    chk("BROAD hPS2 vs top CIs overlap",
        bool(h.ci_lo < top.ci_hi and top.ci_lo < h.ci_hi), True, src="q21")
    from scipy.stats import spearmanr
    for tag, d in (("NARROW", nar), ("BROAD", bro)):
        rz = spearmanr(np.log10(d.n_measurable), d.z).statistic
        rp = spearmanr(np.log10(d.n_measurable), d.obs_pct).statistic
        chk(f"{tag}: z tracks size (rho>0.4)", bool(rz > 0.4), True, src="q21")
        chk(f"{tag}: obs% does NOT (|rho|<0.2)", bool(abs(rp) < 0.2), True, src="q21")

    print("\n--- size-matched lift (q15) ---")
    L = pd.read_csv(O + "q15_size_matched_GUT_HEALTHY_EPI.csv").set_index("panel_id")
    for p, v in [("FOLI_hPS2", 22.0), ("FOLI_mPS3", 15.0), ("COSMX_H6K", 5.0),
                 ("XEN_H5K", 1.9), ("COSMX_HIO", 3.0)]:
        chk(f"{p} lift vs matched null", L.loc[p, "lift_vs_matched"], v, 0.15, "q15")
    chk("all nulls within 2x of panel size", bool(L.null_within_2x.all()), True, src="q15")

    print("\n--- redundancy (q3 all panels) ---")
    Q = pd.read_csv(O + "q3_redundancy_all_GUT_HEALTHY_EPI.csv").sort_values(
        "pct_genes_redundant").reset_index(drop=True)
    chk("panels scored", len(Q), 30, tol=0, src="q3_all")
    chk("GEOMX_TCR excluded", bool("GEOMX_TCR" not in set(Q.panel_id)), True, src="q3_all")
    chk("hPS2 redundancy rank", int(Q.index[Q.panel_id == "FOLI_hPS2"][0]) + 1, 14, tol=0, src="q3_all")
    chk("XEN_H_COLON more redundant than hPS2",
        bool(Q[Q.panel_id == "XEN_H_COLON"].pct_genes_redundant.iloc[0]
             > Q[Q.panel_id == "FOLI_hPS2"].pct_genes_redundant.iloc[0]), True, src="q3_all")

    print("\n--- detectability threshold sweep (q17) ---")
    T = pd.read_csv(O + "q17_detectability_threshold_sweep.csv")
    piv = T.pivot(index="panel_id", columns="threshold", values="IBD_rel")
    chk("hPS2 positive at all thresholds", bool((piv.loc["FOLI_hPS2"] > 0).all()), True, src="q17")
    chk("mPS3 positive at all thresholds", bool((piv.loc["FOLI_mPS3"] > 0).all()), True, src="q17")
    chk("XEN_H_COLON NOT sign-stable",
        bool(not ((piv.loc["XEN_H_COLON"] > 0).all() or (piv.loc["XEN_H_COLON"] < 0).all())),
        True, src="q17")
    chk("no panel negative at all thresholds", int((piv < 0).all(axis=1).sum()), 0, tol=0, src="q17")

    print("\n--- global variation, broad reference (q19) ---")
    G = pd.read_csv(O + "q19_global_variation_BROAD_HUMAN.csv")
    k = G.sort_values("knn_AUC_resid", ascending=False).reset_index(drop=True)
    n = G.sort_values("nmi_AUC_resid", ascending=False).reset_index(drop=True)
    chk("hPS2 kNN resid rank", int(k.index[k.panel_id == "FOLI_hPS2"][0]) + 1, 15, tol=0, src="q19")
    chk("hPS2 NMI resid rank", int(n.index[n.panel_id == "FOLI_hPS2"][0]) + 1, 24, tol=0, src="q19")
    chk("knn_AUC tracks size", bool(G.knn_AUC_vs_size_rho.dropna().iloc[0] > 0.85), True, src="q19")

    print("\n--- budget curve (q18) ---")
    B = pd.read_csv(O + "q18_budget_table.csv").set_index("budget")
    chk("random 5000 genes accuracy", B.loc[5000, "random_acc"], 81.0, 0.3, "q18")
    chk("best panel at 5000 is hPS2", B.loc[5000, "best_panel"], "FOLI_hPS2", src="q18")
    chk("hPS2 accuracy", B.loc[5000, "best_acc"], 85.2, 0.4, "q18")

    print("\n--- compartment decomposition, 12-type vs 72-type gut (q23) ---")
    K = pd.read_csv(O + "q23_compartment_decomposition.csv").set_index("panel_id")
    chk("all 9 panels share 12 cell types", int(K.n_shared.nunique()), 1, tol=0, src="q23")
    chk("shared cell types = 12", int(K.n_shared.iloc[0]), 12, tol=0, src="q23")
    # Adding 60 competing classes must make the SAME epithelial types harder, never easier.
    # If this ever flips sign the decomposition is not measuring what it claims.
    chk("difficulty tax negative for every panel",
        int((K.effect_harder_problem < 0).sum()), len(K), tol=0, src="q23")
    chk("difficulty tax median", float(K.effect_harder_problem.median()), -5.8, 0.3, "q23")
    # hPS2 is the most epithelium-specialised panel: the added immune/stromal classes drag its
    # mean down further than any other panel's. This is the project's central claim.
    chk("hPS2 has the most negative composition term",
        K.effect_denominator.idxmin(), "FOLI_hPS2", src="q23")
    chk("CosMx IO has the most positive composition term",
        K.effect_denominator.idxmax(), "COSMX_HIO", src="q23")
    chk("hPS2 composition term", float(K.loc["FOLI_hPS2", "effect_denominator"]), -10.5, 0.3, "q23")
    chk("CosMx IO composition term", float(K.loc["COSMX_HIO", "effect_denominator"]), 21.8, 0.3,
        "q23")

    print("\n--- epithelial-subset paired test (q23) ---")
    P = pd.read_csv(O + "q23_epithelial_subset_paired.csv").set_index("other")
    chk("hPS2 beats every other panel on epithelium",
        int((P.diff_pts > 0).sum()), len(P), tol=0, src="q23")
    chk("every epithelial comparison resolved", int(P.resolvable.sum()), len(P), tol=0, src="q23")
    chk("hPS2 vs CosMx HUCC on epithelium", float(P.loc["COSMX_HUCC", "diff_pts"]), 5.9, 0.3, "q23")
    chk("hPS2 vs CosMx HUCC paired SE", float(P.loc["COSMX_HUCC", "se_paired"]), 1.71, 0.1, "q23")
    # THE SIGN FLIP. Same reference, same classifier. Averaged over all 72 cell types hPS2 loses
    # to CosMx HUCC; restricted to the 12 epithelial types it wins. Both are resolved at 2 paired
    # SE, so this is composition, not noise -- and the exfoliome is epithelium.
    W = pd.read_csv(O + "q22_pairwise_resolvable.csv")
    g = W[W.reference == "GUT_HEALTHY"]
    w = g[(g.a == "FOLI_hPS2") & (g.b == "COSMX_HUCC")]
    sign = 1.0
    if w.empty:
        w = g[(g.a == "COSMX_HUCC") & (g.b == "FOLI_hPS2")]
        sign = -1.0
    chk("hPS2 LOSES to CosMx HUCC over all 72 types",
        bool(sign * float(w["diff"].iloc[0]) < 0), True, src="q22")
    chk("that loss is resolved", bool(w.resolvable.iloc[0]), True, src="q22")

    print("\n--- size-matched null carries its uncertainty (q15) ---")
    for ref, exp in (("GUT_HEALTHY_EPI", 8), ("GUT_HEALTHY", 6)):
        S = pd.read_csv(O + f"q15_size_matched_{ref}.csv")
        chk(f"{ref}: every row has a null draw count",
            int(S.null_draws.notna().sum()), len(S), tol=0, src="q15")
        chk(f"{ref}: single-draw nulls carry a borrowed SD",
            int(((S.null_draws == 1) & S.null_sd.isna()).sum()), 0, tol=0, src="q15")
    S = pd.read_csv(O + "q15_size_matched_GUT_HEALTHY.csv")
    chk("72-type: 5K/6K panels absent (compute ceiling, not mismatched null)",
        int(S.panel_id.isin(["COSMX_H6K", "XEN_H5K", "XEN_M5K"]).sum()), 0, tol=0, src="q15")
    chk("72-type: hPS2 lift vs size-matched null",
        float(S.loc[S.panel_id == "FOLI_hPS2", "lift_vs_matched"].iloc[0]), 22.8, 0.3, "q15")

    print("\n--- power rises with cell-type count (q22) ---")
    # More cell types means a smaller paired SE for the same accuracy gap, so a larger share of
    # panel pairs becomes separable. This is why the 72-type reference was built at all.
    f = (W.groupby(["reference", "n_celltypes"], as_index=False)
          .resolvable.mean().sort_values("n_celltypes"))
    chk("frac_resolvable rises monotonically with cell-type count",
        bool((f.resolvable.diff().dropna() > 0).all()), True, src="q22")
    chk("12-type reference resolves fewest pairs",
        f.iloc[0].reference, "GUT_HEALTHY_EPI", src="q22")
    chk("72-type reference resolves most pairs",
        f.iloc[-1].reference, "GUT_HEALTHY", src="q22")

    print("\n" + ("ALL CHECKS PASSED" if not FAIL else f"{len(FAIL)} FAILED: {FAIL}"))
    return 1 if FAIL else 0


if __name__ == "__main__":
    sys.exit(main())
