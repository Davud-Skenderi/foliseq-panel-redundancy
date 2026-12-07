"""Inference on the interface-coverage claim: is it significant, or is it a ranking?

The project's headline reference-free result is that the Foli-seq panels devote the largest share
of their gene budget to host-microbiome interface biology. So far that is a RANKING. For a paper it
needs a null, a test statistic, an interval, and a multiplicity correction, none of which it has.

The null has to respect two things a naive test would get wrong:

  * **Panel size.** A 6,000-gene panel carries more interface genes than a 300-gene one simply by
    being large. The share of budget already normalises for this, but the *sampling variance* of
    that share depends on size too -- a 300-gene panel's share is far noisier than a 6,000-gene
    panel's. A single threshold applied to all of them would be wrong in both directions.
  * **The measurable universe.** Genes are drawn from what CosMx WTx can measure, so a gene no
    platform targets is not counted as an omission.

Design. For each panel of n measured genes, draw N random gene sets of size n from the WTx universe
and count interface hits. That gives an exact empirical null for that panel's interface share.
Report the observed share, the null mean, a z-score, a one-sided empirical p, and a bootstrap CI on
the observed share itself. Correct across the 31 panels with Benjamini-Hochberg.

This is the same size-matched-null logic that had to be applied to lift, to the grey baseline in
fig5h, and to the Gini. Applying it here before a reviewer does.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import PROJ

import numpy as np, pandas as pd
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests
from common import panel_sets

D, O = PROJ + "data/", PROJ + "results/v2/"
N_DRAW = int(os.environ.get("N_DRAW", "20000"))
N_BOOT = 10000
SEED = 0
UNIVERSE_PANEL = "COSMX_H_WTX"


def interface_set(M, universe):
    """Rebuild the 154-gene interface set, keeping the prefix and hand-listed halves separable."""
    pref = ("DEFA", "DEFB", "MUC", "TLR", "NLR", "NOD", "CLDN", "TJP", "TFF")
    A = {g for g in universe if g.startswith(pref)}
    hand = {"LYZ", "REG3A", "REG3G", "PLA2G2A", "LCN2", "CAMP", "ITLN1", "ITLN2", "PRSS2", "CARD9",
            "RIPK2", "MYD88", "TICAM1", "OCLN", "CGN", "MARVELD2", "F11R", "CRB3", "PIGR", "CCL28",
            "JCHAIN", "FCGRT", "TNFSF13B", "FCGBP", "CLCA1", "ZG16", "AGR2", "SPDEF", "ATOH1",
            "MMP7", "DLL1", "DLL4", "SOX9"}
    B = hand & universe
    return A, B, A | B


def main():
    rng = np.random.default_rng(SEED)
    M = pd.read_csv(D + "gene_by_panel.csv", index_col=0)
    S = panel_sets()
    universe = set(M.index[M[UNIVERSE_PANEL] == 1])
    U = np.array(sorted(universe))
    A, B, FULL = interface_set(M, universe)
    print(f"universe {len(U):,} measurable genes; interface set {len(FULL)} "
          f"({len(A)} prefix-matched, {len(B)} hand-listed)")

    # Boolean membership over the universe, so each draw is a vectorised sum.
    idx = {g: i for i, g in enumerate(U)}
    masks = {tag: np.zeros(len(U), bool) for tag in ("full", "prefix", "hand")}
    for tag, GS in (("full", FULL), ("prefix", A), ("hand", B)):
        for g in GS:
            masks[tag][idx[g]] = True

    rows = []
    for p in sorted(S["targeted_spatial_rna"]):
        genes = set(M.index[M[p] == 1]) & universe
        n = len(genes)
        if n < 50:
            print(f"  {p}: only {n} measurable genes, skipped"); continue
        hit = np.zeros(len(U), bool)
        for g in genes:
            hit[idx[g]] = True
        r = dict(panel_id=p, n_measurable=n)
        for tag in ("full", "prefix", "hand"):
            obs = int((hit & masks[tag]).sum())
            obs_pct = 100 * obs / n
            # The null is EXACTLY hypergeometric: drawing n genes without replacement from a
            # universe of |U| genes of which K are interface genes. So there is no need to simulate
            # -- simulation only adds Monte Carlo error and imposes a p-value floor of 1/(N_DRAW+1),
            # which with BH across 30 panels floored every q at 0.00125. Use the exact
            # distribution; a permutation check is run below to confirm it agrees.
            K, Nu = int(masks[tag].sum()), len(U)
            pval = float(hypergeom.sf(obs - 1, Nu, K, n))
            # Expected COUNT is n*K/Nu; expected PERCENTAGE is 100*(n*K/Nu)/n = 100*K/Nu. The
            # first version left the factor of n in and produced null means like 442%, which the
            # permutation check at the bottom of this script caught on the first run.
            null_mean = 100 * K / Nu
            null_sd = 100 * np.sqrt(n * (K / Nu) * (1 - K / Nu) * (Nu - n) / (Nu - 1)) / n
            null_pct = None
            # Bootstrap CI on the observed share: resample the panel's own genes.
            bs = np.array([masks[tag][rng.choice(np.flatnonzero(hit), n, replace=True)].sum()
                           for _ in range(N_BOOT)]) * 100.0 / n
            r.update({f"{tag}_obs_pct": round(obs_pct, 3),
                      f"{tag}_obs_n": obs,
                      f"{tag}_null_mean_pct": round(null_mean, 3),
                      f"{tag}_null_sd_pct": round(null_sd, 3),
                      f"{tag}_z": round(float((obs_pct - null_mean) / max(null_sd, 1e-9)), 2),
                      f"{tag}_p_emp": pval,
                      f"{tag}_ci_lo": round(float(np.percentile(bs, 2.5)), 3),
                      f"{tag}_ci_hi": round(float(np.percentile(bs, 97.5)), 3)})
        rows.append(r)
        print(f"  {p:28s} n={n:5d}  obs {r['full_obs_pct']:5.2f}%  "
              f"null {r['full_null_mean_pct']:5.2f}%  z={r['full_z']:+6.2f}  p={r['full_p_emp']:.2e}",
              flush=True)

    R = pd.DataFrame(rows)
    for tag in ("full", "prefix", "hand"):
        R[f"{tag}_q_BH"] = multipletests(R[f"{tag}_p_emp"], method="fdr_bh")[1]
    R = R.sort_values("full_z", ascending=False)
    R.to_csv(O + "q20_interface_inference.csv", index=False)
    print(f"\nwrote results/v2/q20_interface_inference.csv  ({len(R)} panels, exact hypergeometric)")

    # Monte Carlo check on the two headline panels: does the exact null match a permutation null?
    print("\n=== permutation check against the exact hypergeometric null ===")
    for p_ in ("FOLI_hPS2", "FOLI_mPS3"):
        genes = set(M.index[M[p_] == 1]) & universe
        n = len(genes)
        draws = np.array([masks["full"][rng.choice(len(U), n, replace=False)].sum()
                          for _ in range(N_DRAW)])
        K, Nu = int(masks["full"].sum()), len(U)
        print(f"  {p_}: permutation null {100*draws.mean()/n:.3f}% "
              f"(sd {100*draws.std(ddof=1)/n:.3f}%)   "
              f"exact {100*K/Nu:.3f}% (sd "
              f"{100*np.sqrt(n*(K/Nu)*(1-K/Nu)*(Nu-n)/(Nu-1))/n:.3f}%)")

    cols = ["panel_id", "n_measurable", "full_obs_pct", "full_ci_lo", "full_ci_hi",
            "full_null_mean_pct", "full_z", "full_q_BH"]
    print("\n=== interface enrichment vs a size-matched null, BH-corrected across panels ===")
    print(R[cols].head(12).to_string(index=False))
    sig = R[R.full_q_BH < 0.05]
    print(f"\n{len(sig)} of {len(R)} panels enriched at q < 0.05: {sorted(sig.panel_id)}")
    print("\n=== does the result hold in BOTH halves of the gene set? ===")
    print(R[R.panel_id.str.startswith('FOLI')][
        ["panel_id", "prefix_obs_pct", "prefix_z", "prefix_q_BH",
         "hand_obs_pct", "hand_z", "hand_q_BH"]].to_string(index=False))


if __name__ == "__main__":
    main()
