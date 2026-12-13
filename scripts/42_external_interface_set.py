"""Replace the hand-built interface set with one defined entirely by external annotation.

The 154-gene interface set is robust to splitting it in half (41_), but it is still a set I wrote
down, and for publication "robust to my choices" is weaker than "independent of my choices".

This rebuilds it from named GO:BP and Reactome terms. The only judgement left is WHICH TERMS to
name -- the gene membership comes from the Gene Ontology and Reactome. That is a far more auditable
choice than a gene list: a reviewer can disagree with a term and check what changes.

Two versions are scored, because the choice of breadth is itself a judgement call:

  NARROW   specific processes -- antimicrobial peptide production, mucus secretion, tight junction
           organisation, pattern-recognition receptor signalling, intestinal epithelial
           maintenance, symbiont adhesion. Closest in spirit to the hand-built set.
  BROAD    adds the umbrella terms (defense response to bacterium, defense response to symbiont,
           biological process involved in symbiotic interaction). These are large and full of
           generic immune genes that immuno-oncology panels carry heavily, so BROAD is the
           CONSERVATIVE test -- it should be harder for a gut panel to look enriched.

If Foli-seq is enriched under the hand-built set, the narrow external set and the broad external
set, the result does not depend on how the gene set was drawn.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import PROJ

import numpy as np, pandas as pd
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests
from common import panel_sets

D, O = PROJ + "data/", PROJ + "results/v2/"
UNIVERSE_PANEL = "COSMX_H_WTX"
N_BOOT = 10000

NARROW = [
    "GOBP_ANTIMICROBIAL_PEPTIDE_PRODUCTION",
    "GOBP_ANTIMICROBIAL_HUMORAL_IMMUNE_RESPONSE_MEDIATED_BY_ANTIMICROBIAL_PEPTIDE",
    "GOBP_MUCUS_SECRETION",
    "REACTOME_O_LINKED_GLYCOSYLATION_OF_MUCINS",
    "GOBP_TIGHT_JUNCTION_ORGANIZATION",
    "GOBP_APICAL_JUNCTION_ASSEMBLY",
    "GOBP_CYTOPLASMIC_PATTERN_RECOGNITION_RECEPTOR_SIGNALING_PATHWAY",
    "GOBP_MYD88_DEPENDENT_TOLL_LIKE_RECEPTOR_SIGNALING_PATHWAY",
    "GOBP_MYD88_INDEPENDENT_TOLL_LIKE_RECEPTOR_SIGNALING_PATHWAY",
    "GOBP_TRANSCYTOSIS",
    "GOBP_ADHESION_OF_SYMBIONT_TO_HOST",
    "GOBP_MAINTENANCE_OF_GASTROINTESTINAL_EPITHELIUM",
    "GOBP_INTESTINAL_EPITHELIAL_STRUCTURE_MAINTENANCE",
]
BROAD_EXTRA = [
    "GOBP_DEFENSE_RESPONSE_TO_BACTERIUM",
    "GOBP_DEFENSE_RESPONSE_TO_SYMBIONT",
    "GOBP_BIOLOGICAL_PROCESS_INVOLVED_IN_SYMBIOTIC_INTERACTION",
    "GOBP_ANTIMICROBIAL_HUMORAL_RESPONSE",
]


def build(gs, names, universe):
    found = gs[gs.gs_name.isin(names)]
    missing = sorted(set(names) - set(found.gs_name))
    if missing:
        print("  WARNING term not found:", missing)
    genes = set()
    for g in found.genes:
        genes |= set(g)
    return genes & universe, found


def score(M, S, universe, iface, tag, rng):
    U = np.array(sorted(universe))
    idx = {g: i for i, g in enumerate(U)}
    mask = np.zeros(len(U), bool)
    for g in iface:
        mask[idx[g]] = True
    K, Nu = int(mask.sum()), len(U)
    rows = []
    for p in sorted(S["targeted_spatial_rna"]):
        genes = set(M.index[M[p] == 1]) & universe
        n = len(genes)
        if n < 50:
            continue
        hit = np.zeros(len(U), bool)
        for g in genes:
            hit[idx[g]] = True
        obs = int((hit & mask).sum())
        nm = 100 * K / Nu
        nsd = 100 * np.sqrt(n * (K / Nu) * (1 - K / Nu) * (Nu - n) / (Nu - 1)) / n
        bs = np.array([mask[rng.choice(np.flatnonzero(hit), n, replace=True)].sum()
                       for _ in range(N_BOOT)]) * 100.0 / n
        rows.append(dict(set_name=tag, set_size=K, panel_id=p, n_measurable=n,
                         obs_n=obs, obs_pct=round(100 * obs / n, 3),
                         ci_lo=round(float(np.percentile(bs, 2.5)), 3),
                         ci_hi=round(float(np.percentile(bs, 97.5)), 3),
                         null_pct=round(nm, 3),
                         z=round((100 * obs / n - nm) / max(nsd, 1e-9), 2),
                         p=float(hypergeom.sf(obs - 1, Nu, K, n))))
    R = pd.DataFrame(rows)
    R["q_BH"] = multipletests(R.p, method="fdr_bh")[1]
    return R.sort_values("z", ascending=False)


def main():
    rng = np.random.default_rng(0)
    M = pd.read_csv(D + "gene_by_panel.csv", index_col=0)
    gs = pd.read_pickle(D + "genesets.pkl")
    S = panel_sets()
    universe = set(M.index[M[UNIVERSE_PANEL] == 1])
    print(f"universe: {len(universe):,} measurable genes\n")

    out = []
    for tag, names in (("EXTERNAL_NARROW", NARROW), ("EXTERNAL_BROAD", NARROW + BROAD_EXTRA)):
        iface, found = build(gs, names, universe)
        print(f"{tag}: {len(found)} terms -> {len(iface)} measurable genes")
        R = score(M, S, universe, iface, tag, rng)
        out.append(R)
        top = R.head(6)[["panel_id", "n_measurable", "obs_pct", "ci_lo", "ci_hi", "null_pct", "z", "q_BH"]]
        print(top.to_string(index=False))
        fo = R[R.panel_id.str.startswith("FOLI")]
        rank = {p: int(R.reset_index(drop=True).index[R.reset_index(drop=True).panel_id == p][0]) + 1
                for p in fo.panel_id}
        print("  Foli-seq ranks:", {k: f"{v}/{len(R)}" for k, v in rank.items()})
        print(f"  significant at q<0.05: {int((R.q_BH < 0.05).sum())} of {len(R)}\n")

    A = pd.concat(out, ignore_index=True)
    A.to_csv(O + "q21_external_interface_inference.csv", index=False)
    print("wrote results/v2/q21_external_interface_inference.csv")


if __name__ == "__main__":
    main()
