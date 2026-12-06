"""Add the Allen Brain Cell Atlas consortium spatial panels.

These are option 4 from the 5 Dec census: panels designed by labs and consortia rather than sold by
a vendor. They are real, citable design decisions, they are public, and they add two species the
project had no coverage of at all.

  ABC_ZHUANG_MERFISH_1        1122   mouse brain MERFISH (Zhuang-ABCA-1)
  ABC_MERFISH_MOUSE_WB         550   mouse whole-brain MERFISH (C57BL6J-638850)
  ABC_XENIUM_MARMOSET_BG       300   marmoset basal ganglia Xenium (HMBA; 541 transcript rows)
  ABC_XENIUM_SEAAD_CAH         464   human caudate Xenium (SEA-AD, Alzheimer's)
  ABC_MERSCOPE_MACAQUE_BG      315   macaque basal ganglia MERSCOPE (HMBA)
  ABC_MERSCOPE_HUMAN_BG        314   human basal ganglia MERSCOPE (HMBA)
  ABC_SUBCORTEX_XENIUM_MARMO   300   marmoset subcortex Xenium (HMBA)

Two honest limitations, recorded in panel_meta.csv so they travel with the data:

1. **They are all brain panels.** Every one. For a project about gut epithelium they are useful as
   out-of-tissue contrast -- which is exactly what the tissue-effect analysis needs -- but they
   cannot speak to gut content. Do not read a low interface score here as a design criticism; a
   basal-ganglia panel has no reason to carry mucins.

2. **Macaque and marmoset symbols are passed through as human.** `common.to_human` handles human
   and mouse only. Primate orthologs are largely 1:1 with human HGNC symbols, so passing them
   through is far better than dropping the panels, but it is not a real ortholog mapping and the
   mapping_rate column will overstate confidence. Flagged as `symbol_mapping: passthrough`.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import PROJ

import pandas as pd
from common import to_human, canon_h

RAW = "/home/claude/newpanels3/"
D = PROJ + "data/"

PANELS = {
    "ABC_ZHUANG_MERFISH_1": ("Zhuang-ABCA-1 mouse brain MERFISH (1122)", "Mouse", "MERFISH", "mouse"),
    "ABC_MERFISH_MOUSE_WB": ("ABC mouse whole-brain MERFISH (550)", "Mouse", "MERFISH", "mouse"),
    "ABC_XENIUM_MARMOSET_BG": ("HMBA marmoset basal ganglia Xenium (300)", "Marmoset", "10x Xenium", "passthrough"),
    "ABC_SEA_AD_CaH_Xenium": ("SEA-AD human caudate Xenium (464)", "Human", "10x Xenium", "human"),
    "ABC_HMBA_BG_MERSCOPE_Macaque": ("HMBA macaque basal ganglia MERSCOPE (315)", "Macaque", "Vizgen MERSCOPE", "passthrough"),
    "ABC_MERSCOPE_HUMAN_BG": ("HMBA human basal ganglia MERSCOPE (314)", "Human", "Vizgen MERSCOPE", "human"),
    "ABC_HMBA_Subcortex_Xenium_Marmoset": ("HMBA marmoset subcortex Xenium (300)", "Marmoset", "10x Xenium", "passthrough"),
}
RENAME = {"ABC_HMBA_Subcortex_Xenium_Marmoset": "ABC_XENIUM_MARMOSET_SUBCTX",
          "ABC_SEA_AD_CaH_Xenium": "ABC_XENIUM_SEAAD_CAH",
          "ABC_HMBA_BG_MERSCOPE_Macaque": "ABC_MERSCOPE_MACAQUE_BG"}


def main():
    M = pd.read_csv(D + "gene_by_panel.csv", index_col=0)
    meta = pd.read_csv(D + "panel_meta.csv")
    if "symbol_mapping" not in meta.columns:
        meta["symbol_mapping"] = meta.species.map(lambda s: "human" if s == "Human" else "mouse")
    added = []
    for stem, (name, species, platform, mapping) in PANELS.items():
        f = RAW + stem + ".csv"
        if not os.path.exists(f):
            print(f"  {stem}: missing, skipped"); continue
        d = pd.read_csv(f)
        col = "gene_symbol" if "gene_symbol" in d.columns else d.columns[1]
        # Some of these files are TRANSCRIPT-level: ABC_XENIUM_MARMOSET_BG has 541 rows for ~300
        # genes, the extra rows carrying no molecular_type. Counting rows as targets gave that
        # panel a 55% "mapping rate" that was really a wrong denominator, not a mapping failure.
        if "molecular_type" in d.columns:
            d = d[d.molecular_type.notna()]
        syms = sorted(set(str(x).strip() for x in d[col].dropna() if str(x).strip()))
        if mapping == "passthrough":
            # Not an ortholog mapping. Canonicalise against HGNC and keep what matches.
            hs = sorted({h for h in (canon_h(s) for s in syms) if h})
        else:
            hs = sorted({h for h in (to_human(s, species) for s in syms) if h})
        pid = RENAME.get(stem, stem)
        new = [h for h in hs if h not in M.index]
        if new:
            M = M.reindex(M.index.union(new)).fillna(0)
        M[pid] = 0
        M.loc[[h for h in hs if h in M.index], pid] = 1
        added.append(dict(panel_id=pid, platform=platform, panel_name=name, species=species,
                          modality="RNA", assay_type="spatial", technology="Imaging, in situ",
                          n_targets=len(syms), n_human_mapped=len(hs),
                          mapping_rate=round(len(hs) / max(len(syms), 1), 3),
                          symbol_mapping=mapping,
                          note="Allen Brain Cell Atlas; BRAIN tissue only; "
                               + ("primate symbols passed through, not orthology-mapped"
                                  if mapping == "passthrough" else "consortium panel")))
        print(f"  {pid:28s} {len(syms):5d} targets -> {len(hs):5d} human symbols  "
              f"({len(hs)/max(len(syms),1):.0%})  [{mapping}]")

    M = M.astype(int)
    M.to_csv(D + "gene_by_panel.csv")
    meta = pd.concat([meta[~meta.panel_id.isin([a["panel_id"] for a in added])],
                      pd.DataFrame(added)], ignore_index=True).sort_values("panel_id")
    meta.to_csv(D + "panel_meta.csv", index=False)
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from common import panel_sets
    S = panel_sets()
    print(f"\n{M.shape[1]} matrix columns; {len(S['targeted_spatial_rna'])} targeted spatial RNA panels")
    print("species now covered:", sorted(meta.species.dropna().unique()))


if __name__ == "__main__":
    main()
