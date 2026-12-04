"""Add the nine Xenium v1 (<500-gene) ready-to-use panels to gene_by_panel.csv.

The 4 Dec meeting asked for 40-50 panels: ~10 analysed panels is too narrow to defend, and a
reviewer will ask why the comparison omits the modern tissue-specific panels. These nine are 10x's
entire pre-designed <500-gene menu.

One of them matters more than the rest. XEN_H_COLON is a 322-gene panel designed for colon
epithelium -- absorptive enterocytes, enteroendocrine cells, goblet cells, Paneth cells. It is the
closest commercial analogue to what Foli-seq is doing that exists, and until now the comparison did
not contain it. Everything the project says about Foli-seq carrying gut content that commercial
panels miss should be re-checked against this panel specifically.

Source: the "Download gene list" links on 10xgenomics.com/products/xenium-v1-panel, which redirect
to CSVs on cdn.10xgenomics.com. Gene counts match the counts printed on that page.

Column naming is inconsistent across the nine files ("Gene" vs "Genes", "Ensembl ID" vs
"Ensembl_ID", "Ensemble ID" with the typo), so the symbol column is found by position rather than
by name.
"""
import os, sys, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import PROJ

import pandas as pd
from common import to_human

RAW = "/home/claude/newpanels/"
D = PROJ + "data/"

PANELS = {
    "v1-human-immunooncology": ("XEN_H_IO", "Human", "Xenium Human Immuno-Oncology (380)"),
    "v1-human-multi":          ("XEN_H_MULTI", "Human", "Xenium Human Multi-Tissue and Cancer (377)"),
    "v1-human-breast":         ("XEN_H_BREAST", "Human", "Xenium Human Breast (280)"),
    "v1-human-brain":          ("XEN_H_BRAIN", "Human", "Xenium Human Brain (266)"),
    "v1-human-lung":           ("XEN_H_LUNG", "Human", "Xenium Human Lung (289)"),
    "v1-human-skin":           ("XEN_H_SKIN", "Human", "Xenium Human Skin (260)"),
    "v1-human-colon":          ("XEN_H_COLON", "Human", "Xenium Human Colon (322)"),
    "v1-mouse-brain":          ("XEN_M_BRAIN", "Mouse", "Xenium Mouse Brain (247)"),
    "v1-mouse-multi":          ("XEN_M_MULTI", "Mouse", "Xenium Mouse Tissue Atlassing (379)"),
}


def main():
    M = pd.read_csv(D + "gene_by_panel.csv", index_col=0)
    meta = pd.read_csv(D + "panel_meta.csv")
    added = []
    for stem, (pid, species, name) in PANELS.items():
        f = RAW + stem + ".csv"
        if not os.path.exists(f):
            print(f"  {pid}: {f} missing, skipped"); continue
        d = pd.read_csv(f, encoding="utf-8-sig")
        syms = d.iloc[:, 0].dropna().astype(str).str.strip()       # symbol column is always first
        syms = sorted(set(s for s in syms if s and not s.startswith(("NegControl", "BLANK", "Unassigned"))))
        hs = sorted({h for h in (to_human(s, species) for s in syms) if h})
        new = [h for h in hs if h not in M.index]
        if new:
            M = M.reindex(M.index.union(new)).fillna(0)
        M[pid] = 0
        M.loc[[h for h in hs if h in M.index], pid] = 1
        added.append(dict(panel_id=pid, platform="10x Xenium", panel_name=name, species=species,
                          modality="RNA", technology="Imaging, in situ", n_targets=len(syms),
                          n_human_mapped=len(hs), mapping_rate=round(len(hs) / max(len(syms), 1), 3),
                          note="Xenium v1 pre-designed panel, cdn.10xgenomics.com"))
        print(f"  {pid:14s} {len(syms):4d} targets -> {len(hs):4d} human symbols  ({name})")

    M = M.astype(int)
    M.to_csv(D + "gene_by_panel.csv")
    meta = pd.concat([meta[~meta.panel_id.isin([a['panel_id'] for a in added])],
                      pd.DataFrame(added)], ignore_index=True)
    meta.to_csv(D + "panel_meta.csv", index=False)
    print(f"\ngene_by_panel.csv now holds {M.shape[1]} panels x {M.shape[0]:,} genes")

    # The colon panel is the one that changes the Foli-seq argument, so report the overlap now.
    if "XEN_H_COLON" in M.columns:
        for p in ["FOLI_hPS2", "FOLI_mPS3"]:
            a, b = set(M.index[M[p] == 1]), set(M.index[M.XEN_H_COLON == 1])
            print(f"{p} vs XEN_H_COLON: {len(a & b)} shared, {len(a - b)} only {p}, {len(b - a)} only colon")


if __name__ == "__main__":
    main()
