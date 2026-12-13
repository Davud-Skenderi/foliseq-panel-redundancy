"""Add the remaining Bruker/NanoString panels, tagged by modality.

Only ONE of these is a spatial imaging panel. The other three are nCounter, which is a bulk
multiplexed assay, not in-situ imaging. They share the constraint this project is about -- genes
are chosen in advance and anything left off is never measured -- but they are not spatial, and
mixing them into the spatial comparison would silently change what that comparison means.

So each gets an explicit `modality` in panel_meta.csv, and downstream scripts that are about
spatial panel design should filter on it. They are included because the meeting asked for breadth
and because nCounter panels are a legitimate reference point for how a 790-gene targeted panel gets
built, not because they belong in the imaging comparison.

  GEOMX_TCR       146 targets   GeoMx TCR Profiling Add-On          spatial
  NCOUNTER_H_CVD  790 genes     nCounter CVD Pathophysiology        bulk
  NCOUNTER_M_CVD  790 genes     nCounter Mouse CVD Pathophysiology  bulk
  NCOUNTER_M_AD   ~770 genes    nCounter Mouse AD Consortium        bulk
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import PROJ

import openpyxl
import pandas as pd
from common import to_human

RAW = "/home/claude/newpanels2/"
D = PROJ + "data/"

PANELS = {
    "geomx_tcr":           ("GEOMX_TCR", "Human", "GeoMx TCR Profiling Add-On (146)",
                            "NanoString GeoMx", "spatial", "Gene Details"),
    "human_cvd":           ("NCOUNTER_H_CVD", "Human", "nCounter CVD Pathophysiology (790)",
                            "NanoString nCounter", "bulk multiplexed", "Gene and Probe Details"),
    "mouse_cvd":           ("NCOUNTER_M_CVD", "Mouse", "nCounter Mouse CVD Pathophysiology (790)",
                            "NanoString nCounter", "bulk multiplexed", "Gene and Probe Details"),
    "mouse_ad_consortium": ("NCOUNTER_M_AD", "Mouse", "nCounter Mouse AD Consortium (~770)",
                            "NanoString nCounter", "bulk multiplexed", "Gene and Probe Details"),
}
SKIP = ("NegPrb", "NegProbe", "POS_", "NEG_", "Negative", "Positive", "BLANK", "None")


def symbols(path, sheet):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb[sheet]
    rows = list(ws.iter_rows(values_only=True))
    # Find the header row, then the column whose name mentions a gene/target symbol.
    hdr_i, col = None, None
    for i, r in enumerate(rows[:12]):
        cells = [str(c).strip().lower() if c is not None else "" for c in r]
        for j, c in enumerate(cells):
            if c in ("gene name", "gene", "target name", "gene symbol", "target", "display name"):
                hdr_i, col = i, j
                break
        if hdr_i is not None:
            break
    if col is None:
        hdr_i, col = 0, 0
    out = []
    for r in rows[hdr_i + 1:]:
        v = r[col] if col < len(r) else None
        if v is None:
            continue
        s = str(v).strip()
        if s and not s.startswith(SKIP):
            out.append(s)
    return sorted(set(out))


def main():
    M = pd.read_csv(D + "gene_by_panel.csv", index_col=0)
    meta = pd.read_csv(D + "panel_meta.csv")
    # NOTE: `modality` in panel_meta.csv already means the ANALYTE (RNA / DNA / Protein). The
    # spatial-vs-bulk distinction is a different axis and lives in `assay_type`. An earlier version
    # of this script wrote "spatial"/"bulk" into `modality` and collided the two.
    added = []
    for stem, (pid, species, name, platform, modality, sheet) in PANELS.items():
        f = RAW + stem + ".xlsx"
        if not os.path.exists(f):
            print(f"  {pid}: missing, skipped"); continue
        syms = symbols(f, sheet)
        hs = sorted({h for h in (to_human(s, species) for s in syms) if h})
        new = [h for h in hs if h not in M.index]
        if new:
            M = M.reindex(M.index.union(new)).fillna(0)
        M[pid] = 0
        M.loc[[h for h in hs if h in M.index], pid] = 1
        added.append(dict(panel_id=pid, platform=platform, panel_name=name, species=species,
                          modality="RNA", assay_type=modality, technology=("Imaging, in situ" if modality == "spatial"
                                                         else "Bulk multiplexed (nCounter)"),
                          n_targets=len(syms), n_human_mapped=len(hs),
                          mapping_rate=round(len(hs) / max(len(syms), 1), 3),
                          note="brukerspatialbiology.com gene list"))
        print(f"  {pid:16s} {modality:8s} {len(syms):5d} targets -> {len(hs):5d} human symbols")

    M = M.astype(int)
    M.to_csv(D + "gene_by_panel.csv")
    meta = pd.concat([meta[~meta.panel_id.isin([a["panel_id"] for a in added])],
                      pd.DataFrame(added)], ignore_index=True)
    meta.to_csv(D + "panel_meta.csv", index=False)
    n_sp = (meta.assay_type == "spatial").sum()
    print(f"\n{M.shape[1]} panels total: {n_sp} spatial, {len(meta) - n_sp} other")


if __name__ == "__main__":
    main()
