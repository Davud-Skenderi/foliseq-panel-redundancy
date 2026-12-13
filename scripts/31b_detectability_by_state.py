"""SUPERSEDED 6 Dec 2026 by scripts/37_detectability_robustness.py and v3_fig14.

This script scores a gene as detected at >=5% of cells, a default rather than an argued choice, and
the headline it produced -- that Xenium Human Colon is the worst panel in inflamed gut at -3.2 --
does not survive varying that threshold: the same panel reads +1.8, +3.0 and +5.3 at 1%, 10% and
20%. Use 37_ instead, which sweeps four thresholds and reports only what is sign-stable.

The surviving result is that both Foli-seq panels are positive at every threshold, along with the
immuno-oncology and universal-cell-characterisation panels.
"""
import os, sys
sys.path.insert(0, 'scripts')
from paths import PROJ
import numpy as np, pandas as pd, scanpy as sc
D, O, E = PROJ+"data/", PROJ+"results/v2/", PROJ+"external/expr/"
DNA = ["AMPLI_COMP_V3","IDT_XGEN_PANCANCER"]
M = pd.read_csv(D+"gene_by_panel.csv", index_col=0)
panels = [c for c in M.columns if c not in DNA]
allrows=[]
for ref,tag in [("gut_healthy.h5ad","GUT_HEALTHY"),("gut_ibd.h5ad","GUT_IBD"),("gut_crc.h5ad","GUT_CRC")]:
    a = sc.read_h5ad(E+ref)
    rng = np.random.default_rng(0)
    if a.n_obs>3000: a = a[sorted(rng.choice(a.n_obs,3000,replace=False))].copy()
    sc.pp.normalize_total(a,target_sum=1e4); sc.pp.log1p(a)
    meas=set(a.var_names.astype(str))
    fr=np.asarray((a.X>0).mean(axis=0)).ravel()
    det=pd.Series(fr,index=a.var_names.astype(str))
    for p in panels:
        g=sorted(set(M.index[M[p]==1])&meas)
        if len(g)<10: continue
        d=det.loc[g]
        allrows.append(dict(panel_id=p,reference=tag,n_measured=len(g),
                            pct_detected_5pct=100*(d>=0.05).mean(),
                            median_frac_cells=float(d.median())))
    print(tag,"done",flush=True)
R=pd.DataFrame(allrows)
R.to_csv(O+"q17_detectability_gut_states.csv",index=False)
piv=R.pivot_table(index="panel_id",columns="reference",values="pct_detected_5pct")
piv=piv[["GUT_HEALTHY","GUT_IBD","GUT_CRC"]]
piv["IBD_minus_healthy"]=piv.GUT_IBD-piv.GUT_HEALTHY
piv["CRC_minus_healthy"]=piv.GUT_CRC-piv.GUT_HEALTHY
print("\n=== % of panel genes detected in >=5% of cells, by tissue state ===")
print(piv.sort_values("IBD_minus_healthy",ascending=False).round(1).to_string())
piv.to_csv(O+"q17_detectability_state_shift.csv")
