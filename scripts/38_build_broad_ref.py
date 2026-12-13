"""Build a broad, pan-tissue human reference.

Yiming, 4 Dec: "If a metric requires a bulk or single-cell dataset, use broad high-quality
references (Human Cell Atlas) rather than tissue-specific ones."

The unsupervised metrics in 31_ were run on GUT_HEALTHY -- the Gut Cell Atlas -- which is exactly
the tissue-specific choice he was warning against. The point of knn_overlap and cluster_similarity
is to ask whether a panel preserves the global structure of expression; measured on one tissue,
"global" means "global within the gut", and a gut panel is flattered by construction.

Tabula Sapiens is in the CELLxGENE Census but published per tissue, so this samples across tissues
and concatenates. The result is a human reference spanning many organs, which is what those metrics
need as their notion of "everything".

Sampling is capped per (tissue, cell type) so that a large organ cannot dominate the neighbourhood
structure the metrics are built on -- the same reason 16_build_gut_refs.py caps per cell type.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import PROJ

import numpy as np, pandas as pd, anndata as ad, cellxgene_census

CENSUS_VERSION = "2025-11-08"
PER_GROUP = 25           # cells per (tissue, cell type)
MIN_GROUP = 15           # drop groups rarer than this
OUT = PROJ + "external/expr/broad_human.h5ad"


def main():
    with cellxgene_census.open_soma(census_version=CENSUS_VERSION) as census:
        ds = census["census_info"]["datasets"].read().concat().to_pandas()
        ts = ds[ds.dataset_title.str.startswith("Tabula Sapiens -", na=False)]
        print(f"{len(ts)} Tabula Sapiens tissue datasets, "
              f"{ts.dataset_total_cell_count.sum():,} cells in total")

        obs = cellxgene_census.get_obs(
            census, "homo_sapiens",
            value_filter=f"dataset_id in {ts.dataset_id.tolist()!r} and is_primary_data == True",
            column_names=["soma_joinid", "dataset_id", "tissue_general", "cell_type",
                          "assay", "disease"])
        obs = obs[obs.disease == "normal"]
        print(f"{len(obs):,} primary normal cells across {obs.tissue_general.nunique()} tissues "
              f"and {obs.cell_type.nunique()} cell types")

        rng = np.random.default_rng(0)
        keep = []
        for (t, ct), g in obs.groupby(["tissue_general", "cell_type"], observed=True):
            if len(g) < MIN_GROUP:
                continue
            take = g.soma_joinid.values
            keep.extend(rng.choice(take, min(PER_GROUP, len(take)), replace=False))
        keep = sorted(int(x) for x in keep)
        print(f"sampling {len(keep):,} cells (<= {PER_GROUP} per tissue x cell type)")

        a = cellxgene_census.get_anndata(
            census, "homo_sapiens", obs_coords=keep,
            obs_column_names=["tissue_general", "cell_type", "assay", "dataset_id"])

    # anndata refuses to write when the index name matches a column whose values differ, so drop
    # the source column after promoting it to the index.
    a.var_names = a.var["feature_name"].astype(str)
    a.var = a.var.drop(columns=["feature_name"])
    a.var.index.name = None
    a.var_names_make_unique()
    a.obs["celltype"] = a.obs["cell_type"].astype(str)
    # Drop genes detected in almost nothing: they carry no structure and inflate the kNN cost.
    det = np.asarray((a.X > 0).sum(axis=0)).ravel()
    a = a[:, det >= 3].copy()
    a.write_h5ad(OUT)
    print(f"\nwrote {OUT}")
    print(f"  {a.n_obs:,} cells x {a.n_vars:,} genes")
    print(f"  {a.obs.tissue_general.nunique()} tissues, {a.obs.celltype.nunique()} cell types")
    print("  tissues:", ", ".join(sorted(a.obs.tissue_general.astype(str).unique())[:18]))


if __name__ == "__main__":
    main()
