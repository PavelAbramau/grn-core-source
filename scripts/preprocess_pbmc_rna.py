#!/usr/bin/env python
"""Preprocess raw 10x multiome PBMC 3k RNA counts into a QC'd, normalized loom file.

Fills the role originally scoped for a pre-existing `healthy_fibroblasts.loom`:
this is the base (non-toy) RNA input that scripts/make_toy_dataset.py subsamples.

Input:  data/toy/raw/data/toy/raw/pbmc_granulocyte_sorted_3k_filtered_feature_bc_matrix.h5
        (10x Genomics "PBMC from a healthy donor, granulocytes removed by cell
        sorting, 3k" multiome dataset; Gene Expression + Peaks features)
Output: data/raw/pbmc_3k_rna.loom
"""
import logging
import sys
from pathlib import Path

import numpy as np
import scanpy as sc

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger(__name__)

REPO_ROOT = Path(__file__).resolve().parent.parent
RAW_H5 = REPO_ROOT / "data/toy/raw/data/toy/raw/pbmc_granulocyte_sorted_3k_filtered_feature_bc_matrix.h5"
OUTPUT_LOOM = REPO_ROOT / "data/raw/pbmc_3k_rna.loom"

MIN_GENES_PER_CELL = 200
MIN_CELLS_PER_GENE = 3
MAX_PCT_COUNTS_MT = 20.0
N_TOP_GENES = 2000
MARKER_GENES = ["CD3D", "MS4A1", "LYZ"]  # sanity-check these survive HVG/QC


def main() -> None:
    logger.info("Loading raw 10x multiome h5: %s", RAW_H5)
    adata = sc.read_10x_h5(RAW_H5, gex_only=True)
    adata.var_names_make_unique()
    logger.info("Loaded raw RNA matrix: %d cells x %d genes", *adata.shape)

    logger.info("Computing QC metrics")
    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)

    logger.info(
        "Filtering cells (min_genes=%d, pct_counts_mt<%.1f) and genes (min_cells=%d)",
        MIN_GENES_PER_CELL, MAX_PCT_COUNTS_MT, MIN_CELLS_PER_GENE,
    )
    sc.pp.filter_cells(adata, min_genes=MIN_GENES_PER_CELL)
    sc.pp.filter_genes(adata, min_cells=MIN_CELLS_PER_GENE)
    adata = adata[adata.obs["pct_counts_mt"] < MAX_PCT_COUNTS_MT].copy()
    logger.info("After QC filtering: %d cells x %d genes", *adata.shape)

    adata.layers["counts"] = adata.X.copy()

    logger.info("Normalizing (target_sum=1e4) and log1p-transforming")
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    logger.info("Selecting top %d highly variable genes", N_TOP_GENES)
    sc.pp.highly_variable_genes(adata, n_top_genes=N_TOP_GENES)
    n_hvg = int(adata.var["highly_variable"].sum())
    logger.info("Flagged %d highly variable genes", n_hvg)

    present_markers = [g for g in MARKER_GENES if g in adata.var_names]
    hvg_markers = [g for g in present_markers if adata.var.loc[g, "highly_variable"]]
    logger.info(
        "Marker gene sanity check: %s present, %s flagged HVG",
        present_markers, hvg_markers,
    )

    # write_loom() stores names under the attribute key named by
    # obs.index.name/var.index.name (default "obs_names"/"var_names") --
    # sc.read_loom() only auto-restores real names from the loompy-standard
    # "CellID"/"Gene" keys, otherwise silently falls back to positional
    # integer strings and cell barcodes are lost on read.
    adata.obs.index.name = "CellID"
    adata.var.index.name = "Gene"

    OUTPUT_LOOM.parent.mkdir(parents=True, exist_ok=True)
    logger.info("Writing loom: %s", OUTPUT_LOOM)
    adata.write_loom(OUTPUT_LOOM)
    logger.info("Done. Final shape: %d cells x %d genes", *adata.shape)


if __name__ == "__main__":
    sys.exit(main())
