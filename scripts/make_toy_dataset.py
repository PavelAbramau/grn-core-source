#!/usr/bin/env python
"""Build a small, non-degenerate toy RNA loom for pySCENIC/SCENIC+ pipeline testing.

1. Loads data/raw/pbmc_3k_rna.loom (see scripts/preprocess_pbmc_rna.py for how
   that file was produced from raw 10x multiome PBMC data).
2. Subsamples to ~300 cells (random, fixed seed=42) and to the union of genes
   present in allTFs_hg38.txt plus 2000 highly variable genes.
3. Saves the result as data/toy/toy_fibroblasts.loom, preserving all existing
   obs/var metadata columns and layers.
4. Prints shape before and after subsampling.

Note: the filename toy_fibroblasts.loom is kept as originally requested even
though the underlying cells are PBMC, not fibroblasts (see plan notes) -- the
real healthy_fibroblasts.loom was unrecoverable, and PBMC 3k multiome data
was used instead per user decision.
"""
import logging
import sys
from pathlib import Path

import numpy as np
import scanpy as sc

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger(__name__)

REPO_ROOT = Path(__file__).resolve().parent.parent
INPUT_LOOM = REPO_ROOT / "data/raw/pbmc_3k_rna.loom"
TF_LIST = REPO_ROOT / "scenicplus/resources/allTFs_hg38.txt"
OUTPUT_LOOM = REPO_ROOT / "data/toy/toy_fibroblasts.loom"
OUTPUT_BARCODES = REPO_ROOT / "data/toy/toy_cell_barcodes.txt"

N_CELLS = 300
N_HVG = 2000
SEED = 42


def main() -> None:
    logger.info("Loading loom: %s", INPUT_LOOM)
    adata = sc.read_loom(INPUT_LOOM)
    logger.info("Shape before subsampling: %d cells x %d genes", *adata.shape)

    logger.info("Loading TF list: %s", TF_LIST)
    tf_names = {line.strip() for line in TF_LIST.read_text().splitlines() if line.strip()}
    tf_genes_present = adata.var_names.intersection(tf_names)
    logger.info("%d/%d TFs from list present in dataset", len(tf_genes_present), len(tf_names))

    if "highly_variable" not in adata.var.columns:
        logger.info("No precomputed HVG flags found; computing top %d HVGs now", N_HVG)
        sc.pp.highly_variable_genes(adata, n_top_genes=N_HVG)
    # loom round-trips bool columns as uint8 (0/1); indexing an Index with a
    # non-bool int array does positional fancy-indexing, not boolean
    # masking, and silently produces garbage instead of raising an error.
    hvg_mask = adata.var["highly_variable"].astype(bool)
    hvg_genes = adata.var_names[hvg_mask]
    logger.info("%d highly variable genes selected", len(hvg_genes))

    keep_genes = tf_genes_present.union(hvg_genes)
    keep_genes = adata.var_names[adata.var_names.isin(keep_genes)]  # preserve original order
    logger.info(
        "Keeping %d genes total (%d TFs + %d HVGs, %d overlap)",
        len(keep_genes), len(tf_genes_present), len(hvg_genes),
        len(tf_genes_present.intersection(hvg_genes)),
    )

    n_cells = min(N_CELLS, adata.n_obs)
    rng = np.random.default_rng(SEED)
    cell_idx = rng.choice(adata.n_obs, size=n_cells, replace=False)
    cell_idx.sort()

    toy = adata[cell_idx, keep_genes].copy()
    logger.info("Shape after subsampling: %d cells x %d genes", *toy.shape)

    # see preprocess_pbmc_rna.py for why this matters: write_loom() only
    # round-trips real names through sc.read_loom() if the attribute is
    # named "CellID"/"Gene".
    toy.obs.index.name = "CellID"
    toy.var.index.name = "Gene"

    OUTPUT_LOOM.parent.mkdir(parents=True, exist_ok=True)
    logger.info("Writing toy loom: %s", OUTPUT_LOOM)
    toy.write_loom(OUTPUT_LOOM)

    OUTPUT_BARCODES.write_text("\n".join(toy.obs_names) + "\n")
    logger.info("Wrote %d toy cell barcodes to %s", toy.n_obs, OUTPUT_BARCODES)


if __name__ == "__main__":
    sys.exit(main())
