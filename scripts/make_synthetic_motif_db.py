#!/usr/bin/env python
"""Build a tiny SYNTHETIC cisTarget-format motif database for local smoke-testing.

The real hg38 region-based cisTarget SCREEN database is ~46GB (33GB rankings
+ 13GB scores) and cannot be downloaded or used on this machine (see
config/hpc.yaml, which points at the real thing for actual HPC runs). This
generates fake-but-correctly-shaped rankings/scores feather files (verified
against the installed ctxcore's actual Feather v2 schema: columns = region
IDs, plus one index column named "motifs") and a matching motif-to-TF
annotation table (columns verified against pycistarget's
load_motif_annotations).

The database's region universe deliberately extends beyond the toy dataset's
own regions with synthetic "background" regions. If the query region set
(scripts/run_full_pipeline_baseline.py's region_sets/all_regions bed) were
identical to the database's entire region universe, no motif could ever show
enrichment -- there'd be no background left to be enriched against, by
construction. A handful of motifs are given designed-in enrichment (toy
regions ranked best) against that larger background so the downstream
pipeline (prepare_menr -> eGRN -> AUCell -> create_scplus_mudata) has real
cistromes to work with.

Results produced against this database are NOT scientifically meaningful --
only useful to confirm scripts/run_full_pipeline_baseline.py's code path
runs end-to-end. Real runs must use config/hpc.yaml with the real database.
"""
import logging
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger(__name__)

REPO_ROOT = Path(__file__).resolve().parent.parent
TOY_ATAC_PICKLE = REPO_ROOT / "data/toy/toy_fibroblasts_atac_cistopic.pkl"
TF_LIST = REPO_ROOT / "scenicplus/resources/allTFs_hg38.txt"
OUT_DIR = REPO_ROOT / "data/toy/fixtures_synthetic"

N_MOTIFS = 100
# NES is a z-score of each motif's AUC against the mean/std of ALL motifs'
# AUCs -- if enriched motifs are too large a fraction of that reference set,
# they inflate their own baseline and depress their own z-score. Empirically
# verified: 5/20 (25%) capped NES at ~1.7, well under the 3.0 threshold. Keep
# this a small fraction of N_MOTIFS.
N_ENRICHED_MOTIFS = 3  # motifs given designed-in enrichment for the toy regions
N_BACKGROUND_REGIONS = 20000  # extra regions so foreground != whole universe
SEED = 42


def main() -> None:
    rng = np.random.default_rng(SEED)

    logger.info("Loading toy ATAC region universe from: %s", TOY_ATAC_PICKLE)
    with open(TOY_ATAC_PICKLE, "rb") as f:
        toy_cistopic_obj = pickle.load(f)
    foreground_regions = list(toy_cistopic_obj.region_names)
    logger.info("%d toy (foreground) regions", len(foreground_regions))

    background_regions = [
        f"chr21:{90_000_000 + i * 100}-{90_000_000 + i * 100 + 50}"
        for i in range(N_BACKGROUND_REGIONS)
    ]
    all_regions = foreground_regions + background_regions
    n_regions = len(all_regions)
    logger.info("%d background regions added; %d total region universe", len(background_regions), n_regions)

    tf_names = [
        line.strip() for line in TF_LIST.read_text().splitlines() if line.strip()
    ][:N_MOTIFS]
    motif_ids = [f"synthetic_motif_{i:04d}" for i in range(len(tf_names))]
    logger.info(
        "%d synthetic motifs mapped 1:1 to real TF names, %d with designed-in enrichment",
        len(motif_ids), N_ENRICHED_MOTIFS,
    )

    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # --- Rankings: one row per motif, each a permutation of 0..n_regions-1
    # ranking ALL regions (per ctxcore.rnkdb docstring: 0-based, whole-genome
    # ranking). For the first N_ENRICHED_MOTIFS motifs, foreground regions
    # are forced into the best (lowest) ranks so they show real, designed
    # enrichment; remaining motifs are fully random.
    logger.info("Building synthetic rankings (motifs x regions)")
    n_fg = len(foreground_regions)
    rankings = np.empty((len(motif_ids), n_regions), dtype="int32")
    for i in range(len(motif_ids)):
        if i < N_ENRICHED_MOTIFS:
            fg_ranks = rng.permutation(n_fg)  # best ranks: 0..n_fg-1
            bg_ranks = n_fg + rng.permutation(n_regions - n_fg)
            rankings[i] = np.concatenate([fg_ranks, bg_ranks])
        else:
            rankings[i] = rng.permutation(n_regions)

    # ctxcore.ctdb.init_ct_db only accepts int16/int32/float32 for values,
    # and (separately) its "index column not found" check is `not
    # index_column_idx`, truthy-falsy buggy for index 0 -- so the "motifs"
    # index column must come last, not first.
    rankings_df = pd.DataFrame(rankings, columns=all_regions)
    rankings_df["motifs"] = motif_ids
    rankings_path = OUT_DIR / "synthetic.regions_vs_motifs.rankings.feather"
    rankings_df.to_feather(rankings_path)
    logger.info("Wrote %s", rankings_path)

    # --- Scores: NES-like float scores (higher = more enriched).
    # DEM (unlike cistarget) does differential enrichment WITHIN a single
    # region_set_folder subfolder, comparing each .bed file's regions
    # against every *other* .bed file in that same subfolder (see
    # scenicplus-validation-harness/prepare_inputs.py) -- e.g. an even/odd
    # split of this same foreground pool into set_a/set_b. If every
    # foreground region gets the same uniform score boost regardless of
    # which half it lands in, set_a vs set_b has zero score difference and
    # DEM finds nothing to report (same empty-write pattern as cistarget).
    # Concentrate the boost on evenly-indexed foreground regions only
    # (matching prepare_inputs.py's i % 2 == 0 -> set_a convention) so
    # set_a vs set_b has genuine log2FC signal for DEM to detect.
    logger.info("Building synthetic scores (motifs x regions)")
    scores = rng.uniform(0, 2, size=(len(motif_ids), n_regions)).astype("float32")
    fg_even_idx = np.arange(0, n_fg, 2)
    scores[:N_ENRICHED_MOTIFS, fg_even_idx] = rng.uniform(5, 8, size=(N_ENRICHED_MOTIFS, len(fg_even_idx))).astype("float32")
    scores_df = pd.DataFrame(scores, columns=all_regions)
    scores_df["motifs"] = motif_ids
    scores_path = OUT_DIR / "synthetic.regions_vs_motifs.scores.feather"
    scores_df.to_feather(scores_path)
    logger.info("Wrote %s", scores_path)

    # --- Motif-to-TF annotation table (columns per pycistarget.utils.load_motif_annotations) ---
    # Includes both direct and orthology rows: prepare_menr's default
    # extended_annotation=["Orthology_annot"] set, and scenicplus's own
    # _cistromes_to_adata() crashes (set.union() on zero args) if the
    # extended cistromes end up completely empty, as they would with only
    # direct-annotation rows.
    logger.info("Building synthetic motif2tf annotation table")
    direct_df = pd.DataFrame({
        "#motif_id": motif_ids,
        "gene_name": tf_names,
        "motif_similarity_qvalue": 0.0,
        "orthologous_identity": 1.0,
        "description": "gene is directly annotated",
    })
    orthology_df = direct_df.copy()
    orthology_df["description"] = "gene is orthologous to a gene that is directly annotated"
    annot_df = pd.concat([direct_df, orthology_df], ignore_index=True)
    annot_path = OUT_DIR / "synthetic.motifs-motif2tf.tbl"
    annot_df.to_csv(annot_path, sep="\t", index=False)
    logger.info("Wrote %s", annot_path)


if __name__ == "__main__":
    sys.exit(main())
