#!/usr/bin/env python
"""Subset the base ATAC cisTopic object to the same toy cells as the RNA side.

Loads data/raw/pbmc_3k_atac_cistopic.pkl (see scripts/preprocess_pbmc_atac.py)
and data/toy/toy_cell_barcodes.txt (written by scripts/make_toy_dataset.py),
and saves data/toy/toy_fibroblasts_atac_cistopic.pkl containing only those
cells -- needed because SCENIC+'s eRegulon/region-gene inference requires
matched RNA+ATAC cells, and make_toy_dataset.py only handles the RNA side.

CistopicObject.subset() drops any fitted LDA model (models are derived from
the cells they were fit on), and scenicplus's prepare_GEX_ACC step needs a
fitted model in cistopic_obj.selected_model to impute accessibility -- so
this re-fits a (small, toy-scale) LDA model on the subsetted object.
"""
import logging
import pickle
import shutil
import subprocess
import sys
from pathlib import Path

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger(__name__)

REPO_ROOT = Path(__file__).resolve().parent.parent
INPUT_PICKLE = REPO_ROOT / "data/raw/pbmc_3k_atac_cistopic.pkl"
TOY_BARCODES = REPO_ROOT / "data/toy/toy_cell_barcodes.txt"
OUTPUT_PICKLE = REPO_ROOT / "data/toy/toy_fibroblasts_atac_cistopic.pkl"
WORK_DIR = REPO_ROOT / "data/toy/_atac_work"

LDA_TOPICS = [5, 10]  # smaller than the base model: only ~300 toy cells
LDA_ITERATIONS = 150


def main() -> None:
    from pycisTopic.lda_models import evaluate_models
    from pycisTopic.utils import prepare_tag_cells

    logger.info("Loading cisTopic object: %s", INPUT_PICKLE)
    with open(INPUT_PICKLE, "rb") as f:
        cistopic_obj = pickle.load(f)
    logger.info(
        "Shape before subsampling: %d cells x %d regions",
        len(cistopic_obj.cell_names), len(cistopic_obj.region_names),
    )

    toy_barcodes = [b.strip() for b in TOY_BARCODES.read_text().splitlines() if b.strip()]
    # cistopic_obj.cell_names are tagged "<barcode>___<project>" (see
    # create_cistopic_object_from_fragments' split_pattern). subset() can
    # match plain barcodes against stripped names, but only if *every*
    # requested cell is found -- a single missing barcode raises KeyError
    # and aborts the whole call instead of just dropping it. A handful of
    # toy cells can legitimately be ATAC-side dropouts (e.g. no fragments
    # survived the chr21 restriction in preprocess_pbmc_atac.py), so
    # pre-filter against the same stripped-name matching subset() uses.
    stripped_names = set(prepare_tag_cells(cistopic_obj.cell_names, split_pattern="___"))
    toy_barcodes = [b for b in toy_barcodes if b in stripped_names]
    toy_cistopic_obj = cistopic_obj.subset(cells=toy_barcodes, copy=True)
    logger.info(
        "%d/%d toy RNA barcodes matched in the ATAC cisTopic object",
        len(toy_cistopic_obj.cell_names), len(toy_barcodes),
    )
    logger.info(
        "Shape after subsampling: %d cells x %d regions",
        len(toy_cistopic_obj.cell_names), len(toy_cistopic_obj.region_names),
    )

    WORK_DIR.mkdir(parents=True, exist_ok=True)
    pre_lda_pickle = WORK_DIR / "toy_cistopic_obj_pre_lda.pkl"
    with open(pre_lda_pickle, "wb") as f:
        pickle.dump(toy_cistopic_obj, f)

    logger.info("Re-fitting LDA topic model on toy cell subset (topics=%s)", LDA_TOPICS)
    topic_model_list_pickle = WORK_DIR / "toy_topic_model_list.pkl"
    # Ray creates a Unix domain socket under this temp dir; macOS caps AF_UNIX
    # paths at 103 bytes, which our deeply nested repo path blows past.
    lda_tmp_dir = Path("/tmp/spx_toy_atac_lda")
    lda_tmp_dir.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        [
            sys.executable, "-m", "pycisTopic.cli.pycistopic",
            "topic_modeling", "lda",
            "-i", str(pre_lda_pickle),
            "-o", str(topic_model_list_pickle),
            "-t", *[str(t) for t in LDA_TOPICS],
            "-p", "1",
            "-n", str(LDA_ITERATIONS),
            "-s", "42",
            "-T", str(lda_tmp_dir),
        ],
        check=True,
    )
    shutil.rmtree(lda_tmp_dir, ignore_errors=True)
    with open(topic_model_list_pickle, "rb") as f:
        models = pickle.load(f)
    best_model = evaluate_models(models, select_model=None, return_model=True, plot=False)
    toy_cistopic_obj.add_LDA_model(best_model)

    OUTPUT_PICKLE.parent.mkdir(parents=True, exist_ok=True)
    with open(OUTPUT_PICKLE, "wb") as f:
        pickle.dump(toy_cistopic_obj, f)
    logger.info("Wrote toy cisTopic object (with fitted LDA model) to %s", OUTPUT_PICKLE)


if __name__ == "__main__":
    sys.exit(main())
