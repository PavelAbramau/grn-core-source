#!/usr/bin/env python
"""Preprocess raw 10x multiome PBMC 3k ATAC fragments into a cisTopic object.

SCENIC+ (unlike pySCENIC) always needs matched scATAC accessibility to infer
region-gene links and eRegulons -- this builds that side, restricted to the
same cells that survived RNA QC (scripts/preprocess_pbmc_rna.py), via the
installed pycisTopic package's own API/CLI (MACS2 peak calling -> consensus
peaks -> CistopicObject -> LDA topic modeling).

Settings below (topic counts, iterations) are toy/laptop-scale, not
HPC-scale -- this is meant to produce a usable non-toy base object quickly,
not a publication-quality topic model.

This machine has very little free disk (a few hundred MB after accounting
for macOS's own local snapshots, which aren't reclaimable here). The full
genome-wide fragments file is 467MB and its pseudobulk bed/bigwig/MACS2
byproducts would multiply that several times over, so this restricts ATAC
processing to a single small chromosome (chr21, ~1.5% of the genome) instead
of genome-wide, and deletes each large intermediate as soon as it's consumed.
A real (HPC) run should drop TARGET_CHROMS and process the whole genome.

Input:  data/toy/raw/data/toy/raw/pbmc_granulocyte_sorted_3k_atac_fragments.tsv.gz
        data/raw/pbmc_3k_rna.loom (for the valid cell barcode list)
Output: data/raw/pbmc_3k_atac_cistopic.pkl
"""
import gzip
import logging
import pickle
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pysam
import scanpy as sc

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger(__name__)

REPO_ROOT = Path(__file__).resolve().parent.parent
FULL_FRAGMENTS = REPO_ROOT / "data/toy/raw/data/toy/raw/pbmc_granulocyte_sorted_3k_atac_fragments.tsv.gz"
RNA_LOOM = REPO_ROOT / "data/raw/pbmc_3k_rna.loom"
CHROMSIZES_FILE = REPO_ROOT / "resources/hg38/hg38.chrom.sizes"
WORK_DIR = REPO_ROOT / "data/raw/_atac_work"
OUTPUT_PICKLE = REPO_ROOT / "data/raw/pbmc_3k_atac_cistopic.pkl"

SAMPLE_ID = "pbmc_3k"
N_CPU = 2
PEAK_HALF_WIDTH = 250
LDA_TOPICS = [10, 15]  # toy-scale; a real HPC run would use a wider sweep
LDA_ITERATIONS = 150   # toy-scale; pycisTopic tutorials default to 500
TARGET_CHROMS = ["chr21"]  # disk-constrained toy scope; drop this for a real run


def load_chromsizes() -> pd.DataFrame:
    df = pd.read_csv(CHROMSIZES_FILE, sep="\t", header=None, names=["Chromosome", "End"])
    df = df[df["Chromosome"].isin(TARGET_CHROMS)]
    df["Start"] = 0
    return df[["Chromosome", "Start", "End"]]


def make_chrom_filtered_fragments(out_path: Path) -> Path:
    """Write a bgzipped+tabixed fragments file restricted to TARGET_CHROMS."""
    plain_path = out_path.with_suffix("")
    target = set(TARGET_CHROMS)
    with gzip.open(FULL_FRAGMENTS, "rt") as fin, open(plain_path, "w") as fout:
        for line in fin:
            if line.startswith("#"):
                continue
            chrom = line.split("\t", 1)[0]
            if chrom in target:
                fout.write(line)
    pysam.tabix_compress(str(plain_path), str(out_path), force=True)
    pysam.tabix_index(str(out_path), preset="bed", force=True)
    plain_path.unlink()
    logger.info("Chromosome-filtered fragments (%s): %s", TARGET_CHROMS, out_path)
    return out_path


def main() -> None:
    from pycisTopic.cistopic_class import create_cistopic_object_from_fragments
    from pycisTopic.iterative_peak_calling import get_consensus_peaks
    from pycisTopic.lda_models import evaluate_models
    from pycisTopic.pseudobulk_peak_calling import export_pseudobulk, peak_calling

    WORK_DIR.mkdir(parents=True, exist_ok=True)
    bed_dir = WORK_DIR / "pseudobulk_bed"
    bigwig_dir = WORK_DIR / "pseudobulk_bigwig"
    macs_dir = WORK_DIR / "macs2"
    bed_dir.mkdir(exist_ok=True)
    bigwig_dir.mkdir(exist_ok=True)
    macs_dir.mkdir(exist_ok=True)

    FRAGMENTS = make_chrom_filtered_fragments(WORK_DIR / "fragments.chrom_filtered.tsv.gz")

    logger.info("Loading valid cell barcodes from RNA-QC'd loom: %s", RNA_LOOM)
    valid_bc = list(sc.read_loom(RNA_LOOM).obs_names)
    logger.info("%d valid barcodes carried over from RNA QC", len(valid_bc))

    chromsizes = load_chromsizes()

    logger.info("Building single-group pseudobulk fragments/bigwig for peak calling")
    cell_data = pd.DataFrame(
        {"pseudobulk": "all_cells", "sample_id": SAMPLE_ID},
        index=valid_bc,
    )
    _, bed_paths = export_pseudobulk(
        input_data=cell_data,
        variable="pseudobulk",
        chromsizes=chromsizes,
        bed_path=str(bed_dir),
        bigwig_path=str(bigwig_dir),
        path_to_fragments={SAMPLE_ID: str(FRAGMENTS)},
        sample_id_col="sample_id",
        n_cpu=N_CPU,
        normalize_bigwig=False,
        temp_dir=str(WORK_DIR / "tmp"),
    )

    logger.info("Running MACS2 peak calling")
    macs2_bin = str(Path(sys.executable).parent / "macs2")
    narrow_peaks_dict = peak_calling(
        macs_path=macs2_bin,
        bed_paths=bed_paths,
        outdir=str(macs_dir),
        genome_size="hs",
        n_cpu=N_CPU,
    )
    logger.info("Cleaning up pseudobulk bed/bigwig (no longer needed, disk-constrained)")
    shutil.rmtree(bed_dir, ignore_errors=True)
    shutil.rmtree(bigwig_dir, ignore_errors=True)

    logger.info("Deriving consensus peaks")
    consensus_peaks = get_consensus_peaks(
        narrow_peaks_dict=narrow_peaks_dict,
        peak_half_width=PEAK_HALF_WIDTH,
        chromsizes=chromsizes,
    )
    consensus_peaks_bed = WORK_DIR / "consensus_peaks.bed"
    consensus_peaks.df[["Chromosome", "Start", "End"]].to_csv(
        consensus_peaks_bed, sep="\t", header=False, index=False
    )
    logger.info("%d consensus peaks -> %s", len(consensus_peaks), consensus_peaks_bed)
    shutil.rmtree(macs_dir, ignore_errors=True)

    logger.info("Building CistopicObject")
    cistopic_obj = create_cistopic_object_from_fragments(
        path_to_fragments=str(FRAGMENTS),
        path_to_regions=str(consensus_peaks_bed),
        valid_bc=valid_bc,
        n_cpu=N_CPU,
        project=SAMPLE_ID,
    )
    logger.info(
        "CistopicObject: %d cells x %d regions",
        len(cistopic_obj.cell_names), len(cistopic_obj.region_names),
    )

    pre_lda_pickle = WORK_DIR / "cistopic_obj_pre_lda.pkl"
    with open(pre_lda_pickle, "wb") as f:
        pickle.dump(cistopic_obj, f)

    logger.info("Running LDA topic modeling via pycistopic CLI (topics=%s)", LDA_TOPICS)
    topic_model_list_pickle = WORK_DIR / "topic_model_list.pkl"
    # Ray (used internally for LDA modeling) creates a Unix domain socket
    # under this temp dir; macOS caps AF_UNIX paths at 103 bytes, which our
    # deeply nested repo path blows past. Use a short /tmp path instead.
    lda_tmp_dir = Path("/tmp/spx_atac_lda")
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

    logger.info("Selecting best topic model")
    with open(topic_model_list_pickle, "rb") as f:
        models = pickle.load(f)
    best_model = evaluate_models(models, select_model=None, return_model=True, plot=False)
    cistopic_obj.add_LDA_model(best_model)

    OUTPUT_PICKLE.parent.mkdir(parents=True, exist_ok=True)
    with open(OUTPUT_PICKLE, "wb") as f:
        pickle.dump(cistopic_obj, f)
    logger.info("Done. Wrote CistopicObject with fitted LDA model to %s", OUTPUT_PICKLE)

    logger.info("Cleaning up remaining work dir intermediates")
    for p in (pre_lda_pickle, topic_model_list_pickle, FRAGMENTS, Path(str(FRAGMENTS) + ".tbi")):
        Path(p).unlink(missing_ok=True)


if __name__ == "__main__":
    sys.exit(main())
