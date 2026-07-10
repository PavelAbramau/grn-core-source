#!/usr/bin/env python
"""Run the unmodified, installed scenicplus package's full pipeline as a baseline.

Drives the real scenicplus CLI (installed via `pip install ./scenicplus`, see
scripts/setup_environment.sh) as subprocesses, in the sequence its own
Snakemake workflow uses:

    prepare_data prepare_GEX_ACC
    prepare_data download_genome_annotations
    prepare_data search_space
    grn_inference TF_to_gene
    grn_inference region_to_gene
    grn_inference motif_enrichment_cistarget
    prepare_data prepare_menr
    grn_inference eGRN            (direct, then extended)
    grn_inference AUCell          (direct, then extended)
    grn_inference create_scplus_mudata

Nothing under the local scenicplus/ source checkout is imported or edited
directly -- every step below is a subprocess call into the installed CLI,
using this script's own interpreter (so it runs in whichever conda env this
script itself is invoked from).

Every intermediate artifact is copied into <results_control_dir>/ with a
descriptive, numbered filename. Run with --config config/local_smoketest.yaml
for a local smoke test (synthetic motif DB, not scientifically meaningful) or
--config config/hpc.yaml on the cluster with real data.
"""
import argparse
import logging
import pickle
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import scanpy as sc
import yaml

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger(__name__)

REPO_ROOT = Path(__file__).resolve().parent.parent


def run_step(step_name: str, cli_args: list[str]) -> None:
    logger.info("=== STEP START: %s ===", step_name)
    cmd = [sys.executable, "-m", "scenicplus.cli.scenicplus"] + [str(a) for a in cli_args]
    logger.info("Running: %s", " ".join(cmd))
    subprocess.run(cmd, check=True)
    logger.info("=== STEP DONE: %s ===", step_name)


def save_artifact(src: Path, results_control_dir: Path, dest_name: str) -> None:
    dest = results_control_dir / dest_name
    shutil.copy2(src, dest)
    logger.info("Saved artifact: %s -> %s", src, dest)


def write_region_bed_from_cistopic(cistopic_pickle: Path, out_bed: Path) -> None:
    """Export a cisTopic object's region set as a single bed file region set."""
    logger.info("Loading cisTopic object: %s", cistopic_pickle)
    with open(cistopic_pickle, "rb") as f:
        cistopic_obj = pickle.load(f)
    out_bed.parent.mkdir(parents=True, exist_ok=True)
    with open(out_bed, "w") as f:
        for region in cistopic_obj.region_names:
            chrom, coords = region.split(":")
            start, end = coords.split("-")
            f.write(f"{chrom}\t{start}\t{end}\n")
    logger.info("Wrote %d regions to %s", len(cistopic_obj.region_names), out_bed)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True, type=Path)
    args = parser.parse_args()

    logger.info("Loading config: %s", args.config)
    with open(args.config) as f:
        cfg = yaml.safe_load(f)

    def cfg_path(key: str) -> Path:
        p = Path(cfg[key])
        return p if p.is_absolute() else REPO_ROOT / p

    work_dir = cfg_path("work_dir")
    results_control_dir = cfg_path("results_control_dir")
    work_dir.mkdir(parents=True, exist_ok=True)
    results_control_dir.mkdir(parents=True, exist_ok=True)
    n_cpu = str(cfg.get("n_cpu", 1))

    # --- Step 0: convert RNA loom to h5ad (scenicplus's CLI reads h5ad/h5mu, not loom) ---
    logger.info("=== STEP START: convert RNA loom to h5ad ===")
    rna_h5ad = work_dir / "rna.h5ad"
    rna_adata = sc.read_loom(cfg_path("rna_loom"))
    # prepare_GEX_ACC (--do_not_use_raw_for_GEX_anndata below) reads .X
    # directly rather than .raw (which we don't populate) -- use raw counts
    # here, matching the convention GRN inference expects.
    rna_adata.X = rna_adata.layers["counts"].copy()
    rna_adata.write_h5ad(rna_h5ad)
    logger.info("=== STEP DONE: convert RNA loom to h5ad -> %s ===", rna_h5ad)

    # --- Step 0b: export toy ATAC region set as a bed file for motif enrichment ---
    region_set_folder = work_dir / "region_sets"
    write_region_bed_from_cistopic(
        cfg_path("atac_cistopic_pickle"),
        region_set_folder / "all_regions" / "consensus_peaks.bed",
    )

    # --- Step 1: prepare_GEX_ACC ---
    # pycisTopic tags cell names "<barcode>___<project>" (see
    # create_cistopic_object_from_fragments), but our RNA h5ad has plain
    # barcodes -- prepare_GEX_ACC's process_multiome_data() matches ATAC/GEX
    # cell names with no stripping of its own, only via bc_transform_func
    # applied to the GEX side, so tell it to append the same suffix.
    with open(cfg_path("atac_cistopic_pickle"), "rb") as f:
        atac_cell_names = pickle.load(f).cell_names
    barcode_suffix = atac_cell_names[0].split("___", 1)[1]
    logger.info("ATAC barcode suffix detected: ___%s", barcode_suffix)

    multiome_mudata = work_dir / "multiome_mudata.h5mu"
    run_step("prepare_GEX_ACC", [
        "prepare_data", "prepare_GEX_ACC",
        "--cisTopic_obj_fname", cfg_path("atac_cistopic_pickle"),
        "--GEX_anndata_fname", rna_h5ad,
        "--out_file", multiome_mudata,
        "--do_not_use_raw_for_GEX_anndata",
        "--bc_transform_func", f"lambda x: x + '___{barcode_suffix}'",
    ])
    save_artifact(multiome_mudata, results_control_dir, "01_multiome_mudata.h5mu")

    # --- Step 2: download_genome_annotations ---
    gene_annotation = work_dir / "gene_annotation.tsv"
    chromsizes = work_dir / "chromsizes.tsv"
    run_step("download_genome_annotations", [
        "prepare_data", "download_genome_annotations",
        "--species", cfg["species"],
        "--genome_annotation_out_fname", gene_annotation,
        "--chromsizes_out_fname", chromsizes,
    ])
    # download_genome_annotations derives chromsizes *and* UCSC-style
    # chromosome renaming ("21" -> "chr21") via the same NCBI eutils lookup
    # keyed on the assembly string parsed out of biomart's display name
    # (e.g. "GRCh38.p14"); when that lookup doesn't resolve, it silently
    # skips both, leaving gene_annotation.tsv in Ensembl-style naming ("21",
    # "MT") that won't overlap our UCSC-style ("chr21") region set at all in
    # the search_space join. Gene annotation content itself comes straight
    # from biomart and is reliable -- only fix the naming/chromsizes gap.
    if not chromsizes.exists():
        logger.warning(
            "download_genome_annotations did not produce chromsizes.tsv "
            "(NCBI assembly lookup failure); using resources/hg38/hg38.chrom.sizes instead"
        )
        hg38_chromsizes = pd.read_csv(
            REPO_ROOT / "resources/hg38/hg38.chrom.sizes", sep="\t", header=None, names=["Chromosome", "End"],
        )
        hg38_chromsizes["Start"] = 0
        hg38_chromsizes[["Chromosome", "Start", "End"]].to_csv(chromsizes, sep="\t", index=False)

        logger.warning("Converting gene_annotation.tsv chromosome names to UCSC style to match")
        gene_annotation_df = pd.read_csv(gene_annotation, sep="\t")
        ucsc_style = {**{str(i): f"chr{i}" for i in range(1, 23)}, "X": "chrX", "Y": "chrY", "MT": "chrM"}
        gene_annotation_df = gene_annotation_df[gene_annotation_df["Chromosome"].isin(ucsc_style)]
        gene_annotation_df["Chromosome"] = gene_annotation_df["Chromosome"].map(ucsc_style)
        gene_annotation_df.to_csv(gene_annotation, sep="\t", index=False)

    # --- Step 3: search_space ---
    search_space = work_dir / "search_space.tsv"
    run_step("search_space", [
        "prepare_data", "search_spance",  # sic: typo in scenicplus's own CLI subcommand name
        "--multiome_mudata_fname", multiome_mudata,
        "--gene_annotation_fname", gene_annotation,
        "--chromsizes_fname", chromsizes,
        "--out_fname", search_space,
    ])

    # --- Step 4: TF-to-gene adjacencies ---
    tf_to_gene_adj = work_dir / "tf_to_gene_adj.tsv"
    run_step("TF_to_gene", [
        "grn_inference", "TF_to_gene",
        "--multiome_mudata_fname", multiome_mudata,
        "--tf_names", cfg_path("tf_list"),
        "--temp_dir", work_dir / "tmp",
        "--out_tf_to_gene_adjacencies", tf_to_gene_adj,
        "--n_cpu", n_cpu,
    ])
    save_artifact(tf_to_gene_adj, results_control_dir, "02_tf_to_gene_adjacencies.tsv")

    # --- Step 5: region-to-gene adjacencies ---
    region_to_gene_adj = work_dir / "region_to_gene_adj.tsv"
    run_step("region_to_gene", [
        "grn_inference", "region_to_gene",
        "--multiome_mudata_fname", multiome_mudata,
        "--search_space_fname", search_space,
        "--temp_dir", work_dir / "tmp",
        "--out_region_to_gene_adjacencies", region_to_gene_adj,
        "--n_cpu", n_cpu,
    ])
    save_artifact(region_to_gene_adj, results_control_dir, "03_region_to_gene_adjacencies.tsv")

    # --- Step 6: motif enrichment (cistarget) ---
    cistarget_result = work_dir / "cistarget_result.hdf5"
    motif_enrichment_args = [
        "grn_inference", "motif_enrichment_cistarget",
        "--region_set_folder", region_set_folder,
        "--cistarget_db_fname", cfg_path("motif_rankings_db"),
        "--output_fname_cistarget_result", cistarget_result,
        "--temp_dir", work_dir / "tmp",
        "--species", cfg["species_long"],
        "--path_to_motif_annotations", cfg_path("motif2tf_tbl"),
        "--n_cpu", n_cpu,
    ]
    if "auc_threshold" in cfg:
        # auc_threshold caps how many top-ranked regions count toward
        # enrichment (default 0.005 = top 0.5%, sized for real ~million-
        # region genome-wide databases). The synthetic smoke-test database's
        # foreground region set is a much larger fraction of its much
        # smaller universe, so the default would cap recovery at a level no
        # region arrangement could ever cross -- config/local_smoketest.yaml
        # overrides this; config/hpc.yaml leaves it at scenicplus's default.
        # rank_threshold must be raised to at least match: ctxcore asserts
        # the auc_threshold-derived cutoff fits within it.
        motif_enrichment_args += ["--auc_threshold", str(cfg["auc_threshold"])]
        motif_enrichment_args += ["--rank_threshold", str(cfg["rank_threshold"])]
    run_step("motif_enrichment_cistarget", motif_enrichment_args)
    save_artifact(cistarget_result, results_control_dir, "04_motif_enrichment_cistarget_result.hdf5")

    # --- Step 7: prepare_menr (direct + extended cistromes) ---
    direct_cistromes = work_dir / "direct_cistromes.h5ad"
    extended_cistromes = work_dir / "extended_cistromes.h5ad"
    tf_names_out = work_dir / "tf_names.txt"
    run_step("prepare_menr", [
        "prepare_data", "prepare_menr",
        "--paths_to_motif_enrichment_results", cistarget_result,
        "--multiome_mudata_fname", multiome_mudata,
        "--out_file_tf_names", tf_names_out,
        "--out_file_direct_annotation", direct_cistromes,
        "--out_file_extended_annotation", extended_cistromes,
    ])
    save_artifact(direct_cistromes, results_control_dir, "05a_cistromes_direct.h5ad")
    save_artifact(extended_cistromes, results_control_dir, "05b_cistromes_extended.h5ad")

    # --- Step 8: eGRN (direct + extended) ---
    # min_target_genes (default 10) drops eRegulons whose GSEA leading edge
    # is smaller than this. Our ATAC side is chr21-restricted (disk
    # constraint, see preprocess_pbmc_atac.py) while RNA/TF genes span the
    # whole genome, so only ~26 of 3340 toy genes have any region link at
    # all -- the default threshold is unreachable at this toy scale. A real
    # genome-wide HPC run wouldn't have this gap; config/hpc.yaml leaves the
    # default in place.
    egrn_extra_args = []
    if "min_target_genes" in cfg:
        egrn_extra_args += ["--min_target_genes", str(cfg["min_target_genes"])]

    eregulons_direct = work_dir / "eregulons_direct.tsv"
    run_step("eGRN (direct)", [
        "grn_inference", "eGRN",
        "--TF_to_gene_adj_fname", tf_to_gene_adj,
        "--region_to_gene_adj_fname", region_to_gene_adj,
        "--cistromes_fname", direct_cistromes,
        "--ranking_db_fname", cfg_path("motif_rankings_db"),
        "--eRegulon_out_fname", eregulons_direct,
        "--temp_dir", work_dir / "tmp",
        "--n_cpu", n_cpu,
    ] + egrn_extra_args)
    save_artifact(eregulons_direct, results_control_dir, "06a_eregulons_direct.tsv")

    eregulons_extended = work_dir / "eregulons_extended.tsv"
    run_step("eGRN (extended)", [
        "grn_inference", "eGRN",
        "--TF_to_gene_adj_fname", tf_to_gene_adj,
        "--region_to_gene_adj_fname", region_to_gene_adj,
        "--cistromes_fname", extended_cistromes,
        "--ranking_db_fname", cfg_path("motif_rankings_db"),
        "--eRegulon_out_fname", eregulons_extended,
        "--temp_dir", work_dir / "tmp",
        "--is_extended",
        "--n_cpu", n_cpu,
    ] + egrn_extra_args)
    save_artifact(eregulons_extended, results_control_dir, "06b_eregulons_extended.tsv")

    # --- Step 9: AUCell (direct + extended; each h5mu holds Gene_based + Region_based) ---
    auc_direct = work_dir / "auc_direct.h5mu"
    run_step("AUCell (direct)", [
        "grn_inference", "AUCell",
        "--eRegulon_fname", eregulons_direct,
        "--multiome_mudata_fname", multiome_mudata,
        "--aucell_out_fname", auc_direct,
        "--n_cpu", n_cpu,
    ])
    save_artifact(auc_direct, results_control_dir, "07a_auc_direct.h5mu")

    auc_extended = work_dir / "auc_extended.h5mu"
    run_step("AUCell (extended)", [
        "grn_inference", "AUCell",
        "--eRegulon_fname", eregulons_extended,
        "--multiome_mudata_fname", multiome_mudata,
        "--aucell_out_fname", auc_extended,
        "--n_cpu", n_cpu,
    ])
    save_artifact(auc_extended, results_control_dir, "07b_auc_extended.h5mu")

    # --- Step 10: final combined SCENIC+ MuData ---
    scplus_mudata = results_control_dir / "08_scplus_mudata.h5mu"
    run_step("create_scplus_mudata", [
        "grn_inference", "create_scplus_mudata",
        "--multiome_mudata_fname", multiome_mudata,
        "--e_regulon_auc_direct_mudata_fname", auc_direct,
        "--e_regulon_auc_extended_mudata_fname", auc_extended,
        "--e_regulon_metadata_direct_fname", eregulons_direct,
        "--e_regulon_metadata_extended_fname", eregulons_extended,
        "--out_file", scplus_mudata,
    ])
    logger.info("Pipeline complete. Artifacts saved under: %s", results_control_dir)


if __name__ == "__main__":
    main()
