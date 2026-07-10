"""Snakemake script: GRN builder (violet node 4). Run once for direct, once for extended."""


import anndata
import pandas as pd
from grn_core_source.grn_builder.gsea_approach import build_grn

is_extended = snakemake.wildcards.variant == "extended"

tf_to_gene = pd.read_table(str(snakemake.input.tf_to_gene))
region_to_gene = pd.read_table(str(snakemake.input.region_to_gene))
cistromes = anndata.read_h5ad(str(snakemake.input.cistromes))

eRegulons = build_grn(
    tf_to_gene=tf_to_gene,
    region_to_gene=region_to_gene,
    cistromes=cistromes,
    is_extended=is_extended,
    temp_dir=snakemake.params.temp_dir,
    order_regions_to_genes_by="importance",
    order_TFs_to_genes_by="importance",
    gsea_n_perm=1000,
    quantiles=(0.85, 0.90),
    top_n_regionTogenes_per_gene=(5, 10, 15),
    top_n_regionTogenes_per_region=(),
    binarize_using_basc=False,
    min_regions_per_gene=0,
    rho_dichotomize_tf2g=True,
    rho_dichotomize_r2g=True,
    rho_dichotomize_eregulon=True,
    keep_only_activating=False,
    rho_threshold=snakemake.params.get("rho_threshold", 0.03),  # confirm real default in gsea_approach.py -- RHO_THRESHOLD constant
    NES_thr=0,
    adj_pval_thr=1,
    min_target_genes=5,
    n_cpu=snakemake.threads,
    merge_eRegulons=True,
    disable_tqdm=False,
    seed=555,
)

# _format_egrns is a private helper (commands.py's own, not in our copied files) --
# reimplemented here since it's short and we need it for output parity with results_control/
REGION_TO_GENE_COLUMNS = ["Region", "Gene", "importance", "rho", "importance_x_rho", "importance_x_abs_rho"]
formatted = []
for ereg in eRegulons:
    r2g = pd.DataFrame(ereg.regions2genes, columns=REGION_TO_GENE_COLUMNS)
    n_regions = len(set(r2g["Region"]))
    n_genes = len(set(r2g["Gene"]))
    name = ereg.transcription_factor + "_" + ("extended" if is_extended else "direct") + "_" + \
        ("+" if "positive tf2g" in ereg.context else "-") + "/" + \
        ("+" if "positive r2g" in ereg.context else "-")
    r2g["TF"] = ereg.transcription_factor
    r2g["is_extended"] = is_extended
    r2g["eRegulon_name"] = name
    r2g["Gene_signature_name"] = f"{name}_({n_genes}g)"
    r2g["Region_signature_name"] = f"{name}_({n_regions}r)"
    formatted.append(r2g)

eRegulon_metadata = pd.concat(formatted)
eRegulon_metadata = eRegulon_metadata.merge(
    right=tf_to_gene.rename({"target": "Gene"}, axis=1),
    how="left", on=["TF", "Gene"], suffixes=["_R2G", "_TF2G"],
)
# NB: real infer_grn also runs calculate_triplet_score() on this before saving --
# that requires ranking_db_fname (cistarget feather) and lives in triplet_score.py,
# which we did NOT copy (it's a downstream annotation step, not core GRN inference).
# results_control/'s eRegulons tables WILL have triplet-score columns ours won't --
# expect and account for this specific, known column-set difference in compare_to_control.py.
eRegulon_metadata.to_csv(str(snakemake.output[0]), sep="\t", header=True, index=False)