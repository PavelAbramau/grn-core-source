"""Snakemake script: region-gene linking (violet node 2)."""
import mudata
import pandas as pd
from grn_core_source.enhancer_to_gene import calculate_regions_to_genes_relationships

mdata = mudata.read(str(snakemake.input.multiome_mudata))
search_space = pd.read_table(str(snakemake.input.search_space))

adj = calculate_regions_to_genes_relationships(
    df_exp_mtx=mdata["scRNA"].to_df(),
    df_acc_mtx=mdata["scATAC"].to_df(),
    search_space=search_space,
    temp_dir=snakemake.params.temp_dir,
    mask_expr_dropout=snakemake.params.get("mask_expr_dropout", False),
    importance_scoring_method=snakemake.params.get("importance_scoring_method", "GBM"),
    correlation_scoring_method=snakemake.params.get("correlation_scoring_method", "SR"),
    n_cpu=snakemake.threads,
)
adj.to_csv(str(snakemake.output[0]), sep="\t", header=True, index=False)