#snakemake - TF-gene linking

import mudata
from grn_core_source.TF_to_gene import calculate_TFs_to_genes_relationships


mdata = mudata.read(str(snakemake.input.multiome_mudata))

with open(snakemake.input.tf_names) as f:
    tf_names = f.read().split("\n")
tf_names = [t for t in tf_names if t]  # drop empty trailing line

adj = calculate_TFs_to_genes_relationships(
    df_exp_mtx=mdata["scRNA"].to_df(),
    tf_names=tf_names,
    temp_dir=snakemake.params.temp_dir,
    method=snakemake.params.get("method", "GBM"),
    n_cpu=snakemake.threads,
    seed=snakemake.params.get("seed", 666),  # 666 is calculate_TFs_to_genes_relationships's own default
)
adj.to_csv(str(snakemake.output[0]), sep="\t", header=True, index=False)