"""Snakemake script: aggregate TF-region / cistrome building (violet node 3)."""
import mudata
from grn_core_source.data_wrangling.cistarget_wrangling import get_and_merge_cistromes

mdata = mudata.read(str(snakemake.input.multiome_mudata))
scplus_regions = set(mdata["scATAC"].var_names)

# paths_to_motif_enrichment_results takes a LIST -- cistarget result +
# dem result both go in, get_and_merge_cistromes reads/merges both internally
motif_enrichment_paths = list(snakemake.input.motif_enrichment_results)

direct_cistromes, extended_cistromes = get_and_merge_cistromes(
    paths_to_motif_enrichment_results=motif_enrichment_paths,
    scplus_regions=scplus_regions,
    direct_annotation=snakemake.params.get("direct_annotation", ["Direct_annot"]),
    extended_annotation=snakemake.params.get("extended_annotation", ["Orthology_annot"]),
)
direct_cistromes.write_h5ad(str(snakemake.output.direct))
extended_cistromes.write_h5ad(str(snakemake.output.extended))