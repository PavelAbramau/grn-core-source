# grn-core-source

Standalone extraction of SCENIC+'s GRN-inference core — TF-gene linking,
region-gene linking, GRN building (GSEA), and eRegulon AUC scoring — with
all preprocessing, motif enrichment, and export/plotting code removed.

Vendored from [aertslab/scenicplus](https://github.com/aertslab/scenicplus)
(GPL-3.0), pinned at `840dab8` (`v1.0a2-2-g840dab8`, 2026-01-16). See
`LICENSE` for the upstream SCENIC+ Academic Non-Commercial License.

Excludes: scRNA/scATAC preprocessing, pycisTarget motif enrichment, genome
annotation, and all export/plotting. See sibling repo `grn-core-wrapper`
for a thin wrapper around the installed `scenicplus` package instead.

## Setup

```bash
conda env create -f environment/environment.yml
conda activate grn_core_source
pip install -r environment/requirements.txt
pip install --no-build-isolation "pybedtools==0.9.1"
pip install -e .
```

Copy large binary fixtures from `grn-core-wrapper` (or regenerate via
`scenicplus-validation-harness/`):

```bash
cp ../grn-core-wrapper/data/fixtures/{combined_GEX_ACC_mudata.h5mu,cistromes_direct.h5ad,cistromes_extended.h5ad} data/fixtures/
```

## Pipeline

```mermaid
flowchart LR
    M["MuData\n(GEX+ACC)"] --> R1["TF-gene\nlinking"]
    M --> R2["Region-gene\nlinking"]
    R1 --> R3["GRN builder\n(direct/extended)"]
    R2 --> R3
    C["cistromes"] --> R3
    R3 --> R4["eRegulon AUC\nscoring"]
    M --> R4
    R4 --> O["AUCell_*.h5mu"]
```

| Output | Rule | Inputs |
|---|---|---|
| `results/tf_to_gene.tsv` | `tf_gene_linking` | MuData, `tf_names.txt` |
| `results/region_to_gene.tsv` | `region_gene_linking` | MuData, `search_space.tsv` |
| `results/eRegulons_{direct,extended}.tsv` | `grn_builder` | linking outputs + cistromes |
| `results/AUCell_{direct,extended}.h5mu` | `eregulon_auc` | MuData + eRegulons |

## Running

```bash
snakemake --snakefile workflow/Snakefile --cores 4 -p        # full pipeline
snakemake --snakefile workflow/Snakefile --cores 4 -n -p     # dry run
snakemake --snakefile workflow/Snakefile --cores 4 -p --forcerun eregulon_auc
```

## Testing

```bash
python tests/compare_to_control.py
```

Compares `results/*.tsv` against frozen ground-truth in `results_control/`
(same toy dataset, full unmodified SCENIC+ pipeline). AUCell `.h5mu` files
are too large to commit, so only the TSV outputs are checked.

## Layout

```
config/config.yaml       fixture paths, n_cpu
data/fixtures/            small fixtures committed; .h5mu/.h5ad gitignored
scripts/                  Snakemake driver scripts
src/grn_core_source/      vendored GRN-core library
workflow/Snakefile        4 rules: linking ×2, grn_builder, eregulon_auc
results_control/          frozen comparison TSVs
```
