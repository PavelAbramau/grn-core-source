# grn-core-source

Isolated, readable extraction of SCENIC+'s GRN-inference core: TF-gene
linking, region-gene linking, GRN building (GSEA approach), and eRegulon
AUC scoring — with all preprocessing (pycisTopic/pycisTarget), motif
enrichment, and downstream export/plotting code removed.

Source vendored and adapted from
[aertslab/scenicplus](https://github.com/aertslab/scenicplus)
(GPL-3.0), pinned at commit `840dab85de3044846234c157e327b6ea0290abfb`
(`v1.0a2-2-g840dab8`, 2026-01-16).
See LICENSE for the full SCENIC+ Academic Non-Commercial License text carried
over from upstream.

## What this repo excludes

- scRNA/scATAC preprocessing (Scanpy/Seurat, pycisTopic)
- Motif enrichment (pycisTarget: DEM, Homer, cistarget)
- Genome annotation / search-space download steps
- Loom/UCSC/Cytoscape export, all plotting

See `grn-core-wrapper` (sibling project) for a thinner wrapper that calls
the full installed `scenicplus` package instead of vendoring source.

## Known dependency fixes (numpy 2.0 compatibility)

This codebase predates numpy 2.0's removal of several deprecated aliases.
Patched in this repo:

- `scenicplus_class.py`: `numpy.lib.function_base.iterable` → `numpy.iterable`
- `utils.py`: `np.asfarray` → `np.asarray(..., dtype=float)`
- `grn_builder/gsea_approach.py`: monkeypatches `np.in1d = np.isin` at
  import time, since the installed `gseapy` version still calls the
  removed API internally (fix lives at module level, not the driver
  script, because joblib's default `loky` backend spawns fresh worker
  processes that re-import the module independently)

Also patched: `run_eregulon_auc.py` converts MuData `.obs`/`.var` **indices**
to plain numpy `object` dtype before `write_h5mu()` — with
`pull_on_update=False`, top-level `mdata.var.index` stays Arrow-backed even
after fixing modality indices, and pandas 2.x's Arrow string dtype has no
registered writer in this version of anndata.

## Setup

```bash
cd grn-core-source
conda env create -f environment/environment.yml
conda activate grn_core_source
pip install -r environment/requirements.txt
pip install --no-build-isolation "pybedtools==0.9.1"
pip install -e .
```

### Fixture files (not committed — large binaries)

Small text fixtures are committed under `data/fixtures/`. Copy the large
binary fixtures from the sibling `grn-core-wrapper` repo (or regenerate via
`scenicplus-validation-harness/`):

```bash
cp ../grn-core-wrapper/data/fixtures/combined_GEX_ACC_mudata.h5mu data/fixtures/
cp ../grn-core-wrapper/data/fixtures/cistromes_direct.h5ad data/fixtures/
cp ../grn-core-wrapper/data/fixtures/cistromes_extended.h5ad data/fixtures/
```

Required fixture paths (see `config/config.yaml`):

| File | Size (approx.) | Role |
|---|---|---|
| `data/fixtures/combined_GEX_ACC_mudata.h5mu` | ~10 MB | Multiome MuData (scRNA + scATAC) |
| `data/fixtures/tf_names.txt` | committed | TF name list |
| `data/fixtures/search_space.tsv` | committed | Region-to-gene search space |
| `data/fixtures/cistromes_direct.h5ad` | ~500 KB | Direct motif cistromes |
| `data/fixtures/cistromes_extended.h5ad` | ~500 KB | Extended motif cistromes |

## Running

All commands assume the repo root and an activated `grn_core_source` env.

### Full pipeline (all final outputs)

```bash
snakemake --snakefile workflow/Snakefile --cores 4
```

With printed shell commands (recommended):

```bash
snakemake --snakefile workflow/Snakefile --cores 4 -p
```

Dry run:

```bash
snakemake --snakefile workflow/Snakefile --cores 4 -n -p
```

### Run or rerun specific targets

```bash
# Only AUCell outputs (upstream rules run as needed)
snakemake --snakefile workflow/Snakefile --cores 4 -p \
  results/AUCell_direct.h5mu results/AUCell_extended.h5mu

# Force rerun of one rule
snakemake --snakefile workflow/Snakefile --cores 4 -p --forcerun eregulon_auc

# Individual steps
snakemake --snakefile workflow/Snakefile --cores 4 -p results/tf_to_gene.tsv
snakemake --snakefile workflow/Snakefile --cores 4 -p results/region_to_gene.tsv
snakemake --snakefile workflow/Snakefile --cores 4 -p results/eRegulons_direct.tsv
snakemake --snakefile workflow/Snakefile --cores 4 -p results/eRegulons_extended.tsv
snakemake --snakefile workflow/Snakefile --cores 4 -p results/AUCell_direct.h5mu
snakemake --snakefile workflow/Snakefile --cores 4 -p results/AUCell_extended.h5mu
```

### Troubleshooting

```bash
snakemake --snakefile workflow/Snakefile --cores 4 -n -q   # job summary
snakemake --snakefile workflow/Snakefile --unlock          # stale lock
snakemake --snakefile workflow/Snakefile --dag | dot -Tpng > workflow_dag.png
```

Thread count defaults to `n_cpu` in `config/config.yaml` (currently `4`).

## Pipeline inputs and outputs

```mermaid
flowchart TD
    subgraph fixtures["External inputs (data/fixtures/)"]
        M["combined_GEX_ACC_mudata.h5mu"]
        TF["tf_names.txt"]
        SS["search_space.tsv"]
        CD["cistromes_direct.h5ad"]
        CE["cistromes_extended.h5ad"]
    end

    subgraph step1["Step 1 — linking (parallel)"]
        R1["tf_gene_linking"]
        R2["region_gene_linking"]
    end

    subgraph step2["Step 2 — GRN builder"]
        R3D["grn_builder (direct)"]
        R3E["grn_builder (extended)"]
    end

    subgraph step3["Step 3 — AUCell scoring"]
        R4D["eregulon_auc (direct)"]
        R4E["eregulon_auc (extended)"]
    end

    M --> R1
    TF --> R1
    M --> R2
    SS --> R2

    R1 --> O1["results/tf_to_gene.tsv"]
    R2 --> O2["results/region_to_gene.tsv"]

    O1 --> R3D
    O2 --> R3D
    CD --> R3D
    O1 --> R3E
    O2 --> R3E
    CE --> R3E

    R3D --> O3D["results/eRegulons_direct.tsv"]
    R3E --> O3E["results/eRegulons_extended.tsv"]

    M --> R4D
    O3D --> R4D
    M --> R4E
    O3E --> R4E

    R4D --> O4D["results/AUCell_direct.h5mu"]
    R4E --> O4E["results/AUCell_extended.h5mu"]
```

| Output | Rule | Script | Inputs |
|---|---|---|---|
| `results/tf_to_gene.tsv` | `tf_gene_linking` | `scripts/run_tf_to_gene.py` | `combined_GEX_ACC_mudata.h5mu`, `tf_names.txt` |
| `results/region_to_gene.tsv` | `region_gene_linking` | `scripts/run_region_to_gene.py` | `combined_GEX_ACC_mudata.h5mu`, `search_space.tsv` |
| `results/eRegulons_direct.tsv` | `grn_builder` | `scripts/run_grn_builder.py` | `tf_to_gene.tsv`, `region_to_gene.tsv`, `cistromes_direct.h5ad` |
| `results/eRegulons_extended.tsv` | `grn_builder` | `scripts/run_grn_builder.py` | `tf_to_gene.tsv`, `region_to_gene.tsv`, `cistromes_extended.h5ad` |
| `results/AUCell_direct.h5mu` | `eregulon_auc` | `scripts/run_eregulon_auc.py` | `combined_GEX_ACC_mudata.h5mu`, `eRegulons_direct.tsv` |
| `results/AUCell_extended.h5mu` | `eregulon_auc` | `scripts/run_eregulon_auc.py` | `combined_GEX_ACC_mudata.h5mu`, `eRegulons_extended.tsv` |

`rule all` completes when all four final targets exist (both eRegulon tables
and both AUCell `.h5mu` files). Linking outputs are intermediate but required
upstream.

Scratch directory: `results/tmp/` (gitignored).

## Testing against control

```bash
snakemake --snakefile workflow/Snakefile --cores 4
python tests/compare_to_control.py
```

Compares `results/*.tsv` against frozen ground-truth from the full,
unmodified SCENIC+ Snakemake pipeline (same toy dataset), committed in
`results_control/`. AUCell `.h5mu` control files are not committed (too
large); comparison covers TF-gene, region-gene, and eRegulon tables.

## Layout

```
grn-core-source/
  config/config.yaml           # fixture paths, n_cpu
  data/fixtures/               # small text fixtures committed; .h5mu/.h5ad gitignored
  docs/architecture.md         # stage diagram
  environment/                 # conda + pip deps
  results/                     # pipeline output (gitignored, regenerable)
  results_control/             # frozen comparison TSVs (committed)
  scripts/                     # Snakemake driver scripts
  src/grn_core_source/         # vendored GRN-core library
  tests/compare_to_control.py
  workflow/Snakefile           # 4 rules: linking ×2, grn_builder, eregulon_auc
```

## Git hygiene

`.gitignore` excludes regenerable/large artifacts:

- `results/` — all pipeline outputs
- `.snakemake/` — Snakemake metadata and logs
- `data/fixtures/*.h5mu`, `data/fixtures/*.h5ad` — large binary fixtures
- `*.feather`, `data/raw/`, `results/tmp/`, `results_control/_work/`

Initial commit (run from the repo root — **not** from `grn-core-wrapper/`):

```bash
cd /Users/pavelabramau/Documents/grn-core-source-scenicplus/grn-core-source

# First time only
git init -b main

# Stage everything except .gitignore exclusions; use `git add -A` so zsh globs
# like results_control/*.txt do not fail when a pattern has no matches.
git add -A
git status   # confirm no results/, .snakemake/, or *.h5mu are staged

git commit -m "Initial commit: vendored GRN-core with Snakemake pipeline."
```

Add GitHub remote and push:

```bash
git remote add origin git@github.com:YOUR_USER/grn-core-source.git
git push -u origin main
```
