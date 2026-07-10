import sys

import mudata
import pandas as pd
from grn_core_source.eregulon_enrichment import score_eRegulons

mudata.set_options(pull_on_update=False)


def _debug_mdata_dtypes(mdata: mudata.MuData, *, stream=sys.stderr) -> None:
    """Print exact dtypes for mdata.obs/var and each modality's obs/var."""

    def _print_index(label: str, index: pd.Index) -> None:
        print(f"  {label}.index: dtype={index.dtype!r} ({type(index.dtype).__name__})", file=stream)
        if hasattr(index, "array"):
            print(
                f"    index.array: type={type(index.array).__name__}, "
                f"dtype={getattr(index.array, 'dtype', 'n/a')!r}",
                file=stream,
            )

    def _print_df(label: str, df: pd.DataFrame) -> None:
        print(f"{label} ({len(df.columns)} columns, {len(df)} rows):", file=stream)
        _print_index(label, df.index)
        if df.columns.empty:
            print("  (no columns)", file=stream)
        else:
            for col in df.columns:
                print(f"  {label}['{col}']: dtype={df[col].dtype!r}", file=stream)

    print("=== mdata_AUC dtype debug ===", file=stream)
    _print_df("mdata.obs", mdata.obs)
    _print_df("mdata.var", mdata.var)
    for mod_name, ad in mdata.mod.items():
        print(f"--- modality: {mod_name} ---", file=stream)
        _print_df(f"mdata.mod['{mod_name}'].obs", ad.obs)
        _print_df(f"mdata.mod['{mod_name}'].var", ad.var)
    print("=== end dtype debug ===", file=stream)


def _object_index(index: pd.Index) -> pd.Index:
    # Round-trip through numpy so pandas does not recreate a pyarrow StringDtype index.
    return pd.Index(index.to_numpy().astype(str), dtype=object)


mdata_multiome = mudata.read(str(snakemake.input.multiome_mudata))
eRegulons = pd.read_table(str(snakemake.input.eregulons))

gene_region_AUC = score_eRegulons(
    eRegulons=eRegulons,
    gex_mtx=mdata_multiome["scRNA"].to_df(),
    acc_mtx=mdata_multiome["scATAC"].to_df(),
    n_cpu=1,
)

mdata_AUC = mudata.MuData({
    "Gene_based": mudata.AnnData(X=gene_region_AUC["Gene_based"]),
    "Region_based": mudata.AnnData(X=gene_region_AUC["Region_based"]),
})

# pull_on_update=False keeps top-level mdata.obs/var stale after modality fixes.
for ad in mdata_AUC.mod.values():
    ad.obs.index = _object_index(ad.obs.index)
    ad.var.index = _object_index(ad.var.index)

mdata_AUC.obs.index = _object_index(mdata_AUC.obs.index)
mdata_AUC.var.index = _object_index(mdata_AUC.var.index)

_debug_mdata_dtypes(mdata_AUC)

mdata_AUC.write_h5mu(str(snakemake.output[0]))
