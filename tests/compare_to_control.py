#!/usr/bin/env python
"""Compare this repo's Snakemake outputs against frozen control files.

Control files in ``results_control/`` were produced by the full, unmodified
SCENIC+ Snakemake pipeline (Phase 1) on the same toy dataset. Prints a full
diff on any mismatch.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
RESULTS = REPO_ROOT / "results"
CONTROL = REPO_ROOT / "results_control"

TSV_PAIRS = [
    (
        "tf_to_gene",
        RESULTS / "tf_to_gene.tsv",
        CONTROL / "snakemake_04_tf_to_gene_adjacencies.tsv",
    ),
    (
        "region_to_gene",
        RESULTS / "region_to_gene.tsv",
        CONTROL / "snakemake_05_region_to_gene_adjacencies.tsv",
    ),
    (
        "eRegulons direct",
        RESULTS / "eRegulons_direct.tsv",
        CONTROL / "snakemake_09a_eregulons_direct.tsv",
    ),
    (
        "eRegulons extended",
        RESULTS / "eRegulons_extended.tsv",
        CONTROL / "snakemake_09b_eregulons_extended.tsv",
    ),
]

failures: list[str] = []


def fail(msg: str) -> None:
    failures.append(msg)
    print(f"[FAIL] {msg}")


def ok(msg: str) -> None:
    print(f"[OK]   {msg}")


def compare_tsv(label: str, test_path: Path, control_path: Path) -> None:
    print(f"\n=== {label} ===")
    print(f"  test:    {test_path}")
    print(f"  control: {control_path}")

    test_df = pd.read_csv(test_path, sep="\t")
    control_df = pd.read_csv(control_path, sep="\t")

    if list(test_df.columns) != list(control_df.columns):
        fail(
            f"{label}: column sets differ.\n"
            f"    test:    {list(test_df.columns)}\n"
            f"    control: {list(control_df.columns)}"
        )
    else:
        ok(f"{label}: same columns ({len(test_df.columns)})")

    if len(test_df) != len(control_df):
        fail(f"{label}: row count differs: test={len(test_df)} control={len(control_df)}")
    else:
        ok(f"{label}: same row count ({len(test_df)})")

    common_cols = [c for c in test_df.columns if c in control_df.columns]
    if common_cols:
        t = test_df[common_cols].sort_values(by=common_cols).reset_index(drop=True)
        c = control_df[common_cols].sort_values(by=common_cols).reset_index(drop=True)
        if not t.equals(c):
            diff = t.compare(c)
            fail(f"{label}: table content differs.\n{diff.head(20)}")
        else:
            ok(f"{label}: table content identical")


def main() -> int:
    for _, test_path, control_path in TSV_PAIRS:
        for path in (test_path, control_path):
            if not path.exists():
                print(f"[FAIL] missing file: {path}")
                return 1

    for label, test_path, control_path in TSV_PAIRS:
        compare_tsv(label, test_path, control_path)

    print("\n" + "=" * 70)
    if failures:
        print(f"RESULT: FAIL -- {len(failures)} mismatch(es) found (see [FAIL] lines above)")
        return 1
    print("RESULT: PASS -- pipeline outputs match committed control files")
    return 0


if __name__ == "__main__":
    sys.exit(main())
