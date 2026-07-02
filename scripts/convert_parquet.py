#!/usr/bin/env python3
"""
Convert TensorQTL cis_nominal parquet files to tab-delimited text files
Handles chromosome-chunked outputs
"""
import pandas as pd
from pathlib import Path
import sys

# Configuration
BASE_DIR = "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
TENSOR_DIR   = Path(BASE_DIR) / "tensor"

# SV iteration label
PC_LABEL = "PC1-15"

# Define sources: (input_dir, output_dir)
SOURCES = [(TENSOR_DIR   / PC_LABEL, TENSOR_DIR   / "txt_files" / PC_LABEL)]

print("Converting parquet files to txt...")
total_converted = 0
total_failed    = 0

for input_dir, output_dir in SOURCES:
    print(f"\n{'='*60}")
    print(f"Processing: {input_dir}")
    print(f"{'='*60}")

    if not input_dir.exists():
        print(f"  WARNING: Directory not found: {input_dir}")
        continue

    output_dir.mkdir(parents=True, exist_ok=True)

    parquet_files = sorted(input_dir.glob("*.parquet"))
    if not parquet_files:
        print(f"  WARNING: No parquet files found in {input_dir}")
        continue

    print(f"Found {len(parquet_files)} parquet files")

    # Pattern: EtOH_T24_chr1.cis_qtl_pairs.1.parquet
    from collections import defaultdict
    condition_files = defaultdict(list)
    for f in parquet_files:
        # Extract condition by stripping _chrN_cis suffix
        # e.g. EtOH_T24_chr1 -> EtOH_T24
        condition = "_".join(f.name.split("_chr")[0].split("_"))
        condition_files[condition].append(f)

    for condition, files in sorted(condition_files.items()):
        try:
            txt_file = output_dir / f"{condition}_cis_nominal.txt"
            # Sort by chromosome number from end of filename e.g. .2.parquet
            dfs = []
            for f in sorted(files, key=lambda x: int(x.suffixes[-2].strip("."))):
                dfs.append(pd.read_parquet(f))
            df = pd.concat(dfs, ignore_index=True)
            df.to_csv(txt_file, sep='\t', index=False)
            print(f"  ✓ {condition}: {len(files)} chr files, {len(df):,} rows -> {txt_file.name}")
            total_converted += 1
        except Exception as e:
            print(f"  ✗ {condition}: {e}")
            total_failed += 1

print(f"\n{'='*60}")
print(f"OVERALL SUMMARY")
print(f"Total converted: {total_converted}")
print(f"Total failed:    {total_failed}")
print(f"{'='*60}")
sys.exit(0 if total_failed == 0 else 1)
