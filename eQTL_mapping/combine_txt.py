#!/usr/bin/env python3
"""
Combine all TensorQTL nominal results into separate files per PCA iteration
"""
import pandas as pd
from pathlib import Path
import sys

# Configuration
BASE_DIR = "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
TENSOR_DIR   = Path(BASE_DIR) / "tensor"

PC_LABEL = "PC1-15"

SOURCES = [(TENSOR_DIR / "txt_files" / PC_LABEL, TENSOR_DIR / "combined_nominal" / PC_LABEL)]

print("Combining TensorQTL nominal results...")
total_processed = 0
total_failed    = 0

for input_dir, output_dir in SOURCES:
    print(f"\n{'='*60}")
    print(f"Processing: {input_dir}")
    print(f"{'='*60}")

    if not input_dir.exists():
        print(f"  WARNING: Directory not found: {input_dir}")
        continue

    output_dir.mkdir(parents=True, exist_ok=True)

    txt_files = sorted(input_dir.glob("*.txt"))
    if not txt_files:
        print(f"  WARNING: No txt files found in {input_dir}")
        continue

    print(f"Found {len(txt_files)} txt files")

    all_dfs  = []
    processed = 0
    failed    = 0

    for txt_file in txt_files:
        try:
            # Extract condition from filename
            condition = txt_file.stem.replace("_cis_nominal", "").replace("_cis", "")

            df = pd.read_csv(txt_file, sep='\t')
            df.insert(0, 'condition', condition)

            all_dfs.append(df)
            processed += 1

            if processed % 20 == 0:
                print(f"  Processed {processed}/{len(txt_files)} files...")

        except Exception as e:
            print(f"  ✗ Error with {txt_file.name}: {e}")
            failed += 1

    if not all_dfs:
        print(f"  WARNING: No dataframes to combine")
        total_failed += failed
        continue

    print(f"\n  Combining {len(all_dfs)} dataframes...")
    combined_df = pd.concat(all_dfs, ignore_index=True)
    print(f"  Total rows: {len(combined_df):,}")
    print(f"  Columns: {', '.join(combined_df.columns)}")

    output_file = output_dir / f"tensorqtl_nominal_{PC_LABEL}_combined.txt.gz"
    print(f"  Saving to {output_file.name}...")
    combined_df.to_csv(output_file, sep='\t', index=False, compression='gzip')

    file_size_mb = output_file.stat().st_size / (1024 * 1024)
    print(f"  File size: {file_size_mb:.1f} MB")
    print(f"  Summary: {processed} processed, {failed} failed")

    total_processed += processed
    total_failed    += failed

print(f"\n{'='*60}")
print(f"OVERALL SUMMARY")
print(f"Total files processed: {total_processed}")
print(f"Total files failed:    {total_failed}")
print(f"{'='*60}")
sys.exit(0 if total_failed == 0 else 1)