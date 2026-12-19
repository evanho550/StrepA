#!/usr/bin/env python3
"""
subset_alignment_by_cluster.py

Reads fastBAPS cluster assignments (columns: isolate, cluster) and a full
core genome alignment FASTA, then writes one per-cluster alignment to the
specified output directory.

Usage:
    python subset_alignment_by_cluster.py \
        --alignment /path/to/alignment.fasta \
        --clusters  /path/to/fastbaps_clusters.csv \
        --outdir    /path/to/gubbins_results/all_core_genes \
        [--min-taxa 4]

Output files are named:  gubbins_input_cluster_N.aln
At the end of the run, the script prints the suggested --array range
to paste directly into your sbatch command.
"""

import argparse
import os
import sys
from collections import defaultdict
from Bio import SeqIO
import pandas as pd


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--alignment", required=True,
                   help="Core genome alignment FASTA")
    p.add_argument("--clusters",  required=True,
                   help="fastbaps_clusters.csv (columns: isolate, cluster)")
    p.add_argument("--outdir",    required=True,
                   help="Output directory for per-cluster .aln files")
    p.add_argument("--min-taxa",  type=int, default=4,
                   help="Skip clusters with fewer sequences than this (default: 4)")
    return p.parse_args()


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    # ── Load cluster assignments ──────────────────────────────────────────────
    df = pd.read_csv(args.clusters)

    # Normalise column names in case of surrounding whitespace or quotes
    df.columns = [c.strip().strip('"').lower() for c in df.columns]

    if "isolate" not in df.columns or "cluster" not in df.columns:
        print(f"[ERROR] Expected columns 'isolate' and 'cluster'. "
              f"Found: {list(df.columns)}")
        sys.exit(1)

    # Build cluster_id (as string) → [isolate] map
    cluster_map = defaultdict(list)
    for _, row in df.iterrows():
        cid = str(int(row["cluster"]))
        cluster_map[cid].append(str(row["isolate"]).strip())

    print(f"[INFO] {len(df)} isolates across {len(cluster_map)} clusters "
          f"loaded from {args.clusters}")

    # ── Load full alignment ───────────────────────────────────────────────────
    print(f"[INFO] Loading alignment: {args.alignment}")
    print(f"       (This may take a moment for large alignments...)")
    all_seqs = SeqIO.to_dict(SeqIO.parse(args.alignment, "fasta"))
    print(f"[INFO] Loaded {len(all_seqs)} sequences from alignment")

    # ── Write per-cluster alignments ─────────────────────────────────────────
    written_ids  = []
    skipped_ids  = []
    missing_total = 0

    for cluster_id in sorted(cluster_map.keys(), key=lambda x: int(x)):
        isolates = cluster_map[cluster_id]
        records  = []
        missing  = []

        for iso in isolates:
            if iso in all_seqs:
                records.append(all_seqs[iso])
            else:
                missing.append(iso)

        if missing:
            print(f"[WARN]  Cluster {cluster_id}: {len(missing)} isolate(s) not "
                  f"found in alignment — {missing}")
            missing_total += len(missing)

        if len(records) < args.min_taxa:
            print(f"[SKIP]  Cluster {cluster_id}: only {len(records)} sequence(s) "
                  f"(< {args.min_taxa} minimum). Skipping.")
            skipped_ids.append(int(cluster_id))
            continue

        out_file = os.path.join(
            args.outdir, f"gubbins_input_cluster_{cluster_id}.aln"
        )
        SeqIO.write(records, out_file, "fasta")
        print(f"[INFO]  Cluster {cluster_id}: {len(records)} sequences → "
              f"{os.path.basename(out_file)}")
        written_ids.append(int(cluster_id))

    # ── Summary ───────────────────────────────────────────────────────────────
    print()
    print(f"[DONE] Wrote {len(written_ids)} alignment(s), "
          f"skipped {len(skipped_ids)}.")
    if missing_total:
        print(f"[WARN] {missing_total} isolate(s) total not found in alignment.")
    if skipped_ids:
        print(f"       Skipped cluster IDs (too few taxa): {skipped_ids}")

    # Print the --array value to paste directly into sbatch
    if written_ids:
        lo, hi = min(written_ids), max(written_ids)
        if set(written_ids) == set(range(lo, hi + 1)):
            array_str = f"{lo}-{hi}"
        else:
            # Non-contiguous: print explicit comma-separated list
            array_str = ",".join(str(i) for i in sorted(written_ids))
        print()
        print("=" * 60)
        print(f"  SLURM --array value for sbatch:")
        print(f"  --array={array_str}")
        print("=" * 60)


if __name__ == "__main__":
    main()
