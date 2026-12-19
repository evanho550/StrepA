#!/usr/bin/env python3
"""
mask_invalid_chars.py

Scans per-cluster alignment files and replaces any characters that Gubbins
does not accept (anything outside ACGTNacgtn-) with 'N'. Reports which
isolates and files were affected.

Rewrites files in-place. Run this before (re)submitting Gubbins jobs.

Usage:
    python mask_invalid_chars.py --indir /path/to/gubbins_results/all_core_genes
    python mask_invalid_chars.py --indir /path/to/gubbins_results/corekaburra_only_genes

    # Dry run (report only, don't modify files):
    python mask_invalid_chars.py --indir /path/to/dir --dry-run
"""

import argparse
import os
import re
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq

ALLOWED = set("ACGTNacgtn-")
INVALID_RE = re.compile(r"[^ACGTNacgtn\-]")


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--indir", required=True,
                   help="Directory containing gubbins_input_cluster_N.aln files")
    p.add_argument("--dry-run", action="store_true",
                   help="Report issues without modifying any files")
    return p.parse_args()


def mask_sequence(seq_str):
    """Replace all non-ACGTNacgtn- characters with N. Returns (masked_str, count)."""
    masked = INVALID_RE.sub("N", seq_str)
    count = sum(1 for a, b in zip(seq_str, masked) if a != b)
    return masked, count


def process_file(filepath, dry_run):
    records = list(SeqIO.parse(filepath, "fasta"))
    modified = False
    file_report = []

    new_records = []
    for rec in records:
        seq_str = str(rec.seq)
        masked, count = mask_sequence(seq_str)
        if count > 0:
            file_report.append(
                f"    {rec.id}: {count} character(s) masked"
            )
            modified = True
            if not dry_run:
                rec = SeqRecord(Seq(masked), id=rec.id,
                                description=rec.description)
        new_records.append(rec)

    if modified:
        tag = "[DRY RUN] " if dry_run else ""
        print(f"{tag}Modified: {os.path.basename(filepath)}")
        for line in file_report:
            print(line)
        if not dry_run:
            SeqIO.write(new_records, filepath, "fasta")
    
    return modified


def main():
    args = parse_args()

    # Only match true cluster input files, not Gubbins intermediates
    aln_files = sorted(
        os.path.join(args.indir, f)
        for f in os.listdir(args.indir)
        if re.fullmatch(r"gubbins_input_cluster_\d+\.aln", f)
    )

    if not aln_files:
        print(f"[ERROR] No gubbins_input_cluster_N.aln files found in {args.indir}")
        return

    print(f"[INFO] Scanning {len(aln_files)} alignment file(s) in {args.indir}")
    if args.dry_run:
        print("[INFO] Dry run — no files will be modified\n")

    modified_count = 0
    for filepath in aln_files:
        if process_file(filepath, args.dry_run):
            modified_count += 1

    print()
    if modified_count == 0:
        print("[DONE] No invalid characters found — all alignments are clean.")
    elif args.dry_run:
        print(f"[DONE] {modified_count} file(s) would be modified (dry run).")
    else:
        print(f"[DONE] {modified_count} file(s) modified in-place.")


if __name__ == "__main__":
    main()
