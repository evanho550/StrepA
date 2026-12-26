#!/usr/bin/env python3
"""
ambiguous_base_filter.py

Step 0 of the GenomegaMap selection analysis pipeline.

Purpose:
    Scan gene alignments for sequences containing disallowed nucleotide
    characters (anything outside ACGTNacgtn-, matching the same allowed-
    character policy used for Gubbins input), remove those sequences from
    each alignment, and write out:
        1. Cleaned alignments (disallowed sequences removed)
        2. A diagnostic summary report (one row per alignment)
        3. A detailed per-sequence removal log (for traceability)

    This replaces/broadens the old run's N-only filter
    (ambiguous_codon_summary_detailed.py), to stay consistent with the
    allowed-character policy used elsewhere in the project (Gubbins).

Usage:
    python ambiguous_base_filter.py \
        --input_dir genomegamap_gene_alignments \
        --output_dir ambiguous_base_filtering/cleaned_alignments \
        --summary_csv ambiguous_base_filtering/ambiguous_base_summary_report.csv \
        --removed_log ambiguous_base_filtering/removed_sequences_log.txt

Notes:
    - Allowed characters: A, C, G, T, N, a, c, g, t, n, - (matches Gubbins'
      "only ACGTNacgtn- are permitted" policy).
    - A sequence is removed in its ENTIRETY if it contains even one
      disallowed character (same approach the old run used for N).
    - Alignments where ALL sequences get removed will produce an empty
      output file and are flagged separately in the printed summary --
      these likely need to be excluded entirely downstream.
    - Check --extensions matches your actual alignment file naming
      convention before running on the full dataset (defaults cover the
      common cases, but worth a quick `ls` check first).
"""

import argparse
import csv
from pathlib import Path

ALLOWED_CHARS = set("ACGTNacgtn-")


def read_fasta(file_path):
    """Yield (header, sequence) tuples from a FASTA file."""
    header = None
    seq_chunks = []
    with open(file_path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq_chunks)
                header = line
                seq_chunks = []
            else:
                seq_chunks.append(line)
        if header is not None:
            yield header, "".join(seq_chunks)


def find_disallowed_chars(seq):
    """Return a sorted list of unique disallowed characters found in seq."""
    return sorted(set(seq) - ALLOWED_CHARS)


def process_alignment(file_path, output_dir, removed_log_handle):
    total_seqs = 0
    removed_seqs = 0
    total_disallowed_chars = 0
    kept_records = []

    for header, seq in read_fasta(file_path):
        total_seqs += 1
        disallowed = find_disallowed_chars(seq)
        if disallowed:
            removed_seqs += 1
            char_count = sum(seq.count(c) for c in disallowed)
            total_disallowed_chars += char_count
            removed_log_handle.write(
                f"{file_path.name}\t{header.lstrip('>')}\t"
                f"disallowed_chars={','.join(disallowed)}\tcount={char_count}\n"
            )
        else:
            kept_records.append((header, seq))

    # Write cleaned alignment (even if empty, so the gap is explicit downstream)
    output_path = output_dir / file_path.name
    with open(output_path, "w") as out_f:
        for header, seq in kept_records:
            out_f.write(f"{header}\n{seq}\n")

    return {
        "File": file_path.name,
        "TotalSequencesOriginal": total_seqs,
        "SequencesRemoved": removed_seqs,
        "SequencesRemaining": len(kept_records),
        "TotalDisallowedCharacters": total_disallowed_chars,
        "PercentSequencesRemoved": round(100 * removed_seqs / total_seqs, 2) if total_seqs else 0,
    }


def main():
    parser = argparse.ArgumentParser(
        description="Filter gene alignments for disallowed nucleotide characters."
    )
    parser.add_argument("--input_dir", required=True, help="Directory containing raw gene alignments")
    parser.add_argument("--output_dir", required=True, help="Directory to write cleaned alignments")
    parser.add_argument("--summary_csv", required=True, help="Path to write the summary CSV report")
    parser.add_argument("--removed_log", required=True, help="Path to write the per-sequence removal log")
    parser.add_argument(
        "--extensions",
        nargs="+",
        default=["*.fas", "*.fasta", "*.aln.fas", "*.aln.fasta"],
        help="Glob patterns for alignment files to process (check this matches your file naming first)",
    )
    args = parser.parse_args()

    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    summary_csv = Path(args.summary_csv)
    removed_log_path = Path(args.removed_log)

    output_dir.mkdir(parents=True, exist_ok=True)
    summary_csv.parent.mkdir(parents=True, exist_ok=True)
    removed_log_path.parent.mkdir(parents=True, exist_ok=True)

    # Collect files, avoiding double-counting if multiple patterns match the same file
    files = sorted(set(f for ext in args.extensions for f in input_dir.glob(ext)))

    if not files:
        print(f"No alignment files found in {input_dir} matching {args.extensions}")
        print("Check the --extensions argument matches your actual file naming convention.")
        return

    results = []
    with open(removed_log_path, "w") as removed_log_handle:
        removed_log_handle.write("AlignmentFile\tSequenceHeader\tDisallowedChars\tCount\n")
        for file_path in files:
            result = process_alignment(file_path, output_dir, removed_log_handle)
            results.append(result)

    # Sort by SequencesRemoved descending, most-affected alignments first
    results.sort(key=lambda r: r["SequencesRemoved"], reverse=True)

    with open(summary_csv, "w", newline="") as csv_f:
        fieldnames = [
            "File",
            "TotalSequencesOriginal",
            "SequencesRemoved",
            "SequencesRemaining",
            "TotalDisallowedCharacters",
            "PercentSequencesRemoved",
        ]
        writer = csv.DictWriter(csv_f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(results)

    # Flag alignments where ALL sequences were removed (now empty) -- these need attention
    emptied = [r["File"] for r in results if r["SequencesRemaining"] == 0 and r["TotalSequencesOriginal"] > 0]

    total_files = len(results)
    total_removed = sum(r["SequencesRemoved"] for r in results)
    max_removed = max((r["SequencesRemoved"] for r in results), default=0)

    print(f"Processed {total_files} alignments.")
    print(f"Total sequences removed across all alignments: {total_removed}")
    print(f"Max sequences removed from a single alignment: {max_removed}")
    if emptied:
        print(f"\nWARNING: {len(emptied)} alignment(s) had ALL sequences removed (now empty):")
        for fname in emptied:
            print(f"  - {fname}")
        print("These will likely need to be excluded entirely downstream (e.g. at the Step 2 sequence-count filter).")
    print(f"\nSummary report: {summary_csv}")
    print(f"Per-sequence removal log: {removed_log_path}")


if __name__ == "__main__":
    main()
