import argparse
import csv
from pathlib import Path
from Bio import SeqIO

STOP_CODONS = {"TAA", "TAG", "TGA"}
VALID_BASES = {"A", "C", "G", "T", "-"}


def clean_sequence(seq):
    return "".join(seq.split()).upper()


def is_refound(seq_id):
    return "_refound_" in seq_id


def has_internal_stop(seq):
    codons = [seq[i:i + 3] for i in range(0, len(seq), 3)]
    for i, codon in enumerate(codons[:-1]):  # exclude final codon
        if codon in STOP_CODONS:
            return True, i + 1, codon
    return False, None, None


def has_invalid_triplet(seq):
    for i in range(0, len(seq), 3):
        triplet = seq[i:i + 3]
        if len(triplet) != 3:
            return True, i + 1, triplet
        if not all(base in VALID_BASES for base in triplet):
            return True, i + 1, triplet
    return False, None, None


def process_file(fasta_path):
    cleaned = []
    removed = []  # list of dicts, one per removed sequence, for structured CSV logging
    reason_counts = {
        "ambiguous_base_N": 0,
        "length_not_div_by_3": 0,
        "internal_stop_codon": 0,
        "invalid_triplet": 0,
    }
    refound_reason_counts = {
        "ambiguous_base_N": 0,
        "length_not_div_by_3": 0,
        "internal_stop_codon": 0,
        "invalid_triplet": 0,
    }
    total_input = 0
    total_refound_input = 0

    for record in SeqIO.parse(fasta_path, "fasta"):
        total_input += 1
        seq_id = record.id
        refound = is_refound(seq_id)
        if refound:
            total_refound_input += 1

        seq = clean_sequence(str(record.seq))

        if "N" in seq:
            reason_counts["ambiguous_base_N"] += 1
            if refound:
                refound_reason_counts["ambiguous_base_N"] += 1
            removed.append({
                "SequenceID": seq_id,
                "IsRefound": refound,
                "RemovalReason": "ambiguous_base_N",
                "Detail": "ambiguous base (N)",
                "CodonIndex": "",
                "Codon": "",
            })
            continue

        if len(seq) % 3 != 0:
            reason_counts["length_not_div_by_3"] += 1
            if refound:
                refound_reason_counts["length_not_div_by_3"] += 1
            removed.append({
                "SequenceID": seq_id,
                "IsRefound": refound,
                "RemovalReason": "length_not_div_by_3",
                "Detail": "length not divisible by 3",
                "CodonIndex": "",
                "Codon": "",
            })
            continue

        stop, codon_index, codon = has_internal_stop(seq)
        if stop:
            reason_counts["internal_stop_codon"] += 1
            if refound:
                refound_reason_counts["internal_stop_codon"] += 1
            removed.append({
                "SequenceID": seq_id,
                "IsRefound": refound,
                "RemovalReason": "internal_stop_codon",
                "Detail": f"internal STOP codon ({codon}) at codon {codon_index}",
                "CodonIndex": codon_index,
                "Codon": codon,
            })
            continue

        bad, bad_index, bad_triplet = has_invalid_triplet(seq)
        if bad:
            reason_counts["invalid_triplet"] += 1
            if refound:
                refound_reason_counts["invalid_triplet"] += 1
            removed.append({
                "SequenceID": seq_id,
                "IsRefound": refound,
                "RemovalReason": "invalid_triplet",
                "Detail": f"invalid triplet ({bad_triplet}) at codon {bad_index}",
                "CodonIndex": bad_index,
                "Codon": bad_triplet,
            })
            continue

        # NOTE: previous version unconditionally trimmed the final codon here,
        # assuming the alignment ended in a stop codon. That assumption was false:
        # the ref-guided back-alignment step never appended the stop codon in the
        # first place (lost upstream when MAFFT dropped the trailing "*" during
        # protein alignment), so the "last codon" here is always real coding
        # sequence. GenomegaMap expects stop codons excluded/absent, which is
        # already true at this point -- no trimming needed or correct to do.

        # Clean header down to just the accession/ID
        record.id = record.id.split()[0]
        record.description = record.id
        cleaned.append(record)

    return cleaned, removed, reason_counts, refound_reason_counts, total_input, total_refound_input


def main():
    parser = argparse.ArgumentParser(description="Step 1: preprocess gene alignments for GenomegaMap.")
    parser.add_argument("--input_dir", required=True, help="Directory of Step 0 output alignments")
    parser.add_argument("--output_dir", required=True, help="Directory to write cleaned alignments")
    parser.add_argument("--log_file", required=True, help="Path to write the detailed per-sequence removal log")
    parser.add_argument("--summary_csv", required=True, help="Path to write the per-file summary CSV")
    parser.add_argument("--removed_csv", required=True,
                         help="Path to write the per-sequence removal CSV (structured, includes refound flag)")
    parser.add_argument(
        "--extensions",
        nargs="+",
        default=["*.fasta", "*.aln.fas", "*.aln.fasta", "*.fas"],
        help="Glob patterns for alignment files to process (check this matches your file naming first)",
    )
    args = parser.parse_args()

    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    log_file = Path(args.log_file)
    summary_csv = Path(args.summary_csv)
    removed_csv = Path(args.removed_csv)

    output_dir.mkdir(parents=True, exist_ok=True)
    log_file.parent.mkdir(parents=True, exist_ok=True)
    summary_csv.parent.mkdir(parents=True, exist_ok=True)
    removed_csv.parent.mkdir(parents=True, exist_ok=True)

    files = sorted(set(f for ext in args.extensions for f in input_dir.glob(ext)))
    if not files:
        print(f"No alignment files found in {input_dir} matching {args.extensions}")
        print("Check the --extensions argument matches your actual file naming convention.")
        return

    log_lines = []
    summary_rows = []
    all_removed_rows = []  # for the structured per-sequence CSV, across all files

    for fasta in files:
        print(f"Processing {fasta.name}...")
        (cleaned_records, removed_records, reason_counts,
         refound_reason_counts, total_input, total_refound_input) = process_file(fasta)

        # Output filename: normalize to .cleaned.fas regardless of input extension
        out_name = fasta.name
        for suffix in (".aln.fasta", ".aln.fas", ".fasta", ".fas"):
            if out_name.endswith(suffix):
                out_name = out_name[: -len(suffix)] + ".cleaned.fas"
                break
        out_path = output_dir / out_name
        SeqIO.write(cleaned_records, out_path, "fasta")

        total_removed = sum(reason_counts.values())
        total_refound_removed = sum(refound_reason_counts.values())

        summary_rows.append({
            "File": fasta.name,
            "TotalSequencesInput": total_input,
            "TotalRefoundInput": total_refound_input,
            "Removed_AmbiguousBase_N": reason_counts["ambiguous_base_N"],
            "Removed_LengthNotDivBy3": reason_counts["length_not_div_by_3"],
            "Removed_InternalStopCodon": reason_counts["internal_stop_codon"],
            "Removed_InvalidTriplet": reason_counts["invalid_triplet"],
            "TotalRemoved": total_removed,
            "TotalRefoundRemoved": total_refound_removed,
            "Refound_InternalStopCodon": refound_reason_counts["internal_stop_codon"],
            "SequencesRemaining": len(cleaned_records),
        })

        if removed_records:
            log_lines.append(f"{fasta.name}:")
            for r in removed_records:
                log_lines.append(f"  - Removed {r['SequenceID']} ({r['Detail']})")
                row = dict(r)
                row["File"] = fasta.name
                all_removed_rows.append(row)
            log_lines.append("")

    if log_lines:
        with open(log_file, "w") as logf:
            logf.write("\n".join(log_lines))
    else:
        with open(log_file, "w") as logf:
            logf.write("No sequences removed in any files.\n")

    summary_rows.sort(key=lambda r: r["TotalRemoved"], reverse=True)
    with open(summary_csv, "w", newline="") as csv_f:
        fieldnames = [
            "File",
            "TotalSequencesInput",
            "TotalRefoundInput",
            "Removed_AmbiguousBase_N",
            "Removed_LengthNotDivBy3",
            "Removed_InternalStopCodon",
            "Removed_InvalidTriplet",
            "TotalRemoved",
            "TotalRefoundRemoved",
            "Refound_InternalStopCodon",
            "SequencesRemaining",
        ]
        writer = csv.DictWriter(csv_f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(summary_rows)

    # Structured per-sequence removal CSV -- this is what preserves the
    # pseudogenization story (gene x isolate x refound-status x reason) for
    # later analysis, e.g. "what fraction of isolates have gene X disrupted".
    with open(removed_csv, "w", newline="") as csv_f:
        fieldnames = ["File", "SequenceID", "IsRefound", "RemovalReason", "Detail", "CodonIndex", "Codon"]
        writer = csv.DictWriter(csv_f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(all_removed_rows)

    emptied = [r["File"] for r in summary_rows if r["SequencesRemaining"] == 0 and r["TotalSequencesInput"] > 0]
    total_files = len(summary_rows)
    total_removed_overall = sum(r["TotalRemoved"] for r in summary_rows)
    total_refound_removed_overall = sum(r["TotalRefoundRemoved"] for r in summary_rows)
    max_removed = max((r["TotalRemoved"] for r in summary_rows), default=0)

    print(f"\nProcessed {total_files} alignments.")
    print(f"Total sequences removed across all alignments: {total_removed_overall}")
    print(f"  of which refound: {total_refound_removed_overall}")
    print(f"Max sequences removed from a single alignment: {max_removed}")
    if emptied:
        print(f"\nWARNING: {len(emptied)} alignment(s) had ALL sequences removed (now empty):")
        for fname in emptied:
            print(f"  - {fname}")
    print(f"\nDetailed log: {log_file}")
    print(f"Summary CSV: {summary_csv}")
    print(f"Per-sequence removal CSV: {removed_csv}")


if __name__ == "__main__":
    main()