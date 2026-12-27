import os
from Bio import SeqIO
from collections import defaultdict

# Paths
input_aln = os.path.join(os.environ["PANAROO_RESULTS_DIR"], "ref_guided_core_gene_alignment.aln")
output_aln = os.path.join(os.environ["PANAROO_RESULTS_DIR"], "ref_guided_core_gene_alignment_dedup.aln")
log_file   = os.path.join(os.environ["PANAROO_RESULTS_DIR"], "duplicate_sequences_removed.log")

print("[INFO] Reading alignment...")
records = list(SeqIO.parse(input_aln, "fasta"))
print(f"[INFO] Loaded {len(records)} sequences")

# Build hash of sequence -> list of IDs
seq_to_ids = defaultdict(list)
for record in records:
    seq_to_ids[str(record.seq)].append(record.id)

# Identify duplicates
kept = []
removed = []
seen_seqs = set()

for record in records:
    seq = str(record.seq)
    if seq not in seen_seqs:
        seen_seqs.add(seq)
        kept.append(record)
    else:
        removed.append(record.id)

print(f"[INFO] Kept {len(kept)} sequences")
print(f"[INFO] Removed {len(removed)} duplicate sequences")

# Write deduplicated alignment
SeqIO.write(kept, output_aln, "fasta")
print(f"[INFO] Deduplicated alignment written to: {output_aln}")

# Write log of removed sequences with their duplicate group
with open(log_file, "w") as lf:
    lf.write("# Duplicate sequences removed from core genome alignment\n")
    lf.write("# Format: REMOVED_ID\tKEPT_ID\n\n")
    for seq, ids in seq_to_ids.items():
        if len(ids) > 1:
            kept_id = ids[0]
            for dup_id in ids[1:]:
                lf.write(f"{dup_id}\t{kept_id}\n")

print(f"[INFO] Duplicate log written to: {log_file}")

# Sanity check
print("\n[INFO] Duplicate groups:")
for seq, ids in seq_to_ids.items():
    if len(ids) > 1:
        print(f"  Kept: {ids[0]}")
        for dup in ids[1:]:
            print(f"    Removed: {dup}")
