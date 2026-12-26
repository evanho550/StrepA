#!/bin/bash
source "$(dirname "$0")/../config.sh"

# ============================
# Configuration
# ============================

INPUT_DIR="$PANAROO_RESULTS_DIR/combined_unaligned_protein_sequences"
OUTPUT_FILE="$PANAROO_RESULTS_DIR/all_longest_proteins_updated.faa"

# ============================
# Safety checks
# ============================

if [[ -f "$OUTPUT_FILE" ]]; then
    echo "❌ Output file '$OUTPUT_FILE' already exists. Aborting to avoid overwrite."
    exit 1
fi

# Create output file
> "$OUTPUT_FILE"

# ============================
# Processing
# ============================

echo "Finding all .aa.fasta files in $INPUT_DIR..."

num_files=$(find "$INPUT_DIR" -type f -name "*.aa.fasta" | wc -l)
echo "Found $num_files FASTA files to process."

find "$INPUT_DIR" -type f -name "*.aa.fasta" | while read -r fasta_file; do
    gene_name=$(basename "$fasta_file" .aa.fasta)
    echo "Processing $gene_name ..."

    awk -v gene="$gene_name" '
    BEGIN{
        RS=">";
        ORS="";
        maxlen=0
    }
    NR>1{
        header=$1; $1="";
        seq=$0; gsub(/\n/,"",seq);

        # genome accession = text before first semicolon
        split(header, h, ";");
        genome=h[1];

        if(length(seq) > maxlen){
            maxlen = length(seq);
            maxseq = seq;
            maxgenome = genome;
            maxheader = header;
        }
    }
    END{
        if (maxlen > 0)
            print ">gene=" gene \
                  "|genome=" maxgenome \
                  "|source=" maxheader "\n" \
                  maxseq "\n";
    }' "$fasta_file" >> "$OUTPUT_FILE"

done

# ============================
# Summary
# ============================

echo "✅ Combined representative FASTA saved to $OUTPUT_FILE"
echo "Total sequences in output: $(grep -c "^>" "$OUTPUT_FILE")"

