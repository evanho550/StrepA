import argparse
import os
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# Bacterial codon table (NCBI translation table 11 amino acid assignments)
bacterial_codon_table = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "TCT": "S",
    "TCC": "S", "TCA": "S", "TCG": "S", "TAT": "Y", "TAC": "Y",
    "TAA": "*", "TAG": "*", "TGT": "C", "TGC": "C", "TGA": "*",
    "TGG": "W", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P", "CAT": "H",
    "CAC": "H", "CAA": "Q", "CAG": "Q", "CGT": "R", "CGC": "R",
    "CGA": "R", "CGG": "R", "ATT": "I", "ATC": "I", "ATA": "I",
    "ATG": "M", "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "AGT": "S",
    "AGC": "S", "AGA": "R", "AGG": "R", "GTT": "V", "GTC": "V",
    "GTA": "V", "GTG": "V", "GCT": "A", "GCC": "A", "GCA": "A",
    "GCG": "A", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G"
}

def translate_dna_to_protein(dna_seq):
    protein = ""
    for i in range(0, len(dna_seq), 3):
        codon = dna_seq[i:i+3].upper()
        if len(codon) < 3:
            continue  # skip incomplete trailing codon instead of mapping to "X"
        protein += bacterial_codon_table.get(codon, "X")
    # Strip a single trailing stop codon if present, so BLASTp doesn't choke on "*"
    if protein.endswith("*"):
        protein = protein[:-1]
    return protein

def process_fasta_file(input_file, output_folder):
    translated_sequences = []
    with open(input_file, "r") as fasta_file:
        for record in SeqIO.parse(fasta_file, "fasta"):
            dna_seq = str(record.seq)
            protein_seq = translate_dna_to_protein(dna_seq)
            protein_record = SeqRecord(Seq(protein_seq), id=record.id, description="")
            translated_sequences.append(protein_record)

    base_name = os.path.basename(input_file)
    name, ext = os.path.splitext(base_name)
    output_file = os.path.join(output_folder, f"{name}.aa.fasta")

    with open(output_file, "w") as output:
        SeqIO.write(translated_sequences, output, "fasta")
    print(f"Translated: {input_file} -> {output_file}")

def process_folder(input_folder, output_folder):
    os.makedirs(output_folder, exist_ok=True)
    for file in os.listdir(input_folder):
        if file.endswith(".fasta") or file.endswith(".fa"):
            input_file = os.path.join(input_folder, file)
            process_fasta_file(input_file, output_folder)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Translate DNA sequences in a folder to protein sequences")
    parser.add_argument("unaligned_gene_sequences", help="Folder containing FASTA files with DNA sequences")
    parser.add_argument("unaligned_protein_sequences", help="Folder to save translated protein FASTA files")
    args = parser.parse_args()
    process_folder(args.unaligned_gene_sequences, args.unaligned_protein_sequences)
