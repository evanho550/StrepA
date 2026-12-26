"""
generate_XMLs.py

Step 2 (ML estimation) - generates GenomegaMap ML XML configs for each
cleaned gene alignment produced by Step 1.

Filtering applied here (per genomegamap_pipeline_master_doc.md, Step 2):
    - Genes with fewer than 5 sequences total are excluded (this covers
      singleton genes automatically, since 1 < 5).
    - GenomegaMap cannot run reliably on alignments this small.

Inputs:
    genomegamap_analysis/cleaned_fastas/*.cleaned.fas   (Step 1 output)

Outputs:
    genomegamap_analysis/ml_estimation/alignment_xmls/<gene>.xml
    genomegamap_analysis/ml_estimation/ml_excluded_genes.csv
    genomegamap_analysis/ml_estimation/ml_estimation_log.txt
"""

import csv
import os
from datetime import datetime
from pathlib import Path

# ---- Paths (adjust BASE if running outside the standard project layout) ----
# NOTE: this copy is set for the 4-gene rerun (cleaned_fastas/filtered -> alignment_xmls_filtered).
# The main run (4,469 genes) used CLEAN_DIR = BASE / "cleaned_fastas" and XML_DIR = ML_DIR / "alignment_xmls".
BASE = Path(os.environ["GENOMEGAMAP_DIR"])
CLEAN_DIR = BASE / "cleaned_fastas" / "filtered"
ML_DIR = BASE / "ml_estimation"
XML_DIR = ML_DIR / "alignment_xmls_filtered"
EXCLUDED_CSV = ML_DIR / "ml_excluded_genes.csv"
LOG_FILE = ML_DIR / "ml_estimation_log.txt"

MIN_SEQUENCES = 5  # genes with fewer than this many sequences are excluded


def count_sequences(fasta_path: Path) -> int:
    """Count the number of '>' header lines in a fasta file."""
    count = 0
    with open(fasta_path) as f:
        for line in f:
            if line.startswith(">"):
                count += 1
    return count


def main():
    XML_DIR.mkdir(parents=True, exist_ok=True)

    fasta_files = sorted(CLEAN_DIR.glob("*.cleaned.fas"))
    total_genes = len(fasta_files)

    excluded = []
    written = 0

    log_lines = [
        f"=== generate_XMLs.py run: {datetime.now().isoformat(timespec='seconds')} ===",
        f"Input directory: {CLEAN_DIR}",
        f"Output XML directory: {XML_DIR}",
        f"Minimum sequence threshold: {MIN_SEQUENCES}",
        f"Total gene alignments found: {total_genes}",
        "",
    ]

    for fasta in fasta_files:
        gene_name = fasta.stem.replace(".cleaned", "")
        n_seqs = count_sequences(fasta)

        if n_seqs < MIN_SEQUENCES:
            excluded.append({
                "GeneName": gene_name,
                "NumSequences": n_seqs,
                "RemovalReason": "fewer_than_min_sequences",
                "Detail": f"{n_seqs} sequence(s); minimum required is {MIN_SEQUENCES}",
            })
            continue

        xml_path = XML_DIR / f"{gene_name}.xml"
        xml_text = f"""<?xml version="1.1"?>
<gcat xmlns="http://www.danielwilson.me.uk/gcat">
    <libraries>
        <library file="libgenomegaMap.so"/>
    </libraries>
    <data>
        <codon_count id="seqs" distribution="seqs~" file="{fasta.resolve()}" format="fasta" encoding="codon61"/>
    </data>
    <parameters>
        <continuous_scalar id="theta" distribution="" value="0.17"/>
        <continuous_scalar id="kappa" distribution="" value="1.0"/>
        <continuous_scalar id="omega" distribution="" value="1.0"/>
        <continuous_vector id="pi">
            {" ".join(["0.0163934426229508"] * 61)} 0.0163934426229508
        </continuous_vector>
    </parameters>
    <transformations>
        <to_continuous_mosaic id="omegas" x="omega" length="seqs"/>
        <ny98_pdrm id="mut" theta="theta" kappa="kappa" omega="omegas" pi="pi" length="seqs"/>
    </transformations>
    <distributions>
        <genomegaMap id="seqs~" mut="mut"/>
    </distributions>
    <powell>
        theta kappa omega
    </powell>
</gcat>
"""
        with open(xml_path, "w") as f:
            f.write(xml_text)
        written += 1

    # Write structured exclusion CSV (mirrors Step 1's removed-sequences CSV pattern)
    with open(EXCLUDED_CSV, "w", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=["GeneName", "NumSequences", "RemovalReason", "Detail"]
        )
        writer.writeheader()
        writer.writerows(excluded)

    log_lines.append(f"XMLs written: {written}")
    log_lines.append(f"Genes excluded (<{MIN_SEQUENCES} sequences): {len(excluded)}")
    log_lines.append(f"Exclusion details: {EXCLUDED_CSV}")

    with open(LOG_FILE, "a") as f:
        f.write("\n".join(log_lines) + "\n\n")

    print(f"Wrote {written} XMLs to {XML_DIR}")
    print(f"Excluded {len(excluded)} genes (<{MIN_SEQUENCES} sequences) -> {EXCLUDED_CSV}")
    print(f"Log appended to {LOG_FILE}")


if __name__ == "__main__":
    main()
