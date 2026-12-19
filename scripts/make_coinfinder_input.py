import pandas as pd
import os

df = pd.read_csv(os.path.join(os.environ["PANAROO_RESULTS_DIR"], "gene_presence_absence_roary.csv"))

metadata_cols = 14
genome_columns = df.columns[metadata_cols:]

presence_pairs = []
for _, row in df.iterrows():
    gene = row["Gene"]
    for genome in genome_columns:
        if pd.notna(row[genome]) and str(row[genome]).strip() != "":
            presence_pairs.append((gene, genome))

out_path = os.path.join(os.environ["COINFINDER_RESULTS_DIR"], "gene_genome_presence_all_genes.tsv")
with open(out_path, "w") as out:
    for gene, genome in presence_pairs:
        out.write(f"{gene}\t{genome}\n")

print(f"Written {len(presence_pairs)} presence pairs to {out_path}")
