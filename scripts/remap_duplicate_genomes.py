import argparse
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument("--log", required=True)
parser.add_argument("--tsv", required=True)
args = parser.parse_args()

# Load duplicate mapping
dup_map = {}
with open(args.log) as f:
    for line in f:
        if line.startswith('#') or not line.strip():
            continue
        removed, kept = line.strip().split()
        dup_map[removed] = kept

# Load TSV, remap, and overwrite
tsv = args.tsv
df = pd.read_csv(tsv, sep='\t', header=None, names=['gene', 'genome'])
df['genome'] = df['genome'].replace(dup_map)
df.to_csv(tsv, sep='\t', header=False, index=False)

print(f'Remapped {len(dup_map)} genome IDs')
print(f'Unique genomes now: {df["genome"].nunique()}')
