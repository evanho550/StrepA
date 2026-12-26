#!/usr/bin/env python3
"""
generate_bayesian_xmls.py
Step 4: Generate Bayesian XML configs (.a.xml and .b.xml) per gene,
using ML estimates as starting values.

Input:  post_ml_filtering/ml_results_filtered.tsv
Output: bayesian_inference/bayesian_xmls/{gene}.a.xml
        bayesian_inference/bayesian_xmls/{gene}.b.xml
        bayesian_inference/bayesian_xmls/gene_list.txt  (for SLURM array)
        bayesian_inference/mcmc_results/                (created here, populated by gcat)
"""

import pandas as pd
import os

# --- Paths ---
BASE     = os.environ["GENOMEGAMAP_DIR"]
ML_TSV   = os.path.join(BASE, "post_ml_filtering/ml_results_filtered.tsv")
FASTA_DIR   = os.path.join(BASE, "cleaned_fastas")
XML_OUT_DIR  = os.path.join(BASE, "bayesian_inference/bayesian_xmls")
MCMC_OUT_DIR = os.path.join(BASE, "bayesian_inference/mcmc_results")

# --- MCMC settings ---
NITER         = 100000
THINNING      = 5       # log every 5th iteration → 20,000 logged samples per chain
BURNIN        = 0       # don't discard in-run; remove first 10k iterations post-hoc
SCREEN_UPDATE = 1000    # print to screen every 1000 iterations (not every 1)

PI_VALUES = "\n      ".join(["0.0163934426229508"] * 61)

def make_xml(gene, theta, kappa, omega, chain):
    fasta_path = os.path.join(FASTA_DIR, f"{gene}.cleaned.fas")
    mcmc_out   = os.path.join(MCMC_OUT_DIR, f"{gene}.genomegaMapConstant.{chain}.mcmc.txt")

    return f"""<?xml version="1.1"?>
<!-- genomegaMap Bayesian inference: constant omega for {gene}, chain {chain} -->
<gcat xmlns="http://www.danielwilson.me.uk/gcat">

  <!-- Section 1: Libraries -->
  <libraries>
    <library file="libgenomegaMap.so"/>
  </libraries>

  <!-- Section 2: Data -->
  <data>
    <codon_count id="seqs" distribution="seqs~"
                 file="{fasta_path}"
                 format="fasta" encoding="codon61"/>
  </data>

  <!-- Section 3: Parameters (ML estimates used as starting values) -->
  <parameters>
    <continuous_scalar id="theta" distribution="theta~" value="{theta:.6f}"/>
    <continuous_scalar id="kappa" distribution="kappa~" value="{kappa:.6f}"/>
    <continuous_mosaic id="omega"
                       distribution="omega~"
                       length="seqs"
                       boundaries="0"
                       values="{omega:.6f}"/>
    <continuous_vector id="pi">
      {PI_VALUES}
    </continuous_vector>
  </parameters>

  <!-- Section 4: Transformations -->
  <transformations>
    <ny98_pdrm id="mut"
               theta="theta"
               kappa="kappa"
               omega="omega"
               pi="pi"
               length="seqs"/>
    <continuous_vector_element id="omega0" vector="omega" element="0"/>
  </transformations>

  <!-- Section 5: Distributions (priors and likelihood) -->
  <distributions>
    <improper_log_uniform_distribution id="theta~"/>
    <improper_log_uniform_distribution id="kappa~"/>
    <gamma_distribution id="marginal_omega~" shape="1" scale="1"/>
    <continuous_mosaic_distribution id="omega~"
                                    p="0.000001"
                                    marginal="marginal_omega~"/>
    <genomegaMap id="seqs~" mut="mut"/>
  </distributions>

  <!-- Section 6: MCMC settings -->
  <mcmc niter="{NITER}" seed="timer" screen_update="{SCREEN_UPDATE}">
    <log_uniform_proposal parameter="theta" half-width="0.2" weight="1"/>
    <log_uniform_proposal parameter="kappa" half-width="0.5" weight="1"/>
    <continuous_mosaic_log_uniform_proposal parameter="omega"
                                            half-width="1"
                                            weight="1"/>
    <log burnin="{BURNIN}" thinning="{THINNING}" file="{mcmc_out}">
      <parameter idref="theta"/>
      <parameter idref="kappa"/>
      <parameter idref="omega0"/>
      <loglikelihood idref="seqs"/>
    </log>
  </mcmc>

</gcat>
"""

# --- Main ---
os.makedirs(XML_OUT_DIR, exist_ok=True)
os.makedirs(MCMC_OUT_DIR, exist_ok=True)

ml = pd.read_csv(ML_TSV, sep="\t")
print(f"Loaded {len(ml)} genes from {ML_TSV}")

gene_list = []
missing_fastas = []

for _, row in ml.iterrows():
    gene  = row["gene"]
    theta = row["theta"]
    kappa = row["kappa"]
    omega = row["omega"]

    fasta_path = os.path.join(FASTA_DIR, f"{gene}.cleaned.fas")
    if not os.path.exists(fasta_path):
        missing_fastas.append(gene)
        continue

    for chain in ["a", "b"]:
        xml_path = os.path.join(XML_OUT_DIR, f"{gene}.{chain}.xml")
        with open(xml_path, "w") as f:
            f.write(make_xml(gene, theta, kappa, omega, chain))

    gene_list.append(gene)

# Write gene list for SLURM array indexing
gene_list_path = os.path.join(XML_OUT_DIR, "gene_list.txt")
with open(gene_list_path, "w") as f:
    for gene in gene_list:
        f.write(gene + "\n")

print(f"\n--- Summary ---")
print(f"  XMLs generated:  {len(gene_list) * 2} ({len(gene_list)} genes × 2 chains)")
print(f"  Missing FASTAs:  {len(missing_fastas)}")
if missing_fastas:
    for g in missing_fastas:
        print(f"    - {g}")
print(f"  Gene list:       {gene_list_path}")
print(f"\nArray range for SLURM: 1-{len(gene_list)}")
