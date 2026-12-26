#!/usr/bin/env python3
"""
filter_ml_sanity_check.py
Step 3: Post-ML filtering before Bayesian MCMC.

Filters:
  1. Negative parameters: any of theta, kappa, omega < 0
  2. Zero log-likelihood: log_lik == 0

Run from: genomegamap_analysis/
Input:    ml_estimation/ML_results_all.tsv
Output:   post_ml_filtering/ml_results_filtered.tsv
          post_ml_filtering/filtered_genes_log.csv
"""

import pandas as pd
import os

# --- Paths (relative to genomegamap_analysis/) ---
ML_TSV      = "ml_estimation/ML_results_all.tsv"
OUT_DIR     = "post_ml_filtering"
FILTERED_TSV = os.path.join(OUT_DIR, "ml_results_filtered.tsv")
LOG_CSV      = os.path.join(OUT_DIR, "filtered_genes_log.csv")

# --- Load ---
ml = pd.read_csv(ML_TSV, sep="\t")
print(f"Loaded {len(ml)} genes from {ML_TSV}")

# --- Check status column ---
non_success = ml[ml["status"] != "SUCCESS"]
if len(non_success) > 0:
    print(f"WARNING: {len(non_success)} non-SUCCESS rows found:")
    print(non_success[["gene", "status"]].to_string())
else:
    print("All rows status=SUCCESS. Good.")

# --- Build exclusion list ---
excluded_rows = []
keep_mask = pd.Series(True, index=ml.index)

# Filter 1: any negative parameter
neg_mask = (ml["theta"] < 0) | (ml["kappa"] < 0) | (ml["omega"] < 0)
for _, row in ml[neg_mask].iterrows():
    reasons = []
    if row["theta"] < 0: reasons.append("negative_theta")
    if row["kappa"] < 0: reasons.append("negative_kappa")
    if row["omega"] < 0: reasons.append("negative_omega")
    excluded_rows.append({
        "gene":    row["gene"],
        "theta":   row["theta"],
        "kappa":   row["kappa"],
        "omega":   row["omega"],
        "log_lik": row["log_lik"],
        "reason":  ";".join(reasons)
    })
keep_mask[neg_mask] = False

# Filter 2: zero log-likelihood (applied only to genes not already excluded)
zero_lik_mask = (ml["log_lik"] == 0) & keep_mask
for _, row in ml[zero_lik_mask].iterrows():
    excluded_rows.append({
        "gene":    row["gene"],
        "theta":   row["theta"],
        "kappa":   row["kappa"],
        "omega":   row["omega"],
        "log_lik": row["log_lik"],
        "reason":  "zero_log_lik"
    })
keep_mask[zero_lik_mask] = False

# --- Summary ---
print(f"\n--- Filtering Summary ---")
print(f"  Negative parameter(s): {neg_mask.sum()}")
print(f"  Zero log-likelihood:   {zero_lik_mask.sum()}")
print(f"  Total excluded:        {(~keep_mask).sum()}")
print(f"  Passing to Bayesian:   {keep_mask.sum()}")

# --- Write outputs ---
os.makedirs(OUT_DIR, exist_ok=True)

ml[keep_mask].to_csv(FILTERED_TSV, sep="\t", index=False)
print(f"\nFiltered results written to: {FILTERED_TSV}")

if excluded_rows:
    pd.DataFrame(excluded_rows).to_csv(LOG_CSV, index=False)
    print(f"Exclusion log written to:    {LOG_CSV}")
else:
    print("No genes excluded — log file not written.")
