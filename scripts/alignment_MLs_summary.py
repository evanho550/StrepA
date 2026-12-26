#!/usr/bin/env python3
"""
alignment_MLs_summary.py

Summarises GenomegaMap maximum-likelihood output files (.ML).

For each file the script determines one of four outcomes:
  SUCCESS   - theta, kappa, omega all parsed correctly
  NO_CONV   - minimiser output found but one/more parameters missing
  ERROR     - file contains a recognisable error message
  EMPTY     - file is zero bytes or whitespace only
  UNKNOWN   - none of the above patterns matched

Usage:
  python alignment_MLs_summary.py [--ml-dir PATH] [--out-dir PATH] [--verbose]

Defaults:
  --ml-dir  $GENOMEGAMAP_DIR/ml_estimation/combined_MLs
  --out-dir  parent of --ml-dir, i.e. ml_estimation/  (summary TSV and report written here)
"""

import os
import re
import glob
import argparse
import statistics
from collections import Counter
from datetime import datetime

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
DEFAULT_ML_DIR = os.path.join(os.environ["GENOMEGAMAP_DIR"], "ml_estimation", "combined_MLs")

# ---------------------------------------------------------------------------
# Regex patterns
# ---------------------------------------------------------------------------
RE_THETA  = re.compile(r"theta\s*=\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)")
RE_KAPPA  = re.compile(r"kappa\s*=\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)")
RE_OMEGA  = re.compile(r"omega\s*=\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)")
RE_LOGLIK = re.compile(r"=\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)\s*$")  # last = value on minimiser line
RE_MINIMISED = re.compile(r"Function is minimized", re.IGNORECASE)
RE_ERROR_KEYWORDS = re.compile(
    r"(error|exception|segfault|killed|aborted|traceback|nan|inf|"
    r"failed|cannot|unable|illegal|signal|terminated)",
    re.IGNORECASE,
)

# ---------------------------------------------------------------------------
# Parsing
# ---------------------------------------------------------------------------

def parse_ml_file(path: str) -> dict:
    """Return a dict with keys: status, gene, theta, kappa, omega, log_lik, notes."""
    gene = os.path.basename(path).replace(".ML", "")
    result = dict(gene=gene, status="UNKNOWN",
                  theta=None, kappa=None, omega=None,
                  log_lik=None, notes="")

    try:
        with open(path, "r", errors="replace") as fh:
            content = fh.read()
    except OSError as exc:
        result["status"] = "ERROR"
        result["notes"] = f"Could not read file: {exc}"
        return result

    if not content.strip():
        result["status"] = "EMPTY"
        result["notes"] = "File is empty or whitespace only"
        return result

    # ---- extract parameters ------------------------------------------------
    m_theta  = RE_THETA.search(content)
    m_kappa  = RE_KAPPA.search(content)
    m_omega  = RE_OMEGA.search(content)
    m_minim  = RE_MINIMISED.search(content)

    # log-likelihood from the "Function is minimized at f(...) = VALUE" line
    log_lik = None
    if m_minim:
        # grab the line and pull the last numeric value
        line = content[m_minim.start():content.find("\n", m_minim.start())]
        m_ll = RE_LOGLIK.search(line)
        if m_ll:
            log_lik = float(m_ll.group(1))

    theta = float(m_theta.group(1)) if m_theta else None
    kappa = float(m_kappa.group(1)) if m_kappa else None
    omega = float(m_omega.group(1)) if m_omega else None

    if theta is not None and kappa is not None and omega is not None:
        result.update(status="SUCCESS",
                      theta=theta, kappa=kappa, omega=omega,
                      log_lik=log_lik)
        return result

    # ---- partial convergence -----------------------------------------------
    if m_minim or any(v is not None for v in (theta, kappa, omega)):
        missing = [p for p, v in [("theta", theta), ("kappa", kappa), ("omega", omega)]
                   if v is None]
        result.update(status="NO_CONV",
                      theta=theta, kappa=kappa, omega=omega,
                      log_lik=log_lik,
                      notes=f"Missing: {', '.join(missing)}")
        return result

    # ---- error keywords -----------------------------------------------------
    error_lines = [ln.strip() for ln in content.splitlines()
                   if RE_ERROR_KEYWORDS.search(ln)]
    if error_lines:
        result["status"] = "ERROR"
        result["notes"] = " | ".join(error_lines[:3])  # first 3 matching lines
        return result

    # ---- truly unknown output ----------------------------------------------
    # store first 200 chars as a clue
    result["notes"] = repr(content[:200])
    return result


# ---------------------------------------------------------------------------
# Summary statistics helper
# ---------------------------------------------------------------------------

def five_num(values: list) -> dict:
    """Return min, p25, median, p75, max, mean, stdev for a list of floats."""
    v = sorted(values)
    n = len(v)
    if n == 0:
        return {k: None for k in ("n", "min", "p25", "median", "p75", "max", "mean", "stdev")}

    def percentile(p):
        idx = (n - 1) * p / 100
        lo, hi = int(idx), min(int(idx) + 1, n - 1)
        return v[lo] + (v[hi] - v[lo]) * (idx - lo)

    return dict(
        n=n,
        min=v[0],
        p25=percentile(25),
        median=percentile(50),
        p75=percentile(75),
        max=v[-1],
        mean=statistics.mean(v),
        stdev=statistics.stdev(v) if n > 1 else 0.0,
    )


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description="Summarise GenomegaMap ML output files.")
    parser.add_argument("--ml-dir",  default=DEFAULT_ML_DIR,
                        help="Directory containing *.ML files")
    parser.add_argument("--out-dir", default=None,
                        help="Where to write summary files (default: same as --ml-dir)")
    parser.add_argument("--verbose", action="store_true",
                        help="Print per-file status to stdout")
    args = parser.parse_args()

    ml_dir  = args.ml_dir
    out_dir = args.out_dir or os.path.dirname(os.path.abspath(ml_dir))

    ml_files = sorted(glob.glob(os.path.join(ml_dir, "*.ML")))
    if not ml_files:
        print(f"[ERROR] No .ML files found in {ml_dir}")
        return

    print(f"[{datetime.now():%Y-%m-%d %H:%M:%S}]  Found {len(ml_files)} .ML files in {ml_dir}")

    # ---- parse all files ---------------------------------------------------
    records = []
    for path in ml_files:
        r = parse_ml_file(path)
        records.append(r)
        if args.verbose:
            tag = f"[{r['status']:<8}]"
            extra = ""
            if r["status"] == "SUCCESS":
                extra = (f"  theta={r['theta']:.4f}  kappa={r['kappa']:.4f}"
                         f"  omega={r['omega']:.6f}")
            elif r["notes"]:
                extra = f"  {r['notes'][:80]}"
            print(f"  {tag}  {r['gene']}{extra}")

    # ---- status counts -----------------------------------------------------
    status_counts = Counter(r["status"] for r in records)
    successes = [r for r in records if r["status"] == "SUCCESS"]

    # ---- write TSV ---------------------------------------------------------
    tsv_path = os.path.join(out_dir, "ML_results_all.tsv")
    with open(tsv_path, "w") as fh:
        fh.write("gene\tstatus\ttheta\tkappa\tomega\tlog_lik\tnotes\n")
        for r in records:
            fh.write("\t".join([
                r["gene"],
                r["status"],
                f"{r['theta']:.6g}"   if r["theta"]   is not None else "NA",
                f"{r['kappa']:.6g}"   if r["kappa"]   is not None else "NA",
                f"{r['omega']:.6g}"   if r["omega"]   is not None else "NA",
                f"{r['log_lik']:.4f}" if r["log_lik"] is not None else "NA",
                r["notes"].replace("\t", " "),
            ]) + "\n")
    print(f"\n  → Full results table : {tsv_path}")

    # ---- write problem-file list -------------------------------------------
    problem_path = os.path.join(out_dir, "ML_problem_files.tsv")
    problems = [r for r in records if r["status"] != "SUCCESS"]
    with open(problem_path, "w") as fh:
        fh.write("gene\tstatus\tnotes\n")
        for r in problems:
            fh.write(f"{r['gene']}\t{r['status']}\t{r['notes']}\n")
    print(f"  → Problem files list : {problem_path}")

    # ---- console report ----------------------------------------------------
    banner = "=" * 60
    print(f"\n{banner}")
    print("  GENOMEGAMAP ML SUMMARY REPORT")
    print(f"  Generated : {datetime.now():%Y-%m-%d %H:%M:%S}")
    print(f"  ML dir    : {ml_dir}")
    print(banner)

    print(f"\n{'FILE STATUS BREAKDOWN':}")
    print(f"  Total files   : {len(records)}")
    for status in ("SUCCESS", "NO_CONV", "ERROR", "EMPTY", "UNKNOWN"):
        n = status_counts.get(status, 0)
        pct = 100 * n / len(records) if records else 0
        print(f"  {status:<10} : {n:>5}  ({pct:.1f}%)")

    if successes:
        print(f"\nPARAMETER DISTRIBUTIONS  (n={len(successes)} successful genes)")
        for param in ("theta", "kappa", "omega"):
            vals = [r[param] for r in successes]
            s = five_num(vals)
            print(f"\n  {param.upper()}")
            print(f"    mean ± sd  : {s['mean']:.4f} ± {s['stdev']:.4f}")
            print(f"    min        : {s['min']:.4f}")
            print(f"    25th pct   : {s['p25']:.4f}")
            print(f"    median     : {s['median']:.4f}")
            print(f"    75th pct   : {s['p75']:.4f}")
            print(f"    max        : {s['max']:.4f}")

        # omega-specific bins (useful for selection signal overview)
        omegas = [r["omega"] for r in successes]
        n_neg  = sum(1 for o in omegas if o < 0)          # shouldn't happen but flag it
        n_puri = sum(1 for o in omegas if 0 <= o < 1)
        n_neut = sum(1 for o in omegas if o == 1)
        n_pos  = sum(1 for o in omegas if o > 1)
        print(f"\n  OMEGA SELECTION SIGNAL BINS")
        print(f"    ω < 0    (anomalous) : {n_neg:>5}")
        print(f"    0 ≤ ω < 1 (purifying): {n_puri:>5}  ({100*n_puri/len(omegas):.1f}%)")
        print(f"    ω = 1    (neutral)   : {n_neut:>5}")
        print(f"    ω > 1    (positive)  : {n_pos:>5}  ({100*n_pos/len(omegas):.1f}%)")

    if problems:
        print(f"\nPROBLEM FILE BREAKDOWN  (n={len(problems)})")
        for status in ("NO_CONV", "ERROR", "EMPTY", "UNKNOWN"):
            subset = [r for r in problems if r["status"] == status]
            if not subset:
                continue
            print(f"\n  {status} ({len(subset)} files)")
            for r in subset[:10]:   # show first 10 of each type
                note = r["notes"][:70] if r["notes"] else ""
                print(f"    {r['gene']:<30}  {note}")
            if len(subset) > 10:
                print(f"    ... and {len(subset)-10} more (see {problem_path})")

    print(f"\n{banner}\n")


if __name__ == "__main__":
    main()
