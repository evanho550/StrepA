library(dplyr)
library(tidyr)
library(readr)
library(stringr)

# ============================================================
# SET THESE PATHS FOR YOUR NEW DATASET
# ============================================================
setwd("path/to/panaroo_results")  # <-- update this

# Inputs must be in the working directory: Panaroo's gene_presence_absence_roary.csv and the BLASTp output from virulence_blast_updated.sh (blastp_virulence_all_longest.tsv).
GPA_FILE       <- "gene_presence_absence_roary.csv"
BLAST_RAW_FILE <- "blastp_virulence_all_longest.tsv"          # raw BLAST output
BLAST_OUT_FILE <- "blastp_virulence_all_longest_filtered.tsv"  # QC-filtered BLAST output (written by this script)
MASTER_OUT     <- "master_gene_virulence_lookup.csv"           # final Gene -> virulence_class table

# ============================================================
# Manually-resolved conflicts: genes where BLAST and name/
# annotation matching disagreed, and a human reviewed the
# annotation text to make the final call.
# Add new rows here as new conflicts are reviewed in the future.
# ============================================================
manual_resolutions <- tibble::tribble(
  ~Gene,        ~virulence_class,
  "fbaB",       "SfbII_like",
  "group_3403", "SfbII_like"
)

# ============================================================
# 1. Load Panaroo gene presence/absence
# ============================================================
gpa <- read_csv(GPA_FILE, show_col_types = FALSE)

# ============================================================
# 2. Virulence gene map (Methods 1+2: name matching + annotation
#    keyword search), updated for the new dataset's group_XXXX IDs
# ============================================================
virulence_map <- list(
  arcA  = c("arcA"),
  scpA  = c("scpA","scpAB"),
  emm   = c("emm","group_5833","group_4208",
            "group_3237","group_5309"),
  fbaA  = c(),
  hylA  = c("hylA","group_4481"),
  nga   = c("nga"),
  prtF1 = c("prtF1"),
  spr28 = c("alp3~~~spr28"),
  sdaB  = c("sdaB"),
  sda1  = c("sda1","group_3486"),
  sfbI  = c(),
  SfbII_like = c("fbaB","group_3795","group_3390","group_3403"),
  sfbX  = c(),
  sib35 = c(),
  sic   = c("sic"),
  ska   = c("ska"),
  slo   = c("slo"),
  sagA  = c("sagA","group_5512"),
  smeZ  = c("smeZ"),
  sof   = c(),
  spd3  = c(),
  speB  = c("speB"),
  speG  = c("speG~~~speg","group_5803"),
  speJ  = c("spej"),
  tig   = c("tig")
)

virulence_lookup <- tibble(Gene = gpa$Gene) %>%
  rowwise() %>%
  mutate(
    virulence_class = {
      hits <- names(virulence_map)[
        sapply(virulence_map, function(x) Gene %in% x)
      ]
      if (length(hits) == 0) NA_character_
      else paste(hits, collapse = ";")
    }
  ) %>%
  ungroup() %>%
  filter(!is.na(virulence_class))

cat("Method 1+2 (name/annotation) genes found:", nrow(virulence_lookup), "\n")

# ============================================================
# 3. Load raw BLAST hits and apply manuscript QC thresholds
#    (>=70% identity, >=70% query coverage, e-value < 1e-10)
# ============================================================
blast_raw <- read_tsv(
  BLAST_RAW_FILE,
  col_names = c(
    "qseqid","sseqid","pident","length","mismatch","gapopen",
    "qstart","qend","sstart","send","evalue","bitscore",
    "qlen","slen"
  ),
  show_col_types = FALSE
)

blast_filtered <- blast_raw %>%
  mutate(
    isolate        = str_extract(qseqid, "(GCA_|GCF_)[0-9]+\\.[0-9]+"),
    query_gene     = str_extract(qseqid, "gene=([^|]+)") %>% str_remove("^gene="),
    query_coverage = length / qlen
  ) %>%
  filter(
    pident >= 70,
    query_coverage >= 0.70,
    evalue <= 1e-10,
    !is.na(isolate)
  )

write_tsv(blast_filtered, BLAST_OUT_FILE)
cat("Raw BLAST hits:", nrow(blast_raw), "\n")
cat("Hits passing QC:", nrow(blast_filtered), "\n")

# ============================================================
# 4. Resolve one virulence_class per query_gene from BLAST
#    (keep strongest hit if a gene passed QC against >1 reference)
# ============================================================
blast_gene_class <- blast_filtered %>%
  group_by(query_gene) %>%
  slice_max(bitscore, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(
    Gene = query_gene,
    virulence_class = sseqid
  )

# ============================================================
# 5. Detect conflicts between BLAST and name/annotation matching
# ============================================================
conflicts <- blast_gene_class %>%
  inner_join(virulence_lookup, by = "Gene", suffix = c("_blast", "_namematch")) %>%
  filter(virulence_class_blast != virulence_class_namematch)

unresolved_conflicts <- conflicts %>% filter(!Gene %in% manual_resolutions$Gene)

if (nrow(unresolved_conflicts) > 0) {
  cat("\nWARNING:", nrow(unresolved_conflicts), "NEW unresolved conflict(s) - review annotation text and add to manual_resolutions:\n")
  print(unresolved_conflicts)
} else if (nrow(conflicts) > 0) {
  cat("\nAll", nrow(conflicts), "conflict(s) have documented manual resolutions. Proceeding.\n")
} else {
  cat("\nNo conflicts between BLAST and name/annotation matching.\n")
}

# ============================================================
# 6. Build master lookup table:
#    - Manual resolutions take top priority
#    - Then name/annotation matching (Methods 1+2)
#    - Then BLAST-only genes not already classified (Method 3)
# ============================================================
master_virulence_lookup <- bind_rows(
  manual_resolutions,
  virulence_lookup %>% filter(!Gene %in% manual_resolutions$Gene),
  blast_gene_class %>% filter(!Gene %in% c(manual_resolutions$Gene, virulence_lookup$Gene))
) %>%
  distinct(Gene, .keep_all = TRUE)

write_csv(master_virulence_lookup, MASTER_OUT)

cat("\n--- Summary ---\n")
cat("Manual resolutions applied:", nrow(manual_resolutions), "\n")
cat("Method 1+2 genes:", sum(!virulence_lookup$Gene %in% manual_resolutions$Gene), "\n")
cat("Method 3 (BLAST-only) genes added:",
    sum(!blast_gene_class$Gene %in% c(manual_resolutions$Gene, virulence_lookup$Gene)), "\n")
cat("Total genes in master lookup:", nrow(master_virulence_lookup), "\n")
cat("Saved to:", MASTER_OUT, "\n")
