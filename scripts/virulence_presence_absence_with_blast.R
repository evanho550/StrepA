library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(stringr)

# ============================================================
# SET PATHS
# ============================================================
setwd("path/to/panaroo_results")  # <-- update this

# Inputs must be in the working directory: Panaroo's gene_presence_absence_roary.csv, fastbaps_clusters.csv (from fastbaps_analysis.R), and the BLASTp output from virulence_blast_updated.sh.
GPA_FILE     <- "gene_presence_absence_roary.csv"
CLUSTER_FILE <- "fastbaps_clusters.csv"
BLAST_FILE   <- "blastp_virulence_all_longest.tsv"

# ============================================================
# 1. Load GPA and FastBAPS clusters
# ============================================================
gpa <- read_csv(GPA_FILE, show_col_types = FALSE)

meta_cols <- c("Gene", "Annotation")
isolate_cols <- colnames(gpa) %>%
  setdiff(meta_cols) %>%
  .[grepl("^(GCA_|GCF_)", .)]

clusters <- read_csv(CLUSTER_FILE, show_col_types = FALSE) %>%
  rename(fastbaps_cluster = cluster)

# After loading clusters, restrict isolate_cols to only
# isolates with a cluster assignment (excludes the 29
# phylogenetically deduplicated isolates not in FastBAPS)
isolate_cols <- isolate_cols[isolate_cols %in% clusters$isolate]

cat("Isolates after restricting to clustered set:", length(isolate_cols), "\n")

cat("Isolates detected:", length(isolate_cols), "\n")

# ============================================================
# 2. Virulence gene map (Methods 1+2: name matching +
#    annotation keyword search), updated for new dataset.
#    group_XXXX IDs are specific to this Panaroo run.
# ============================================================
virulence_map <- list(
  arcA       = c("arcA"),
  scpA       = c("scpA","scpAB"),
  emm        = c("emm","group_5833","group_4208","group_3237","group_5309"),
  fbaA       = c(),
  hylA       = c("hylA","group_4481"),
  nga        = c("nga"),
  spr28      = c("alp3~~~spr28"),
  sdaB       = c("sdaB"),
  sda1       = c("sda1","group_3486"),
  sfbI_prtF1 = c("prtF1"),
  SfbII_like = c("fbaB","group_3795","group_3390","group_3403"),
  sfbX       = c(),
  sib35      = c(),
  sic        = c("sic"),
  ska        = c("ska"),
  slo        = c("slo"),
  sagA       = c("sagA","group_5512"),
  smeZ       = c("smeZ"),
  sof        = c("group_1185"),
  spd3       = c(),
  speB       = c("speB"),
  speG       = c("speG~~~speg","group_5803"),
  speJ       = c("spej"),
  tig        = c("tig","group_2470")
)

all_classes <- names(virulence_map)

# Build Method 1+2 lookup: Gene -> virulence_class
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

cat("Method 1+2 genes found:", nrow(virulence_lookup), "\n")

# ============================================================
# 3. Load BLAST hits and apply manuscript QC thresholds:
#    >= 70% identity, >= 70% query coverage, e-value < 1e-10
#
#    Note: fbaB and group_3403 both hit prtF2 via BLAST but
#    are retained as SfbII_like (confirmed by annotation text).
#    This is handled automatically below because Method 1+2
#    takes priority over BLAST for any gene already classified.
# ============================================================
blast_raw <- read_tsv(
  BLAST_FILE,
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
    pident         >= 70,
    query_coverage >= 0.70,
    evalue         <= 1e-10,
    !is.na(isolate)
  )

write_tsv(blast_filtered, "blastp_virulence_all_longest_filtered.tsv")
cat("BLAST hits passing QC:", nrow(blast_filtered), "\n")

# ============================================================
# 4. Extract gene -> virulence_class from BLAST (Method 3).
#    Keep best hit per gene cluster.
#    Only add genes NOT already classified by Method 1+2.
#
#    IMPORTANT: Rather than using only the one representative
#    isolate from the BLAST query header, we add BLAST-derived
#    gene->class mappings to the combined lookup and propagate
#    via the full GPA matrix, so all isolates carrying a gene
#    cluster are correctly credited.
# ============================================================
blast_gene_class <- blast_filtered %>%
  group_by(query_gene) %>%
  slice_max(bitscore, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(
    Gene            = query_gene,
    virulence_class = sseqid
  ) %>%
  filter(!Gene %in% virulence_lookup$Gene)  # Method 1+2 takes priority

cat("Method 3 (BLAST-only) genes added:", nrow(blast_gene_class), "\n")

# ============================================================
# 5. Combine Method 1+2 and Method 3 into one lookup table
# ============================================================
combined_lookup <- bind_rows(virulence_lookup, blast_gene_class)
cat("Total virulence genes in combined lookup:", nrow(combined_lookup), "\n")

# ============================================================
# 6. Convert GPA to long format using combined lookup.
#    Joining via GPA matrix (not BLAST isolate column) ensures
#    presence/absence is correctly propagated across ALL
#    isolates carrying each gene cluster.
# ============================================================
gpa_long <- gpa %>%
  inner_join(combined_lookup, by = "Gene") %>%
  pivot_longer(
    all_of(isolate_cols),
    names_to  = "isolate",
    values_to = "value"
  ) %>%
  mutate(
    present     = as.integer(!is.na(value) & value != ""),
    copy_number = present
  ) %>%
  select(isolate, virulence_class, present, copy_number)

# ============================================================
# 7. Summarise per isolate x virulence_class, fill grid,
#    join cluster assignments
# ============================================================
gpa_summarised <- gpa_long %>%
  group_by(isolate, virulence_class) %>%
  summarise(
    present     = as.integer(any(present == 1)),
    copy_number = sum(copy_number),
    .groups     = "drop"
  )

grid <- expand.grid(
  isolate         = isolate_cols,
  virulence_class = all_classes,
  stringsAsFactors = FALSE
)

combined_complete <- grid %>%
  left_join(gpa_summarised, by = c("isolate","virulence_class")) %>%
  mutate(
    present     = ifelse(is.na(present), 0L, present),
    copy_number = ifelse(is.na(copy_number), 0L, copy_number)
  ) %>%
  left_join(clusters, by = "isolate")

write_csv(combined_complete, "virulence_presence_per_isolate_combined.csv")

# ============================================================
# 8. Per-cluster summaries
# ============================================================

# --- Prevalence ---
cluster_prev <- combined_complete %>%
  group_by(fastbaps_cluster, virulence_class) %>%
  summarise(prevalence = mean(present), .groups = "drop") %>%
  group_by(virulence_class) %>%
  filter(max(prevalence, na.rm = TRUE) > 0) %>%
  ungroup() %>%
  mutate(
    virulence_class  = factor(virulence_class),
    fastbaps_cluster = factor(fastbaps_cluster)
  )

write_csv(cluster_prev, "virulence_prevalence_per_fastbaps_cluster.csv")

# --- Mean copy number ---
cluster_mean <- combined_complete %>%
  group_by(fastbaps_cluster, virulence_class) %>%
  summarise(mean_copy_number = mean(copy_number), .groups = "drop") %>%
  group_by(virulence_class) %>%
  filter(max(mean_copy_number, na.rm = TRUE) > 0) %>%
  ungroup() %>%
  mutate(
    virulence_class  = factor(virulence_class),
    fastbaps_cluster = factor(fastbaps_cluster)
  )

write_csv(cluster_mean, "virulence_mean_copy_number_per_fastbaps_cluster.csv")

# --- Copy number variance ---
cluster_var <- combined_complete %>%
  group_by(fastbaps_cluster, virulence_class) %>%
  summarise(
    var_copy_number = ifelse(n() > 1, var(copy_number), 0),
    .groups = "drop"
  ) %>%
  group_by(virulence_class) %>%
  filter(max(var_copy_number, na.rm = TRUE) > 0) %>%
  ungroup() %>%
  mutate(
    virulence_class  = factor(virulence_class),
    fastbaps_cluster = factor(fastbaps_cluster)
  )

write_csv(cluster_var, "virulence_variance_copy_number_per_fastbaps_cluster.csv")

# ============================================================
# 9. Heatmaps
# ============================================================

# --- Prevalence ---
ggplot(cluster_prev,
       aes(x = fastbaps_cluster, y = virulence_class, fill = prevalence)) +
  geom_tile(color = "grey70", linewidth = 0.3) +
  scale_fill_gradient(low = "white", high = "steelblue", limits = c(0, 1)) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank()) +
  labs(fill = "Prevalence", x = "FastBAPS Cluster", y = NULL)

ggsave("virulence_heatmap_prevalence.png", width = 8, height = 6, dpi = 300)
cat("Saved: virulence_heatmap_prevalence.png\n")

# --- Mean copy number ---
ggplot(cluster_mean,
       aes(x = fastbaps_cluster, y = virulence_class, fill = mean_copy_number)) +
  geom_tile(color = "grey70", linewidth = 0.3) +
  scale_fill_gradient(low = "white", high = "firebrick") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank()) +
  labs(fill = "Mean Copy Number", x = "FastBAPS Cluster", y = NULL)

ggsave("virulence_heatmap_mean_copy_number.png", width = 8, height = 6, dpi = 300)
cat("Saved: virulence_heatmap_mean_copy_number.png\n")

# --- Copy number variance ---
ggplot(cluster_var,
       aes(x = fastbaps_cluster, y = virulence_class, fill = var_copy_number)) +
  geom_tile(color = "grey70", linewidth = 0.3) +
  scale_fill_gradient(low = "white", high = "darkblue") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank()) +
  labs(fill = "Copy Number Variance", x = "FastBAPS Cluster", y = NULL)

ggsave("virulence_heatmap_copy_number_variance.png", width = 8, height = 6, dpi = 300)
cat("Saved: virulence_heatmap_copy_number_variance.png\n")

cat("\nAll done.\n")
