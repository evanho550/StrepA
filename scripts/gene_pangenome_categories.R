library(dplyr)
library(tidyr)
library(readr)
library(stringr)

# ============================================================
# SET THESE PATHS
# ============================================================
setwd("path/to/panaroo_results")  # <-- update this

GPA_FILE      <- "gene_presence_absence_roary.csv"
MASTER_LOOKUP <- "master_gene_virulence_lookup.csv"  # from previous script
OUT_FILE      <- "gene_pangenome_categories.csv"

# Thresholds (% of isolates)
CORE_THRESHOLD  <- 0.95  # >= 95% = core
CLOUD_THRESHOLD <- 0.15  # <  15% = cloud, between = shell

# ============================================================
# 1. Load GPA matrix, identify isolate columns
# ============================================================
gpa <- read_csv(GPA_FILE, show_col_types = FALSE)

meta_cols <- c("Gene", "Annotation")
isolate_cols <- colnames(gpa) %>%
  setdiff(meta_cols) %>%
  .[grepl("^(GCA_|GCF_)", .)]

n_isolates <- length(isolate_cols)
cat("Total isolates detected:", n_isolates, "\n")

# ============================================================
# 2. Compute prevalence and pangenome category per gene
# ============================================================
gpa_long <- gpa %>%
  select(Gene, all_of(isolate_cols)) %>%
  pivot_longer(all_of(isolate_cols), names_to = "isolate", values_to = "present") %>%
  mutate(present = as.integer(!is.na(present) & present != ""))

gene_prevalence <- gpa_long %>%
  group_by(Gene) %>%
  summarise(
    n_present = sum(present),
    prevalence = n_present / n_isolates,
    .groups = "drop"
  ) %>%
  mutate(
    pangenome_category = case_when(
      prevalence >= CORE_THRESHOLD  ~ "core",
      prevalence <  CLOUD_THRESHOLD ~ "cloud",
      TRUE                          ~ "shell"
    )
  )

cat("\nPangenome category breakdown:\n")
print(table(gene_prevalence$pangenome_category))

# ============================================================
# 3. Join with virulence lookup table
# ============================================================
master_lookup <- read_csv(MASTER_LOOKUP, show_col_types = FALSE)

virulence_with_category <- master_lookup %>%
  left_join(gene_prevalence, by = "Gene")

write_csv(virulence_with_category, OUT_FILE)

cat("\nVirulence genes with pangenome category written to:", OUT_FILE, "\n")
print(virulence_with_category)

# ============================================================
# 4. SANITY CHECK: known core virulence genes per manuscript
#    should all classify as "core" here, and should NOT appear
#    as Coinfinder nodes if Coinfinder was correctly restricted
#    to shell genes (15-95%)
# ============================================================
expected_core_genes <- c("tig", "speB", "slo", "ska", "sdaB", "scpA", "nga", "hylA")

sanity_check <- virulence_with_category %>%
  filter(Gene %in% expected_core_genes | virulence_class %in% expected_core_genes)

cat("\n--- SANITY CHECK: expected core virulence genes ---\n")
print(sanity_check %>% select(Gene, virulence_class, prevalence, pangenome_category))

mismatches <- sanity_check %>% filter(pangenome_category != "core")
if (nrow(mismatches) > 0) {
  cat("\nWARNING:", nrow(mismatches), "expected-core virulence gene(s) did NOT classify as core:\n")
  print(mismatches)
} else {
  cat("\nAll expected core virulence genes classified as core. Good.\n")
}

cat("\nAny of these genes appearing as Coinfinder/Gephi nodes would indicate\n")
cat("Coinfinder input was not correctly restricted to shell genes (15-95%).\n")
