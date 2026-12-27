library(dplyr)
library(readr)

# ============================================================
# SET THESE PATHS
# ============================================================
setwd("path/to/panaroo_results")  # <-- update this

NODES_FILE     <- "path/to/coinfinder_results/coin_asso_nodes.tsv"
VIRULENCE_FILE <- "gene_pangenome_categories.csv"
OUT_FILE       <- "coin_asso_nodes_with_virulence.csv"

# ============================================================
# 1. Load Coinfinder nodes and virulence lookup
# ============================================================
nodes <- read_tsv(NODES_FILE, show_col_types = FALSE)
virulence <- read_csv(VIRULENCE_FILE, show_col_types = FALSE)

# ============================================================
# 2. Join on gene ID (nodes$ID <-> virulence$Gene)
# ============================================================
nodes_annotated <- nodes %>%
  left_join(virulence %>% select(Gene, virulence_class), by = c("ID" = "Gene")) %>%
  mutate(
    is_virulence    = ifelse(!is.na(virulence_class), 1, 0),
    virulence_class = ifelse(is.na(virulence_class), "none", virulence_class)
  )

write_csv(nodes_annotated, OUT_FILE)

# ============================================================
# 3. Summary
# ============================================================
cat("Total nodes in network:", nrow(nodes), "\n")
cat("Nodes matched to a virulence gene:", sum(nodes_annotated$is_virulence == 1), "\n")
cat("\nVirulence classes found among network nodes:\n")
print(nodes_annotated %>% filter(is_virulence == 1) %>% count(virulence_class, sort = TRUE))

cat("\nSaved to:", OUT_FILE, "\n")
cat("Import this into Gephi's Data Laboratory (Import Spreadsheet), matching on the 'Id' column,\n")
cat("then use Appearance > Nodes > Size (Ranking, on is_virulence) and\n")
cat("Appearance > Nodes > Color (Partition, on is_virulence or virulence_class) to style the network.\n")
