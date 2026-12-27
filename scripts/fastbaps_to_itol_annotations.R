library(RColorBrewer)
setwd("path/to/panaroo_results")  # <-- update this

# ---- Edit these ----
input_file    <- "fastbaps_clusters.csv"
output_file   <- "fastbaps_itol_annotations.txt"
dataset_label <- "Clusters"
# --------------------

# 15 maximally distinct colors (Kelly palette)
kelly_colors <- c(
  "#E6194B", # red
  "#3CB44B", # green
  "#4363D8", # blue
  "#F58231", # orange
  "#911EB4", # purple
  "#42D4F4", # cyan
  "#F032E6", # magenta
  "#469990", # teal
  "#9A6324", # brown
  "#800000", # maroon
  "#AAFFC3", # mint
  "#FFE119", # yellow
  "#DCBEFF", # lavender
  "#000075", # navy
  "#A9A9A9"  # grey
)

df <- read.csv(input_file, stringsAsFactors = FALSE)

unique_clusters <- sort(unique(df$cluster))
n <- length(unique_clusters)
if (n > length(kelly_colors)) stop("More clusters than available colors!")

cluster_color <- setNames(kelly_colors[1:n], unique_clusters)

con <- file(output_file, "w")
writeLines(c(
  "DATASET_COLORSTRIP",
  "SEPARATOR TAB",
  paste0("DATASET_LABEL\t", dataset_label),
  paste0("COLOR\t", kelly_colors[1]),
  "DATA"
), con)

for (i in seq_len(nrow(df))) {
  isolate <- df$isolate[i]
  cluster <- df$cluster[i]
  color   <- cluster_color[as.character(cluster)]
  writeLines(paste(isolate, color, paste0("Cluster_", cluster), sep = "\t"), con)
}

close(con)
cat(sprintf("Done! %d entries, %d clusters -> %s\n", nrow(df), n, output_file))
