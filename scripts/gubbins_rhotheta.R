# Input: per-branch table from concatenate_per_branch_stats.sh (written there as combined_per_branch_statistics.csv; this script expects it saved as combined_per_branch_statistics_all_genes.csv).
#gubbins rho/theta analysis
setwd("path/to/gubbins_results")  # folder containing combined_per_branch_statistics_all_genes.csv
# Load libraries
library(dplyr)
library(ggplot2)
library(readr)

# =====================
# 1. Load Data
# =====================
data <- read_tsv("combined_per_branch_statistics_all_genes.csv", show_col_types = FALSE)

# Note: source column is still named "Cluster" in the raw Gubbins output;
# renaming here so all downstream code/labels use "Group" terminology.
data <- data %>% rename(Group = Cluster)

# =====================
# 2. Summary Statistics
# =====================
summary_stats <- data %>%
  group_by(Group) %>%
  summarise(
    mean_rho_theta = mean(`rho/theta`, na.rm = TRUE),
    median_rho_theta = median(`rho/theta`, na.rm = TRUE),
    mean_r_m = mean(`r/m`, na.rm = TRUE),
    median_r_m = median(`r/m`, na.rm = TRUE),
    total_branches = n()
  )

write_csv(summary_stats, "rho_theta_summary_stats_per_group_all_genes.csv")

# =====================
# 3. Add Counts for Axis Labels
# =====================
counts <- data %>%
  group_by(Group) %>%
  summarise(n = n())

data <- data %>%
  left_join(counts, by = "Group") %>%
  mutate(GroupLabel = paste0("Group ", Group, " (n=", n, ")"),
         GroupLabel = factor(GroupLabel, 
                             levels = unique(GroupLabel[order(-n)])))

# =====================
# 4. Boxplot of rho/theta
# =====================
p1 <- ggplot(data, aes(x = GroupLabel, y = `rho/theta`)) +
  geom_boxplot(outlier.shape = NA, fill = "lightblue") +
  geom_jitter(width = 0.2, alpha = 0.3, color = "blue") +
  theme_minimal() +
  labs(
    x = "Group (with number of branches)",
    y = "rho/theta",
    title = "Distribution of rho/theta per Group"
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# =====================
# 5. Violin Plot of r/m
# =====================
p2 <- ggplot(data, aes(x = GroupLabel, y = `r/m`)) +
  geom_violin(trim = FALSE, fill = "lightgreen") +
  geom_jitter(width = 0.2, alpha = 0.3, color = "darkgreen") +
  theme_minimal() +
  labs(
    x = "Group (with number of branches)",
    y = "r/m",
    title = "Distribution of r/m per Group"
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# =====================
# 6. Save & Show Plots
# =====================
ggsave("rho_theta_boxplot.png", plot = p1, width = 8, height = 6, bg = "white")
ggsave("r_m_violin_plot.png", plot = p2, width = 8, height = 6, bg = "white")

# Display in R session
print(p1)
print(p2)

print("Summary statistics and plots saved successfully.")

# Range of mean r/m across groups
r_m_range <- summary_stats %>%
  summarise(
    min_mean_r_m = min(mean_r_m, na.rm = TRUE),
    max_mean_r_m = max(mean_r_m, na.rm = TRUE)
  )

print(r_m_range)

# =====================
# Summary statistics for reporting
# =====================

# ---- Overall statistics (all branches) ----
overall_stats <- data %>%
  summarise(
    mean_rho_theta = mean(`rho/theta`, na.rm = TRUE),
    median_rho_theta = median(`rho/theta`, na.rm = TRUE),
    mean_r_m = mean(`r/m`, na.rm = TRUE),
    median_r_m = median(`r/m`, na.rm = TRUE)
  )

print("Overall statistics (all branches):")
print(overall_stats)


# ---- Per-group means and medians ----
group_stats <- data %>%
  group_by(Group) %>%
  summarise(
    mean_rho_theta = mean(`rho/theta`, na.rm = TRUE),
    median_rho_theta = median(`rho/theta`, na.rm = TRUE),
    mean_r_m = mean(`r/m`, na.rm = TRUE),
    median_r_m = median(`r/m`, na.rm = TRUE),
    n_branches = n()
  )

print("Per-group statistics:")
print(group_stats)


# ---- Variance within groups ----
within_variance <- data %>%
  group_by(Group) %>%
  summarise(
    var_rho_theta = var(`rho/theta`, na.rm = TRUE),
    var_r_m = var(`r/m`, na.rm = TRUE)
  )

mean_within_var_rho_theta <- mean(within_variance$var_rho_theta, na.rm = TRUE)
mean_within_var_r_m <- mean(within_variance$var_r_m, na.rm = TRUE)

cat("\nMean within-group variance:\n")
cat("rho/theta:", mean_within_var_rho_theta, "\n")
cat("r/m:", mean_within_var_r_m, "\n")


# ---- Variance across groups (variance of group means) ----
across_var_rho_theta <- var(group_stats$mean_rho_theta, na.rm = TRUE)
across_var_r_m <- var(group_stats$mean_r_m, na.rm = TRUE)

cat("\nVariance across groups (variance of group means):\n")
cat("rho/theta:", across_var_rho_theta, "\n")
cat("r/m:", across_var_r_m, "\n")
