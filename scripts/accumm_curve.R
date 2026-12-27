# Pangenome accumulation curve (Heaps' law fit) with AIC comparison of open vs closed models.
# Adapted from a script by Omar Cornejo; modified to read Panaroo's gene_presence_absence.Rtab.
# Load necessary libraries
library(ggplot2)
library(tidyr)
setwd("path/to/panaroo_results")  # folder containing gene_presence_absence.Rtab (Panaroo output)

##############################

# 1. Generate or Load Data
# Rows = Gene Clusters, Columns = Genomes
# Replace this with: df <- read.csv("your_matrix.csv", row.names = 1)

num_genes <- 6568
num_genomes <- 1892
# Load Panaroo presence/absence matrix
pa_raw <- read.table(
  "gene_presence_absence.Rtab",
  header = TRUE, sep = "\t", row.names = 1, check.names = FALSE
)
df <- as.data.frame(pa_raw)  # genes x genomes, already 0/1


##############################

# 2. Rarefaction Function
calculate_accumulation <- function(data, permutations = 100) {
  n_genomes <- ncol(data)
  acc_matrix <- matrix(NA, nrow = permutations, ncol = n_genomes)
  
  for (i in 1:permutations) {
    # Randomly shuffle the order of the columns (genomes)
    shuffled_idx <- sample(1:n_genomes)
    temp_data <- data[, shuffled_idx]
    
    # Calculate cumulative presence (count genes with sum > 0 at each step)
    # cumsum across rows for each genome step
    cumulative_sums <- apply(temp_data, 1, cumsum)
    # Transpose back and check how many are > 0
    acc_matrix[i, ] <- colSums(t(cumulative_sums) > 0)
  }
  
  # Return data frame with Mean and SD
  results <- data.frame(
    Genomes = 1:n_genomes,
    Mean_Genes = colMeans(acc_matrix),
    SD_Genes = apply(acc_matrix, 2, sd)
  )
  return(results)
}

# Run the calculation
accumulation_results <- calculate_accumulation(df, permutations = 50)

# 3. Fit Heaps' Law Model
# Formula: n = K * N^gamma
fit <- nls(Mean_Genes ~ K * (Genomes^gamma), 
           data = accumulation_results, 
           start = list(K = accumulation_results$Mean_Genes[1], gamma = 0.5))

summary_fit <- summary(fit)
K_val <- as.numeric(coef(fit)["K"])
gamma_val <- as.numeric(coef(fit)["gamma"])

# 4. Visualization
ggplot(accumulation_results, aes(x = Genomes, y = Mean_Genes)) +
  geom_errorbar(aes(ymin = Mean_Genes - SD_Genes, ymax = Mean_Genes + SD_Genes), 
                width = 0.2, alpha = 0.3) +
  geom_point(color = "steelblue", size = 2) +
  stat_function(fun = function(x) K_val * (x^gamma_val), 
                color = "red", size = 1) +
  labs(title = "Pangenome Accumulation Curve (Heaps' Law)",
       subtitle = paste0("Model: n = ", round(K_val, 2), " * N^", round(gamma_val, 3)),
       x = "Number of Genomes",
       y = "Total Gene Clusters") +
  theme_minimal()

# Print the parameters
cat("Estimated Gamma (gamma):", gamma_val, "\n")




################################
### Some additional code I had to use AIC to compare open vs close models
################################

# 1. Define the Models
# Model 1: Heaps' Law (Open)
# Formula: y = K * x^gamma
fit_heaps <- nls(Mean_Genes ~ K * (Genomes^gamma), 
                 data = accumulation_results, 
                 start = list(K = accumulation_results$Mean_Genes[1], gamma = 0.5))

# Model 2: Asymptotic Model (Closed)
# Formula: y = A * (1 - exp(-B * x))
# A is the horizontal asymptote (the total predicted pangenome size)
fit_asymp <- nls(Mean_Genes ~ A * (1 - exp(-B * Genomes)), 
                 data = accumulation_results, 
                 start = list(A = max(accumulation_results$Mean_Genes) * 1.2, B = 0.1))

# 2. Compare Models using AIC
# Lower AIC value indicates a better fit
aic_heaps <- AIC(fit_heaps)
aic_asymp <- AIC(fit_asymp)

cat("AIC for Heaps Law (Open):", aic_heaps, "\n")
cat("AIC for Asymptotic (Closed):", aic_asymp, "\n\n")

# Determine the winner
if (aic_heaps < aic_asymp) {
  cat("Conclusion: The Pangenome is likely OPEN (Heaps' Law fits better).\n")
} else {
  cat("Conclusion: The Pangenome is likely CLOSED (Asymptotic model fits better).\n")
}

# 3. Visualization of both fits
ggplot(accumulation_results, aes(x = Genomes, y = Mean_Genes)) +
  geom_point(alpha = 0.5) +
  # Power Law Fit
  stat_function(fun = function(x) coef(fit_heaps)[1] * (x^coef(fit_heaps)[2]), 
                aes(color = "Heaps (Open)"), size = 1) +
  # Asymptotic Fit
  stat_function(fun = function(x) coef(fit_asymp)[1] * (1 - exp(-coef(fit_asymp)[2] * x)), 
                aes(color = "Asymptotic (Closed)"), size = 1) +
  scale_color_manual(name = "Model", values = c("Heaps (Open)" = "red", "Asymptotic (Closed)" = "blue")) +
  labs(title = "Model Comparison: Open vs. Closed Pangenome",
       x = "Number of Genomes",
       y = "Total Gene Clusters") +
  theme_minimal()