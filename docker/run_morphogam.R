library(MorphoGAM)

# Get command line arguments
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: run_morphogam.R <input_csv> <output_csv>")
}

input_file <- args[1]
output_file <- args[2]

# Read PCA coordinates with header
# Input format: donor_id/donor1/donor, PC1, PC2
data <- read.csv(input_file, header = TRUE)

# Auto-detect donor column name (supports donor_id, donor1, donor)
donor_col <- intersect(c("donor_id", "donor1", "donor"), names(data))
if (length(donor_col) == 0) {
  stop("No donor column found (expected donor_id, donor1, or donor)")
}
donor_ids <- data[[donor_col[1]]]
pca_matrix <- as.matrix(data[, c("PC1", "PC2")])

# Run CurveFinder - this finds the principal curve
fit <- CurveFinder(pca_matrix)

# Extract trajectory scores (t coordinate from xyt)
t_scores <- fit$xyt[, "t"]

# Create output dataframe with donor_id and trajectory scores
output_df <- data.frame(donor_id = donor_ids, trajectory_score = t_scores)

# Write output with header
write.csv(output_df, output_file, row.names = FALSE)
