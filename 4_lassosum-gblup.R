#!/usr/bin/env Rscript
# ==============================================================================
# Load necessary libraries
# ==============================================================================
library(data.table)

# ==============================================================================
# 1. Global parameter settings
# ==============================================================================
# Define the trait name directly in the script
trait <- "trait"

set.seed(123)
hiblup <- "/hiblup/hiblup"
threads <- 20  
epsilon <- 1e-10

cat(sprintf("\n========== Start Lassosum2 & HiBLUP processing for trait: %s ==========\n", trait))

# ==============================================================================
# 2. Relative path configuration and directory creation
# ==============================================================================
results_dir <- "lassosum2_gblup"
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

geno_prefix <- trait
pheno_file <- paste0(trait, "_phe.txt")

# ==============================================================================
# 3. Read phenotype and cross-validation splits
# ==============================================================================
pheno <- fread(pheno_file, header = TRUE)
setnames(pheno, c("FID", "IID", "pheno"))
n <- nrow(pheno)

folds <- readRDS("folds/folds_5fold_seed123.rds")

# ==============================================================================
# 4. Initialize result containers
# ==============================================================================
cv_results <- data.table(
  Fold = integer(),
  COR = numeric(),
  MSE = numeric(),
  MAE = numeric()
)

cat(sprintf("=== Starting 5-fold GBLUP using lassosum SNPs weighted by abs(beta) for trait %s ===\n\n", trait))

# ==============================================================================
# 5. Execute 5-Fold Loop
# ==============================================================================
for (i in 1:5) {
  cat(sprintf(">>> Processing Fold %d for trait %s \n", i, trait))
  
  # --- 5.1 Read lassosum outputs (all SNPs) ---
  beta_file <- file.path("lassosum", sprintf("best_beta_fold%d.txt", i))
  beta_dt <- fread(beta_file)
  setnames(beta_dt, c("chr", "rsid", "pos", "a1", "a0", "beta_lassosum2"))
  
  # --- 5.2 Handle beta == 0 (assign extremely small value) ---
  beta_dt[beta_lassosum2 == 0, beta_lassosum2 := epsilon]
  
  # --- 5.3 Calculate weights: abs(beta_lassosum2) ---
  weights <- (beta_dt$beta_lassosum2)^2
  weight_dt <- data.table(SNP = beta_dt$rsid, weight = weights)
  weight_file <- file.path(results_dir, sprintf("weights_fold%d.txt", i))
  fwrite(weight_dt, weight_file, sep = "\t", col.names = TRUE, quote = FALSE, row.names = FALSE)
  
  # --- 5.4 Format test phenotype (set test set pheno to NA) ---
  all_pheno <- copy(pheno)
  all_pheno[folds[[i]], pheno := NA]
  all_pheno_file <- file.path(results_dir, sprintf("all_pheno_fold%d.txt", i))
  fwrite(all_pheno, all_pheno_file, sep = "\t", col.names = FALSE, na = "NA", quote = FALSE)
  
  # --- 5.5 HiBLUP: Build  GRM ---
  g1_out <- file.path(results_dir, sprintf("g1_fold%d", i))
  system(sprintf("%s --make-xrm --code-method 1 --bfile %s --add --snp-weight %s --threads %d --out %s",
                 hiblup, geno_prefix, weight_file, threads, g1_out), ignore.stdout = TRUE)
  
  # --- 5.6 HiBLUP ---
  pred_out <- file.path(results_dir, sprintf("pred_fold%d", i))
  system(sprintf("%s --single-trait --pheno %s --pheno-pos 3 --xrm %s.GA --add --r2 --threads %d --out %s",
                 hiblup, all_pheno_file, g1_out, threads, pred_out), ignore.stdout = TRUE)
  
  # --- 5.7 Evaluate Predictions ---
  pred_dt <- fread(sprintf("%s.rand", pred_out))
  # Match IIDs between phenotype and predictions
  pred_values <- pred_dt[[sprintf("g1_fold%d.GA", i)]][match(pheno[folds[[i]]]$IID, pred_dt$ID)]
  true_values <- pheno[folds[[i]]]$pheno
  
  cor_this <- cor(pred_values, true_values, use = "complete.obs")
  mse_this <- mean((pred_values - true_values)^2, na.rm = TRUE)
  mae_this <- mean(abs(pred_values - true_values), na.rm = TRUE)
  
  cv_results <- rbind(cv_results,
                      data.table(Fold = i, COR = cor_this, MSE = mse_this, MAE = mae_this))
  
  cat(sprintf("  Fold %d: r = %.5f, MSE = %.5f, MAE = %.5f for trait %s\n",
              i, cor_this, mse_this, mae_this, trait))
}

# ==============================================================================
# 6. Summarize and Save Results
# ==============================================================================

cat("\n================================================\n")
cat(sprintf(" 5-fold CV Final Results for trait %s \n", trait))
cat("================================================\n")
cat(sprintf("Mean Pearson r : %.4f (± %.4f)\n", mean(cv_results$COR), sd(cv_results$COR)))
cat(sprintf("Mean MSE       : %.4f (± %.4f)\n", mean(cv_results$MSE), sd(cv_results$MSE)))
cat(sprintf("Mean MAE       : %.4f (± %.4f)\n", mean(cv_results$MAE), sd(cv_results$MAE)))
cat("================================================\n")

# Save final average results
cv_results_avg <- data.table(
  Fold = "Mean",
  COR = mean(cv_results$COR),
  MSE = mean(cv_results$MSE),
  MAE = mean(cv_results$MAE)
)

# Convert Fold column to character before rbind to match "Mean"
cv_results[, Fold := as.character(Fold)]
cv_results <- rbind(cv_results, cv_results_avg)


fwrite(cv_results, file.path(results_dir, "LASSOSUM2_GBLUP_Results.txt"), sep = "\t", quote = FALSE)
cat(sprintf("\n========== Lassosum & HiBLUP analysis for trait %s completed! ==========\n", trait))