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
chr <- 26  # Number of chromosomes for the species
prsice_R <- "/prsice/PRSice.R"
prsice_linux <- "/prsice/PRSice_linux"
hiblup <- "/hiblup/hiblup"
ld <- "/ldpanel"

cat(sprintf("\n========== Start PRSice2 & HiBLUP processing for trait: %s ==========\n", trait))

# ==============================================================================
# 2. Relative path configuration and directory creation
# ==============================================================================
# Default to being in the corresponding trait directory, using relative paths
gwas_dir <- "gwas"
results_dir <- "prsice2"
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
res_list <- list()

cat(sprintf("=== Starting 5-fold PRS computation using PRSice2 for trait %s ===\n\n", trait))

# ==============================================================================
# 5. Execute 5-Fold Loop
# ==============================================================================
for (i in 1:5) {
  cat(sprintf(">>> Processing Fold %d for trait %s \n", i, trait))
  
  # --- File paths for the current fold ---
  sumstats <- file.path(gwas_dir, sprintf("mlma_fold%d.mlma", i))
  test_prefix <- file.path(gwas_dir, sprintf("test_fold%d", i))
  test_phe <- file.path(gwas_dir, sprintf("test_pheno_fold%d.txt", i))
  
  res_mlma <- file.path(results_dir, sprintf("mlma_fold%d.mlma", i))
  test_phe_with_header <- file.path(results_dir, sprintf("test_pheno_fold%d_header.txt", i))
  
  # --- 5.1 Format test phenotype (add header) ---
  test_pheno_dt <- fread(test_phe, header = FALSE)
  setnames(test_pheno_dt, c("FID", "IID", "pheno"))
  fwrite(test_pheno_dt, test_phe_with_header, sep = "\t", col.names = TRUE, na = "NA", quote = FALSE)
  
  # --- 5.2 Format summary statistics (add header) ---
  mlma <- fread(sumstats)
  setnames(mlma, c("Chr", "SNP", "BP", "A1", "A2", "MAF", "BETA", "SE", "P"))
  fwrite(mlma, res_mlma, sep = "\t", col.names = TRUE)
  
  # --- 5.3 PRSice2: Calculate PGS ---
  # Replaced hardcoded '--num-auto 26' with dynamic '--num-auto %d' using the 'chr' variable
  system(sprintf("Rscript %s --prsice %s --base %s --target %s --binary-target F --pheno %s --num-auto %d --stat BETA --seed 123 --ld %s --out %s/res_fold%d --thread 20 --clump-kb 50kb --clump-r2 0.2 --print-snp",
                 prsice_R, prsice_linux, res_mlma, test_prefix, test_phe_with_header, chr, ld, results_dir, i), ignore.stdout = TRUE)
  
  # --- 5.4 Extract Main SNPs based on best threshold ---
  summ_dt <- fread(file.path(results_dir, sprintf("res_fold%d.summary", i)))
  best_th <- summ_dt$Threshold
  
  snp_dt <- fread(file.path(results_dir, sprintf("res_fold%d.snp", i)))
  main_snps <- snp_dt[P < best_th, SNP]
  fwrite(data.table(SNP = main_snps), file.path(results_dir, sprintf("main_snps_fold%d.txt", i)), col.names = FALSE)
  
  # --- 5.5 Create all_pheno with NA for test set (for HiBLUP) ---
  all_pheno <- copy(pheno)
  all_pheno[folds[[i]], pheno := NA]
  fwrite(all_pheno, file.path(results_dir, sprintf("all_pheno_fold%d.txt", i)), sep = "\t", col.names = FALSE, na = "NA", quote = FALSE)
  
  # --- 5.6 HiBLUP: Build G1 main effect GRM ---
  system(sprintf("%s --make-xrm --code-method 1 --bfile %s --extract %s/main_snps_fold%d.txt --add --threads 20 --out %s/g1_fold%d",
                 hiblup, geno_prefix, results_dir, i, results_dir, i), ignore.stdout = TRUE)
  
  # --- 5.7 HiBLUP: Dual-component prediction ---
  system(sprintf("%s --single-trait --pheno %s/all_pheno_fold%d.txt --pheno-pos 3 --xrm %s/g1_fold%d.GA --add --r2 --threads 20 --out %s/pred_fold%d",
                 hiblup, results_dir, i, results_dir, i, results_dir, i), ignore.stdout = TRUE)
  
  # --- 5.8 Evaluate Predictions ---
  pred_dt <- fread(file.path(results_dir, sprintf("pred_fold%d.rand", i)))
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
  
  # --- 5.9 Save PRS.R2 and Num_SNP summary ---
  res_list[[i]] <- data.frame(
    Fold = i,
    PRS.R2 = summ_dt$PRS.R2,
    Num_SNP = summ_dt$Num_SNP
  )
}

# ==============================================================================
# 6. Summarize and Save Results
# ==============================================================================
# Output Fold Thresholds & Num_SNP
all_res <- rbindlist(res_list)
fwrite(all_res, file.path(results_dir, "res_Fold_Threshold_NumSNP.txt"), sep = "\t")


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



fwrite(cv_results, file.path(results_dir, "PRSICE2_Results.txt"), sep = "\t", quote = FALSE)
cat(sprintf("\n========== PRSice2 & HiBLUP analysis for trait %s completed! ==========\n", trait))