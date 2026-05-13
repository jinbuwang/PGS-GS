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
k_folds <- 5
threads <- 20
chr <- 26 ### Number of chromosomes for the species
plink <- "/plink"  ### Path to the PLINK software

cat(sprintf("\n========== Start processing trait: %s ==========\n", trait))

# ==============================================================================
# 2. Relative path configuration and directory creation
# ==============================================================================
# Default to being in the corresponding trait directory, using relative paths
pheno_file <- paste0(trait, "_phe.txt")
geno_prefix <- trait  

gwas_dir <- "gwas"
folds_dir <- "folds"
dir.create(gwas_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(folds_dir, showWarnings = FALSE, recursive = TRUE)

# ==============================================================================
# 3. Read phenotype and cross-validation splits
# ==============================================================================
pheno <- fread(pheno_file, header = TRUE)
setnames(pheno, c("FID", "IID", "pheno"))
n <- nrow(pheno)

folds <- readRDS(file.path(folds_dir, "folds_5fold_seed123.rds"))

# ==============================================================================
# 4. Execute K-Fold loop analysis
# ==============================================================================
for (i in 1:k_folds) {
  cat(sprintf("\n>>> Processing Fold %d / %d ...\n", i, k_folds))
  
  test_idx <- folds[[i]]
  train_idx <- setdiff(seq_len(n), test_idx)
  
  # --- 4.1 Generate keep files ---
  train_keep_file <- file.path(folds_dir, sprintf("train_keep_fold%d.txt", i))
  test_keep_file <- file.path(folds_dir, sprintf("test_keep_fold%d.txt", i))
  
  fwrite(pheno[train_idx, .(FID, IID)], train_keep_file, sep = "\t", col.names = FALSE)
  fwrite(pheno[test_idx, .(FID, IID)], test_keep_file, sep = "\t", col.names = FALSE)
  
  # --- 4.2 Extract PLINK files for training and testing sets ---
  train_bed <- file.path(gwas_dir, sprintf("train_fold%d", i))
  test_bed <- file.path(gwas_dir, sprintf("test_fold%d", i))
  
  system(sprintf("%s --bfile %s --keep %s --make-bed --chr-set %d --out %s", 
                 plink, geno_prefix, train_keep_file, chr, train_bed), ignore.stdout = TRUE)
  system(sprintf("%s --bfile %s --keep %s --make-bed --chr-set %d --out %s", 
                 plink, geno_prefix, test_keep_file, chr, test_bed), ignore.stdout = TRUE)
  
  # --- 4.3 Write corresponding phenotype files for training and testing sets ---
  train_pheno_file <- file.path(gwas_dir, sprintf("train_pheno_fold%d.txt", i))
  test_pheno_file <- file.path(gwas_dir, sprintf("test_pheno_fold%d.txt", i))
  
  fwrite(pheno[train_idx, ], train_pheno_file, sep = "\t", col.names = FALSE)
  fwrite(pheno[test_idx, ], test_pheno_file, sep = "\t", col.names = FALSE)
  
  # --- 4.4 Calculate GRM on the training set ---
  grm_prefix <- file.path(gwas_dir, sprintf("grm_fold%d", i))
  system(sprintf("gcta --bfile %s --make-grm --autosome-num %d --out %s --thread-num %d", 
                 train_bed, chr, grm_prefix, threads), ignore.stdout = TRUE)
  
  # --- 4.5 Run MLMA on the training set ---
  mlma_out <- file.path(gwas_dir, sprintf("mlma_fold%d", i))
  system(sprintf("gcta --mlma --bfile %s --grm %s --pheno %s --out %s --autosome-num %d --thread-num %d", 
                 train_bed, grm_prefix, train_pheno_file, mlma_out, chr, threads), ignore.stdout = TRUE)
  
  cat(sprintf("  Fold %d analysis completed.\n", i))
}

cat(sprintf("\n========== 5-Fold GWAS analysis for trait %s completed successfully! ==========\n", trait))