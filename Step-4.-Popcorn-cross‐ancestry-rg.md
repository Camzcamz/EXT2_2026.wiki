This page documents the pipeline for **estimating the cross-ancestry genetic correlation** between the AFR 1KG-like and EUR 1KG-like externalizing GWAS using [Popcorn](https://github.com/brielin/Popcorn). Analyses are conducted in R (Step 1) and bash (Step 2-3).

---
## Table of Contents
- [Overview](#overview)
- [Step 1 — Prepare GWAS Input Files](#step-1--prepare-gwas-input-files)
- [Step 2 — Estimate Cross-Ancestry LD Scores](#step-2--estimate-cross-ancestry-ld-scores)
- [Step 3 — Estimate Cross-Ancestry Genetic Correlation](#step-3--estimate-cross-ancestry-genetic-correlation)

---
## Overview
This code assumes the following directory structure:
- `ref/` — contains all reference files
  - `1KG_AFR_AF_maf005.txt.gz` — AFR allele frequency file (MAF ≥ 0.005) created from the AFR 1KG superpopulation
  - `1KG_EUR_AF_maf005.txt.gz` — EUR allele frequency file (MAF ≥ 0.005) created from the EUR 1KG superpopulation
  - `POP_X_LD/` — cross-ancestry LD score files and AFR & EUR 1KG reference panel bfiles
- `results/` — AFR and EUR GWAS summary statistics
- `output/` — Popcorn output directory for formatted GWAS input files and rg results
- `Popcorn/` — [Popcorn](https://github.com/brielin/Popcorn) program folder

All paths in the code are written relative to a single base directory, which the user sets once at the start of the script.

---
## Step 1 — Prepare GWAS Input Files
This step formats the AFR and EUR GWAS summary statistics for Popcorn input. The required column format is: rsid a1 a2 af N beta SE Z P CHR BP.
Allele frequencies (`af`) are derived from ancestry-matched 1KG allele frequency reference files (MAF ≥ 0.005), with effect allele frequency (`EAF`) computed as `1 - ALT_AF` after allele matching.

> **Outputs:** `EXTERNALIZING_GWAS_AFR_Q_05192025_POP.txt`, `EXTERNALIZING_GWAS_EUR_Q_05192025_POP.txt`

```r
library(dplyr)
library(data.table)

# Set your working directory
setwd("~/your/directory")

## AFR 
AFR_ref <- fread("ref/1KG_AFR_AF_maf005.txt.gz")
AFR_ref <- dplyr::select(AFR_ref, RSID, REF, ALT, AF_ALT_AFR_1000G)
names(AFR_ref) <- c("SNP", "REF", "ALT", "af")

AFR_df <- fread("results/EXTERNALIZING_GWAS_AFR_Q_05192025.txt.gz")
AFR_ref_df <- left_join(AFR_df, AFR_ref, by = "SNP")

# Allele frequency alignment
AFR_ref_df$ALT_AF <- with(AFR_ref_df,
  ifelse((REF == A1) & (ALT == A2), af,
  ifelse((REF == A2) & (ALT == A1), 1 - af, NA)))
AFR_ref_df$ALT_AF <- as.numeric(AFR_ref_df$ALT_AF)
AFR_ref_df$EAF <- 1 - AFR_ref_df$ALT_AF

AFR_df <- dplyr::select(AFR_ref_df, SNP, A1, A2, EAF, N, BETA, SE, Z, P, CHR, BP)

names(AFR_df) <- c("rsid", "a1", "a2", "af", "N", "beta", "SE", "Z", "P", "CHR", "BP")

AFR_df$N <- round(AFR_df$N, digits = 0)

write.table(AFR_df, "output/EXTERNALIZING_GWAS_AFR_Q_05192025_POP.txt",
            sep = "\t", col.names = TRUE, row.names = FALSE, quote = FALSE)

## EUR 
EUR_ref <- fread("ref/1KG_EUR_AF_maf005.txt.gz")
EUR_ref <- dplyr::select(EUR_ref, RSID, REF, ALT, AF_ALT_EUR_1000G)
names(EUR_ref) <- c("SNP", "REF", "ALT", "af")

EUR_df <- fread("results/EXTERNALIZING_GWAS_EUR_Q_05192025.txt.gz")
EUR_ref_df <- left_join(EUR_df, EUR_ref, by = "SNP")

# Allele frequency alignment
EUR_ref_df$ALT_AF <- with(EUR_ref_df,
  ifelse((REF == A1) & (ALT == A2), af,
  ifelse((REF == A2) & (ALT == A1), 1 - af, NA)))
EUR_ref_df$ALT_AF <- as.numeric(EUR_ref_df$ALT_AF)
EUR_ref_df$EAF <- 1 - EUR_ref_df$ALT_AF

EUR_df <- dplyr::select(EUR_ref_df, SNP, A1, A2, EAF, N, BETA, SE, Z, P, CHR, BP)

names(EUR_df) <- c("rsid", "a1", "a2", "af", "N", "beta", "SE", "Z", "P", "CHR", "BP")

EUR_df$N <- round(EUR_df$N, digits = 0)

write.table(EUR_df, "output/EXTERNALIZING_GWAS_EUR_Q_05192025_POP.txt",
            sep = "\t", col.names = TRUE, row.names = FALSE, quote = FALSE)
```

---
## Step 2 — Estimate Cross-Ancestry LD Scores

Cross-ancestry LD scores were computed from 1KG EUR and AFR reference panels (MAF set to 0.01, chromosomes 1–22, no duplicates, MHC excluded). Two sets of scores are computed: with and without the `--gen_effect` flag. For more details, see [Popcorn](https://github.com/brielin/Popcorn).

Before running Popcorn, create and activate a dedicated Python environment and install the package :

> **Outputs:** `EUR_AFR_POP_ld_scores.cscore`, `EUR_AFR_POP_ld_scores_gen_effect.cscore`

```bash
cd ~/your/directory/Popcorn
python3 -m venv .venv
source .venv/bin/activate
pip install -e .
cd ~/your/directory/

# Without --gen_effect (for standard cross-ancestry rg)
popcorn compute --SNPs_to_store 50000 \
  --bfile1 ref/POP_X_LD/all_phase3_king2d_eur_snps_maf01_1_22_no_dup_exc_chr_merged_no_mhc \
  --bfile2 ref/POP_X_LD/all_phase3_king2d_afr_snps_maf01_1_22_no_dup_exc_chr_merged_no_mhc \
  ref/POP_X_LD/EUR_AFR_POP_ld_scores.cscore

# With --gen_effect (for genetic effect correlation)
popcorn compute --SNPs_to_store 50000 \
  --bfile1 ref/POP_X_LD/all_phase3_king2d_eur_snps_maf01_1_22_no_dup_exc_chr_merged_no_mhc \
  --bfile2 ref/POP_X_LD/all_phase3_king2d_afr_snps_maf01_1_22_no_dup_exc_chr_merged_no_mhc \
  --gen_effect \
  ref/POP_X_LD/EUR_AFR_POP_ld_scores_gen_effect.cscore
```

---
## Step 3 — Estimate Cross-Ancestry Genetic Correlation
Cross-ancestry rg is estimated using `popcorn fit`. Two models are run: the standard cross-ancestry genetic correlation model and the genetic effect correlation model. For more details, see [Popcorn](https://github.com/brielin/Popcorn).

> **Outputs:** `EXTERNALIZING_GWAS_EUR_AFR_rg.txt`, `EXTERNALIZING_GWAS_EUR_AFR_rg_gen_effect.txt`

```bash
# Standard cross-ancestry rg (without --gen_effect)
popcorn fit -v 1 \
  --cfile ref/POP_X_LD/EUR_AFR_POP_ld_scores.cscore \
  --maf 0.01 \
  --sfile1 output/EXTERNALIZING_GWAS_EUR_Q_05192025_POP.txt \
  --sfile2 output/EXTERNALIZING_GWAS_AFR_Q_05192025_POP.txt \
  output/EXTERNALIZING_GWAS_EUR_AFR_rg.txt

# Genetic effect correlation (with --gen_effect)
popcorn fit -v 1 \
  --cfile ref/POP_X_LD/EUR_AFR_POP_ld_scores_gen_effect.cscore \
  --maf 0.01 \
  --gen_effect \
  --sfile1 output/EXTERNALIZING_GWAS_EUR_Q_05192025_POP.txt \
  --sfile2 output/EXTERNALIZING_GWAS_AFR_Q_05192025_POP.txt \
  output/EXTERNALIZING_GWAS_EUR_AFR_rg_gen_effect.txt
```