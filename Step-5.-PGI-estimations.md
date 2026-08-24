This page documents the pipeline for computing **ancestry-specific and cross-ancestry posterior SNP effect sizes and their respective externalizing polygenic indices** using [PRS-CSx](https://github.com/getian107/PRScsx) and [PLINK 2.0](https://www.cog-genomics.org/plink/2.0/). PRS-CSx integrates GWAS summary statistics from multiple ancestries under coupled continuous shrinkage priors to improve cross-population polygenic prediction. PLINK 2.0 is used to calculate polygenic indices (PGIs) in a target sample. Analyses are conducted in R (Step 1) and bash (Step 2-4).

PGI-outcome regression analyses were harmonized across cohorts. For an example of these analyses, please clone the following repository made available by Richard Karlsson Linnèr `git clone https://bitbucket.org/karlssonlinnerlab/ext_sibling_pgi_analysis`. 

---

## Table of Contents
- [Overview](#overview)
- [Step 1 — Prepare GWAS Input Files](#step-1--prepare-gwas-input-files)
- [Step 2 — Run PRS-CSx (SLURM)](#step-2--run-prs-csx-slurm)
- [Step 3 — Merge Posteriors](#step-3--merge-posteriors)
- [Step 4 — Estimate Polygenic Indices](#step-4--estimate-polygenic-indices)

---

## Overview

This code assumes the following directory structure:

- `ref/` — EUR and AFR LD reference panels constructed using the 1KG reference panel (`ldblk_1kg_eur` and `ldblk_1kg_afr`) and the cross-ancestry HapMap3 SNP reference file (`snpinfo_mult_1kg_hm3`) downloaded from the [PRS-CSx repository](https://github.com/getian107/PRScsx)
- `results/` — EUR and AFR GWAS summary statistics
- `PRScsx/` — formatted GWAS input files and output directory
  - `posteriors/` — merged posterior effect size files
  - `PRScsx_05_19_2025/` — per-chromosome PRS-CSx output files
  - `PGI/` — PLINK2 polygenic index output files
- `tools/` — [PLINK 2.0](https://www.cog-genomics.org/plink/2.0/)

All paths in the code are written relative to a single base directory, which the user sets once at the start of each script.

**GWAS sample sizes used:**

| Ancestry | N |
|----------|---|
| EUR | 3,943,075 |
| AFR | 303,641 |

---

## Step 1 — Prepare GWAS Input Files

This step formats the GWAS summary statistics for PRS-CSx input (columns: `SNP A1 A2 BETA P`) and converts the HapMap3 SNP reference file into `.bim` format for use as the list of SNPs on which to calculate posteriors.

> **Outputs:** `EUR_EXTERNALIZING_2_GWAS_05192025.txt`, `AFR_EXTERNALIZING_2_GWAS_05192025.txt`, `snpinfo_mult_1kg_hm3.bim`

```r
library(dplyr)
library(data.table)

# Set your working directory
setwd("path/to/your/directory")

# EUR GWAS
EUR_df <- fread("results/EXTERNALIZING_GWAS_EUR_Q_05192025.txt.gz")
EUR_df <- dplyr::select(EUR_df, SNP, A1, A2, BETA, P)
write.table(EUR_df,
            "PRScsx/EUR_EXTERNALIZING_2_GWAS_05192025.txt",
            sep = "\t", col.names = TRUE, row.names = FALSE, quote = FALSE)

# AFR GWAS
AFR_df <- fread("results/EXTERNALIZING_GWAS_AFR_Q_05192025.txt.gz")
AFR_df <- dplyr::select(AFR_df, SNP, A1, A2, BETA, P)
write.table(AFR_df,
            "PRScsx/AFR_EXTERNALIZING_2_GWAS_05192025.txt",
            sep = "\t", col.names = TRUE, row.names = FALSE, quote = FALSE)

# HapMap3 SNP list to .bim format 
HM3_df <- fread("ref/ldblk_1kg_eur/snpinfo_mult_1kg_hm3")
HM3_df$V3 <- 0
HM3_df_bim <- dplyr::select(HM3_df, CHR, SNP, V3, BP, A1, A2)
write.table(HM3_df_bim,
            "PRScsx/snpinfo_mult_1kg_hm3.bim",
            sep = "\t", col.names = FALSE, row.names = FALSE, quote = FALSE)
```

---

## Step 2 — Run PRS-CSx (SLURM)

PRS-CSx is run per chromosome in parallel on a SLURM cluster. Each job processes one chromosome for both EUR and AFR GWAS simultaneously, with `--meta=True` to also output meta-analyzed posteriors. The global shrinkage parameter φ is set to auto (`phiauto`).

Adjust `--ref_dir`, `--bim_prefix`, `--sst_file`, `--out_dir`, and SLURM fields `ADJUST` for your cluster environment.


> **Outputs:** per-chromosome posterior files for EUR, AFR, and META, e.g. for chr 1: `EXT2_05192025_chr1_EUR_pst_eff_a1_b0.5_phiauto_chr1.txt`, `EXT2_05192025_chr1_AFR_pst_eff_a1_b0.5_phiauto_chr1.txt`, `EXT2_05192025_chr1_META_pst_eff_a1_b0.5_phiauto_chr1.txt`


```bash
JOB_NAME="PRScsx"
OUTPUT_DIR="/path/to/PRScsx_05_19_2025"

for chrom in {1..22}; do

  cat <<EOT > ${JOB_NAME}_chr${chrom}.sh
#!/bin/bash
#SBATCH -J ${JOB_NAME}_chr${chrom}
#SBATCH -o ${JOB_NAME}_chr${chrom}.o%j
#SBATCH -N ADJUST
#SBATCH -n ADJUST
#SBATCH -p ADJUST
#SBATCH -t 2:00:00
#SBATCH -A ADJUST
#SBATCH --mail-type=all
#SBATCH --mail-user=ADJUST@institution.edu

module load python3

python /path/to/PRScsx/PRScsx.py \
  --ref_dir=/path/to/ref/ \
  --bim_prefix=/path/to/PRScsx/snpinfo_mult_1kg_hm3 \
  --sst_file=/path/to/PRScsx/EUR_EXTERNALIZING_2_GWAS_05192025.txt,/path/to/PRScsx/AFR_EXTERNALIZING_2_GWAS_05192025.txt \
  --n_gwas=3943075,303641 \
  --pop=EUR,AFR \
  --seed=123459921 \
  --meta=True \
  --chrom=${chrom} \
  --out_dir=${OUTPUT_DIR} \
  --out_name=EXT2_05192025_chr${chrom}
EOT

  sbatch /path/to/PRScsx/${JOB_NAME}_chr${chrom}.sh

done
```

---

## Step 3 — Merge Posteriors

Concatenate per-chromosome posterior files into a single genome-wide file for each ancestry and for the meta-analyzed posteriors.

> **Outputs:** `EXT2_AFR_all_chromosomes_05202025.txt`, `EXT2_EUR_all_chromosomes_05202025.txt`, `EXT2_META_all_chromosomes_05202025.txt`


```bash
BASE_DIR=~/...   # set your base directory

POST_DIR="$BASE_DIR/PRScsx/posteriors"
PRSCSX_DIR="$BASE_DIR/PRScsx/PRScsx_05_19_2025"

mkdir -p "$POST_DIR"

# AFR posteriors
> "$POST_DIR/EXT2_AFR_all_chromosomes_05202025.txt"
for chr in {1..22}; do
  cat "$PRSCSX_DIR/EXT2_05192025_chr${chr}_AFR_pst_eff_a1_b0.5_phiauto_chr${chr}.txt" \
    >> "$POST_DIR/EXT2_AFR_all_chromosomes_05202025.txt"
done

# EUR posteriors
> "$POST_DIR/EXT2_EUR_all_chromosomes_05202025.txt"
for chr in {1..22}; do
  cat "$PRSCSX_DIR/EXT2_05192025_chr${chr}_EUR_pst_eff_a1_b0.5_phiauto_chr${chr}.txt" \
    >> "$POST_DIR/EXT2_EUR_all_chromosomes_05202025.txt"
done

# META posteriors
> "$POST_DIR/EXT2_META_all_chromosomes_05202025.txt"
for chr in {1..22}; do
  cat "$PRSCSX_DIR/EXT2_05192025_chr${chr}_META_pst_eff_a1_b0.5_phiauto_chr${chr}.txt" \
    >> "$POST_DIR/EXT2_META_all_chromosomes_05202025.txt"
done
```
---

## Step 4 — Estimate Polygenic Indices

PGIs are computed from the merged posterior effect sizes using PLINK2 `--score` for all individuals with genetic data in a target sample (here, bfiles starting with `all_chromosomes_merged`). Columns 1, 2, and 3 of the posterior file correspond to SNP ID, effect allele, and posterior effect size, respectively. `no-mean-imputation` drops missing genotypes rather than imputing them. `cols=+scoresums` adds the raw score sum to the output alongside the default score average.

Adjust `--bfile`, `--score`, and `--out` paths for your target dataset and cluster environment. Run separately for each ancestry-specific posterior.

> **Outputs:** `EXT_2_EUR_PGI.sscore`, `EXT_2_AFR_PGI.sscore`, `EXT_2_META_PGI.sscore`

```bash
BASE_DIR=~/...   # set your base directory

PLINK2=/path/to/tools/plink2
BFILE=/path/to/target_genotypes/all_chromosomes_merged
POST_DIR="$BASE_DIR/PRScsx/posteriors"
PGI_DIR="$BASE_DIR/PRScsx/PGI"

mkdir -p "$PGI_DIR"

# EUR posteriors
"$PLINK2" \
  --bfile "$BFILE" \
  --score "$POST_DIR/EXT2_EUR_all_chromosomes_05202025_format.txt" 1 2 3 \
    no-mean-imputation cols=+scoresums \
  --out "$PGI_DIR/EXT_2_EUR_PGI"

# AFR posteriors
"$PLINK2" \
  --bfile "$BFILE" \
  --score "$POST_DIR/EXT2_AFR_all_chromosomes_05202025_format.txt" 1 2 3 \
    no-mean-imputation cols=+scoresums \
  --out "$PGI_DIR/EXT_2_AFR_PGI"

# META posteriors
"$PLINK2" \
  --bfile "$BFILE" \
  --score "$POST_DIR/EXT2_META_all_chromosomes_05202025_format.txt" 1 2 3 \
    no-mean-imputation cols=+scoresums \
  --out "$PGI_DIR/EXT_2_META_PGI"
```
