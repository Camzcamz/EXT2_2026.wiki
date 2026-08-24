This page runs **Genomic Structural Equation Modeling (Genomic SEM)** on 3 externalizing-related traits individuals whose genetic ancestry is most similar to the African superpopulation in the 1000 Genomes Project (AFR 1KG-like). All analyses are conducted in R. For installation and usage instructions, as well as the required reference panel files, see the excellent [Genomic SEM wiki](https://github.com/GenomicSEM/GenomicSEM/wiki).

---

## Table of Contents
- [Overview](#overview)
- [Traits Analyzed](#traits-analyzed)
- [Step 1 — Munging](#step-1--munging)
- [Step 2 — LD Score Regression](#step-2--ld-score-regression)
- [Step 3 — Common Factor Model](#step-3--common-factor-model)
- [Step 4 — Prepare Sumstats for Multivariate GWAS](#step-4--prepare-sumstats-for-multivariate-gwas)
- [Step 5 — Run Multivariate GWAS](#step-5--run-multivariate-gwas)

---

## Overview
This code assumes the following directory structure:
- `ref/` — contains all reference files - The `snpinfo_1kg_hm3` file was obtained from the `ldblk_1kg_afr.tar.gz` folder downloaded from the [PRScsx ReadMe](https://github.com/getian107/PRScsx?tab=readme-ov-file). LD scores and other reference files were calculated in-house using the 1KG AFR reference panel and formatted for Genomic SEM with the [`create_AFR_ld_scores.sh`](https://github.com/Camzcamz/externalizing_2026/blob/main/GSEM/create_AFR_ld_scores.sh) script.
- `data/` — contains all raw GWAS summary statistics
- `munge/` — output directory for munged summary statistics
- `ldsc_object/` — output directory for LD Score Regression results
- `sumstats/` — output directory for merged sumstats for the multivariate GWAS
- `results/` — output directory for CFM results and the multivariate GWAS

All paths in the code are written relative to a single base directory, which the user sets once at the start of the script.

---

## Traits Analyzed
| Code | Trait |
|------|-------|
| ALCP | Problematic Alcohol Use |
| CUD  | Cannabis Use Disorder |
| SMOK | Smoking Initiation |

---

## Step 1 — Munging
This step filters SNPs by imputation quality (INFO ≥ 0.90) and minor allele frequency (MAF ≥ 0.05) and restricts variants to the HapMap3 SNP list. Each file corresponds to a preprocessed GWAS summary statistics file, ordered to match `trait.names`. All paths are constructed relative to `base_dir`.

> **Output:** one `.sumstats.gz` file per trait, written to `munge/`

```r
library(GenomicSEM)
library(data.table)
library(dplyr)

# Set base directory
base_dir <- "PATH_TO_PROJECT"
setwd(base_dir)

# Input files (ordered to match trait.names)
input_files <- file.path(base_dir, c(
  "data/ALCP/CLEANED.afr_alcp_sumstats.txt.gz",
  "data/CUD/CLEANED.afr_cud_sumstats.txt.gz",
  "data/SMOK/CLEANED.afr_smok_public.gz"
))

trait.names <- c("ALCP", "CUD", "SMOK")
info.filter <- 0.90
maf.filter  <- 0.05
hm3         <- file.path(base_dir, "ref/ldblk_1kg_afr/snpinfo_1kg_hm3")

# Create output directory
munge_dir <- "munge/"
dir.create(munge_dir, showWarnings = FALSE, recursive = TRUE)

# Switch to output directory
setwd(munge_dir)

for (i in seq_along(input_files)) {
  munge(
    files       = input_files[i],
    hm3         = hm3,
    trait.names = trait.names[i],
    info.filter = info.filter,
    maf.filter  = maf.filter
  )
  cat("Completed munging for", trait.names[i], "\n")
}

# Return to base directory
setwd(base_dir)
```

---

## Step 2 — LD Score Regression
Estimate the genetic variance-covariance matrix **S** and its sampling covariance matrix **V** across all 3 traits using LDSC.

`sample.prev` and `population.prev` convert the observed-scale **S** matrix to the liability scale for case/control traits. These values were set to `NA` for continuous traits. For additional details on how to calculate N and the prevalences to provide, refer to the [Genomic SEM wiki](https://github.com/GenomicSEM/GenomicSEM/wiki).

AFR LD scores were calculated in-house from the 1KG AFR reference panel (`ref/1KG.ldscore.AFR`) with the [`create_AFR_ld_scores.sh`](https://github.com/Camzcamz/externalizing_2026/blob/main/GSEM/create_AFR_ld_scores.sh) script.

> **Output:** LDSC object saved to `LDSCoutput_AFR.rds`

```r
trait.names     <- c("ALCP", "CUD", "SMOK")
traits          <- file.path("munge", paste0(trait.names, ".sumstats.gz"))
sample.prev     <- c(0.500, 0.500, 0.500)
population.prev <- c(0.220, 0.028, 0.380)

ld  <- "ref/1KG.ldscore.AFR"
wld <- "ref/1KG.ldscore.AFR"

# Create output directory
ldsc_dir <- "ldsc_object"
dir.create(ldsc_dir, showWarnings = FALSE, recursive = TRUE)

full_ldsc <- ldsc(
  traits          = traits,
  sample.prev     = sample.prev,
  population.prev = population.prev,
  ld              = ld,
  wld             = wld,
  trait.names     = trait.names,
  ldsc.log        = file.path(ldsc_dir, "ALCP_CUD_SMOK_AFR_model"),
  stand           = TRUE
)

rownames(full_ldsc$S) <- trait.names
colnames(full_ldsc$S) <- trait.names

# Save output
saveRDS(full_ldsc, file = file.path(ldsc_dir, "LDSCoutput_AFR.rds"))
```

---

## Step 3 — Common Factor Model
Fit a single latent factor (EXTERNALIZING) to the 3 traits using the LDSC-estimated **S** and **V** matrices. All 3 traits load freely onto the EXTERNALIZING factor, and factor variance is fixed to 1.

> **Output:** model fit indices (χ², df, CFI, SRMR) and parameters `EXT2_AFR_model_fit.csv` and `EXT2_AFR_model_results.csv`

```r
LDSCoutput <- readRDS("ldsc_object/LDSCoutput_AFR.rds")

extgwasmodel <- '
  EXTERNALIZING =~ NA*CUD + ALCP + SMOK
  EXTERNALIZING ~~ 1*EXTERNALIZING
'

CommonFactor_gsem <- usermodel(
  covstruc = LDSCoutput,
  model    = extgwasmodel,
  CFIcalc  = TRUE,
  imp_cov  = TRUE
)

# Create output directory
results_dir <- "results"
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

# Save output
fwrite(CommonFactor_gsem$modelfit, file.path(results_dir, "EXT2_AFR_model_fit.csv"))
fwrite(CommonFactor_gsem$results,  file.path(results_dir, "EXT2_AFR_model_results.csv"))
```

---

## Step 4 — Prepare Sumstats for Multivariate GWAS
Harmonize and merge the 3 GWAS summary statistics files against the 1KG AFR reference panel. The resulting file contains per-SNP statistics for all traits. Each trait requires specifying how its summary statistics were originally estimated (`se.logit`, `OLS`, `linprob`).

> **Output:** formatted summary statistics for the multivariate GWAS, `AFR_sumstats_formatted.txt.gz`

```r
# Input files (ordered to match trait.names)
files <- file.path(base_dir, c(
  "data/ALCP/CLEANED.afr_alcp_sumstats.txt.gz",
  "data/CUD/CLEANED.afr_cud_sumstats.txt.gz",
  "data/SMOK/CLEANED.afr_smok_public.gz"
))

ref         <- file.path(base_dir, "ref/1KG_AFR_AF_maf005_formatted.txt.gz")
trait.names <- c("ALCP", "CUD", "SMOK")

se.logit <- c(
  TRUE,  # ALCP
  FALSE, # CUD
  FALSE  # SMOK
)
OLS <- c(
  FALSE, # ALCP
  FALSE, # CUD
  FALSE  # SMOK
)
linprob <- c(
  FALSE, # ALCP
  TRUE,  # CUD
  TRUE   # SMOK
)

info.filter <- 0.60
maf.filter  <- 0.01

# Create output directory
output_dir <- file.path(base_dir, "sumstats/")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Switch to output directory
setwd(output_dir)

e_sumstats <- sumstats(
  files       = files,
  ref         = ref,
  trait.names = trait.names,
  se.logit    = se.logit,
  OLS         = OLS,
  linprob     = linprob,
  info.filter = info.filter,
  maf.filter  = maf.filter,
  keep.indel  = FALSE,
  parallel    = FALSE,
  cores       = NULL
)

# Save output
con <- gzfile("AFR_sumstats_formatted.txt.gz", "w")
write.table(e_sumstats, file = con, sep = "\t", col.names = TRUE, row.names = FALSE, quote = FALSE)
close(con)
```

---

## Step 5 — Run Multivariate GWAS
Fit the common factor model at each SNP with [userGWAS](https://rpubs.com/JaFuente/userGWASa) to obtain multivariate GWAS summary statistics for the latent EXTERNALIZING factor, along with an omnibus heterogeneity statistic (`Q_omnibus`). The sample size of the factor (N_hat) is estimated from SNPs in the MAF range 0.1–0.4 using the factor standard error (`SE_EXTERNALIZING`).

> **Output:** AFR EXT multivariate GWAS, `EXTERNALIZING_GWAS_AFR_Q.txt.gz`

```r
LDSCoutput_AFR_Final <- readRDS("ldsc_object/LDSCoutput_AFR.rds")
model_sumstats       <- fread("sumstats/AFR_sumstats_formatted.txt.gz", data.table = FALSE)

model <- '
  EXTERNALIZING =~ 1*CUD + ALCP + SMOK
  EXTERNALIZING ~ SNP
'

GWASoutput <- userGWAS(
  covstruc   = LDSCoutput_AFR_Final,   # ldsc() output
  SNPs       = model_sumstats,     # sumstats() output
  model      = model,        # lavaan-style syntax (including SNP lines)
  usermod    = NULL,         # pre-fitted no-SNP model output. Default is NULL.
  analytic   = TRUE,         # activates the analytic estimator
  batch_size = 100000        # number of SNPs processed per batch (tune to available RAM)
)

# Estimate effective sample size (N_hat) from mid-MAF SNPs
GWASoutput_Nhat <- subset(GWASoutput, GWASoutput$MAF <= 0.4 & GWASoutput$MAF >= 0.1)
N_hat_F1        <- mean(1 / ((2 * GWASoutput_Nhat$MAF * (1 - GWASoutput_Nhat$MAF)) * GWASoutput_Nhat$SE_EXTERNALIZING^2))
GWASoutput$N    <- N_hat_F1

# Create output directory
results_dir <- "results"
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

# Save output
con <- gzfile(file.path(results_dir, "EXTERNALIZING_GWAS_AFR_Q.txt.gz"), "w")
write.table(GWASoutput, file = con, sep = "\t", col.names = TRUE, row.names = FALSE, quote = FALSE)
close(con)
```
