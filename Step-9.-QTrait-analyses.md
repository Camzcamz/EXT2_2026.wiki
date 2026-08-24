This page documents the pipeline for running the **European QTrait analyses using Genomic SEM**. A single LDSC object is computed across all indicator traits and all external traits. QTrait is then run on that shared LDSC object. The pipeline can be adapted to other ancestry groups by using ancestry-specific GWAS and reference files. It is not adapted for cross-ancestry analyses. Please refer to the [Genomic SEM wiki](https://github.com/GenomicSEM/GenomicSEM/wiki) and the [QTrait tutorial](https://rpubs.com/JaFuente/QTrait) before running these analyses. Analyses are conducted in R.


---

## Table of Contents

1. [Overview](#overview)
2. [Key Inputs](#key-inputs)
3. [Step 1 — Run LDSC](#step-1--run-ldsc)
4. [Step 2 — Run QTrait](#step-2--run-qtrait)

---

## Overview

This code assumes the following directory structure:

- `code/` — Analysis scripts
  - `prevalences.csv` — external trait and prevalence table (see [Key Inputs](#key-inputs))
- `ref/`
  - `eur_w_ld_chr/` — [European LD reference files](https://utexas.app.box.com/s/vkd36n197m8klbaio3yzoxsee6sxo11v) provided by the [Genomic SEM wiki](https://github.com/GenomicSEM/GenomicSEM/wiki)
- `munged_indicators/` — Munged `.sumstats.gz` files created in [Step 1 - GSEM EUR EXT Model](https://github.com/Camzcamz/EXT2_2026/wiki/Step-1.-GSEM-EUR-EXT-Model#step-1--munging)
- `munged_external/` — Munged `.sumstats.gz` files for all external traits
- `ldsc/` — LDSC output file (`.RData`)
- `results/` — QTrait results

---

## Key Inputs

### `prevalences.csv`

This file controls which external traits are included in the analysis and provides sample and population prevalences for binary traits.

Because the QTrait χ² statistic, lSRMR effect size, and factor loadings all depend on the variances and covariances in the LDSC matrices, binary traits require population and sample prevalence to convert LDSC's heritability and genetic covariance estimates to the liability scale. Population and sample prevalences are set to NA for continuous traits. 

Create a file with the following columns to be used by the pipeline:

| Column | Description |
|--------|-------------|
| `Trait_file` | Filename of the munged sumstats in `munged_external/` (e.g., `Alzheimers.Disease.sumstats.gz`) |
| `sample_prev_EUR` | Sample prevalence in EUR GWAS (cases / total N); `NA` for continuous traits |
| `final_pop_prev_EUR` | Population prevalence used for liability-scale conversion; `NA` for continuous traits |

---

## Step 1 — Run LDSC

A single `ldsc()` call is made across all munged indicator and external trait sumstats simultaneously. This produces one `LDSCoutput` object that is passed directly to `QTrait`.

> **Output:** LDSC object written to `LDSCoutput_EUR_ALL.RData`

### Code

```r
# Libraries
library(GenomicSEM)
library(data.table)

# Set working directory
wd <- "path/to/your/directory"
setwd(wd)
ld  <- "ref/eur_w_ld_chr"
wld <- "ref/eur_w_ld_chr"

# Load prevalence table
# Columns used: Trait_file, sample_prev_EUR, final_pop_prev_EUR
prev <- fread("code/prevalences.csv", data.table = FALSE)

# Fixed Indicator Traits
traits_ind <- c("munged_indicators/ADHD.sumstats.gz",
                "munged_indicators/ALCP.sumstats.gz",
                "munged_indicators/CUD.sumstats.gz",
                "munged_indicators/FSEX.sumstats.gz",
                "munged_indicators/NSEX.sumstats.gz",
                "munged_indicators/RISK.sumstats.gz",
                "munged_indicators/SMOK.sumstats.gz")

sample.prev_ind <- c(.5,   # ADHD
                     NA,   # ALCP
                     .5,   # CUD
                     NA,   # FSEX
                     NA,   # NSEX
                     .26,  # RISK
                     .5)   # SMOK

population.prev_ind <- c(.05,   # ADHD
                         NA,    # ALCP
                         .026,  # CUD
                         NA,    # FSEX
                         NA,    # NSEX
                         .26,   # RISK
                         .46)   # SMOK

# Build Full Trait List (Indicators + All External Traits)
traits_ext          <- paste0("munged_external/", prev$Trait_file)
sample.prev_ext     <- prev$sample_prev_EUR
population.prev_ext <- prev$final_pop_prev_EUR
traits_all          <- c(traits_ind, traits_ext)
sample.prev_all     <- c(sample.prev_ind, sample.prev_ext)
population.prev_all <- c(population.prev_ind, population.prev_ext)
trait.names_all <- gsub(".sumstats.gz", "", basename(traits_all))

# Run LDSC Once Across All Traits
ldsc_log_path   <- "ldsc/LDSCoutput_EUR_ALL"
ldsc_rdata_path <- paste0(ldsc_log_path, ".RData")
s_stand_path    <- paste0(ldsc_log_path, "_S_Stand.txt")
LDSCoutput <- ldsc(traits          = traits_all,
                   sample.prev     = sample.prev_all,
                   population.prev = population.prev_all,
                   ld              = ld,
                   wld             = wld,
                   trait.names     = trait.names_all,
                   ldsc.log        = ldsc_log_path,
                   stand           = TRUE)

# Save LDSC results
rownames(LDSCoutput$S_Stand) <- colnames(LDSCoutput$S_Stand)
save(LDSCoutput, file = ldsc_rdata_path)
```

---

## Step 2 — Run QTrait

`QTrait` is called once on the full `LDSCoutput` object.

> **Output:** QTrait results table for all external traits `EUR_EXT_2_Qtrait_results_04_2026.txt`

### Code

```r
# Load Shared LDSC Object (if not already in environment)
load("ldsc/LDSCoutput_EUR_ALL.RData")

# Indicators = columns 1–7; external traits = all remaining columns
indicators  <- colnames(LDSCoutput$S)[1:7]
traits_qt   <- colnames(LDSCoutput$S)[8:ncol(LDSCoutput$S)]

# Run QTrait on Full LDSC Object
qtrait_out <- QTrait(LDSCoutput      = LDSCoutput,
                     indicators      = indicators,
                     traits          = traits_qt,
                     mresid          = 0.25,
                     mresidthreshold = 0.10,
                     lsrmr           = 0.25,
                     lsrmrthreshold  = 0.10,
                     save.plots      = TRUE,
                     stdout          = TRUE)

# Add trait name column and reorder
qtrait_out$External_trait <- rownames(qtrait_out)
qtrait_out <- qtrait_out[, c("External_trait", setdiff(names(qtrait_out), "External_trait"))]

# Save results
write.table(qtrait_out,
            file = "results/EUR_EXT_2_Qtrait_results_04_2026.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)
```
