This page documents the **cross-ancestry fine-mapping pipeline for the externalizing ancestry-specific GWAS** using [SuSiEx](https://github.com/getian107/SuSiEx). SuSiEx extends Sum of Single Effects (SuSiE) regression to jointly fine-map GWAS loci across multiple ancestries, leveraging ancestry-matched LD reference panels to improve credible set resolution. Analyses are conducted in R (Steps 2, 5, 6) and bash (Steps 1, 3, 4).

***

## Table of Contents
- [Overview](#overview)
- [Step 1 — Build Ancestry-Matched 1KG Reference Panels](#step-1--build-ancestry-matched-1kg-reference-panels)
  - [AFR Reference Panel](#afr-reference-panel)
  - [EUR Reference Panel](#eur-reference-panel)
- [Step 2 — Format GWAS Summary Statistics](#step-2--format-gwas-summary-statistics-r)
- [Step 3 — LD Clumping to Define Fine-Mapping Regions](#step-3--ld-clumping-to-define-fine-mapping-regions)
- [Step 4 — Define Union of Fine-Mapping Regions](#step-4--define-union-of-fine-mapping-regions)
- [Step 5 — Format GWAS Summary Statistics](#step-5--format-gwas-summary-statistics)
- [Step 6 — Run SuSiEx](#step-6--run-susiex)

***

## Overview

This code assumes the following directory structure:

- `ref/` — per-chromosome 1KG reference bfiles and working directory for reference panel preparation
  - `temp/` — per-chromosome filtered bfiles (MAF > 0.005, from upstream QC)
  - `temp_susieX/` — merged and cleaned reference bfiles for SuSiEx
    - `clumped_results/` — PLINK clumping output files
- `META/` — meta-analysis GWAS summary statistics
- `SuSiEx/` — [SuSiEx](https://github.com/getian107/SuSiEx) executable, input files, and results
  - `EXT2/` — formatted GWAS input files for SuSiEx
  - `clumping_regions/` — region files and merged region list
  - `SusieX/` — SuSiEx output files
- `results/` — EUR and AFR GWAS summary statistics
- `tools/` — [PLINK 1.9](https://www.cog-genomics.org/plink/) and [PLINK 2.0](https://www.cog-genomics.org/plink/2.0/)

All paths are written relative to `BASE_DIR`, which the user sets once at the start of each script.

***

## Step 1 — Build Ancestry-Matched 1KG Reference Panels

Merge per-chromosome 1KG bfiles into genome-wide AFR and EUR reference panels for SuSiEx. This involves a two-pass merge: an initial attempt to detect mismatched and duplicate variants, followed by removal and a clean re-merge.

### AFR Reference Panel

> **Output:** `merged_afr_snps_maf005_auto.{bed,bim,fam}`

```bash
BASE_DIR=~/...   # set your base directory
export PLINK="$BASE_DIR/tools"
cd "$BASE_DIR/ref"

mkdir -p temp_susieX

# Pass 1: initial merge to identify missnps and duplicates
rm -f temp_susieX/merge_list_afr.txt
for chr in {2..22}; do
  echo "$BASE_DIR/ref/temp/all_phase3_king2d_afr_snps_maf005_chr${chr}" \
    >> temp_susieX/merge_list_afr.txt
done

$PLINK/plink \
  --bfile "$BASE_DIR/ref/temp/all_phase3_king2d_afr_snps_maf005_chr1" \
  --merge-list temp_susieX/merge_list_afr.txt \
  --make-bed \
  --out temp_susieX/merged_afr_snps_maf005_initial
# Expected warnings: variants with ID "." and multiple-position duplicates.
# The missnp file will be used in the next step.

# Pass 2: per-chromosome — remove duplicates and "." IDs
echo "." > temp_susieX/problematic_alleles.txt

for CHR in {1..22}; do
  $PLINK/plink2 \
    --bfile "$BASE_DIR/ref/temp/all_phase3_king2d_afr_snps_maf005_chr${CHR}" \
    --rm-dup force-first \
    --exclude temp_susieX/problematic_alleles.txt \
    --make-bed \
    --out temp_susieX/all_phase3_king2d_afr_snps_maf005_no_dup_chr${CHR}
done

# Pass 2: per-chromosome — remove missnps flagged in Pass 1
for CHR in {1..22}; do
  $PLINK/plink \
    --bfile temp_susieX/all_phase3_king2d_afr_snps_maf005_no_dup_chr${CHR} \
    --exclude temp_susieX/merged_afr_snps_maf005_initial-merge.missnp \
    --make-bed \
    --out temp_susieX/all_phase3_king2d_afr_snps_maf005_no_dup_no_missnp_chr${CHR}
done

# Pass 3: clean merge
rm -f temp_susieX/merge_list_afr.txt
for chr in {2..22}; do
  echo "temp_susieX/all_phase3_king2d_afr_snps_maf005_no_dup_no_missnp_chr${chr}" \
    >> temp_susieX/merge_list_afr.txt
done

$PLINK/plink \
  --bfile temp_susieX/all_phase3_king2d_afr_snps_maf005_no_dup_no_missnp_chr1 \
  --merge-list temp_susieX/merge_list_afr.txt \
  --make-bed \
  --out temp_susieX/merged_afr_snps_maf005

# Keep autosomes only
$PLINK/plink \
  --bfile temp_susieX/merged_afr_snps_maf005 \
  --chr 1-22 \
  --make-bed \
  --out temp_susieX/merged_afr_snps_maf005_auto
```

### EUR Reference Panel

> **Output:** `merged_eur_snps_maf005_auto.{bed,bim,fam}`

```bash
# Pass 1: initial merge to identify missnps and duplicates
rm -f temp_susieX/merge_list_eur.txt
for chr in {2..22}; do
  echo "$BASE_DIR/ref/temp/all_phase3_king2d_eur_snps_maf005_chr${chr}" \
    >> temp_susieX/merge_list_eur.txt
done

$PLINK/plink \
  --bfile "$BASE_DIR/ref/temp/all_phase3_king2d_eur_snps_maf005_chr1" \
  --merge-list temp_susieX/merge_list_eur.txt \
  --make-bed \
  --out temp_susieX/merged_eur_snps_maf005_initial
# Expected warnings: variants with ID "." and multiple-position duplicates.

# Pass 2: per-chromosome — remove duplicates and "." IDs
for CHR in {1..22}; do
  $PLINK/plink2 \
    --bfile "$BASE_DIR/ref/temp/all_phase3_king2d_eur_snps_maf005_chr${CHR}" \
    --rm-dup force-first \
    --exclude temp_susieX/problematic_alleles.txt \
    --make-bed \
    --out temp_susieX/all_phase3_king2d_eur_snps_maf005_no_dup_chr${CHR}
done

# Pass 2: per-chromosome — remove missnps flagged in Pass 1
for CHR in {1..22}; do
  $PLINK/plink \
    --bfile temp_susieX/all_phase3_king2d_eur_snps_maf005_no_dup_chr${CHR} \
    --exclude temp_susieX/merged_eur_snps_maf005_initial-merge.missnp \
    --make-bed \
    --out temp_susieX/all_phase3_king2d_eur_snps_maf005_no_dup_no_missnp_chr${CHR}
done

# Pass 3: clean merge
rm -f temp_susieX/merge_list_eur.txt
for chr in {2..22}; do
  echo "temp_susieX/all_phase3_king2d_eur_snps_maf005_no_dup_no_missnp_chr${chr}" \
    >> temp_susieX/merge_list_eur.txt
done

$PLINK/plink \
  --bfile temp_susieX/all_phase3_king2d_eur_snps_maf005_no_dup_no_missnp_chr1 \
  --merge-list temp_susieX/merge_list_eur.txt \
  --make-bed \
  --out temp_susieX/merged_eur_snps_maf005

# Keep autosomes only
$PLINK/plink \
  --bfile temp_susieX/merged_eur_snps_maf005 \
  --chr 1-22 \
  --make-bed \
  --out temp_susieX/merged_eur_snps_maf005_auto
```

***

## Step 2 — Format Meta-Analysis Summary Statistics for SuSiEx

The meta-GWAS input file (`EXT_AFR_EUR_METAANALYSIS.TBL.gz`) was prepared by meta-analyzing the ancestry-specific GWAS using [METAL](https://genome.sph.umich.edu/wiki/METAL_Documentation) with a sample-weighted approach, then subsetting to SNPs present in both the METAL output and the AFR or EUR 1KG reference panels. We provide an example script for conducting a cross-ancestry METAL meta-analysis with a sample-weighting approach in [wiki Step 8 - Replication](https://github.com/Camzcamz/externalizing_2026/wiki/Step-8.-Replication#step-1--metal-cross-ancestry-meta-analysis).

Step 2 prepares the cross-ancestry meta-GWAS summary statistics for use in LD clumping (Step 3). It gets the CHR and BP for each SNP in METAL output using the AFR or EUR 1KG reference panels. The 1KG reference SNP lists (`1KG_AFR_AF_maf005_rsid.txt.gz`, `1KG_EUR_AF_maf005_rsid.txt.gz`) are tab-separated files with columns `SNP CHR BP`, derived from the 1KG EUR and AFR superpopulations filtered on MAF ≥ 0.005.

> **Output:** `METAANALYSIS1_for_MAGMA_SusieX_05192025.txt`

```r
library(data.table)
library(dplyr)

BASE_DIR <- "/path/to/your/directory"   # set your base directory
setwd(BASE_DIR)

# Read META results 
META_results <- fread("META/EXT_AFR_EUR_METAANALYSIS.TBL.gz")

# Subset to SNP and P columns 
META_results_subset <- dplyr::select(META_results, MarkerName, `P-value`)
names(META_results_subset) <- c("SNP", "P")

# Get CHR and BP from 1KG 
EUR_ref <- fread("ref/1KG_ref/temp/1KG_EUR_AF_maf005_rsid.txt.gz")
EUR_ref <- EUR_ref[Chr %in% 1:22]
names(EUR_ref) <- c("SNP", "CHR", "BP")

AFR_ref <- fread("ref/1KG_ref/temp/1KG_AFR_AF_maf005_rsid.txt.gz")
AFR_ref <- AFR_ref[Chr %in% 1:22]
names(AFR_ref) <- c("SNP", "CHR", "BP")

# Merge with METAL results
META_results_subset_AFR <- dplyr::left_join(META_results_subset,AFR_ref)
META_results_subset_EUR <- dplyr::left_join(META_results_subset,EUR_ref)

META_results_subset_AFR <- na.omit(META_results_subset_AFR)
META_results_subset_EUR <- na.omit(META_results_subset_EUR)

# Stack GWAS 
META_union <- rbind(META_results_subset_AFR, META_results_subset_EUR)                

# Drop fully-identical rows 
META_union_dedup <- unique(META_union)

# Save 
fwrite(META_union_dedup, "META/METAANALYSIS1_for_MAGMA_SusieX_07092026.txt", sep = "\t")
```

## Step 3 — LD Clumping to Define Fine-Mapping Regions

LD clumping is applied to the cross-ancestry meta-GWAS using ancestry-matched AFR and EUR reference panels separately. Regions are defined at genome-wide significance (p < 5e-8) with r² < 0.1 within 250 kb windows, extended by gene boundaries from `glist-hg19`.

> **Outputs:** `clumped_results_afr.clumped`, `clumped_results_eur.clumped`

```bash
BASE_DIR=~/...   # set your base directory
export PLINK="$BASE_DIR/tools"
cd "$BASE_DIR/ref"

# Download gene range list
wget https://www.cog-genomics.org/static/bin/plink/glist-hg19

mkdir -p temp_susieX/clumped_results

# AFR: additional MAF and variant filtering before clumping
$PLINK/plink \
  --bfile temp_susieX/merged_afr_snps_maf005_auto \
  --autosome \
  --maf 0.005 \
  --snps-only just-acgt \
  --make-bed \
  --out temp_susieX/merged_afr_snps_maf005_auto_maf_005

$PLINK/plink \
  --bfile temp_susieX/merged_afr_snps_maf005_auto_maf_005 \
  --clump "$BASE_DIR/META/METAANALYSIS1_for_MAGMA_SusieX_07092026.txt" \
  --clump-p1 5e-8 \
  --clump-p2 0.05 \
  --clump-r2 0.1 \
  --clump-kb 250 \
  --clump-range glist-hg19 \
  --out temp_susieX/clumped_results/clumped_results_afr

# EUR: additional MAF and variant filtering before clumping
$PLINK/plink \
  --bfile temp_susieX/merged_eur_snps_maf005_auto \
  --autosome \
  --maf 0.005 \
  --snps-only just-acgt \
  --make-bed \
  --out temp_susieX/merged_eur_snps_maf005_auto_maf_005

$PLINK/plink \
  --bfile temp_susieX/merged_eur_snps_maf005_auto_maf_005 \
  --clump "$BASE_DIR/META/METAANALYSIS1_for_MAGMA_SusieX_07092026.txt" \
  --clump-p1 5e-8 \
  --clump-p2 0.05 \
  --clump-r2 0.1 \
  --clump-kb 250 \
  --clump-range glist-hg19 \
  --out temp_susieX/clumped_results/clumped_results_eur
```

***

## Step 4 — Define Union of Fine-Mapping Regions

Clumped loci are converted to genomic regions extended ±100 kb, then the AFR and EUR region lists are merged into a single non-overlapping set of fine-mapping windows. This uses the [`clump2reg.cpp`](https://github.com/Camzcamz/EXT2_2026/blob/main/SuSiEx/clump2reg.cpp) and [`regMerge.cpp`](https://github.com/Camzcamz/EXT2_2026/blob/main/SuSiEx/regMerge.cpp) utilities (C++ source written by Kai Yuan).

> **Output:** `clumping_regions/merged_regions_output_meta.txt`

```bash
BASE_DIR=~/...   # set your base directory
cd "$BASE_DIR/SuSiEx"

# Compile utilities (only needed once)
g++ clump2reg.cpp -o clump2reg
g++ regMerge.cpp -o regMerge

mkdir -p clumping_regions

# Convert clumped results to ±100 kb regions
./clump2reg \
  "$BASE_DIR/ref/temp_susieX/clumped_results/clumped_results_afr.clumped" \
  "$BASE_DIR/ref/temp_susieX/merged_afr_snps_maf005_auto_maf_005.bim" \
  100000 \
  clumping_regions/meta.AFR.LD.clumped.region.txt

./clump2reg \
  "$BASE_DIR/ref/temp_susieX/clumped_results/clumped_results_eur.clumped" \
  "$BASE_DIR/ref/temp_susieX/merged_eur_snps_maf005_auto_maf_005.bim" \
  100000 \
  clumping_regions/meta.EUR.LD.clumped.region.txt

# Create region file list
rm -f clumping_regions/region_files_list.txt
echo "clumping_regions/meta.AFR.LD.clumped.region.txt   meta.AFR" >  clumping_regions/region_files_list.txt
echo "clumping_regions/meta.EUR.LD.clumped.region.txt   meta.EUR" >> clumping_regions/region_files_list.txt

# Merge AFR and EUR regions
./regMerge clumping_regions/region_files_list.txt clumping_regions/merged_regions_output_meta.txt
```

***

## Step 5 — Format GWAS Summary Statistics

Format the AFR and EUR GWAS summary statistics for SuSiEx input. Required columns are: `SNP CHR BP A1 A2 BETA SE P`.

> **Output:** `afr_ancestry_reformatted.txt`, `eur_ancestry_reformatted.txt`

```r
library(data.table)
library(dplyr)

BASE_DIR <- "/path/to/your/directory"   # set your base directory
setwd(BASE_DIR)

# AFR
afr_gwas <- fread("results/EXTERNALIZING_GWAS_AFR_Q_05192025.txt.gz")
afr_gwas[, `:=`(
  CHR  = as.integer(CHR),
  BP   = as.integer(BP),
  BETA = as.numeric(BETA),
  SE   = as.numeric(SE),
  P    = as.numeric(P)
)]
afr_gwas <- afr_gwas[, .(SNP, CHR, BP, A1, A2, BETA, SE, P)]
fwrite(afr_gwas, "SuSiEx/EXT2/afr_ancestry_reformatted.txt", sep = "\t")

# EUR
eur_gwas <- fread("results/EXTERNALIZING_GWAS_EUR_Q_05192025.txt.gz")
eur_gwas[, `:=`(
  CHR  = as.integer(CHR),
  BP   = as.integer(BP),
  BETA = as.numeric(BETA),
  SE   = as.numeric(SE),
  P    = as.numeric(P)
)]
eur_gwas <- eur_gwas[, .(SNP, CHR, BP, A1, A2, BETA, SE, P)]
fwrite(eur_gwas, "SuSiEx/EXT2/eur_ancestry_reformatted.txt", sep = "\t")
```

***

## Step 6 — Run SuSiEx

SuSiEx is run across all merged fine-mapping regions via R `system()` calls. Ancestry-specific GWAS and LD reference files are supplied jointly. EUR summary statistics and reference panel are passed first, AFR second, matching the order in `--n_gwas`.

> **Outputs per region:**
> - `SuSiEx.EUR.AFR.Chr{n}.Region{n}.cs` — credible sets
> - `SuSiEx.EUR.AFR.Chr{n}.Region{n}.snp` — per-SNP PIPs
> - `SuSiEx.EUR.AFR.Chr{n}.Region{n}.summary` — run summary

```r
library(data.table)
library(stringr)

BASE_DIR <- "/path/to/your/directory"   # set your base directory

# Read merged regions
merged_regions_df <- fread(
  file.path(BASE_DIR, "SuSiEx/clumping_regions/merged_regions_output_meta.txt")
)

# Set paths
susiex_exec <- file.path(BASE_DIR, "SuSiEx/bin/SuSiEx")
sst_files   <- paste(
  file.path(BASE_DIR, "SuSiEx/EXT2/eur_ancestry_reformatted.txt"),
  file.path(BASE_DIR, "SuSiEx/EXT2/afr_ancestry_reformatted.txt"),
  sep = ","
)
ref_files   <- paste(
  file.path(BASE_DIR, "ref/temp_susieX/merged_eur_snps_maf005_auto"),
  file.path(BASE_DIR, "ref/temp_susieX/merged_afr_snps_maf005_auto"),
  sep = ","
)
plink_exec  <- file.path(BASE_DIR, "tools/plink")
output_dir  <- file.path(BASE_DIR, "SuSiEx")

# LD cache files written by SuSiEx alongside the reference bfiles
ld_cache_files <- c(
  file.path(BASE_DIR, "ref/temp_susieX/merged_afr_snps_maf005_auto_ref.bim"),
  file.path(BASE_DIR, "ref/temp_susieX/merged_afr_snps_maf005_auto_frq.frq"),
  file.path(BASE_DIR, "ref/temp_susieX/merged_afr_snps_maf005_auto.ld.bin"),
  file.path(BASE_DIR, "ref/temp_susieX/merged_eur_snps_maf005_auto_ref.bim"),
  file.path(BASE_DIR, "ref/temp_susieX/merged_eur_snps_maf005_auto_frq.frq"),
  file.path(BASE_DIR, "ref/temp_susieX/merged_eur_snps_maf005_auto.ld.bin")
)

for (i in 1:nrow(merged_regions_df)) {

  # Delete stale LD cache before each region
  for (f in ld_cache_files) {
    if (file.exists(f)) file.remove(f)
  }

  chr      <- merged_regions_df$Chr[i]
  start_bp <- merged_regions_df$start.buffer[i]
  end_bp   <- merged_regions_df$end.buffer[i]
  reg      <- merged_regions_df$Reg[i]

  output_name <- sprintf("SuSiEx.EUR.AFR.Chr%d.Region%d", chr, reg)

  command <- paste(
    susiex_exec,
    paste0("--sst_file=",  sst_files),
    "--n_gwas=3943075,303641",
    paste0("--ref_file=",  ref_files),
    paste0("--ld_file=",   ref_files),
    paste0("--out_dir=",   output_dir),
    paste0("--out_name=",  output_name),
    "--level=0.95",
    "--pval_thresh=5e-8",
    "--maf=0.005",
    paste0("--chr=",       chr),
    paste0("--bp=",        start_bp, ",", end_bp),
    "--snp_col=1,1",
    "--chr_col=2,2",
    "--bp_col=3,3",
    "--a1_col=4,4",
    "--a2_col=5,5",
    "--eff_col=6,6",
    "--se_col=7,7",
    "--pval_col=8,8",
    paste0("--plink=",     plink_exec),
    "--mult-step=True",
    "--keep-ambig=True",
    "--threads=16"
  )

  system(command)

  # Warn if expected output files are missing
  for (ext in c(".summary", ".cs", ".snp")) {
    if (!file.exists(file.path(output_dir, paste0(output_name, ext)))) {
      cat(sprintf("Warning: %s%s not found for Chr%d Region%d\n",
                  output_name, ext, chr, reg))
    }
  }
}
```