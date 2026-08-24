This page documents the pipeline for the **quasi-replication analyses of the fine-mapped cross-ancestry externalizing SNPs** in the All of Us (AoU) Program. The pipeline tests whether the fine-mapped SNPs (identified in the discovery sample) replicate in the externalizing GWAS we performed in AoU. Replication is evaluated using complementary statistical tests applied to two fine-mapping confidence thresholds (PIP ≥ 0.50 and PIP ≥ 0.95). We do not provide the AoU EUR and AFR externalizing GWAS. Analyses are conducted in bash (Steps 1,2) and R (Steps 3,4).

Code written by Travis T. Mallard.

---

## Table of Contents

1. [Overview](#overview)
2. [Key Inputs](#key-inputs)
3. [Step 1 — METAL Cross-Ancestry Meta-Analysis](#step-1--metal-cross-ancestry-meta-analysis)
4. [Step 2 — Cross-Ancestry LD Pruning](#step-2--cross-ancestry-ld-pruning)
5. [Step 3 — Replication Tests (PIP ≥ 0.50)](#step-3--replication-tests-pip--050)
6. [Step 4 — Replication Tests (PIP ≥ 0.95)](#step-4--replication-tests-pip--095)

---

## Overview

This code assumes the following directory structure:

- `metal/` — [METAL](https://genome.sph.umich.edu/wiki/METAL_Documentation) directory 
- `code/` — All analysis scripts
- `input/` — All input files
  - `sumstats_disc/` — Fine-mapped EXT2 discovery SNP files (PIP ≥ 0.50 and PIP ≥ 0.95)
  - `sumstats_rep/` — AoU EUR and AFR replication GWAS summary statistics
  - `reference/` — 1KG EUR and AFR reference panel files (`.bed/.bim/.fam.gz`)
- `output/` — All pipeline outputs
  - `metal/` — METAL meta-analysis results (`.tbl`, `.tbl.info`)
  - `pruning/` — LD-pruned SNP lists (`.prune.in`)
- `temp/` — Intermediate temporary files
  - `metal/` — METAL control files and temporary outputs
  - `prune/` — Unzipped reference files and intermediate pruning files

---

## Key Inputs

| File | Description |
|------|-------------|
| `EXT_EUR_AoU_GWAS_hg19_aligned_12222025.txt.gz` | AoU EUR replication GWAS sumstats (hg19-aligned). Columns: `SNP`, `A1`, `A2`, `Z_EUR_EXT`, `P_EUR_EXT`, `N_EUR_EXT`, `A1_FREQ_EUR_EXT` |
| `EXT_AFR_AoU_GWAS_hg19_aligned_12222025.txt.gz` | AoU AFR replication GWAS sumstats (hg19-aligned). Columns: `SNP`, `A1`, `A2`, `Z_AFR_EXT`, `P_AFR_EXT`, `N_AFR_EXT`, `A1_FREQ_AFR_EXT` |
| `EXT2_META_..._FM_SNPs_pip50_noQ_08092025.txt.gz` | Fine-mapped EXT2 discovery SNPs, PIP ≥ 0.50 (excluding Q SNPs). Must contain `SNP`, `Z_EXT`, `A1`, `A2` |
| `EXT2_META_..._FM_SNPs_pip95_noQ_08092025.txt.gz` | Fine-mapped EXT2 discovery SNPs, PIP ≥ 0.95 (excluding Q SNPs). Must contain `SNP`, `Z_EXT`, `A1`, `A2` |
| `all_phase3_king2d_eur_snps_maf01_1_22_no_dup_exc_chr_merged.{bed,bim,fam}.gz` | 1KG EUR reference panel (MAF ≥ 0.01, chr 1–22, deduplicated) |
| `all_phase3_king2d_afr_snps_maf01_1_22_no_dup_exc_chr_merged.{bed,bim,fam}.gz` | 1KG AFR reference panel (MAF ≥ 0.01, chr 1–22, deduplicated) |

---

## Step 1 — METAL Cross-Ancestry Meta-Analysis

Runs a sample-size-weighted METAL meta-analysis combining the AoU EUR and AFR replication GWAS, then filters to SNPs present in both ancestries.

> **Outputs:** `output/metal/EXT_AoU_EUR_AFR_META_12222025_1.tbl`, `output/metal/EXT_AoU_EUR_AFR_META_12222025_1.tbl.info`


### Usage

```bash
bash code/01_run_METAL_EXT_replication.sh
```

### Code

```bash
#!/usr/bin/env bash
set -euo pipefail

#=============================================================================#
# 01_run_METAL_EXT_replication.sh
# METAL sample-size-weighted meta-analysis for EUR + AFR GWAS in All of Us
# NOTE: Replication sumstats provide Z, P, N (no BETA/SE).
# For SCHEME SAMPLESIZE, METAL uses direction + p-value + N. So, we map EFFECT = Z and provide P and N.
#=============================================================================#

### Prepare environment
ROOT_DIR="/path/to/your/directory"
METAL_BIN="/path/to/your/directory/metal"
if [[ ! -x "${METAL_BIN}" ]]; then
  echo "ERROR: METAL executable not found/executable at: ${METAL_BIN}" >&2
  exit 1
fi

### Set input (AoU replication sumstats)
SUM_EUR="${ROOT_DIR}/input/sumstats_rep/EXT_EUR_AoU_GWAS_hg19_aligned_12222025.txt.gz"
SUM_AFR="${ROOT_DIR}/input/sumstats_rep/EXT_AFR_AoU_GWAS_hg19_aligned_12222025.txt.gz"

### Set output / temp
TMP_DIR="${ROOT_DIR}/temp/metal"
OUT_DIR="${ROOT_DIR}/output/metal"
mkdir -p "${TMP_DIR}" "${OUT_DIR}"

### Set METAL control file and output prefix
METAL_CTRL="${TMP_DIR}/EXT_replication_META.metal"
OUT_PREFIX="${OUT_DIR}/EXT_AoU_EUR_AFR_META_12222025_"

#=============================================================================#
# WRITE METAL CONTROL FILE
# NOTE: Column names differ between EUR and AFR files (e.g., Z_EUR_EXT vs
# Z_AFR_EXT), so we set headers separately before each PROCESS command.
#=============================================================================#

echo "[METAL] Writing control file: ${METAL_CTRL}"
cat > "${METAL_CTRL}" <<EOF
SCHEME SAMPLESIZE
GENOMICCONTROL OFF

# Allele-frequency tracking (expects effect-allele frequency for Allele1/A1)
AVERAGEFREQ ON
MINMAXFREQ ON

# -------------------------
# EUR AoU replication GWAS
# -------------------------
MARKER SNP
ALLELE A1 A2
FREQ   A1_FREQ_EUR_EXT
EFFECT Z_EUR_EXT
PVAL   P_EUR_EXT
WEIGHT N_EUR_EXT
PROCESS ${SUM_EUR}

# -------------------------
# AFR AoU replication GWAS
# -------------------------
MARKER SNP
ALLELE A1 A2
FREQ   A1_FREQ_AFR_EXT
EFFECT Z_AFR_EXT
PVAL   P_AFR_EXT
WEIGHT N_AFR_EXT
PROCESS ${SUM_AFR}

OUTFILE ${OUT_PREFIX} .tbl
ANALYZE HETEROGENEITY
EOF

#=============================================================================#
# RUN METAL
#=============================================================================#

echo "[METAL] Running METAL..."
"${METAL_BIN}" "${METAL_CTRL}"

echo "[METAL] Done. Outputs are located at: ${OUT_DIR}"
ls -lh "${OUT_DIR}" | sed -n '1,200p'

#=============================================================================#
# POST-FILTER: keep only SNPs present in BOTH EUR and AFR inputs (no '?')
#=============================================================================#

OUT_TBL="${OUT_PREFIX}1.tbl"
TMP_TBL="${OUT_TBL}.tmp"

if [[ ! -f "${OUT_TBL}" ]]; then
  echo "ERROR: Expected METAL output not found: ${OUT_TBL}" >&2
  exit 1
fi

echo "[METAL] Filtering METAL output to SNPs present in both inputs..."

awk 'BEGIN{FS=OFS="\t"}
     NR==1{
       for(i=1;i<=NF;i++) if($i=="Direction") d=i;
       if(!d){ print "ERROR: Direction column not found in METAL output header" > "/dev/stderr"; exit 2 }
       print; next
     }
     {
       dir=$d;
       if(index(dir,"?")==0 && length(dir)==2) print
     }' "${OUT_TBL}" > "${TMP_TBL}"

mv -f "${TMP_TBL}" "${OUT_TBL}"

echo "[METAL] Done. Markers retained: $(($(wc -l < "${OUT_TBL}") - 1))"
```

---

## Step 2 — Cross-Ancestry LD Pruning

Creates a cross-ancestry LD-pruned SNP set using 1KG EUR and AFR reference panels. This pruned list serves as the background pool for replication tests in Steps 3–4.

Steps include: 

1. Unzip 1KG EUR and AFR reference files
2. Identify SNPs common to both panels and present in the METAL output
3. Extract target SNPs and merge EUR+AFR panels using `plink1.9 --bmerge`; allele mismatches are iteratively excluded and retried (up to 5 attempts)
4. Joint LD-prune on the merged reference
5. Re-prune separately within EUR and AFR restricted to the joint prune set
6. Final list = intersection of EUR-from-joint and AFR-from-joint

> **Outputs:**  `output/pruning/EXT_AoU_EURAFR_final.indep_pairwise_1000_1_1Emin1.prune.in` 

### Usage

```bash
bash code/02_prune_joint_eurafr_1kg.sh
```

### Code

```bash
#!/usr/bin/env bash
set -euo pipefail

#=============================================================================#
# 02_prune_joint_eurafr_1kg.sh
# PURPOSE
#   Create a cross-ancestry LD-pruned marker set using 1KG EUR + AFR references:
#     1) Create a combined reference by concatenating EUR+AFR samples on a COMMON
#        variant set (no LD matrices required).
#     2) Joint prune on the combined reference.
#     3) Re-prune within EUR and within AFR, restricted to the joint pruned set.
#     4) Final list = intersection of (3) EUR and AFR re-pruned lists.
# NOTE
#   plink2 non-concatenating --pmerge is under development; since EUR/AFR
#   references can differ in variant sets, we use plink1.9 to:
#     - restrict both panels to a common SNP set
#     - merge/concatenate samples (bmerge)
# OUTPUTS
#   output/pruning/EXT_AoU_EURAFR_final.indep_pairwise_1000_1_1Emin1.prune.in
#=============================================================================#

### Prepare environment
ROOT_DIR="/Users/tm265/Documents/projects/externalizing_v2/2_analyses/replication_redux"
PLINK1_BIN="/Users/tm265/Documents/tools/plink1/plink"

if [[ ! -x "${PLINK1_BIN}" ]]; then
  echo "ERROR: plink1 not found or not executable at: ${PLINK1_BIN}" >&2
  exit 1
fi

### Set input
REF_DIR="${ROOT_DIR}/input/reference"
EUR_GZ_PREFIX="${REF_DIR}/all_phase3_king2d_eur_snps_maf01_1_22_no_dup_exc_chr_merged"
AFR_GZ_PREFIX="${REF_DIR}/all_phase3_king2d_afr_snps_maf01_1_22_no_dup_exc_chr_merged"

TMP_DIR="${ROOT_DIR}/temp/prune"
OUT_DIR="${ROOT_DIR}/output/pruning"
mkdir -p "${TMP_DIR}" "${OUT_DIR}"

### Pruning parameters
WINDOW_KB=1000
STEP=1
R2=0.1
THREADS=24
OUTTAG="indep_pairwise_${WINDOW_KB}_${STEP}_1Emin1"

echo "[PRUNE] Project root: ${ROOT_DIR}"
echo "[PRUNE] Using plink1: ${PLINK1_BIN}"

#=============================================================================#
# CREATE UNZIP HELPER FOR PLINK1
#=============================================================================#

unzip_bfile() {
  local gz_prefix="$1"
  local out_prefix="$2"

  if [[ -f "${out_prefix}.bed" && -f "${out_prefix}.bim" && -f "${out_prefix}.fam" ]]; then
    echo "[PRUNE] Found unzipped bfile: ${out_prefix}.{bed,bim,fam}"
    return 0
  fi

  echo "[PRUNE] Unzipping ${gz_prefix}.{bed,bim,fam}.gz -> ${out_prefix}.{bed,bim,fam}"
  gzip -cd "${gz_prefix}.bed.gz" > "${out_prefix}.bed"
  gzip -cd "${gz_prefix}.bim.gz" > "${out_prefix}.bim"
  gzip -cd "${gz_prefix}.fam.gz" > "${out_prefix}.fam"
}

#=============================================================================#
# BUILD SNP LIST FROM METAL OUTPUT
#   - Keep only SNPs present in BOTH studies (Direction has no '?' and length==2)
#=============================================================================#

META_TBL_DEFAULT="${ROOT_DIR}/output/metal/EXT_AoU_EUR_AFR_META_12222025_1.tbl"
META_TBL="${META_TBL_DEFAULT}"

if [[ ! -f "${META_TBL}" ]]; then
  META_TBL="$(ls -t "${ROOT_DIR}"/output/metal/EXT_AoU_EUR_AFR_META_*_1.tbl 2>/dev/null | head -n 1 || true)"
fi

if [[ -z "${META_TBL}" || ! -f "${META_TBL}" ]]; then
  echo "ERROR: Could not find METAL meta-analysis output table." >&2
  echo "Looked for: ${META_TBL_DEFAULT} and ${ROOT_DIR}/output/metal/EXT_AoU_EUR_AFR_META_*_1.tbl" >&2
  exit 1
fi

META_SNPS="${TMP_DIR}/AoU_EXT_META_snps.txt"

echo "[PRUNE] Building SNP list from METAL output: ${META_TBL}"
awk '
  BEGIN { colS=0; colD=0 }
  NR==1 {
    for(i=1;i<=NF;i++){
      if($i=="MarkerName" || $i=="SNP") colS=i
      if($i=="Direction") colD=i
    }
    if(colS==0){
      print "ERROR: Could not locate MarkerName column in METAL header." > "/dev/stderr"
      print "Header tokens: " $0 > "/dev/stderr"
      exit 1
    }
    if(colD==0){
      print "ERROR: Could not locate Direction column in METAL header." > "/dev/stderr"
      print "Header tokens: " $0 > "/dev/stderr"
      exit 1
    }
    next
  }
  {
    snp=$colS
    dir=$colD
    if(snp!="" && snp!="NA" && index(dir,"?")==0 && length(dir)==2) print snp
  }
' "${META_TBL}" | sort -u > "${META_SNPS}"

echo "[PRUNE] METAL SNP count (both studies): $(wc -l < "${META_SNPS}")"

#=============================================================================#
# PREPARE REFERENCE FILES
#=============================================================================#

EUR_BFILE="${TMP_DIR}/EUR_1KG"
AFR_BFILE="${TMP_DIR}/AFR_1KG"
unzip_bfile "${EUR_GZ_PREFIX}" "${EUR_BFILE}"
unzip_bfile "${AFR_GZ_PREFIX}" "${AFR_BFILE}"

EUR_SNPS="${TMP_DIR}/EUR_1KG.snps"
AFR_SNPS="${TMP_DIR}/AFR_1KG.snps"
COMMON_SNPS="${TMP_DIR}/EUR_AFR_common_1KG.snps"
TARGET_SNPS="${TMP_DIR}/EUR_AFR_common_and_meta.snps"

cut -f2 "${EUR_BFILE}.bim" | sort -u > "${EUR_SNPS}"
cut -f2 "${AFR_BFILE}.bim" | sort -u > "${AFR_SNPS}"
comm -12 "${EUR_SNPS}" "${AFR_SNPS}" > "${COMMON_SNPS}"

comm -12 "${COMMON_SNPS}" <(sort -u "${META_SNPS}") > "${TARGET_SNPS}"

echo "[PRUNE] Common EUR∩AFR reference SNPs: $(wc -l < "${COMMON_SNPS}")"
echo "[PRUNE] Target SNPs (common ∩ METAL overlap SNP list): $(wc -l < "${TARGET_SNPS}")"

if [[ "$(wc -l < "${TARGET_SNPS}")" -lt 10000 ]]; then
  echo "WARNING: TARGET_SNPS is quite small (<10k). Double-check rsID overlap between reference and METAL output." >&2
fi

#=============================================================================#
# EXTRACT TARGET SNPS FROM REFERENCE PANELS
#=============================================================================#

EUR_FILT="${TMP_DIR}/EUR_1KG.target"
AFR_FILT="${TMP_DIR}/AFR_1KG.target"

if [[ ! -f "${EUR_FILT}.bed" ]]; then
  echo "[PRUNE] Extracting target SNPs from EUR reference..."
  "${PLINK1_BIN}" \
    --bfile "${EUR_BFILE}" \
    --extract "${TARGET_SNPS}" \
    --make-bed \
    --keep-allele-order \
    --threads "${THREADS}" \
    --out "${EUR_FILT}"
fi

if [[ ! -f "${AFR_FILT}.bed" ]]; then
  echo "[PRUNE] Extracting target SNPs from AFR reference..."
  "${PLINK1_BIN}" \
    --bfile "${AFR_BFILE}" \
    --extract "${TARGET_SNPS}" \
    --make-bed \
    --keep-allele-order \
    --threads "${THREADS}" \
    --out "${AFR_FILT}"
fi

#=============================================================================#
# MERGE EUR + AFR
# Allele mismatches are excluded iteratively (up to 5 attempts)
#=============================================================================#

MERGED="${TMP_DIR}/EURAFR_1KG_merged"
MAX_MERGE_TRIES=5
try=1
EUR_M="${EUR_FILT}"
AFR_M="${AFR_FILT}"

while [[ ${try} -le ${MAX_MERGE_TRIES} ]]; do
  echo "[PRUNE] Merge attempt ${try}/${MAX_MERGE_TRIES} ..."
  rm -f "${MERGED}.missnp" "${MERGED}.log" 2>/dev/null || true

  set +e
  "${PLINK1_BIN}" \
    --bfile "${EUR_M}" \
    --bmerge "${AFR_M}" \
    --make-bed \
    --keep-allele-order \
    --threads "${THREADS}" \
    --out "${MERGED}"
  rc=$?
  set -e

  if [[ ${rc} -eq 0 ]]; then
    echo "[PRUNE] Merge succeeded: ${MERGED}.{bed,bim,fam}"
    break
  fi

  if [[ -f "${MERGED}.missnp" && -s "${MERGED}.missnp" ]]; then
    echo "[PRUNE] Merge failed due to allele mismatches. Excluding missnp and retrying..."
    MISS="${MERGED}.missnp"
    EUR_M2="${TMP_DIR}/EUR_1KG.target.m${try}"
    AFR_M2="${TMP_DIR}/AFR_1KG.target.m${try}"

    "${PLINK1_BIN}" \
      --bfile "${EUR_M}" \
      --exclude "${MISS}" \
      --make-bed \
      --keep-allele-order \
      --threads "${THREADS}" \
      --out "${EUR_M2}"

    "${PLINK1_BIN}" \
      --bfile "${AFR_M}" \
      --exclude "${MISS}" \
      --make-bed \
      --keep-allele-order \
      --threads "${THREADS}" \
      --out "${AFR_M2}"

    EUR_M="${EUR_M2}"
    AFR_M="${AFR_M2}"
    try=$((try+1))
    continue
  fi

  echo "ERROR: Merge failed for an unexpected reason. Check ${MERGED}.log" >&2
  exit 1
done

if [[ ! -f "${MERGED}.bed" ]]; then
  echo "ERROR: Merge did not succeed after ${MAX_MERGE_TRIES} attempts." >&2
  exit 1
fi

#=============================================================================#
# JOINT PRUNING ON MERGED EUR+AFR REFERENCE
#=============================================================================#

JOINT_OUT="${OUT_DIR}/EXT_AoU_EURAFR_joint.${OUTTAG}"
if [[ ! -f "${JOINT_OUT}.prune.in" ]]; then
  echo "[PRUNE] Joint pruning on merged EUR+AFR reference..."
  "${PLINK1_BIN}" \
    --bfile "${MERGED}" \
    --indep-pairwise ${WINDOW_KB} ${STEP} ${R2} \
    --threads "${THREADS}" \
    --out "${JOINT_OUT}"
fi
echo "[PRUNE] Joint prune.in count: $(wc -l < "${JOINT_OUT}.prune.in")"

#=============================================================================#
# RE-PRUNE WITHIN EUR AND AFR, RESTRICTED TO JOINT PRUNE SET
#=============================================================================#

EUR2_OUT="${OUT_DIR}/EXT_AoU_EUR_from_joint.${OUTTAG}"
AFR2_OUT="${OUT_DIR}/EXT_AoU_AFR_from_joint.${OUTTAG}"

if [[ ! -f "${EUR2_OUT}.prune.in" ]]; then
  echo "[PRUNE] Re-pruning within EUR (restricted to joint prune.in)..."
  "${PLINK1_BIN}" \
    --bfile "${EUR_M}" \
    --extract "${JOINT_OUT}.prune.in" \
    --indep-pairwise ${WINDOW_KB} ${STEP} ${R2} \
    --threads "${THREADS}" \
    --out "${EUR2_OUT}"
fi

if [[ ! -f "${AFR2_OUT}.prune.in" ]]; then
  echo "[PRUNE] Re-pruning within AFR (restricted to joint prune.in)..."
  "${PLINK1_BIN}" \
    --bfile "${AFR_M}" \
    --extract "${JOINT_OUT}.prune.in" \
    --indep-pairwise ${WINDOW_KB} ${STEP} ${R2} \
    --threads "${THREADS}" \
    --out "${AFR2_OUT}"
fi

#=============================================================================#
# FINAL PRUNE LIST = INTERSECTION OF EUR-FROM-JOINT AND AFR-FROM-JOINT
#=============================================================================#

FINAL_PRUNE="${OUT_DIR}/EXT_AoU_EURAFR_final.${OUTTAG}.prune.in"

sort -u "${EUR2_OUT}.prune.in" > "${TMP_DIR}/eur2.sorted"
sort -u "${AFR2_OUT}.prune.in" > "${TMP_DIR}/afr2.sorted"
comm -12 "${TMP_DIR}/eur2.sorted" "${TMP_DIR}/afr2.sorted" > "${FINAL_PRUNE}"

echo "[PRUNE] FINAL prune.in saved: ${FINAL_PRUNE}"
echo "[PRUNE] FINAL prune.in count: $(wc -l < "${FINAL_PRUNE}")"
```

---

## Step 3 — Replication Tests (PIP ≥ 0.50)

Runs three replication tests on fine-mapped EXT2 discovery SNPs with PIP ≥ 0.50, using the METAL cross-ancestry meta-analysis as the replication target and the LD-pruned background pool for empirical null distributions. Background SNPs are drawn from the LD-pruned pool, matched on effective genotype variance `V_EFF_REP = Σ(N_anc × 2p(1−p)) / ΣN_anc`, with tolerance expanded up to 3 times if insufficient candidates are found.

Complementary tests are applied in Steps 3 and 4:

| Test | Method | Null hypothesis |
|------|--------|-----------------|
| Joint enrichment | Wilcoxon rank-sum (`alternative = "less"`) | Discovery SNP p-values are not smaller than background |
| Sign concordance | Binomial test (`p = 0.5`) | Effect directions agree by chance |
| Excess nominal hits | Binomial test vs. empirical background rate | Discovery SNP hit rate at P ≤ 0.05 equals background rate |
| Excess Bonferroni hits | Binomial test vs. empirical background rate | Discovery SNP hit rate at P ≤ 0.05/m equals background rate |


> **Outputs:**  Results are printed to stdout, including Wilcoxon, sign concordance, and excess-hits tests.

### Usage
```bash
bash Rscript code/03_replication_tests_META_pip50.R
```

### Code

```r
#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

#==============================================================================#
# USAGE (run from within code directory):
#   Rscript 03_replication_tests_META_pip50.R
# Multi-ancestry replication tests using:
#  - Fine-mapped EXT2 discovery SNPs (PIP>=0.5, noQ) as DISCOVERY
#  - METAL multi-ancestry meta-analysis of AoU EUR + AFR replication GWAS (Step 1)
#  - LD-pruned variants (Step 2) used for BACKGROUND sampling
#  - Background sampling matched on replication effective genotype variance (V_EFF_REP)
#==============================================================================#

#==============================================================================#
# SET ENVIRONMENT AND INPUTS
#==============================================================================#

### Robust helper for setwd
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
if (length(file_arg) == 1) {
  script_path <- sub("^--file=", "", file_arg)
  root_dir <- normalizePath(file.path(dirname(script_path), ".."))
  setwd(root_dir)
}

### Set path to sumstats
fine_mapped_path <- "input/sumstats_disc/EXT2_META_EXT2_EUR_AFR_GWAS_EAF_final_FM_SNPs_pip50_noQ_08092025.txt.gz"
rep_eur_path     <- "input/sumstats_rep/EXT_EUR_AoU_GWAS_hg19_aligned_12222025.txt.gz"
rep_afr_path     <- "input/sumstats_rep/EXT_AFR_AoU_GWAS_hg19_aligned_12222025.txt.gz"
metal_out_path   <- "output/metal/EXT_AoU_EUR_AFR_META_12222025_1.tbl"

### Set path to LD-independent SNPs for background sampling
prune_path <- "output/pruning/EXT_AoU_EURAFR_final.indep_pairwise_1000_1_1Emin1.prune.in"

### Settings for replication tests
n_bg_per_hit    <- 250
n_filter_prop   <- 0.80
vf_tolerance    <- 0.02
vf_expand_steps <- 3

set.seed(20251228)

#==============================================================================#
# SET HELPERS
#==============================================================================#

### Find the first matching column name from a set of candidates; error if missing
pick_col <- function(dt, candidates, label) {
  hits <- intersect(candidates, names(dt))
  if (length(hits) == 0) {
    stop(paste0("Could not find a ", label, " column. Tried: ",
                paste(candidates, collapse = ", "),
                "\nFound columns: ", paste(names(dt), collapse = ", ")))
  }
  hits[1]
}

### Return base complements (A<->T, C<->G); non-ACGT -> NA
compl_base <- function(x) {
  m <- c(A="T", T="A", C="G", G="C")
  out <- unname(m[x])
  out[is.na(out)] <- NA_character_
  out
}

### Flag strand-ambiguous allele pairs (A/T or C/G), where complement matching is unsafe
is_ambiguous <- function(a1, a2) {
  pair <- paste0(a1, "/", a2)
  pair %in% c("A/T","T/A","C/G","G/C")
}

### Compute alignment flags (direct/swapped, plus strand-complement if allowed)
### Returns a list(match = <logical>, flip = <logical>, present = <logical>)
allele_align_flags <- function(a1, a2, ref_a1, ref_a2, ambig) {
  present <- !is.na(a1) & !is.na(a2)

  direct  <- present & (a1 == ref_a1 & a2 == ref_a2)
  swapped <- present & (a1 == ref_a2 & a2 == ref_a1)

  a1c <- compl_base(a1)
  a2c <- compl_base(a2)

  comp_direct  <- present & (!ambig) & (a1c == ref_a1 & a2c == ref_a2)
  comp_swapped <- present & (!ambig) & (a1c == ref_a2 & a2c == ref_a1)

  match <- direct | swapped | comp_direct | comp_swapped
  flip  <- swapped | comp_swapped

  list(match = match, flip = flip, present = present)
}

### Calculate effective genotype variance under HWE: Var(G) = 2p(1-p) for p = EAF
geno_var <- function(p) 2 * p * (1 - p)

#==============================================================================#
# READ DATA
#==============================================================================#

### Check that files exist; error if missing
if (!file.exists(metal_out_path)) {
  stop(paste0("METAL output not found at: ", metal_out_path,
              "\nRun Step 1 first, or update metal_out_path."))
}
if (!file.exists(prune_path)) {
  stop(paste0("Prune list not found at: ", prune_path,
              "\nRun Step 2 first, or update prune_path."))
}

### Load sumstats
fm0      <- fread(fine_mapped_path)
rep_eur  <- fread(rep_eur_path)
rep_afr  <- fread(rep_afr_path)
metal_dt <- fread(metal_out_path)

### Load background pool
prune <- fread(prune_path, header = FALSE)
setnames(prune, "V1", "SNP")

#==============================================================================#
# PARSE METAL-FORMAT REPLICATION SUMSTATS
#==============================================================================#

### Check data and format
req_cols    <- c("MarkerName", "Allele1", "Allele2", "Zscore", "P-value")
missing_req <- setdiff(req_cols, names(metal_dt))
if (length(missing_req) > 0) {
  stop(paste0(
    "METAL output is missing required columns: ", paste(missing_req, collapse = ", "), "\n",
    "Found columns: ", paste(names(metal_dt), collapse = ", ")
  ))
}

### Parse replication sumstats
meta <- metal_dt[, .(
  SNP    = as.character(MarkerName),
  REF_A1 = toupper(as.character(Allele1)),
  REF_A2 = toupper(as.character(Allele2)),
  Z_META = as.numeric(Zscore),
  P_META = as.numeric(`P-value`),
  N_META = as.numeric(Weight)
)]
meta <- meta[!is.na(SNP) & SNP != "" &
               !is.na(P_META) & P_META > 0 & P_META <= 1 &
               !is.na(Z_META)]
meta[, ambig := is_ambiguous(REF_A1, REF_A2)]

#==============================================================================#
# PREPARE ANCESTRY-SPECIFIC DATA
#==============================================================================#

### Parse EUR-specific replication table
rep_eur_std <- rep_eur[, .(
  SNP    = as.character(SNP),
  A1_EUR = toupper(as.character(A1)),
  A2_EUR = toupper(as.character(A2)),
  EAF_EUR = as.numeric(A1_FREQ_EUR_EXT),
  N_EUR   = as.numeric(N_EUR_EXT)
)]

### Parse AFR-specific replication table
rep_afr_std <- rep_afr[, .(
  SNP    = as.character(SNP),
  A1_AFR = toupper(as.character(A1)),
  A2_AFR = toupper(as.character(A2)),
  EAF_AFR = as.numeric(A1_FREQ_AFR_EXT),
  N_AFR   = as.numeric(N_AFR_EXT)
)]

### Merge EUR + AFR + META
m <- merge(meta, rep_eur_std, by = "SNP", all.x = TRUE)
m <- merge(m, rep_afr_std,   by = "SNP", all.x = TRUE)

### Harmonize EUR alleles to META orientation
eur_flags <- allele_align_flags(m$A1_EUR, m$A2_EUR, m$REF_A1, m$REF_A2, m$ambig)
m[, EUR_present := eur_flags$present]
m[, EUR_match   := eur_flags$match]
m[, EUR_flip    := eur_flags$flip]
m <- m[(!EUR_present) | EUR_match]
m[, EAF_EUR_AL := ifelse(is.na(EAF_EUR), NA_real_, ifelse(EUR_flip, 1 - EAF_EUR, EAF_EUR))]

### Harmonize AFR alleles to META orientation
afr_flags <- allele_align_flags(m$A1_AFR, m$A2_AFR, m$REF_A1, m$REF_A2, m$ambig)
m[, AFR_present := afr_flags$present]
m[, AFR_match   := afr_flags$match]
m[, AFR_flip    := afr_flags$flip]
m <- m[(!AFR_present) | AFR_match]
m[, EAF_AFR_AL := ifelse(is.na(EAF_AFR), NA_real_, ifelse(AFR_flip, 1 - EAF_AFR, EAF_AFR))]

### Apply per-ancestry N filters
maxN_EUR <- suppressWarnings(max(m$N_EUR, na.rm = TRUE))
maxN_AFR <- suppressWarnings(max(m$N_AFR, na.rm = TRUE))
m <- m[
  (is.na(N_EUR) | N_EUR > n_filter_prop * maxN_EUR) &
  (is.na(N_AFR) | N_AFR > n_filter_prop * maxN_AFR)
]

#==============================================================================#
# COMPUTE EFFECTIVE GENOTYPE VARIANCE (V_EFF_REP, ALIGNED TO REF_A1)
#==============================================================================#

m[, V_EUR := ifelse(is.na(EAF_EUR_AL), NA_real_, geno_var(EAF_EUR_AL))]
m[, V_AFR := ifelse(is.na(EAF_AFR_AL), NA_real_, geno_var(EAF_AFR_AL))]

m[, wN_EUR := ifelse(is.na(V_EUR) | is.na(N_EUR), 0, N_EUR)]
m[, wN_AFR := ifelse(is.na(V_AFR) | is.na(N_AFR), 0, N_AFR)]
m[, denomN := wN_EUR + wN_AFR]

m[, V_EFF_REP := ifelse(
  denomN > 0,
  (wN_EUR * V_EUR + wN_AFR * V_AFR) / denomN,
  NA_real_
)]

rep_meta_all <- m[!is.na(P_META) & !is.na(Z_META) & !is.na(V_EFF_REP),
                  .(SNP, REF_A1, REF_A2, ambig, Z_META, P_META, V_EFF_REP)]

#==============================================================================#
# PREPARE DISCOVERY HITS & ALIGN ALLELE ORIENTATION
#==============================================================================#

### Check for critical columns
stopifnot("SNP"   %in% names(fm0))
stopifnot("Z_EXT" %in% names(fm0))

### Parse column names
disc_a1_col <- pick_col(
  fm0,
  c("A1", "EA", "EFFECT_ALLELE", "ALLELE1", "Allele1", "effect_allele", "EffectAllele"),
  "discovery effect allele"
)
disc_a2_col <- pick_col(
  fm0,
  c("A2", "NEA", "OTHER_ALLELE", "ALLELE2", "Allele2", "other_allele", "OtherAllele"),
  "discovery other allele"
)

### Prepare the data
fm0_std <- fm0[, .(
  SNP     = as.character(SNP),
  Z_EXT   = as.numeric(Z_EXT),
  DISC_A1 = toupper(as.character(get(disc_a1_col))),
  DISC_A2 = toupper(as.character(get(disc_a2_col)))
)]

### Merge prepared data
fm <- merge(fm0_std, rep_meta_all, by = "SNP", all = FALSE)

### Flag issues/problematic SNPs
disc_flags <- allele_align_flags(fm$DISC_A1, fm$DISC_A2, fm$REF_A1, fm$REF_A2, fm$ambig)
fm[, DISC_keep      := disc_flags$match]
fm[, DISC_flip      := disc_flags$flip]
fm[, Z_EXT_ALIGNED  := ifelse(DISC_keep, ifelse(DISC_flip, -Z_EXT, Z_EXT), NA_real_)]

n_disc_bad <- sum(!fm$DISC_keep, na.rm = TRUE)

#==============================================================================#
# PREPARE LD-PRUNED BACKGROUND POOL
#==============================================================================#

### Restrict to LD-pruned list
rep_meta_pruned <- rep_meta_all[SNP %in% prune$SNP]

### Exclude ALL fine-mapped SNPs
bg_pool <- rep_meta_pruned[!(SNP %in% fm0_std$SNP)]

### Throw error if empty
if (nrow(bg_pool) == 0) stop("Background pool is empty after filtering.")

#==============================================================================#
# SAMPLE BACKGROUND SNPS MATCHING ON GENOTYPE VARIANCE
#==============================================================================#

### Initialize storage
n_fm         <- nrow(fm)
target_nsamp <- n_fm * n_bg_per_hit
sampled_bg_p <- numeric(target_nsamp)
cand_n       <- integer(n_fm)

### For each fine-mapped SNP, sample LD-independent background SNPs
### Matching criterion: |V_EFF_REP(bg) - V_EFF_REP(hit)| <= tolerance (expanded as needed)
pos <- 1L
for (i in seq_len(n_fm)) {

  if (i %% 50 == 0) message("Sampling background for fm SNP ", i, " / ", n_fm)

  target_v   <- fm$V_EFF_REP[i]
  tol        <- vf_tolerance
  candidates <- bg_pool[abs(V_EFF_REP - target_v) <= tol]
  step       <- 0L

  while (nrow(candidates) < n_bg_per_hit && step < vf_expand_steps) {
    step       <- step + 1L
    tol        <- tol * 1.5
    candidates <- bg_pool[abs(V_EFF_REP - target_v) <= tol]
  }

  if (nrow(candidates) == 0) {
    stop(paste0("No background candidates found for fm index=", i,
                ". Increase vf_tolerance or relax N filter/pruning."))
  }

  cand_n[i] <- nrow(candidates)

  if (nrow(candidates) < n_bg_per_hit) {
    sampled <- sample(candidates$P_META, size = n_bg_per_hit, replace = TRUE)
  } else {
    sampled <- sample(candidates$P_META, size = n_bg_per_hit, replace = FALSE)
  }

  sampled_bg_p[pos:(pos + n_bg_per_hit - 1L)] <- sampled
  pos <- pos + n_bg_per_hit
}

#==============================================================================#
# TEST 1: JOINT ENRICHMENT (WILCOXON RANK-SUM TEST)
#==============================================================================#

wilcox_res <- wilcox.test(x = fm$P_META, y = sampled_bg_p, alternative = "less")
print(wilcox_res)

#==============================================================================#
# TEST 2: SIGN CONCORDANCE (BINOMIAL, USING ALIGNED DISCOVERY Z)
#==============================================================================#

fm_sign <- fm[!is.na(Z_EXT_ALIGNED) & !is.na(Z_META)]
fm_sign[, concordant := sign(Z_EXT_ALIGNED) == sign(Z_META)]
concordance_number <- sum(fm_sign$concordant, na.rm = TRUE)

sign_res <- binom.test(x = concordance_number, n = nrow(fm_sign), p = 0.5)
print(sign_res)

#==============================================================================#
# TEST 3: EXCESS NOMINAL / BONFERRONI HITS (BINOMIAL VS BACKGROUND RATE)
#==============================================================================#

prop_bg_05 <- mean(sampled_bg_p <= 0.05, na.rm = TRUE)
prop_bg_bf  <- mean(sampled_bg_p <= (0.05 / nrow(fm)), na.rm = TRUE)

n_fm_05 <- sum(fm$P_META <= 0.05, na.rm = TRUE)
n_fm_bf  <- sum(fm$P_META <= (0.05 / nrow(fm)), na.rm = TRUE)

excess_05_res <- binom.test(x = n_fm_05, n = nrow(fm), p = prop_bg_05)
excess_bf_res  <- binom.test(x = n_fm_bf,  n = nrow(fm), p = prop_bg_bf)

cat("\nBackground rate P<=0.05:", prop_bg_05, "\n")
cat("Discovery count  P<=0.05:", n_fm_05, "of", nrow(fm), "\n\n")
print(excess_05_res)

cat("\nBackground rate P<=0.05/m:", prop_bg_bf, "\n")
cat("Discovery count  P<=0.05/m:", n_fm_bf, "of", nrow(fm), "\n\n")
print(excess_bf_res)

#==============================================================================#
# QC SUMMARY
#==============================================================================#

cat("\nQC:\n")
cat("  Fine-mapped discovery SNPs (pip50 noQ):", nrow(fm0), "\n")
cat("  METAL markers with usable stats:", nrow(rep_meta_all), "\n")
cat("  Discovery SNPs with usable METAL replication stats:", nrow(fm), "\n")
cat("  Discovery SNPs usable for sign test after DISCOVERY <-> META allele alignment:", nrow(fm_sign), "\n")
cat("  Discovery SNPs excluded from sign test due to DISCOVERY <-> META allele mismatch:", n_disc_bad, "\n")
cat("  LD-pruned background pool size (after excluding ALL fine-mapped SNPs):", nrow(bg_pool), "\n")

# Hard assertion: no fine-mapped SNPs in bg_pool
overlap_bg_fm0 <- sum(bg_pool$SNP %in% fm0_std$SNP)
cat("  Overlap between bg_pool and fine-mapped set:", overlap_bg_fm0, "\n")
stopifnot(overlap_bg_fm0 == 0)

# Matching diagnostics
cat("\nMatching diagnostics (candidate set sizes at final tolerance):\n")
cat("  Min candidates:", min(cand_n), "\n")
cat("  Median candidates:", median(cand_n), "\n")
cat("  Mean candidates:", mean(cand_n), "\n")
cat("  Max candidates:", max(cand_n), "\n")
cat("  Hits with < n_bg_per_hit candidates:", sum(cand_n < n_bg_per_hit), "of", length(cand_n), "\n")
```

---

## Step 4 — Replication Tests (PIP ≥ 0.95)

Identical to Step 3, but applied to the stricter PIP ≥ 0.95 fine-mapped SNP set.

### Usage
```bash
bash Rscript code/03_replication_tests_META_pip50.R
```

### Code

```r
#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

#==============================================================================#
# USAGE (run from within code directory):
#   Rscript 03_replication_tests_META_pip95.R
# Multi-ancestry replication tests using:
#  - Fine-mapped EXT2 discovery SNPs (PIP>=0.95, noQ) as DISCOVERY
#  - METAL multi-ancestry meta-analysis of AoU EUR + AFR replication GWAS (Step 1)
#  - LD-pruned variants (Step 2) used for BACKGROUND sampling
#  - Background sampling matched on replication effective genotype variance (V_EFF_REP)
#==============================================================================#

#==============================================================================#
# SET ENVIRONMENT AND INPUTS
#==============================================================================#

### Robust helper for setwd
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
if (length(file_arg) == 1) {
  script_path <- sub("^--file=", "", file_arg)
  root_dir <- normalizePath(file.path(dirname(script_path), ".."))
  setwd(root_dir)
}

### Set path to sumstats
fine_mapped_path <- "input/sumstats_disc/EXT2_META_EXT2_EUR_AFR_GWAS_EAF_final_FM_SNPs_pip95_noQ_08092025.txt.gz"
rep_eur_path     <- "input/sumstats_rep/EXT_EUR_AoU_GWAS_hg19_aligned_12222025.txt.gz"
rep_afr_path     <- "input/sumstats_rep/EXT_AFR_AoU_GWAS_hg19_aligned_12222025.txt.gz"
metal_out_path   <- "output/metal/EXT_AoU_EUR_AFR_META_12222025_1.tbl"

### Set path to LD-independent SNPs for background sampling
prune_path <- "output/pruning/EXT_AoU_EURAFR_final.indep_pairwise_1000_1_1Emin1.prune.in"

### Settings for replication tests
n_bg_per_hit    <- 250
n_filter_prop   <- 0.80
vf_tolerance    <- 0.02
vf_expand_steps <- 3

set.seed(20251228)

#==============================================================================#
# SET HELPERS
#==============================================================================#

### Find the first matching column name from a set of candidates; error if missing
pick_col <- function(dt, candidates, label) {
  hits <- intersect(candidates, names(dt))
  if (length(hits) == 0) {
    stop(paste0("Could not find a ", label, " column. Tried: ",
                paste(candidates, collapse = ", "),
                "\nFound columns: ", paste(names(dt), collapse = ", ")))
  }
  hits[1]
}

### Return base complements (A<->T, C<->G); non-ACGT -> NA
compl_base <- function(x) {
  m <- c(A="T", T="A", C="G", G="C")
  out <- unname(m[x])
  out[is.na(out)] <- NA_character_
  out
}

### Flag strand-ambiguous allele pairs (A/T or C/G), where complement matching is unsafe
is_ambiguous <- function(a1, a2) {
  pair <- paste0(a1, "/", a2)
  pair %in% c("A/T","T/A","C/G","G/C")
}

### Compute alignment flags (direct/swapped, plus strand-complement if allowed)
### Returns a list(match = <logical>, flip = <logical>, present = <logical>)
allele_align_flags <- function(a1, a2, ref_a1, ref_a2, ambig) {
  present <- !is.na(a1) & !is.na(a2)

  direct  <- present & (a1 == ref_a1 & a2 == ref_a2)
  swapped <- present & (a1 == ref_a2 & a2 == ref_a1)

  a1c <- compl_base(a1)
  a2c <- compl_base(a2)

  comp_direct  <- present & (!ambig) & (a1c == ref_a1 & a2c == ref_a2)
  comp_swapped <- present & (!ambig) & (a1c == ref_a2 & a2c == ref_a1)

  match <- direct | swapped | comp_direct | comp_swapped
  flip  <- swapped | comp_swapped

  list(match = match, flip = flip, present = present)
}

### Calculate effective genotype variance under HWE: Var(G) = 2p(1-p) for p = EAF
geno_var <- function(p) 2 * p * (1 - p)

#==============================================================================#
# READ DATA
#==============================================================================#

### Check that files exist; error if missing
if (!file.exists(metal_out_path)) {
  stop(paste0("METAL output not found at: ", metal_out_path,
              "\nRun Step 1 first, or update metal_out_path."))
}
if (!file.exists(prune_path)) {
  stop(paste0("Prune list not found at: ", prune_path,
              "\nRun Step 2 first, or update prune_path."))
}

### Load sumstats
fm0      <- fread(fine_mapped_path)
rep_eur  <- fread(rep_eur_path)
rep_afr  <- fread(rep_afr_path)
metal_dt <- fread(metal_out_path)

### Load background pool
prune <- fread(prune_path, header = FALSE)
setnames(prune, "V1", "SNP")

#==============================================================================#
# PARSE METAL-FORMAT REPLICATION SUMSTATS
#==============================================================================#

### Check data and format
req_cols    <- c("MarkerName", "Allele1", "Allele2", "Zscore", "P-value")
missing_req <- setdiff(req_cols, names(metal_dt))
if (length(missing_req) > 0) {
  stop(paste0(
    "METAL output is missing required columns: ", paste(missing_req, collapse = ", "), "\n",
    "Found columns: ", paste(names(metal_dt), collapse = ", ")
  ))
}

### Parse replication sumstats
meta <- metal_dt[, .(
  SNP    = as.character(MarkerName),
  REF_A1 = toupper(as.character(Allele1)),
  REF_A2 = toupper(as.character(Allele2)),
  Z_META = as.numeric(Zscore),
  P_META = as.numeric(`P-value`),
  N_META = as.numeric(Weight)
)]
meta <- meta[!is.na(SNP) & SNP != "" &
               !is.na(P_META) & P_META > 0 & P_META <= 1 &
               !is.na(Z_META)]
meta[, ambig := is_ambiguous(REF_A1, REF_A2)]

#==============================================================================#
# PREPARE ANCESTRY-SPECIFIC DATA
#==============================================================================#

### Parse EUR-specific replication table
rep_eur_std <- rep_eur[, .(
  SNP     = as.character(SNP),
  A1_EUR  = toupper(as.character(A1)),
  A2_EUR  = toupper(as.character(A2)),
  EAF_EUR = as.numeric(A1_FREQ_EUR_EXT),
  N_EUR   = as.numeric(N_EUR_EXT)
)]

### Parse AFR-specific replication table
rep_afr_std <- rep_afr[, .(
  SNP     = as.character(SNP),
  A1_AFR  = toupper(as.character(A1)),
  A2_AFR  = toupper(as.character(A2)),
  EAF_AFR = as.numeric(A1_FREQ_AFR_EXT),
  N_AFR   = as.numeric(N_AFR_EXT)
)]

### Merge EUR + AFR + META
m <- merge(meta, rep_eur_std, by = "SNP", all.x = TRUE)
m <- merge(m, rep_afr_std,   by = "SNP", all.x = TRUE)

### Harmonize EUR alleles to META orientation
eur_flags <- allele_align_flags(m$A1_EUR, m$A2_EUR, m$REF_A1, m$REF_A2, m$ambig)
m[, EUR_present := eur_flags$present]
m[, EUR_match   := eur_flags$match]
m[, EUR_flip    := eur_flags$flip]
m <- m[(!EUR_present) | EUR_match]
m[, EAF_EUR_AL := ifelse(is.na(EAF_EUR), NA_real_, ifelse(EUR_flip, 1 - EAF_EUR, EAF_EUR))]

### Harmonize AFR alleles to META orientation
afr_flags <- allele_align_flags(m$A1_AFR, m$A2_AFR, m$REF_A1, m$REF_A2, m$ambig)
m[, AFR_present := afr_flags$present]
m[, AFR_match   := afr_flags$match]
m[, AFR_flip    := afr_flags$flip]
m <- m[(!AFR_present) | AFR_match]
m[, EAF_AFR_AL := ifelse(is.na(EAF_AFR), NA_real_, ifelse(AFR_flip, 1 - EAF_AFR, EAF_AFR))]

### Apply per-ancestry N filters
maxN_EUR <- suppressWarnings(max(m$N_EUR, na.rm = TRUE))
maxN_AFR <- suppressWarnings(max(m$N_AFR, na.rm = TRUE))
m <- m[
  (is.na(N_EUR) | N_EUR > n_filter_prop * maxN_EUR) &
  (is.na(N_AFR) | N_AFR > n_filter_prop * maxN_AFR)
]

#==============================================================================#
# COMPUTE EFFECTIVE GENOTYPE VARIANCE (V_EFF_REP, ALIGNED TO REF_A1)
#==============================================================================#

m[, V_EUR := ifelse(is.na(EAF_EUR_AL), NA_real_, geno_var(EAF_EUR_AL))]
m[, V_AFR := ifelse(is.na(EAF_AFR_AL), NA_real_, geno_var(EAF_AFR_AL))]

m[, wN_EUR := ifelse(is.na(V_EUR) | is.na(N_EUR), 0, N_EUR)]
m[, wN_AFR := ifelse(is.na(V_AFR) | is.na(N_AFR), 0, N_AFR)]
m[, denomN := wN_EUR + wN_AFR]

m[, V_EFF_REP := ifelse(
  denomN > 0,
  (wN_EUR * V_EUR + wN_AFR * V_AFR) / denomN,
  NA_real_
)]

rep_meta_all <- m[!is.na(P_META) & !is.na(Z_META) & !is.na(V_EFF_REP),
                  .(SNP, REF_A1, REF_A2, ambig, Z_META, P_META, V_EFF_REP)]

#==============================================================================#
# PREPARE DISCOVERY HITS & ALIGN ALLELE ORIENTATION
#==============================================================================#

### Check for critical columns
stopifnot("SNP"   %in% names(fm0))
stopifnot("Z_EXT" %in% names(fm0))

### Parse column names
disc_a1_col <- pick_col(
  fm0,
  c("A1", "EA", "EFFECT_ALLELE", "ALLELE1", "Allele1", "effect_allele", "EffectAllele"),
  "discovery effect allele"
)
disc_a2_col <- pick_col(
  fm0,
  c("A2", "NEA", "OTHER_ALLELE", "ALLELE2", "Allele2", "other_allele", "OtherAllele"),
  "discovery other allele"
)

### Prepare the data
fm0_std <- fm0[, .(
  SNP     = as.character(SNP),
  Z_EXT   = as.numeric(Z_EXT),
  DISC_A1 = toupper(as.character(get(disc_a1_col))),
  DISC_A2 = toupper(as.character(get(disc_a2_col)))
)]

### Merge prepared data
fm <- merge(fm0_std, rep_meta_all, by = "SNP", all = FALSE)

### Flag issues/problematic SNPs
disc_flags <- allele_align_flags(fm$DISC_A1, fm$DISC_A2, fm$REF_A1, fm$REF_A2, fm$ambig)
fm[, DISC_keep     := disc_flags$match]
fm[, DISC_flip     := disc_flags$flip]
fm[, Z_EXT_ALIGNED := ifelse(DISC_keep, ifelse(DISC_flip, -Z_EXT, Z_EXT), NA_real_)]

n_disc_bad <- sum(!fm$DISC_keep, na.rm = TRUE)

#==============================================================================#
# PREPARE LD-PRUNED BACKGROUND POOL
#==============================================================================#

### Restrict to LD-pruned list
rep_meta_pruned <- rep_meta_all[SNP %in% prune$SNP]

### Exclude ALL fine-mapped SNPs
bg_pool <- rep_meta_pruned[!(SNP %in% fm0_std$SNP)]

### Throw error if empty
if (nrow(bg_pool) == 0) stop("Background pool is empty after filtering.")

#==============================================================================#
# SAMPLE BACKGROUND SNPS MATCHING ON GENOTYPE VARIANCE
#==============================================================================#

### Initialize storage
n_fm         <- nrow(fm)
target_nsamp <- n_fm * n_bg_per_hit
sampled_bg_p <- numeric(target_nsamp)
cand_n       <- integer(n_fm)

### For each fine-mapped SNP, sample LD-independent background SNPs
### Matching criterion: |V_EFF_REP(bg) - V_EFF_REP(hit)| <= tolerance (expanded as needed)
pos <- 1L
for (i in seq_len(n_fm)) {

  if (i %% 50 == 0) message("Sampling background for fm SNP ", i, " / ", n_fm)

  target_v   <- fm$V_EFF_REP[i]
  tol        <- vf_tolerance
  candidates <- bg_pool[abs(V_EFF_REP - target_v) <= tol]
  step       <- 0L

  while (nrow(candidates) < n_bg_per_hit && step < vf_expand_steps) {
    step       <- step + 1L
    tol        <- tol * 1.5
    candidates <- bg_pool[abs(V_EFF_REP - target_v) <= tol]
  }

  if (nrow(candidates) == 0) {
    stop(paste0("No background candidates found for fm index=", i,
                ". Increase vf_tolerance or relax N filter/pruning."))
  }

  cand_n[i] <- nrow(candidates)

  if (nrow(candidates) < n_bg_per_hit) {
    sampled <- sample(candidates$P_META, size = n_bg_per_hit, replace = TRUE)
  } else {
    sampled <- sample(candidates$P_META, size = n_bg_per_hit, replace = FALSE)
  }

  sampled_bg_p[pos:(pos + n_bg_per_hit - 1L)] <- sampled
  pos <- pos + n_bg_per_hit
}

#==============================================================================#
# TEST 1: JOINT ENRICHMENT (WILCOXON RANK-SUM TEST)
#==============================================================================#

wilcox_res <- wilcox.test(x = fm$P_META, y = sampled_bg_p, alternative = "less")
print(wilcox_res)

#==============================================================================#
# TEST 2: SIGN CONCORDANCE (BINOMIAL, USING ALIGNED DISCOVERY Z)
#==============================================================================#

fm_sign <- fm[!is.na(Z_EXT_ALIGNED) & !is.na(Z_META)]
fm_sign[, concordant := sign(Z_EXT_ALIGNED) == sign(Z_META)]
concordance_number <- sum(fm_sign$concordant, na.rm = TRUE)

sign_res <- binom.test(x = concordance_number, n = nrow(fm_sign), p = 0.5)
print(sign_res)

#==============================================================================#
# TEST 3: EXCESS NOMINAL / BONFERRONI HITS (BINOMIAL VS BACKGROUND RATE)
#==============================================================================#

prop_bg_05 <- mean(sampled_bg_p <= 0.05, na.rm = TRUE)
prop_bg_bf  <- mean(sampled_bg_p <= (0.05 / nrow(fm)), na.rm = TRUE)

n_fm_05 <- sum(fm$P_META <= 0.05, na.rm = TRUE)
n_fm_bf  <- sum(fm$P_META <= (0.05 / nrow(fm)), na.rm = TRUE)

excess_05_res <- binom.test(x = n_fm_05, n = nrow(fm), p = prop_bg_05)
excess_bf_res  <- binom.test(x = n_fm_bf,  n = nrow(fm), p = prop_bg_bf)

cat("\nBackground rate P<=0.05:", prop_bg_05, "\n")
cat("Discovery count  P<=0.05:", n_fm_05, "of", nrow(fm), "\n\n")
print(excess_05_res)

cat("\nBackground rate P<=0.05/m:", prop_bg_bf, "\n")
cat("Discovery count  P<=0.05/m:", n_fm_bf, "of", nrow(fm), "\n\n")
print(excess_bf_res)
```

---

