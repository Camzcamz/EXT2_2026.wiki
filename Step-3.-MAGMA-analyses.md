This page contains the analysis pipeline for the **MAGMA gene-based, gene property, and gene-set analyses** of the EXT GWAS in the AFR 1KG-like and EUR 1KG-like ancestry groups, as well as the cross-ancestry MAGMA meta-analysis and its tissue- and cell-type enrichment analyses. Before running the pipeline, install [MAGMA v1.10](https://cncr.nl/research/magma/). For additional information, refer to the [MAGMA manual](https://vu.data.surf.nl/s/MUiv3y1SFRePnyG?dir=/&editing=false&openfile=true). Analyses are conducted in R (Step 1) and bash (Step 2-6). 

---
## Table of Contents
- [Overview](#overview)
- [Reference data](#Reference-data)
- [Step 1 — Prepare MAGMA Input Files](#step-1--prepare-magma-input-files)
- [Step 2 — SNP Annotation](#step-2--snp-annotation)
- [Step 3 — Gene-Based Analysis](#step-3--gene-based-analysis)
- [Step 4 — Meta-Analysis](#step-4--meta-analysis)
- [Step 5 — Gene Property Analyses](#step-5--gene-property-analyses)
  - [GTEx](#gtex)
  - [sn/scRNA-seq](#snscrna-seq)
  - [BrainSpan](#brainspan)
- [Step 6 — Gene-Set Analysis](#step-6--gene-set-analysis)

---

## Overview
The pipeline consists of two main stages:
1. **Preprocessing** (R): Formats GWAS summary statistics and reference panel data for MAGMA input
2. **MAGMA analyses** (Bash): Runs SNP annotation, gene-based tests, meta-analysis, gene property analyses using GTEx v8, sn/scRNA-seq, and BrainSpan gene expression data, and gene-set analyses using MSigDB C5 gene sets

Steps 2–5 and step 6 are run using two different gene annotation builds: ENSEMBL v110 for gene property analyses and NCBI37.3 for gene-set analyses.

All paths in the code are written relative to a single base directory (`BASE_DIR`), which the user sets once at the start of each script. This code assumes the following directory structure:
- `MAGMA/` — MAGMA input/output files
  - `magma` — [MAGMA v1.10](https://cncr.nl/research/magma/) executable
  - `g1000_afr/` — AFR 1KG LD reference panel
  - `g1000_eur/` — EUR 1KG LD reference panel
  - `GTEx/` — GTEx v8 gene expression files
  - `BrainSpan/` — BrainSpan developmental expression files
  - `FUMA_scRNA_data/celltype_subsetted/` — sn/scRNA-seq cell-type expression files
  - `NCBI37.3/` — NCBI37.3 gene location file and gene-set analysis outputs
  - `C5_msigdb/` — MSigDB C5 GO gene set file
- `results/` — AFR GWAS summary statistics and EUR GWAS summary statistics

---

## Reference data
- 1KG reference panel (obtained via [FUMA](https://fuma.ctglab.nl/downloadPage#:~:text=1M-,MAGMA%20files,-MAGMA%20European))
- Gene annotations for the gene property analyses: ENSEMBL build 110 (obtained via [FUMA](https://fuma.ctglab.nl/downloadPage#:~:text=MAGMA%20gene%20boundaries%20Ensembl%20v110))
- Gene annotations for the gene set analyses: NCBI37.3 (obtained via [MAGMA](https://cncr.nl/research/magma/#:~:text=Gene%20locations%2C%20build%2037))
- Gene property data:
   - Tissue expression: 54 tissue-specific gene expression profiles from GTEx v8 (obtained via [FUMA](https://fuma.ctglab.nl/downloadPage#:~:text=GTEx%20v8%20specific%20gene%20expression))
   - Developmental expression: BrainSpan spatiotemporal profiles across 11 defined developmental windows (obtained via [FUMA](https://fuma.ctglab.nl/links#:~:text=170147.%0APMID%3A28972578-,BrainSpan,-Gene%20expression%20data))
   - Cell-type expression: sc/snRNA-seq data (obtained via [T. Phung's GitHub](https://github.com/tanyaphung/scrnaseq_viewer/tree/main?tab=readme-ov-file))
- Gene sets data: 2025 C5 Gene Ontology (GO) classifications (obtained via the [Molecular Signatures Database (MSigDB)](https://www.gsea-msigdb.org/gsea/msigdb/collections.jsp))

---
## Step 1 — Prepare MAGMA Input Files
This step extracts SNP/chromosome/position files from the 1KG reference `.bim` files and formats GWAS p-values for MAGMA input. This step is conducted in R. 

> **Outputs:** `AFR.magma.input.snp.chr.pos.txt`, `EUR.magma.input.snp.chr.pos.txt`, `Ext_2_AFR.magma.input.p.txt`, `Ext_2_EUR.magma.input.p.txt`

```r
library(dplyr)
library(data.table)

# Set your working directory
setwd("path/to/your/directory")

# AFR reference panel
AFR_df <- fread("MAGMA/g1000_afr/g1000_afr.bim")
AFR_df <- dplyr::select(AFR_df, V2, V1, V4)  # SNP, CHR, BP
fwrite(AFR_df, "MAGMA/AFR.magma.input.snp.chr.pos.txt",
       sep = "\t", col.names = FALSE)

# EUR reference panel
EUR_df <- fread("MAGMA/g1000_eur/g1000_eur.bim")
EUR_df <- dplyr::select(EUR_df, V2, V1, V4)
fwrite(EUR_df, "MAGMA/EUR.magma.input.snp.chr.pos.txt",
       sep = "\t", col.names = FALSE)

# AFR GWAS p-values (N = 303,641)
EXT_AFR_df <- fread("results/EXTERNALIZING_GWAS_AFR_Q_05192025.txt.gz")
EXT_AFR_df <- dplyr::select(EXT_AFR_df, SNP, P)
fwrite(EXT_AFR_df, "MAGMA/Ext_2_AFR.magma.input.p.txt",
       sep = "\t", col.names = FALSE)

# EUR GWAS p-values (N = 3,943,075)
EXT_EUR_df <- fread("results/EXTERNALIZING_GWAS_EUR_Q_05192025.txt.gz")
EXT_EUR_df <- dplyr::select(EXT_EUR_df, SNP, P)
fwrite(EXT_EUR_df, "MAGMA/Ext_2_EUR.magma.input.p.txt",
       sep = "\t", col.names = FALSE)
```

---

## Step 2 — SNP Annotation
SNPs are mapped to genes using ENSEMBL v110 coding gene coordinates, separately for each ancestry. Set your `BASE_DIR` before running. 

> **Outputs:** `Ext_2_AFR.genes.annot`, `Ext_2_EUR.genes.annot`

```bash
BASE_DIR=~/...   # set your base directory
MAGMA_P="$BASE_DIR/MAGMA"
MAGMA_BIN="$MAGMA_P/magma"
snploc_afr="$MAGMA_P/AFR.magma.input.snp.chr.pos.txt"
snploc_eur="$MAGMA_P/EUR.magma.input.snp.chr.pos.txt"
gene_loc="$MAGMA_P/ENSGv110.coding.genes.txt"

# AFR
"$MAGMA_BIN" --annotate \
    --snp-loc "$snploc_afr" \
    --gene-loc "$gene_loc" \
    --out "$MAGMA_P/Ext_2_AFR"

# EUR
"$MAGMA_BIN" --annotate \
    --snp-loc "$snploc_eur" \
    --gene-loc "$gene_loc" \
    --out "$MAGMA_P/Ext_2_EUR"
```

---

## Step 3 — Gene-Based Analysis
Gene-level p-values are computed from SNP p-values using ancestry-matched LD reference panels.

> **Outputs:** `Ext_2_AFR.genes.raw`, `Ext_2_AFR.genes.out`, `Ext_2_EUR.genes.raw`, `Ext_2_EUR.genes.out`

```bash
ref_afr="$MAGMA_P/g1000_afr/g1000_afr"
ref_eur="$MAGMA_P/g1000_eur/g1000_eur"

# AFR (N = 303,641)
"$MAGMA_BIN" \
    --bfile "$ref_afr" \
    --pval "$MAGMA_P/Ext_2_AFR.magma.input.p.txt" N=303641 \
    --gene-annot "$MAGMA_P/Ext_2_AFR.genes.annot" \
    --out "$MAGMA_P/Ext_2_AFR"

# EUR (N = 3,943,075)
"$MAGMA_BIN" \
    --bfile "$ref_eur" \
    --pval "$MAGMA_P/Ext_2_EUR.magma.input.p.txt" N=3943075 \
    --gene-annot "$MAGMA_P/Ext_2_EUR.genes.annot" \
    --out "$MAGMA_P/Ext_2_EUR"
```

---

## Step 4 — Meta-Analysis
Cross-ancestry meta-analysis is performed at the gene level.

> **Output:** `magma_meta_raw_Ext_2_AFR_EUR.genes.raw`

```bash
# Gene-level meta-analysis
"$MAGMA_BIN" --meta genes="$MAGMA_P/Ext_2_AFR","$MAGMA_P/Ext_2_EUR" prefix \
    --out "$MAGMA_P/magma_meta_genes_Ext_2_AFR_EUR"

# Raw meta-analysis (used as input for gene property analyses below)
"$MAGMA_BIN" --meta raw="$MAGMA_P/Ext_2_AFR","$MAGMA_P/Ext_2_EUR" prefix \
    --out "$MAGMA_P/magma_meta_raw_Ext_2_AFR_EUR"
```

---

## Step 5 — Gene Property Analyses
All gene property analyses use `direction=greater` (one-sided test). Three sets of gene results are tested across all analyses: AFR, EUR, and META (AFR + EUR).

```bash
gene_results_eur="$BASE_DIR/MAGMA/Ext_2_EUR.genes.raw"
gene_results_afr="$BASE_DIR/MAGMA/Ext_2_AFR.genes.raw"
gene_results_meta="$BASE_DIR/MAGMA/magma_meta_raw_Ext_2_AFR_EUR.genes.raw"
```

### GTEx
Tests enrichment across GTEx v8 tissue-specific expression profiles, conditioned on average expression.

> **Outputs:** `Ext_2_AFR_gtex_avg.gsa.out`, `Ext_2_EUR_gtex_avg.gsa.out`, `magma_meta_raw_Ext_2_AFR_EUR_gtex_avg.gsa.out`

```bash
output_gtEx="$BASE_DIR/MAGMA/GTEx"
mkdir -p "$output_gtEx"
geneprop_avg="$output_gtEx/gtex_v8_ts_avg_log2TPM.txt"
geneprop_general="$output_gtEx/gtex_v8_ts_general_avg_log2TPM.txt"

# AFR and EUR
for ancestry in eur afr; do
  gene_results_var="gene_results_${ancestry}"
  "$MAGMA_BIN" --gene-results "${!gene_results_var}" \
    --gene-covar "$geneprop_avg" \
    --model direction=greater condition=Average \
    --out "$output_gtEx/Ext_2_${ancestry^^}_gtex_avg"
done

# META
"$MAGMA_BIN" --gene-results "$gene_results_meta" \
  --gene-covar "$geneprop_avg" \
  --model direction=greater condition=Average \
  --out "$output_gtEx/magma_meta_raw_Ext_2_AFR_EUR_gtex_avg"
```

### sn/scRNA-seq
Tests enrichment across all sn/scRNA-seq data, conditioned on average expression.

> **Outputs:** per cell-type file (`<base_name>`): `Ext_2_AFR_<base_name>.gsa.out`, `Ext_2_EUR_<base_name>.gsa.out`, `magma_meta_raw_Ext_2_AFR_EUR_<base_name>.gsa.out`

```bash
output_scRNA="$BASE_DIR/MAGMA/scRNA_07082025"
processed_data_dir="$BASE_DIR/MAGMA/FUMA_scRNA_data/celltype_subsetted"
mkdir -p "$output_scRNA"
for txt_file in "$processed_data_dir"/*.txt; do
  base_name=$(basename "$txt_file" .txt)
  "$MAGMA_BIN" --gene-results "$gene_results_afr" \
    --gene-covar "$txt_file" \
    --model direction=greater condition=Average \
    --out "$output_scRNA/Ext_2_AFR_${base_name}"
  "$MAGMA_BIN" --gene-results "$gene_results_eur" \
    --gene-covar "$txt_file" \
    --model direction=greater condition=Average \
    --out "$output_scRNA/Ext_2_EUR_${base_name}"
  "$MAGMA_BIN" --gene-results "$gene_results_meta" \
    --gene-covar "$txt_file" \
    --model direction=greater condition=Average \
    --out "$output_scRNA/magma_meta_raw_Ext_2_AFR_EUR_${base_name}"
done
```

### BrainSpan
Tests enrichment across developmental windows with and without conditioning on average expression. Results are saved in separate subdirectories.

> **Outputs:** without `condition=Average` (in `BrainSpan/`): `Ext_2_EUR_dev_BrainSpan.window.gsa.out`, `Ext_2_AFR_dev_BrainSpan.window.gsa.out`, `magma_meta_raw_Ext_2_AFR_EUR_dev_BrainSpan.window.gsa.out`; with `condition=Average` (in `BrainSpan/average/`): same three filenames

```bash
output_brainspan="$BASE_DIR/MAGMA/BrainSpan"
output_brainspan_avg="$output_brainspan/average"
mkdir -p "$output_brainspan" "$output_brainspan_avg"
geneprop_dev="$output_brainspan/bs_dev_avg_log2RPKM.txt"
```

**Without `condition=Average`**
```bash
# Developmental windows
"$MAGMA_BIN" --gene-results "$gene_results_eur" \
  --gene-covar "$geneprop_dev" \
  --model direction=greater \
  --out "$output_brainspan/Ext_2_EUR_dev_BrainSpan.window"
"$MAGMA_BIN" --gene-results "$gene_results_afr" \
  --gene-covar "$geneprop_dev" \
  --model direction=greater \
  --out "$output_brainspan/Ext_2_AFR_dev_BrainSpan.window"
"$MAGMA_BIN" --gene-results "$gene_results_meta" \
  --gene-covar "$geneprop_dev" \
  --model direction=greater \
  --out "$output_brainspan/magma_meta_raw_Ext_2_AFR_EUR_dev_BrainSpan.window"
```

**With `condition=Average`**
```bash
# Developmental windows
"$MAGMA_BIN" --gene-results "$gene_results_eur" \
  --gene-covar "$geneprop_dev" \
  --model direction=greater condition=Average \
  --out "$output_brainspan_avg/Ext_2_EUR_dev_BrainSpan.window"
"$MAGMA_BIN" --gene-results "$gene_results_afr" \
  --gene-covar "$geneprop_dev" \
  --model direction=greater condition=Average \
  --out "$output_brainspan_avg/Ext_2_AFR_dev_BrainSpan.window"
"$MAGMA_BIN" --gene-results "$gene_results_meta" \
  --gene-covar "$geneprop_dev" \
  --model direction=greater condition=Average \
  --out "$output_brainspan_avg/magma_meta_raw_Ext_2_AFR_EUR_dev_BrainSpan.window"
```

---

## Step 6 — Gene-Set Analysis
Gene-set analyses are run using NCBI37.3 gene results against 2025 MSigDB C5 (Gene Ontology) gene sets. This requires re-annotating SNPs and rerunning gene-based analyses using the NCBI37.3 gene location file (required for MSigDB compatibility).

### Setup
```bash
BASE_DIR=~/...   # set your base directory
MAGMA_BIN="$BASE_DIR/MAGMA/magma"
MAGMA_DIR="$BASE_DIR/MAGMA"
NCBI_DIR="$MAGMA_DIR/NCBI37.3"
mkdir -p "$NCBI_DIR"
```

### SNP Annotation (NCBI37.3)
> **Outputs:** `Ext_2_AFR_NCBI37.genes.annot`, `Ext_2_EUR_NCBI37.genes.annot`

```bash
gene_loc="$NCBI_DIR/NCBI37.3.gene.loc"

# AFR
"$MAGMA_BIN" --annotate \
  --snp-loc "$MAGMA_DIR/AFR.magma.input.snp.chr.pos.txt" \
  --gene-loc "$gene_loc" \
  --out "$NCBI_DIR/Ext_2_AFR_NCBI37"

# EUR
"$MAGMA_BIN" --annotate \
  --snp-loc "$MAGMA_DIR/EUR.magma.input.snp.chr.pos.txt" \
  --gene-loc "$gene_loc" \
  --out "$NCBI_DIR/Ext_2_EUR_NCBI37"
```

### Gene-Based Analysis (NCBI37.3)
> **Outputs:** `Ext_2_AFR_NCBI37.genes.raw`, `Ext_2_EUR_NCBI37.genes.raw`

```bash
# EUR
"$MAGMA_BIN" \
  --bfile "$MAGMA_DIR/g1000_eur/g1000_eur" \
  --pval "$MAGMA_DIR/Ext_2_EUR.magma.input.p.txt" N=3943075 \
  --gene-annot "$NCBI_DIR/Ext_2_EUR_NCBI37.genes.annot" \
  --out "$NCBI_DIR/Ext_2_EUR_NCBI37"

# AFR
"$MAGMA_BIN" \
  --bfile "$MAGMA_DIR/g1000_afr/g1000_afr" \
  --pval "$MAGMA_DIR/Ext_2_AFR.magma.input.p.txt" N=303641 \
  --gene-annot "$NCBI_DIR/Ext_2_AFR_NCBI37.genes.annot" \
  --out "$NCBI_DIR/Ext_2_AFR_NCBI37"
```

### Meta-Analysis (NCBI37.3)
> **Output:** `magma_meta_raw_Ext_2_AFR_EUR_NCBI37.genes.raw`

```bash
# Gene-level meta-analysis
"$MAGMA_BIN" --meta genes="$NCBI_DIR/Ext_2_AFR_NCBI37","$NCBI_DIR/Ext_2_EUR_NCBI37" prefix \
  --out "$NCBI_DIR/magma_meta_genes_Ext_2_AFR_EUR_NCBI37"

# Raw meta-analysis (used as input for gene-set analyses below)
"$MAGMA_BIN" --meta raw="$NCBI_DIR/Ext_2_AFR_NCBI37","$NCBI_DIR/Ext_2_EUR_NCBI37" prefix \
  --out "$NCBI_DIR/magma_meta_raw_Ext_2_AFR_EUR_NCBI37"
```

### C5 Gene Ontology Gene-Set Analysis
> **Outputs:** `Ext_2_EUR_c5_go_NCBI37.gsa.out`, `Ext_2_AFR_c5_go_NCBI37.gsa.out`, `magma_meta_raw_Ext_2_AFR_EUR_c5_go_NCBI37.gsa.out`

```bash
C5_GENESET="$MAGMA_DIR/C5_msigdb/c5.go.v2025.1.Hs.entrez.gmt"
GENE_EUR="$NCBI_DIR/Ext_2_EUR_NCBI37.genes.raw"
GENE_AFR="$NCBI_DIR/Ext_2_AFR_NCBI37.genes.raw"
GENE_META="$NCBI_DIR/magma_meta_raw_Ext_2_AFR_EUR_NCBI37.genes.raw"
mkdir -p "$NCBI_DIR/c5_go_2025"

## EUR
"$MAGMA_BIN" \
  --gene-results "$GENE_EUR" \
  --set-annot "$C5_GENESET" \
  --out "$NCBI_DIR/c5_go_2025/Ext_2_EUR_c5_go_NCBI37"

## AFR
"$MAGMA_BIN" \
  --gene-results "$GENE_AFR" \
  --set-annot "$C5_GENESET" \
  --out "$NCBI_DIR/c5_go_2025/Ext_2_AFR_c5_go_NCBI37"

## META
"$MAGMA_BIN" \
  --gene-results "$GENE_META" \
  --set-annot "$C5_GENESET" \
  --out "$NCBI_DIR/c5_go_2025/magma_meta_raw_Ext_2_AFR_EUR_c5_go_NCBI37"
```
