This page documents the **cross-ancestry externalizing gene prioritization pipeline**, covering [MAGMA](https://cncr.nl/research/magma/) gene-based analysis, [PoPS](https://github.com/FinucaneLab/pops) polygenic priority scoring, formatting the credible set output from [SuSiEx](https://github.com/getian107/SuSiEx), and the [FLAMES](https://github.com/Marijn-Schipper/FLAMES) locus annotation and scoring. 

Please consult the [SuSiEx](https://github.com/getian107/SuSiEx),[PoPS](https://github.com/FinucaneLab/pops), and [FLAMES](https://github.com/Marijn-Schipper/FLAMES) documentation prior to running this code. These pages provide installation steps and data, as well as information on additional specifications.

We ran FLAMES with Pathway-Naive Features to obtain a list of genes for the [SynGo](https://www.syngoportal.org/syngo1/ora) analyses that would not be biased by the non-independence of the training and testing data. The SynGo analyses were run on the SynGo website. Please refer to the Supplemental Information for details on the selected parameters.

The DRUGSETS analyses using ancestry-specific [PoPS](https://github.com/FinucaneLab/pops) output were run by Nathan Bell using a version of DRUGSETS in development as described in the Supplemental Information document. Please refer to the [DRUGSETS GitHub](https://github.com/nybell/drugsets) to run these analyses. 

Analyses are conducted in R (Steps 1, 8) and bash (Steps 2-7, 9-10).

---

## Table of Contents
- [Overview](#overview)
- [Step 1 — Subset Gene List for PoPS Compatibility](#step-1--subset-gene-list-for-pops-compatibility)
- [Step 2 — MAGMA SNP Annotation](#step-2--magma-snp-annotation)
- [Step 3 — MAGMA Gene-Based Analysis and Meta-Analysis](#step-3--magma-gene-based-analysis-and-meta-analysis)
- [Step 4 — MAGMA Tissue Expression Analysis](#step-4--magma-tissue-expression-analysis)
- [Step 5 — Run PoPS (Full Features)](#step-5--run-pops-full-features)
- [Step 6 — Run PoPS (Pathway-Naive Features)](#step-6--run-pops-pathway-naive-features)
- [Step 7 — Format SuSiEx Credible Sets for FLAMES](#step-7--format-susiex-credible-sets-for-flames)
- [Step 8 — Create FLAMES Index Files](#step-8--create-flames-index-files)
- [Step 9 — Run FLAMES (Full Features)](#step-9--run-flames-full-features)
- [Step 10 — Run FLAMES (Pathway-Naive Features)](#step-10--run-flames-pathway-naive-features)

---

## Overview

This code assumes the following directory structure:

- `MAGMA/` — [MAGMA](https://ctg.cncr.nl/software/magma) binary, SNP location files, p-value files, and gene location files
  - `g1000_afr/` and `g1000_eur/` — ancestry-matched 1KG LD reference panels for MAGMA
  - `MAGMA_PoPs/` — MAGMA annotation and gene-based analysis output
- `FLAMES-master/` — [FLAMES](https://github.com/Marijn-Schipper/FLAMES) repository
  - `pops-master` — [PoPS](https://github.com/FinucaneLab/pops) 
  - `Annotation_data/` — PoPS feature matrices, gene annotation, GTEx tissue data (`gtex_v8_ts_avg_log2TPM.txt`)
  - `locus_files/` — per-credible-set locus files formatted for FLAMES (created in Step 7)
  - `annots_full/` — FLAMES per-locus annotation files, full features (created by Step 9 `annotate`)
  - `annots_naive/` — FLAMES per-locus annotation files, pathway-naive features (created by Step 10 `annotate`)
  - `output/` — FLAMES scoring output, full features (created by Step 9 `FLAMES`)
  - `output_pathway_naive/` — FLAMES scoring output, pathway-naive features (created by Step 10 `FLAMES`)
- `SusieX/SuSiEx/` — SuSiEx per-region `.cs` output files created in the [wiki Step 6: SuSiEx fine-mapping](https://github.com/Camzcamz/EXT2_2026/wiki/Step-6.-SuSiEx-fine%E2%80%90mapping) 
  - `SusieX_formatted/` — intermediate formatted credible set files (created in Step 7)
- `results/` — EUR and AFR GWAS summary statistics

All paths are written relative to `BASE_DIR`, which the user sets once at the start of each script.

**FLAMES run structure:** Each FLAMES run comprises two steps — `annotate` (writes to `annots_*/`) and `FLAMES` scoring (writes to `output_*/`). PoPs scores created in Steps 5 & 6, which are used as input for FLAMES, are also located in the `output_*/` folder. 

| Run | PoPS features | Annotation folder | Scoring folder | Index file |
|-----|--------------|-------------------|----------------|------------|
| Full | full — 116 chunks | `annots_full/` | `output/` | `indexfile.txt` |
| Pathway-naive (for SynGo) | pathway-naive — 99 chunks | `annots_naive/` | `output_pathway_naive/` | `indexfile_naive.txt` |

---

## Step 1 — Subset Gene List for PoPS Compatibility

PoPS requires that all genes in the MAGMA analysis also appear in its feature matrix. This step takes the full Ensembl v110 coding gene list and retains only genes present in the PoPS feature row file.

> **Output:** `MAGMA/ENSGv110.coding.genes.subsetPoPS.txt` 

```r
library(dplyr)
library(data.table)

setwd("path/to/your/directory")

ENSGv110.coding <- fread("MAGMA/ENSGv110.coding.genes.txt")
names(ENSGv110.coding)[names(ENSGv110.coding) == "V1"] <- "ENSGID"

PoPS.features <- fread("MAGMA/PoPS.features.rows.txt.gz", header = FALSE)
names(PoPS.features)[names(PoPS.features) == "V1"] <- "ENSGID"

ENSGv110.coding.PoPs <- inner_join(ENSGv110.coding, PoPS.features, by = "ENSGID")
cat("Genes retained:", nrow(ENSGv110.coding.PoPs), "\n")  

fwrite(ENSGv110.coding.PoPs,
       "MAGMA/ENSGv110.coding.genes.subsetPoPS.txt",
       col.names = FALSE, sep = "\t")
```

---

## Step 2 — MAGMA SNP Annotation

Annotate SNPs to genes separately for AFR and EUR using the PoPS-compatible gene list from Step 1.

> **Outputs:** `Ext_2_AFR_PoPS.genes.annot`, `Ext_2_EUR_PoPS.genes.annot`

```bash
BASE_DIR=~/...   # set your base directory
export MAGMA_P="$BASE_DIR/MAGMA"
MAGMA_BIN="$MAGMA_P/magma"

snploc_afr="$MAGMA_P/AFR.magma.input.snp.chr.pos.txt"
snploc_eur="$MAGMA_P/EUR.magma.input.snp.chr.pos.txt"
gene_loc="$MAGMA_P/ENSGv110.coding.genes.subsetPoPS.txt"

mkdir -p "$MAGMA_P/MAGMA_PoPs"

"$MAGMA_BIN" --annotate \
  --snp-loc "$snploc_afr" \
  --gene-loc "$gene_loc" \
  --out "$MAGMA_P/MAGMA_PoPs/Ext_2_AFR_PoPS"

"$MAGMA_BIN" --annotate \
  --snp-loc "$snploc_eur" \
  --gene-loc "$gene_loc" \
  --out "$MAGMA_P/MAGMA_PoPs/Ext_2_EUR_PoPS"
```

---

## Step 3 — MAGMA Gene-Based Analysis and Meta-Analysis

Run MAGMA gene-based analysis for each ancestry using the SNP annotation files from Step 2, then compute both gene-level (`genes`) and raw Z-score (`raw`) meta-analyses across ancestries. The two `cp` commands rename outputs to a shared prefix so that PoPS and FLAMES can use a single `--magma_prefix` argument without overwriting the log from the first meta-analysis run.

> **Outputs:**
> - `magma_meta_Ext_2_AFR_EUR_PoPS.genes.out` — gene-level p-values 
> - `magma_meta_Ext_2_AFR_EUR_PoPS.genes.raw` — raw Z-scores 


```bash
BASE_DIR=~/...   # set your base directory
export MAGMA_P="$BASE_DIR/MAGMA"
MAGMA_BIN="$MAGMA_P/magma"

ref_afr="$MAGMA_P/g1000_afr/g1000_afr"
ref_eur="$MAGMA_P/g1000_eur/g1000_eur"
pval_afr="$MAGMA_P/Ext_2_AFR.magma.input.p.txt"
pval_eur="$MAGMA_P/Ext_2_EUR.magma.input.p.txt"

# AFR gene-based analysis
"$MAGMA_BIN" \
  --bfile "$ref_afr" \
  --pval "$pval_afr" N=303641 \
  --gene-annot "$MAGMA_P/MAGMA_PoPs/Ext_2_AFR_PoPS.genes.annot" \
  --out "$MAGMA_P/MAGMA_PoPs/Ext_2_AFR_PoPS"

# EUR gene-based analysis
"$MAGMA_BIN" \
  --bfile "$ref_eur" \
  --pval "$pval_eur" N=3943075 \
  --gene-annot "$MAGMA_P/MAGMA_PoPs/Ext_2_EUR_PoPS.genes.annot" \
  --out "$MAGMA_P/MAGMA_PoPs/Ext_2_EUR_PoPS"

# Gene-level meta-analysis
"$MAGMA_BIN" \
  --meta genes="$MAGMA_P/MAGMA_PoPs/Ext_2_AFR_PoPS","$MAGMA_P/MAGMA_PoPs/Ext_2_EUR_PoPS" prefix \
  --out "$MAGMA_P/MAGMA_PoPs/magma_meta_genes_Ext_2_AFR_EUR_PoPS"

# Raw Z-score meta-analysis (used by PoPS and tissue analysis)
"$MAGMA_BIN" \
  --meta raw="$MAGMA_P/MAGMA_PoPs/Ext_2_AFR_PoPS","$MAGMA_P/MAGMA_PoPs/Ext_2_EUR_PoPS" prefix \
  --out "$MAGMA_P/MAGMA_PoPs/magma_meta_raw_Ext_2_AFR_EUR_PoPS"

# Rename to shared prefix for use by PoPS (--magma_prefix) and FLAMES (-m)
cp "$MAGMA_P/MAGMA_PoPs/magma_meta_genes_Ext_2_AFR_EUR_PoPS.genes.out" \
   "$MAGMA_P/MAGMA_PoPs/magma_meta_Ext_2_AFR_EUR_PoPS.genes.out"
cp "$MAGMA_P/MAGMA_PoPs/magma_meta_raw_Ext_2_AFR_EUR_PoPS.genes.raw" \
   "$MAGMA_P/MAGMA_PoPs/magma_meta_Ext_2_AFR_EUR_PoPS.genes.raw"
```

---

## Step 4 — MAGMA Tissue Expression Analysis

Test for enrichment of GWAS signal across 54 GTEx v8 tissue types using gene-level Z-scores from the gene-based externalizing meta-analysis.

> **Output:** `Ext_2_tissue_relevance_AFR_EUR_PoPS_gtex_v8.gsa.out` 


```bash
BASE_DIR=~/...   # set your base directory
export MAGMA_P="$BASE_DIR/MAGMA"
MAGMA_BIN="$MAGMA_P/magma"

gene_results="$MAGMA_P/MAGMA_PoPs/magma_meta_raw_Ext_2_AFR_EUR_PoPS.genes.raw"
gene_covar="$BASE_DIR/FLAMES-master/Annotation_data/gtex_v8_ts_avg_log2TPM.txt"
output_tissue="$BASE_DIR/FLAMES-master/Ext_2_tissue_relevance_AFR_EUR_PoPS_gtex_v8"

"$MAGMA_BIN" \
  --gene-results "$gene_results" \
  --gene-covar "$gene_covar" \
  --out "$output_tissue"
```

---

## Step 5 — Run PoPS (Full Features)

Run PoPS using the full feature matrix (116 chunks). 

> **Outputs:** `Ext_2_AFR_EUR_PoPS.coefs`, `Ext_2_AFR_EUR_PoPS.marginals`, `Ext_2_AFR_EUR_PoPS.preds`

```bash
cd "path/to/your/directory"

python FLAMES-master/pops-master/pops.py \
  --gene_annot_path FLAMES-master/Annotation_data/pops_features_full/gene_annot.txt \
  --feature_mat_prefix FLAMES-master/Annotation_data/pops_features_full/munged_features/pops_features \
  --num_feature_chunks 116 \
  --magma_prefix MAGMA/MAGMA_PoPs/magma_meta_Ext_2_AFR_EUR_PoPS \
  --control_features FLAMES-master/Annotation_data/pops_features_full/control.features \
  --out_prefix FLAMES-master/output/Ext_2_AFR_EUR_PoPS
```

---

## Step 6 — Run PoPS (Pathway-Naive Features)

Run PoPS a second time using the pathway-naive feature matrix (99 chunks) to obtain PoPS scores without pathway/gene-set annotations for the SynGO analyses. 

> **Outputs:** `Ext_2_AFR_EUR_PoPS_pathway_naive.coefs`, `.marginals`, `.preds`

```bash
cd "path/to/your/directory"

python FLAMES-master/pops-master/pops.py \
  --gene_annot_path FLAMES-master/Annotation_data/pops_features_pathway_naive/gene_annot.txt \
  --feature_mat_prefix FLAMES-master/Annotation_data/pops_features_pathway_naive/munged_features/pops_features \
  --num_feature_chunks 99 \
  --magma_prefix MAGMA/MAGMA_PoPs/magma_meta_Ext_2_AFR_EUR_PoPS \
  --control_features FLAMES-master/Annotation_data/pops_features_pathway_naive/control.features \
  --out_prefix FLAMES-master/output_pathway_naive/Ext_2_AFR_EUR_PoPS_pathway_naive
```

---

## Step 7 — Format SuSiEx Credible Sets for FLAMES

FLAMES expects one file per credible set with columns `index`, `cred1` (variant ID in `CHR:BP:REF:ALT` format), and `prob1` (CS_PIP). This step adds region and chromosome columns to the SuSiEx `.cs` output, constructs the variant identifier, then splits each file into individual per-credible-set locus files.

> **Output:** one file per credible set at `FLAMES-master/locus_files/locus_{region}.cred{cs_id}`

```bash
cd "path/to/your/directory"

# Add Region column to all .cs files
mkdir -p SusieX/SuSiEx/SusieX_formatted/

for file in SusieX/SusieX/*.cs; do
  filename=$(basename "$file")
  region=$(echo "$filename" | sed -E 's/.*Region([0-9]+)\.cs/\1/')
  awk -v region="$region" \
    'BEGIN {OFS="\t"} NR==1 {print $0, "Region"} NR>1 {print $0, region}' \
    "$file" > SusieX/SuSiEx/SusieX_formatted/"$filename"
done

# Add CHR column
for file in SusieX/SuSiEx/SusieX_formatted/*.cs; do
  filename=$(basename "$file")
  chr=$(echo "$filename" | sed -E 's/.*Chr([0-9]+)\.Region[0-9]+\.cs/\1/')
  awk -v chr="$chr" \
    'BEGIN {OFS="\t"} NR==1 {print $0, "CHR"} NR>1 {print $0, chr}' \
    "$file" > "${file%.cs}_CHR.cs"
done

# Construct CHR:BP:REF:ALT variant ID column
for file in SusieX/SuSiEx/SusieX_formatted/*_CHR.cs; do
  awk 'BEGIN {OFS="\t"}
    NR==1 {print $0, "CHR_BP_REF_ALT"}
    NR>1 {
      split($4, ref, ",")
      split($5, alt, ",")
      print $0, $13 ":" $3 ":" ref[1] ":" alt[1]
    }' "$file" > "${file%.cs}_formatted.cs"
done

# Split into one file per credible set (FLAMES locus file format)
mkdir -p FLAMES-master/locus_files

for file in SusieX/SuSiEx/SusieX_formatted/*_CHR_formatted.cs; do
  X=$(echo "$file" | sed -E 's/.*Region([0-9]+)_CHR_formatted\.cs/\1/')
  awk -v region="$X" 'NR>1 {print $1}' "$file" | sort -u | while read -r Y; do
    awk -v cs_id="$Y" \
      'BEGIN {OFS="\t"; print "index", "cred1", "prob1"}
       NR>1 && $1 == cs_id {print NR-1, $14, $10}' \
      "$file" > FLAMES-master/locus_files/locus_"$X".cred"$Y"
  done
done
```

---

## Step 8 — Create FLAMES Index Files

FLAMES requires an index file mapping each locus file to its corresponding per-locus annotation output path. One index file is created per FLAMES run, each pointing to a different `annots_*/` directory. 

> **Outputs:** `indexfile.txt` (full features), `indexfile_naive.txt` (pathway-naive features)

```r
library(data.table)

setwd("path/to/your/directory")
base_dir  <- normalizePath(getwd())
locus_dir <- file.path(base_dir, "FLAMES-master/locus_files")

# Helper function to create and write an index file
make_index <- function(annot_dir_name, index_filename) {
  annot_dir     <- file.path(base_dir, "FLAMES-master", annot_dir_name)
  index_file    <- file.path(base_dir, "FLAMES-master", index_filename)
  locus_files   <- list.files(path = locus_dir, pattern = "\\.cred", full.names = TRUE)
  genomic_locus <- gsub("locus_", "", basename(locus_files))
  annot_files   <- file.path(annot_dir, paste0("annotated_", genomic_locus, ".txt"))
  index_df      <- data.frame(Filename = locus_files, Annotfiles = annot_files)
  write.table(index_df, file = index_file, sep = "\t",
              row.names = FALSE, col.names = TRUE, quote = FALSE)
  cat("Written:", index_file, "—", nrow(index_df), "loci\n")
}

make_index("annots_full", "indexfile.txt")
make_index("annots_naive", "indexfile_naive.txt")
```

---

## Step 9 — Run FLAMES (Full Features)

Set up the FLAMES conda environment (once only), then run `annotate` followed by `FLAMES` scoring. `annotate` creates `annots_full/` and writes one gene-annotation file per credible set. `FLAMES` reads those files and writes the final prioritization scores to `output/`.

> **Outputs:**
> - `annots_full/` — per-locus annotation files (intermediate; input to scoring)
> - `output/FLAMES_scores.pred` — gene prioritization scores
> - `output/FLAMES_scores.raw` — raw XGB, PoPS, and FLAMES scores
> - `output/FLAMES_scores_ensg.txt` — ENSG IDs for FUMA upload


```bash
BASE_DIR=~/...   # set your base directory
flames_dir="$BASE_DIR/FLAMES-master"

# Set up conda environment (once only)
cd "$flames_dir"
conda env create --file environment.yml
conda activate FLAMES

# Step 1: annotate — writes per-locus annotation files to annots_full/
python "$flames_dir/FLAMES.py" annotate \
  -o "$flames_dir/output/" \
  -a "$flames_dir/Annotation_data/Annotation_data" \
  -p "$flames_dir/output/Ext_2_AFR_EUR_PoPS.preds" \
  -b hg19 \
  -pc prob1 \
  -sc cred1 \
  -m "$BASE_DIR/MAGMA/MAGMA_PoPs/magma_meta_Ext_2_AFR_EUR_PoPS.genes.out" \
  -mt "$flames_dir/Ext_2_tissue_relevance_AFR_EUR_PoPS_gtex_v8.gsa.out" \
  -id "$flames_dir/indexfile.txt"

# Step 2: score — reads annots_full/ and writes final scores to output/
python "$flames_dir/FLAMES.py" FLAMES \
  -id "$flames_dir/indexfile.txt" \
  -o "$flames_dir/output/"

```

---

## Step 10 — Run FLAMES (Pathway-Naive Features)

Re-run FLAMES using the pathway-naive PoPS predictions from Step 6. The conda environment setup is identical to Step 9.

> **Outputs:**
> - `annots_naive/` — per-locus annotation files (intermediate; input to scoring)
> - `output_pathway_naive/FLAMES_scores.pred`
> - `output_pathway_naive/FLAMES_scores.raw`
> - `output_pathway_naive/FLAMES_scores_ensg_pathway_naive.txt`

```bash
BASE_DIR=~/...   # set your base directory
flames_dir="$BASE_DIR/FLAMES-master"

conda activate FLAMES

# Step 1: annotate — writes per-locus annotation files to annots_naive/
python "$flames_dir/FLAMES.py" annotate \
  -o "$flames_dir/output_pathway_naive/" \
  -a "$flames_dir/Annotation_data/Annotation_data" \
  -p "$flames_dir/output_pathway_naive/Ext_2_AFR_EUR_PoPS_pathway_naive.preds" \
  -b hg19 \
  -pc prob1 \
  -sc cred1 \
  -m "$BASE_DIR/MAGMA/MAGMA_PoPs/magma_meta_Ext_2_AFR_EUR_PoPS.genes.out" \
  -mt "$flames_dir/Ext_2_tissue_relevance_AFR_EUR_PoPS_gtex_v8.gsa.out" \
  -id "$flames_dir/indexfile_naive.txt"

# Step 2: score — reads annots_naive/ and writes final scores
python "$flames_dir/FLAMES.py" FLAMES \
  -id "$flames_dir/indexfile_naive.txt" \
  -o "$flames_dir/output_pathway_naive/"

# Extract ENSG IDs for SynGO upload
awk 'NR>1 {print $4}' \
  "$flames_dir/output_pathway_naive/FLAMES_scores.pred" \
  > "$flames_dir/output_pathway_naive/FLAMES_scores_ensg_pathway_naive.txt"
```
