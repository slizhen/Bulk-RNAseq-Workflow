# Bulk-RNAseq Differential Expression Analysis Pipeline
## Project Overview

This project demonstrates a complete bulk RNA-seq analysis workflow using public mouse transcriptomic datasets.

The workflow includes:

- Raw sequencing data download
- Quality control
- Transcript quantification
- Differential expression analysis
- Functional enrichment analysis
- Data visualization
- Biological interpretation
- The project was independently developed to simulate a real-world transcriptomics analysis scenario.

---

## Dataset Information

### Species
Mouse (*Mus musculus*)

### Experimental Design
mouse sciatic nerve injury model with implant exposure under treatment with or without dexamethasone

### Sequencing Platform
Illumina HiSeq 4000

### Data type: Single-end RNA-seq  

### Data Source
Public RNA-seq datasets downloaded from ENA/SRA.

---

## Workflow

### 1. Raw Data Download
Tools:
- wget
OR：
- prefetch
- fasterq-dump

### 2. Quality Control
Tools:
- FastQC
- MultiQC

Outputs:
- Per-base quality evaluation
- Adapter contamination assessment

### 3. Transcript Quantification
Tools:
- Salmon
- tximport

### 4. Differential Expression Analysis
Tools:
- DESeq2

Methods:
- Low-count filtering
- Normalization
- Differential expression testing

### 5. Functional Enrichment Analysis
Tools:
- clusterProfiler

Analyses:
- GO enrichment
- KEGG pathway enrichment

### 6. Data Visualization
Tools:
- ggplot2
- pheatmap

Plots:
- PCA plot
- Volcano plot
- Heatmap

---
## Skills Demonstrated

- Linux command line
- RNA-seq workflow analysis
- Differential expression analysis
- R/Bioconductor
- Transcriptomics data interpretation
- Data visualization
- Reproducible bioinformatics workflow

## Reproducibility

This analysis is fully reproducible using a Conda-based environment.

## Software Environment

Create environment using Conda:

```bash
conda env create -f environment.yml
conda activate rna_seq_env

## Pipeline execution order
bash scripts/01_wget.sh
bash scripts/02_fastqc.sh
bash scripts/03_fastp.sh
bash scripts/04_salmon_quant.sh
Rscript scripts/05_tximport.R
Rscript scripts/06_deseq2
Rscript scripts/07_annatation
Rscript scripts/08_plot
Rscript scripts/09_GOKEGG
Rscript scripts/10_DEG_GO_KEGG
