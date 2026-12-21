# DRAM1-CRC Computational Project

### Exploratory Evaluation of DRAM1 as a Candidate Biomarker of Sensitivity to Glutaminase Inhibition in Colorectal Cancer

## 1. Project Overview

This project investigates the potential relevance of **DRAM1 (Damage-Regulated Autophagy Modulator 1)** as a candidate biomarker in colorectal cancer (CRC), particularly in the context of glutaminase (GLS) inhibition.

The study combines public gene expression data analysis, statistical and pathway-level approaches, and molecular docking to explore whether DRAM1 expression is associated with biological profiles potentially relevant to GLS inhibition.

The project is an exploratory feasibility assessment. It does not aim to establish DRAM1 as a clinically validated predictive biomarker.

## 2. Research Objective

The main objective is to evaluate whether DRAM1 could represent a candidate biomarker for identifying colorectal cancer models with molecular characteristics potentially associated with sensitivity to glutaminase inhibition.

The computational workflow focuses on:

- Exploring DRAM1 and selected metabolic-related genes.
- Examining gene expression patterns across experimental conditions.
- Investigating differential expression and pathway-level changes.
- Exploring the structural interaction of a reference GLS inhibitor with the GLS1 protein.

## 3. Dataset

The project uses the public gene expression dataset:

- **GEO accession:** GSE245085
- **Repository:** NCBI Gene Expression Omnibus (GEO)
- **Experimental model:** HCT116 colorectal cancer cell model
- **Total samples:** 28
  - 12 ex vivo samples
  - 16 in vivo samples

The dataset includes control, Palbociclib, Telaglenastat, and combination treatment conditions.

**Data source:**  
https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE245085

## 4. Computational Workflow

### 4.1 Python Analysis

Python was used for initial dataset inspection, organization, and exploratory expression analysis.

Main tasks included:

- Inspection and organization of gene expression data.
- Sample metadata extraction and organization.
- Calculation of normalized descriptive expression values (CPM).
- Exploratory analysis of selected target genes, including DRAM1 and GLS.
- Descriptive log2 fold-change calculations.
- Generation of exploratory figures and heatmaps.
- Preparation of count and metadata files for downstream R analysis.

### 4.2 R Analysis

R was used for statistical gene expression analysis and pathway-level exploration.

Main approaches included:

- Differential expression analysis using **DESeq2**.
- Separate analyses of ex vivo and in vivo samples.
- Examination of DRAM1 expression across treatment comparisons.
- Exploratory gene set enrichment analysis (GSEA).
- Investigation of selected biological pathways.

### 4.3 Molecular Docking

Molecular docking was performed to explore the structural interaction of a reference GLS inhibitor with GLS1.

Main components included:

- GLS1 crystal structure: **PDB ID 5HL1**.
- Reference ligand: **63J**.
- Docking software: **AutoDock Vina 1.2.7**.
- Selection of chain A for the initial docking workflow.
- Redocking and comparison with the crystallographic ligand pose.

**Docking validation note:** The initial Chain A redocking analysis produced a mean RMSD of approximately 6.22 Å across nine poses. None of the poses achieved an RMSD below 2 Å. Therefore, the current setup did not demonstrate accurate reproduction of the crystallographic binding pose, and the docking results should be interpreted cautiously.

## 5. Repository Structure

```text
DRAM1-CRC-Computational-Project/
│
├── 01_Python_Analysis/
│   ├── Notebook/
│   ├── Results/
│   └── Figures/
│
├── 02_R_Analysis/
│   ├── Scripts/
│   ├── Results/
│   ├── Tables/
│   └── Figures/
│
├── 03_Molecular_Docking/
│   ├── Input_Structures/
│   ├── Prepared_Files/
│   ├── Configuration/
│   ├── Docking_Results/
│   ├── Validation/
│   └── Notebook/
│
└── 04_Supplementary/
    ├── Data_Source/
    ├── Software_Versions/
    └── References/
```

## 6. Tools and Technologies

- **Python:** pandas, NumPy, Matplotlib, Seaborn.
- **R:** DESeq2, GSVA, clusterProfiler, tidyverse, ggplot2, pheatmap.
- **Molecular docking:** AutoDock Vina 1.2.7.
- **Computational environments:** Google Colab and RStudio.

Additional software and package version information is documented in `04_Supplementary/Software_Versions/`.

## 7. Limitations

The findings should be interpreted within the limitations of the available data and computational approaches:

- The expression analysis relies on a single colorectal cancer cell model.
- The analyses are exploratory and do not establish a causal relationship between DRAM1 expression and GLS inhibitor sensitivity.
- Differential expression and pathway-level results require cautious interpretation in the context of sample size and experimental design.
- The available analyses do not provide functional validation of DRAM1 as a predictive biomarker.
- Molecular docking validation did not reproduce the crystallographic ligand pose with high accuracy under the tested setup.
- The structural analysis focused on Chain A; equivalence between the binding pockets of chains A and B was not independently established.

## 8. Reproducibility and Supplementary Materials

This repository contains the computational notebooks, scripts, analysis outputs, figures, docking-related files, and supplementary documentation associated with the project.

Additional information is provided in:

- `04_Supplementary/Data_Source/`
- `04_Supplementary/Software_Versions/`
- `04_Supplementary/References/`
- `03_Molecular_Docking/Validation/`

Software versions should be considered confirmed only when verified in the corresponding computational environment.

## 9. Overall Scope

This repository documents an exploratory computational investigation of DRAM1 in colorectal cancer under glutaminase inhibition-related experimental conditions.

The results are intended to assess the feasibility of further investigating DRAM1 as a candidate biomarker and to identify directions for subsequent experimental validation.

---

**Project type:** Academic computational research project  
**Research area:** Cancer biology, pharmacology, bioinformatics, and molecular docking  
**Data source:** NCBI Gene Expression Omnibus (GEO), GSE245085
