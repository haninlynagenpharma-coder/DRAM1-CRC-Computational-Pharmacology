############################################################
# PROJECT: DRAM1–GLS in Colorectal Cancer
# DATASET: GSE245085
# ANALYSIS: RNA-seq Differential Gene Expression
# SOFTWARE: R / DESeq2
#
# Objective:
# Exploratory investigation of selected metabolic genes
# following treatment with Telaglenastat in CRC models.
#
# Author: HANIN LYNA
# Academic year: 2026–2027
############################################################


############################
# PHASE 01: ENVIRONMENT SETUP
############################

# Clear the working environment
rm(list = ls())

# Configure R options
options(
  stringsAsFactors = FALSE,
  scipen = 999
)

# Display R version
cat("R VERSION:\n")
print(R.version.string)

# Check required packages
required_packages <- c(
  "DESeq2",
  "ggplot2",
  "pheatmap",
  "dplyr"
)

cat("\nPACKAGE AVAILABILITY:\n")

for (pkg in required_packages) {
  cat(
    pkg, ":",
    requireNamespace(pkg, quietly = TRUE),
    "\n"
  )
}

############################
# PHASE 02: DATA IMPORT
############################

# Select the raw gene count file
counts_file <- file.choose()

# Select the sample metadata file
metadata_file <- file.choose()

# Import raw gene counts
counts <- read.csv(
  counts_file,
  row.names = 1,
  check.names = FALSE
)

# Import sample metadata
sample_info <- read.csv(
  metadata_file,
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Display imported data dimensions
cat("\nRAW COUNTS DIMENSIONS:\n")
print(dim(counts))

cat("\nSAMPLE METADATA DIMENSIONS:\n")
print(dim(sample_info))

# Display metadata preview
cat("\nSAMPLE METADATA PREVIEW:\n")
print(head(sample_info))

# Display first gene identifiers
cat("\nFIRST GENE IDENTIFIERS:\n")
print(head(rownames(counts)))

############################
# PHASE 03: DATA QUALITY CONTROL
############################

# 3.1 Check sample alignment

cat("\nSAMPLE ALIGNMENT:\n")

sample_alignment <- identical(
  colnames(counts),
  sample_info$sample
)

cat("Sample order identical:", sample_alignment, "\n")


# 3.2 Check missing values

cat("\nMISSING VALUES:\n")

cat("Counts:", sum(is.na(counts)), "\n")
cat("Metadata:", sum(is.na(sample_info)), "\n")


# 3.3 Check negative values

cat("\nNEGATIVE COUNTS:\n")

cat(
  "Number of negative values:",
  sum(as.matrix(counts) < 0, na.rm = TRUE),
  "\n"
)


# 3.4 Check duplicated identifiers

cat("\nDUPLICATED IDENTIFIERS:\n")

cat(
  "Duplicated gene IDs:",
  sum(duplicated(rownames(counts))),
  "\n"
)

cat(
  "Duplicated sample IDs:",
  sum(duplicated(colnames(counts))),
  "\n"
)


# 3.5 Check count data type

cat("\nCOUNT DATA TYPE:\n")

cat("All columns numeric:",
    all(sapply(counts, is.numeric)), "\n")

cat("All counts are integers:",
    all(as.matrix(counts) == floor(as.matrix(counts))),
    "\n")


# 3.6 Check sample distribution

cat("\nSAMPLE DISTRIBUTION:\n")

print(
  with(
    sample_info,
    table(model, treatment)
  )
)


# 3.7 Calculate library sizes

library_sizes <- colSums(counts)

cat("\nLIBRARY SIZE SUMMARY:\n")

print(summary(library_sizes))


# 3.8 Stop analysis if critical checks fail

stopifnot(
  sample_alignment,
  !anyNA(counts),
  !anyNA(sample_info),
  all(as.matrix(counts) >= 0),
  all(sapply(counts, is.numeric)),
  all(as.matrix(counts) == floor(as.matrix(counts))),
  !anyDuplicated(rownames(counts)),
  !anyDuplicated(colnames(counts))
)

cat("\nPHASE 03: QUALITY CONTROL COMPLETED.\n")

############################
# PHASE 04: METADATA PREPARATION
############################

# 4.1 Convert metadata variables into factors

sample_info$model <- factor(
  sample_info$model,
  levels = c("Ex_vivo", "In_vivo")
)

sample_info$treatment <- factor(
  sample_info$treatment,
  levels = c(
    "Control",
    "Palbociclib",
    "Telaglenastat",
    "Combination"
  )
)


# 4.2 Verify factor levels

cat("\nMODEL LEVELS:\n")
print(levels(sample_info$model))

cat("\nTREATMENT LEVELS:\n")
print(levels(sample_info$treatment))


# 4.3 Separate experimental models

ex_vivo_info <- droplevels(
  sample_info[sample_info$model == "Ex_vivo", ]
)

in_vivo_info <- droplevels(
  sample_info[sample_info$model == "In_vivo", ]
)


# 4.4 Extract corresponding count matrices

ex_vivo_counts <- counts[
  ,
  ex_vivo_info$sample,
  drop = FALSE
]

in_vivo_counts <- counts[
  ,
  in_vivo_info$sample,
  drop = FALSE
]


# 4.5 Verify subset dimensions and alignment

cat("\nEX VIVO DIMENSIONS:\n")
print(dim(ex_vivo_counts))

cat("\nIN VIVO DIMENSIONS:\n")
print(dim(in_vivo_counts))

cat("\nEX VIVO SAMPLE ALIGNMENT:\n")
print(
  identical(
    colnames(ex_vivo_counts),
    ex_vivo_info$sample
  )
)

cat("\nIN VIVO SAMPLE ALIGNMENT:\n")
print(
  identical(
    colnames(in_vivo_counts),
    in_vivo_info$sample
  )
)


# 4.6 Verify treatment distribution after separation

cat("\nEX VIVO TREATMENT DISTRIBUTION:\n")
print(table(ex_vivo_info$treatment))

cat("\nIN VIVO TREATMENT DISTRIBUTION:\n")
print(table(in_vivo_info$treatment))


cat("\nPHASE 04: METADATA PREPARATION COMPLETED.\n")

###########################
# PHASE 05: DESEQ2 DATASET CONSTRUCTION
############################

library(DESeq2)

# 5.1 Prepare count matrices as integer matrices

ex_vivo_counts <- as.matrix(ex_vivo_counts)
in_vivo_counts <- as.matrix(in_vivo_counts)

storage.mode(ex_vivo_counts) <- "integer"
storage.mode(in_vivo_counts) <- "integer"


# 5.2 Prepare column metadata

ex_vivo_coldata <- data.frame(
  treatment = ex_vivo_info$treatment,
  row.names = ex_vivo_info$sample
)

in_vivo_coldata <- data.frame(
  treatment = in_vivo_info$treatment,
  row.names = in_vivo_info$sample
)


# 5.3 Verify count and metadata alignment

stopifnot(
  identical(
    colnames(ex_vivo_counts),
    rownames(ex_vivo_coldata)
  ),
  identical(
    colnames(in_vivo_counts),
    rownames(in_vivo_coldata)
  )
)


# 5.4 Construct DESeq2 objects

dds_ex_vivo <- DESeqDataSetFromMatrix(
  countData = ex_vivo_counts,
  colData = ex_vivo_coldata,
  design = ~ treatment
)

dds_in_vivo <- DESeqDataSetFromMatrix(
  countData = in_vivo_counts,
  colData = in_vivo_coldata,
  design = ~ treatment
)


# 5.5 Remove genes with very low counts

keep_ex_vivo <- rowSums(
  counts(dds_ex_vivo)
) >= 10

keep_in_vivo <- rowSums(
  counts(dds_in_vivo)
) >= 10

dds_ex_vivo <- dds_ex_vivo[keep_ex_vivo, ]

dds_in_vivo <- dds_in_vivo[keep_in_vivo, ]


# 5.6 Report dataset dimensions

cat("\nEX VIVO DESEQ2 DATASET:\n")
print(dds_ex_vivo)

cat("\nIN VIVO DESEQ2 DATASET:\n")
print(dds_in_vivo)

cat("\nGENES RETAINED AFTER FILTERING:\n")

cat(
  "Ex vivo:",
  nrow(dds_ex_vivo),
  "\n"
)

cat(
  "In vivo:",
  nrow(dds_in_vivo),
  "\n"
)

cat("\nPHASE 05: DATASET CONSTRUCTION COMPLETED.\n")


############################
# PHASE 06: DESEQ2 MODEL FITTING
############################

# 6.1 Fit the Ex vivo model

cat("\nFITTING EX VIVO MODEL...\n")

dds_ex_vivo <- DESeq(
  dds_ex_vivo
)

cat("Ex vivo model fitted successfully.\n")


# 6.2 Fit the In vivo model

cat("\nFITTING IN VIVO MODEL...\n")

dds_in_vivo <- DESeq(
  dds_in_vivo
)

cat("In vivo model fitted successfully.\n")


# 6.3 Inspect estimated size factors

cat("\nEX VIVO SIZE FACTORS:\n")
print(sizeFactors(dds_ex_vivo))

cat("\nIN VIVO SIZE FACTORS:\n")
print(sizeFactors(dds_in_vivo))


# 6.4 Inspect dispersion estimates

cat("\nEX VIVO DISPERSION SUMMARY:\n")
print(summary(dispersions(dds_ex_vivo)))

cat("\nIN VIVO DISPERSION SUMMARY:\n")
print(summary(dispersions(dds_in_vivo)))


# 6.5 Inspect model coefficients

cat("\nEX VIVO RESULT NAMES:\n")
print(resultsNames(dds_ex_vivo))

cat("\nIN VIVO RESULT NAMES:\n")
print(resultsNames(dds_in_vivo))


cat("\nPHASE 06: MODEL FITTING COMPLETED.\n")

############################################################
# PHASE 07: DIFFERENTIAL EXPRESSION ANALYSIS
############################################################

# 7.1 Ex vivo: Telaglenastat vs Control

res_ex_tela <- results(
  dds_ex_vivo,
  contrast = c("treatment", "Telaglenastat", "Control"),
  alpha = 0.05
)


# 7.2 Ex vivo: Combination vs Palbociclib

res_ex_combo <- results(
  dds_ex_vivo,
  contrast = c("treatment", "Combination", "Palbociclib"),
  alpha = 0.05
)


# 7.3 In vivo: Telaglenastat vs Control

res_in_tela <- results(
  dds_in_vivo,
  contrast = c("treatment", "Telaglenastat", "Control"),
  alpha = 0.05
)


# 7.4 In vivo: Combination vs Palbociclib

res_in_combo <- results(
  dds_in_vivo,
  contrast = c("treatment", "Combination", "Palbociclib"),
  alpha = 0.05
)


# 7.5 Display result summaries

cat("\nEX VIVO: TELAGLENASTAT VS CONTROL\n")
summary(res_ex_tela)

cat("\nEX VIVO: COMBINATION VS PALBOCICLIB\n")
summary(res_ex_combo)

cat("\nIN VIVO: TELAGLENASTAT VS CONTROL\n")
summary(res_in_tela)

cat("\nIN VIVO: COMBINATION VS PALBOCICLIB\n")
summary(res_in_combo)


# 7.6 Count statistically significant genes

count_significant <- function(res) {
  sum(res$padj < 0.05, na.rm = TRUE)
}

cat("\nSIGNIFICANT GENES (adjusted p-value < 0.05):\n")

cat(
  "Ex vivo - Telaglenastat vs Control:",
  count_significant(res_ex_tela), "\n"
)

cat(
  "Ex vivo - Combination vs Palbociclib:",
  count_significant(res_ex_combo), "\n"
)

cat(
  "In vivo - Telaglenastat vs Control:",
  count_significant(res_in_tela), "\n"
)

cat(
  "In vivo - Combination vs Palbociclib:",
  count_significant(res_in_combo), "\n"
)


# 7.7 Export complete differential expression results

dir.create(
  "DESeq2_results",
  showWarnings = FALSE
)

write.csv(
  as.data.frame(res_ex_tela),
  "DESeq2_results/Ex_vivo_Telaglenastat_vs_Control.csv"
)

write.csv(
  as.data.frame(res_ex_combo),
  "DESeq2_results/Ex_vivo_Combination_vs_Palbociclib.csv"
)

write.csv(
  as.data.frame(res_in_tela),
  "DESeq2_results/In_vivo_Telaglenastat_vs_Control.csv"
)

write.csv(
  as.data.frame(res_in_combo),
  "DESeq2_results/In_vivo_Combination_vs_Palbociclib.csv"
)


cat("\nPHASE 07: DIFFERENTIAL EXPRESSION ANALYSIS COMPLETED.\n")


############################################################
# PHASE 08: SAMPLE-LEVEL DIAGNOSTICS
############################################################

library(ggplot2)

# 8.1 Variance stabilizing transformation

vsd_ex <- vst(dds_ex_vivo, blind = FALSE)
vsd_in <- vst(dds_in_vivo, blind = FALSE)


# 8.2 PCA: Ex vivo

pca_ex_data <- plotPCA(
  vsd_ex,
  intgroup = "treatment",
  returnData = TRUE
)

percent_ex <- round(
  100 * attr(pca_ex_data, "percentVar")
)

pca_ex_plot <- ggplot(
  pca_ex_data,
  aes(PC1, PC2, color = treatment, label = name)
) +
  geom_point(size = 3) +
  geom_text(vjust = -0.8, size = 3) +
  xlab(paste0("PC1: ", percent_ex[1], "% variance")) +
  ylab(paste0("PC2: ", percent_ex[2], "% variance")) +
  theme_classic() +
  ggtitle("PCA - Ex vivo")

print(pca_ex_plot)


# 8.3 PCA: In vivo

pca_in_data <- plotPCA(
  vsd_in,
  intgroup = "treatment",
  returnData = TRUE
)

percent_in <- round(
  100 * attr(pca_in_data, "percentVar")
)

pca_in_plot <- ggplot(
  pca_in_data,
  aes(PC1, PC2, color = treatment, label = name)
) +
  geom_point(size = 3) +
  geom_text(vjust = -0.8, size = 3) +
  xlab(paste0("PC1: ", percent_in[1], "% variance")) +
  ylab(paste0("PC2: ", percent_in[2], "% variance")) +
  theme_classic() +
  ggtitle("PCA - In vivo")

print(pca_in_plot)


# 8.4 Cook's distance per sample

cooks_ex <- assays(dds_ex_vivo)[["cooks"]]
cooks_in <- assays(dds_in_vivo)[["cooks"]]

cat("\nCOOK'S DISTANCE MATRIX DIMENSIONS:\n")
print(dim(cooks_ex))
print(dim(cooks_in))

cat("\nMAXIMUM COOK'S DISTANCE PER EX VIVO SAMPLE:\n")
print(
  apply(cooks_ex, 2, max, na.rm = TRUE)
)

cat("\nMAXIMUM COOK'S DISTANCE PER IN VIVO SAMPLE:\n")
print(
  apply(cooks_in, 2, max, na.rm = TRUE)
)


# 8.5 Visualize Cook's distances

pdf("DESeq2_results/Ex_vivo_Cooks_distance.pdf")
boxplot(
  log10(cooks_ex + 1e-6),
  las = 2,
  main = "Cook's distances - Ex vivo",
  ylab = "log10(Cook's distance)"
)
dev.off()

pdf("DESeq2_results/In_vivo_Cooks_distance.pdf")
boxplot(
  log10(cooks_in + 1e-6),
  las = 2,
  main = "Cook's distances - In vivo",
  ylab = "log10(Cook's distance)"
)
dev.off()


# 8.6 Save PCA plots

ggsave(
  "DESeq2_results/PCA_Ex_vivo.png",
  pca_ex_plot,
  width = 7,
  height = 5,
  dpi = 300
)

ggsave(
  "DESeq2_results/PCA_In_vivo.png",
  pca_in_plot,
  width = 7,
  height = 5,
  dpi = 300
)


cat("\nPHASE 08: DIAGNOSTICS COMPLETED.\n")

############################################################
# PHASE 09: SAMPLE-TO-SAMPLE DISTANCE
############################################################

library(pheatmap)

# Ex vivo
sample_dist_ex <- dist(t(assay(vsd_ex)))
sample_mat_ex <- as.matrix(sample_dist_ex)

pdf("DESeq2_results/Sample_distance_Ex_vivo.pdf",
    width = 8, height = 7)

pheatmap(
  sample_mat_ex,
  clustering_distance_rows = sample_dist_ex,
  clustering_distance_cols = sample_dist_ex,
  main = "Sample-to-sample distance - Ex vivo"
)

dev.off()


# In vivo
sample_dist_in <- dist(t(assay(vsd_in)))
sample_mat_in <- as.matrix(sample_dist_in)

pdf("DESeq2_results/Sample_distance_In_vivo.pdf",
    width = 9, height = 8)

pheatmap(
  sample_mat_in,
  clustering_distance_rows = sample_dist_in,
  clustering_distance_cols = sample_dist_in,
  main = "Sample-to-sample distance - In vivo"
)

dev.off()

cat("PHASE 09 COMPLETED\n")

# Open Ex vivo distance heatmap
pheatmap(
  sample_mat_ex,
  main = "Sample-to-sample distance - Ex vivo"
)

# Open In vivo distance heatmap
pheatmap(
  sample_mat_in,
  main = "Sample-to-sample distance - In vivo"
)


############################################################
# REGENERATE PHASE 09 HEATMAPS
############################################################

# Ex vivo heatmap
pheatmap(
  sample_mat_ex,
  main = "Sample-to-sample distance - Ex vivo",
  filename = "DESeq2_results/Sample_distance_Ex_vivo_NEW.pdf",
  width = 9,
  height = 8
)

# In vivo heatmap
pheatmap(
  sample_mat_in,
  main = "Sample-to-sample distance - In vivo",
  filename = "DESeq2_results/Sample_distance_In_vivo_NEW.pdf",
  width = 10,
  height = 9
)

cat("New heatmaps generated.\n")

browseURL(normalizePath(
  "DESeq2_results/Sample_distance_Ex_vivo_NEW.pdf"
))

browseURL(normalizePath(
  "DESeq2_results/Sample_distance_In_vivo_NEW.pdf"
))

############################################################
# PHASE 10: PCA SAMPLE POSITION REVIEW
############################################################

cat("\n--- EX VIVO PCA ---\n")

print(
  pca_ex_data[
    order(pca_ex_data$PC1),
    c("name", "PC1", "PC2", "group")
  ]
)

cat("\n--- IN VIVO PCA ---\n")

print(
  pca_in_data[
    order(pca_in_data$PC1),
    c("name", "PC1", "PC2", "group")
  ]
)

############################################################
# PHASE 11: EXACT TARGET GENE IDENTIFICATION
############################################################

genes_interest <- c(
  "DRAM1", "GLS", "SLC2A1",
  "SLC5A1", "TP53", "PIK3CA"
)

gene_symbols <- sub(
  ".*_",
  "",
  rownames(res_ex_tela)
)

target_gene_ids <- rownames(res_ex_tela)[
  gene_symbols %in% genes_interest
]

target_genes <- data.frame(
  gene_id = target_gene_ids,
  gene_symbol = sub(".*_", "", target_gene_ids)
)

print(target_genes)

cat("\nNumber of identified genes:", nrow(target_genes), "\n")

############################################################
# PHASE 12: TARGET GENE DIFFERENTIAL EXPRESSION
############################################################

extract_target_results <- function(res, model, comparison) {
  
  df <- as.data.frame(res)
  
  df$gene_id <- rownames(df)
  df$gene_symbol <- sub(".*_", "", df$gene_id)
  
  df <- df[df$gene_symbol %in% genes_interest, ]
  
  df$model <- model
  df$comparison <- comparison
  
  df <- df[, c(
    "gene_symbol",
    "gene_id",
    "baseMean",
    "log2FoldChange",
    "lfcSE",
    "stat",
    "pvalue",
    "padj",
    "model",
    "comparison"
  )]
  
  rownames(df) <- NULL
  return(df)
}

target_results <- do.call(
  rbind,
  list(
    extract_target_results(
      res_ex_tela,
      "Ex_vivo",
      "Telaglenastat_vs_Control"
    ),
    extract_target_results(
      res_ex_combo,
      "Ex_vivo",
      "Combination_vs_Palbociclib"
    ),
    extract_target_results(
      res_in_tela,
      "In_vivo",
      "Telaglenastat_vs_Control"
    ),
    extract_target_results(
      res_in_combo,
      "In_vivo",
      "Combination_vs_Palbociclib"
    )
  )
)

cat("\n--- DRAM1-CENTERED RESULTS ---\n")
print(target_results)

write.csv(
  target_results,
  "DESeq2_results/DRAM1_centered_gene_results.csv",
  row.names = FALSE
)

############################################################
# PHASE 13: DRAM1 EXPRESSION PROFILE
############################################################

# Extract normalized DRAM1 counts
dram1_id <- target_genes$gene_id[
  target_genes$gene_symbol == "DRAM1"
]

dram1_ex <- counts(dds_ex_vivo, normalized = TRUE)[
  dram1_id, ]

dram1_in <- counts(dds_in_vivo, normalized = TRUE)[
  dram1_id, ]

# Prepare plotting data
dram1_data <- rbind(
  data.frame(
    sample = names(dram1_ex),
    expression = as.numeric(dram1_ex),
    model = "Ex_vivo",
    treatment = ex_vivo_info$treatment
  ),
  data.frame(
    sample = names(dram1_in),
    expression = as.numeric(dram1_in),
    model = "In_vivo",
    treatment = in_vivo_info$treatment
  )
)

library(ggplot2)

p_dram1 <- ggplot(
  dram1_data,
  aes(x = treatment, y = expression, fill = treatment)
) +
  geom_boxplot(
    alpha = 0.5,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.12,
    size = 2
  ) +
  facet_wrap(~model, scales = "free_y") +
  labs(
    title = "DRAM1 expression across treatment groups",
    x = "Treatment",
    y = "Normalized counts"
  ) +
  theme_bw() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 35,
      hjust = 1
    )
  )

print(p_dram1)

ggsave(
  "DESeq2_results/DRAM1_expression_profile.png",
  p_dram1,
  width = 11,
  height = 6,
  dpi = 300
)

library(dplyr)

dram1_summary <- dram1_data %>%
  group_by(model, treatment) %>%
  summarise(
    n = n(),
    mean_expression = mean(expression),
    median_expression = median(expression),
    SD = sd(expression),
    min = min(expression),
    max = max(expression),
    .groups = "drop"
  )

print(dram1_summary)

dram1_ordered <- dram1_data[
  order(
    dram1_data$model,
    dram1_data$treatment,
    dram1_data$expression
  ),
]

print(as.data.frame(dram1_ordered))


dram1_id <- target_genes$gene_id[
  target_genes$gene_symbol == "DRAM1"
]

dram1_ex_check <- data.frame(
  sample = colnames(dds_ex_vivo),
  
  raw_counts = as.numeric(
    counts(dds_ex_vivo)[dram1_id, ]
  ),
  
  normalized_counts = as.numeric(
    counts(dds_ex_vivo, normalized = TRUE)[dram1_id, ]
  ),
  
  size_factor = sizeFactors(dds_ex_vivo),
  
  cooks_distance = as.numeric(
    assays(dds_ex_vivo)[["cooks"]][dram1_id, ]
  )
)

dram1_ex_check <- dram1_ex_check[
  dram1_ex_check$sample %in% c("S_7", "S_8", "S_9"),
]

print(as.data.frame(dram1_ex_check))


dram1_gls_data <- data.frame(
  sample = colnames(dds_ex_vivo),
  
  DRAM1 = as.numeric(
    counts(dds_ex_vivo, normalized = TRUE)[dram1_id, ]
  ),
  
  GLS = as.numeric(
    counts(dds_ex_vivo, normalized = TRUE)[
      target_genes$gene_id[
        target_genes$gene_symbol == "GLS"
      ], ]
  )
)

dram1_gls_in <- data.frame(
  sample = colnames(dds_in_vivo),
  
  DRAM1 = as.numeric(
    counts(dds_in_vivo, normalized = TRUE)[dram1_id, ]
  ),
  
  GLS = as.numeric(
    counts(dds_in_vivo, normalized = TRUE)[
      target_genes$gene_id[
        target_genes$gene_symbol == "GLS"
      ], ]
  )
)

cor.test(
  dram1_gls_data$DRAM1,
  dram1_gls_data$GLS,
  method = "spearman",
  exact = FALSE
)

cor.test(
  dram1_gls_in$DRAM1,
  dram1_gls_in$GLS,
  method = "spearman",
  exact = FALSE
)
dram1_gls_data <- data.frame(
  sample = colnames(dds_ex_vivo),
  
  DRAM1 = as.numeric(
    counts(dds_ex_vivo, normalized = TRUE)[dram1_id, ]
  ),
  
  GLS = as.numeric(
    counts(dds_ex_vivo, normalized = TRUE)[
      target_genes$gene_id[
        target_genes$gene_symbol == "GLS"
      ], ]
  )
)

dram1_gls_in <- data.frame(
  sample = colnames(dds_in_vivo),
  
  DRAM1 = as.numeric(
    counts(dds_in_vivo, normalized = TRUE)[dram1_id, ]
  ),
  
  GLS = as.numeric(
    counts(dds_in_vivo, normalized = TRUE)[
      target_genes$gene_id[
        target_genes$gene_symbol == "GLS"
      ], ]
  )
)

cor.test(
  dram1_gls_data$DRAM1,
  dram1_gls_data$GLS,
  method = "spearman",
  exact = FALSE
)

cor.test(
  dram1_gls_in$DRAM1,
  dram1_gls_in$GLS,
  method = "spearman",
  exact = FALSE
)

dram1_gls_in$treatment <- sample_info$treatment[
  match(dram1_gls_in$sample, sample_info$sample)
]

# Partial Spearman: control for treatment group
dram1_rank_res <- residuals(
  lm(rank(DRAM1) ~ treatment, data = dram1_gls_in)
)

gls_rank_res <- residuals(
  lm(rank(GLS) ~ treatment, data = dram1_gls_in)
)

cor(
  dram1_rank_res,
  gls_rank_res,
  method = "pearson"
)


partial_cor_test <- cor.test(
  dram1_rank_res,
  gls_rank_res,
  method = "pearson"
)

print(partial_cor_test)


# Build factorial metadata for In vivo

factorial_info <- data.frame(
  palbociclib = factor(
    ifelse(
      in_vivo_info$treatment %in% c("Palbociclib", "Combination"),
      "Yes", "No"
    ),
    levels = c("No", "Yes")
  ),
  
  telaglenastat = factor(
    ifelse(
      in_vivo_info$treatment %in% c("Telaglenastat", "Combination"),
      "Yes", "No"
    ),
    levels = c("No", "Yes")
  ),
  
  row.names = in_vivo_info$sample
)

# Construct factorial DESeq2 model

dds_in_factorial <- DESeqDataSetFromMatrix(
  countData = counts(dds_in_vivo),
  colData = factorial_info,
  design = ~ palbociclib + telaglenastat +
    palbociclib:telaglenastat
)

dds_in_factorial <- DESeq(dds_in_factorial)

# Display model coefficients
resultsNames(dds_in_factorial)


# Identify DRAM1 gene
dram1_id <- target_genes$gene_id[
  target_genes$gene_symbol == "DRAM1"
]

# Extract factorial interaction result
res_dram1_interaction <- results(
  dds_in_factorial,
  name = "palbociclibYes.telaglenastatYes"
)

# Display DRAM1 result
dram1_interaction_result <- as.data.frame(
  res_dram1_interaction[dram1_id, ]
)

print(dram1_interaction_result)

# Extract factorial interaction results for all target genes

res_interaction_all <- results(
  dds_in_factorial,
  name = "palbociclibYes.telaglenastatYes"
)

interaction_target_results <- as.data.frame(
  res_interaction_all[target_genes$gene_id, ]
)

interaction_target_results$gene_symbol <- target_genes$gene_symbol[
  match(
    rownames(interaction_target_results),
    target_genes$gene_id
  )
]

interaction_target_results <- interaction_target_results[
  ,
  c("gene_symbol", "baseMean", "log2FoldChange",
    "lfcSE", "stat", "pvalue", "padj")
]

print(interaction_target_results)


# Telaglenastat effect in the absence of Palbociclib
res_tela_without_palbo <- results(
  dds_in_factorial,
  name = "telaglenastat_Yes_vs_No"
)

# Telaglenastat effect in the presence of Palbociclib
res_tela_with_palbo <- results(
  dds_in_factorial,
  contrast = list(c(
    "telaglenastat_Yes_vs_No",
    "palbociclibYes.telaglenastatYes"
  ))
)

# Extract results for DRAM1 and SLC2A1
genes_to_check <- target_genes$gene_id[
  target_genes$gene_symbol %in% c("DRAM1", "SLC2A1")
]

simple_effects <- data.frame(
  gene_id = genes_to_check,
  DRAM1_or_SLC2A1 = target_genes$gene_symbol[
    match(genes_to_check, target_genes$gene_id)
  ],
  Tela_without_Palbo_log2FC =
    res_tela_without_palbo[genes_to_check, "log2FoldChange"],
  Tela_without_Palbo_padj =
    res_tela_without_palbo[genes_to_check, "padj"],
  Tela_with_Palbo_log2FC =
    res_tela_with_palbo[genes_to_check, "log2FoldChange"],
  Tela_with_Palbo_padj =
    res_tela_with_palbo[genes_to_check, "padj"]
)

print(simple_effects)


# PHASE 16.1: Check GSEA packages

packages_to_check <- c(
  "fgsea",
  "msigdbr",
  "DESeq2",
  "org.Hs.eg.db"
)

for (pkg in packages_to_check) {
  cat(
    pkg, ":",
    requireNamespace(pkg, quietly = TRUE),
    "\n"
  )
}

# Install msigdbr from CRAN
install.packages("msigdbr")

packages_to_check <- c(
  "fgsea",
  "msigdbr",
  "DESeq2",
  "org.Hs.eg.db"
)

for (pkg in packages_to_check) {
  cat(pkg, ":",
      requireNamespace(pkg, quietly = TRUE),
      "\n")
}

############################################################
# PHASE 17.1: GSEA PREPARATION
############################################################

library(fgsea)
library(msigdbr)
library(dplyr)

# Check msigdbr version
packageVersion("msigdbr")

# Inspect available MSigDB collections
msigdbr_collections()

###########################################################
# PHASE 17.2: EXTRACT HALLMARK GENE SETS
############################################################

hallmark_data <- msigdbr(
  species = "Homo sapiens",
  collection = "H"
)

# Keep only required columns
hallmark_data <- hallmark_data %>%
  dplyr::select(gs_name, gene_symbol)

# Convert gene sets into a pathway list
hallmark_pathways <- split(
  hallmark_data$gene_symbol,
  hallmark_data$gs_name
)

# Remove duplicated genes within each pathway
hallmark_pathways <- lapply(
  hallmark_pathways,
  unique
)

# Inspect the result
cat("Number of Hallmark pathways:",
    length(hallmark_pathways), "\n")

cat("First pathways:\n")
print(head(names(hallmark_pathways)))

cat("\nGenes in first pathway:\n")
print(head(hallmark_pathways[[1]]))

############################################################
# PHASE 17.3: PREPARE RANKED GENE LISTS
############################################################

library(dplyr)

prepare_ranked_genes <- function(res, comparison_name) {
  
  # Convert DESeq2 results to data frame
  res_df <- as.data.frame(res)
  
  # Extract gene symbols from row names
  res_df$gene_symbol <- sub(
    "^.*_",
    "",
    rownames(res_df)
  )
  
  # Keep genes with valid Wald statistics
  res_df <- res_df %>%
    filter(
      !is.na(stat),
      is.finite(stat),
      !is.na(gene_symbol),
      gene_symbol != ""
    )
  
  # Resolve duplicated gene symbols:
  # retain the gene entry with the largest absolute statistic
  res_df <- res_df %>%
    arrange(desc(abs(stat))) %>%
    distinct(gene_symbol, .keep_all = TRUE)
  
  # Create named ranking vector
  ranked_genes <- res_df$stat
  names(ranked_genes) <- res_df$gene_symbol
  
  # Sort from most positive to most negative
  ranked_genes <- sort(ranked_genes, decreasing = TRUE)
  
  cat("\n", comparison_name, "\n")
  cat("Number of ranked genes:", length(ranked_genes), "\n")
  cat("Duplicated symbols:", sum(duplicated(names(ranked_genes))), "\n")
  cat("Positive statistics:", sum(ranked_genes > 0), "\n")
  cat("Negative statistics:", sum(ranked_genes < 0), "\n")
  
  return(ranked_genes)
}

# Prepare the four principal comparisons

rank_in_tela <- prepare_ranked_genes(
  res_in_tela,
  "In vivo: Telaglenastat vs Control"
)

rank_in_combo <- prepare_ranked_genes(
  res_in_combo,
  "In vivo: Combination vs Palbociclib"
)

rank_ex_tela <- prepare_ranked_genes(
  res_ex_tela,
  "Ex vivo: Telaglenastat vs Control"
)

rank_ex_combo <- prepare_ranked_genes(
  res_ex_combo,
  "Ex vivo: Combination vs Palbociclib"
)

# Check gene-set overlap

cat("\nHallmark overlap:\n")

cat(
  "In vivo Tela:",
  sum(names(rank_in_tela) %in% unique(unlist(hallmark_pathways))),
  "\n"
)

cat(
  "In vivo Combination:",
  sum(names(rank_in_combo) %in% unique(unlist(hallmark_pathways))),
  "\n"
)

cat(
  "Ex vivo Tela:",
  sum(names(rank_ex_tela) %in% unique(unlist(hallmark_pathways))),
  "\n"
)

cat(
  "Ex vivo Combination:",
  sum(names(rank_ex_combo) %in% unique(unlist(hallmark_pathways))),
  "\n"
)

############################################################
# PHASE 17.4: FINAL RANKING AND GSEA
############################################################

# Correct gene symbol extraction
prepare_ranked_genes <- function(res, comparison_name) {
  
  res_df <- as.data.frame(res)
  
  # Extract everything after the first underscore
  res_df$gene_symbol <- sub(
    "^[^_]+_",
    "",
    rownames(res_df)
  )
  
  res_df <- res_df %>%
    filter(
      !is.na(stat),
      is.finite(stat),
      !is.na(gene_symbol),
      gene_symbol != ""
    )
  
  res_df <- res_df %>%
    arrange(desc(abs(stat))) %>%
    distinct(gene_symbol, .keep_all = TRUE)
  
  ranked_genes <- res_df$stat
  names(ranked_genes) <- res_df$gene_symbol
  
  ranked_genes <- sort(
    ranked_genes,
    decreasing = TRUE
  )
  
  cat(
    comparison_name,
    "- genes:",
    length(ranked_genes),
    "\n"
  )
  
  return(ranked_genes)
}

# Rebuild all four rankings

rank_in_tela <- prepare_ranked_genes(
  res_in_tela, "In vivo Tela"
)

rank_in_combo <- prepare_ranked_genes(
  res_in_combo, "In vivo Combination"
)

rank_ex_tela <- prepare_ranked_genes(
  res_ex_tela, "Ex vivo Tela"
)

rank_ex_combo <- prepare_ranked_genes(
  res_ex_combo, "Ex vivo Combination"
)

# Run preranked GSEA

set.seed(123)

gsea_in_tela <- fgseaMultilevel(
  pathways = hallmark_pathways,
  stats = rank_in_tela,
  minSize = 15,
  maxSize = 500,
  eps = 0
)

gsea_in_combo <- fgseaMultilevel(
  pathways = hallmark_pathways,
  stats = rank_in_combo,
  minSize = 15,
  maxSize = 500,
  eps = 0
)

gsea_ex_tela <- fgseaMultilevel(
  pathways = hallmark_pathways,
  stats = rank_ex_tela,
  minSize = 15,
  maxSize = 500,
  eps = 0
)

gsea_ex_combo <- fgseaMultilevel(
  pathways = hallmark_pathways,
  stats = rank_ex_combo,
  minSize = 15,
  maxSize = 500,
  eps = 0
)

cat("\nGSEA completed.\n")


###########################################################
# FINAL GSEA SUMMARY
############################################################

library(dplyr)

gsea_in_tela$comparison <- "In vivo: Tela vs Control"
gsea_in_combo$comparison <- "In vivo: Combination vs Palbo"
gsea_ex_tela$comparison <- "Ex vivo: Tela vs Control"
gsea_ex_combo$comparison <- "Ex vivo: Combination vs Palbo"

all_gsea <- bind_rows(
  as.data.frame(gsea_in_tela),
  as.data.frame(gsea_in_combo),
  as.data.frame(gsea_ex_tela),
  as.data.frame(gsea_ex_combo)
)

# Count significant pathways
cat("Significant pathways by comparison:\n")

print(
  all_gsea %>%
    group_by(comparison) %>%
    summarise(
      total_pathways = n(),
      significant_pathways = sum(padj < 0.05, na.rm = TRUE)
    )
)

# Display the 10 best pathways per comparison
top_pathways <- all_gsea %>%
  group_by(comparison) %>%
  arrange(padj, .by_group = TRUE) %>%
  slice_head(n = 10) %>%
  ungroup() %>%
  select(comparison, pathway, NES, pval, padj, size)

print(top_pathways, n = 40)

# Save results
write.csv(
  all_gsea,
  "GSEA_all_results.csv",
  row.names = FALSE
)

write.csv(
  top_pathways,
  "GSEA_top_pathways.csv",
  row.names = FALSE
)

saveRDS(
  list(
    res_ex_tela = res_ex_tela,
    res_ex_combo = res_ex_combo,
    res_in_tela = res_in_tela,
    res_in_combo = res_in_combo,
    gsea_in_tela = gsea_in_tela,
    gsea_in_combo = gsea_in_combo,
    gsea_ex_tela = gsea_ex_tela,
    gsea_ex_combo = gsea_ex_combo
  ),
  "DRAM1_analysis_results.rds"
)

