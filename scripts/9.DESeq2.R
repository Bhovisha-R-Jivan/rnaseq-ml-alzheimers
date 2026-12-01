# Load the required libraries (these are like toolkits that add extra functions to R)
library(DESeq2)      # For analyzing RNA-seq count data
library(ggplot2)     # For making nice plots
library(pheatmap)    # For creating heatmaps (visualizing data patterns)
library(glue)        # For easily combining text and file paths
library(dplyr)       # For organizing and cleaning data
library(matrixStats)
library(AnnotationDbi)
library(org.Hs.eg.db)


# Set up the main folder paths (like telling R where your files live)
desktop_path <- "/mnt/c/Users/Bhovisha/OneDrive/Desktop"  # Your desktop location
project_dir <- glue("{desktop_path}/rnaseq-ml-alzheimers") # Your project folder


# Define where your count data and metadata are stored
count_file_path <- glue("{project_dir}/raw_data/Study1_gene_counts") # Folder with count data
count_file <- "Study1_gene_counts" # The file with gene counts from featureCounts
meta_data <- glue("{project_dir}/raw_data/Study1_MetaData.csv") # File with sample info


# Set up an output folder for saving results (like plots)
outpath <- glue("{project_dir}/analysis/DES/")  # Folder where we'll save DESeq2 results

# Check if the output folder exists; if not, create it (like making a new drawer for your results)
if (!dir.exists(outpath)) {
  dir.create(outpath)  # Creates the folder if it’s not already there
}

# Check that the count file exists
file.exists(file.path(count_file_path, count_file))

# Check that the metadata file exists
file.exists(meta_data)

# Check that the output directory exists
dir.exists(outpath)

# --------------------------------------------------------------Step0 Loading and Cleaning Count Data ---------------------------------------------------------------
# Read the count file (this is a table of how many reads map to each gene)
count_df <- read.delim(glue("{count_file_path}/{count_file}"))  # Load the file into R
head(count_df)  # Peek at the first few rows to see what it looks like

colnames(count_df)  # Show the column names (like sample IDs and gene info)


# Set gene IDs as row names (like labeling each row with the gene name)
rownames(count_df) <- count_df$GeneID  # Move GeneID to row names
count_df$GeneID <- NULL  # Remove the GeneID column since it’s now row names

# Get a quick summary of the data (like a report card for your counts)
summary(count_df)  # Shows min, max, and average counts for each sample


# --------------------------------------------------------------Step1 Loading and Preparing Metadata ---------------------------------------------------------------

# Read the metadata file
# The  metadata file is semicolon-delimited (;), rather than comma-delimited read.csv2() uses semicolons as the default separator.
meta_data_df <- read.csv2(meta_data, stringsAsFactors = FALSE)

# Convert sex into a categorical variable (factor).This allows R and DESeq2 to treat sex as a categorical variable rather than as ordinary character text.
meta_data_df$sex <- factor(meta_data_df$sex)

# Convert diagnosis into a categorical variable.
meta_data_df$diagnosis <- factor(meta_data_df$diagnosis)

# Set GEO sample accession IDs as row names.
# The count matrix uses GSM identifiers as its sample column names.
# GEO_Accession..exp. contains those same GSM identifiers.
rownames(meta_data_df) <- meta_data_df$GEO_Accession..exp.

# Remove the identifier column after assigning it as row names.
meta_data_df$GEO_Accession..exp. <- NULL

# --------------------------------------------------------------Step2 Matching Count Data to Metadata ---------------------------------------------------------------

# Obtain the sample identifiers from the metadata row names.
# These are GSM accession IDs, which also identify the columns in the gene count matrix.
# Reorder the count matrix's columns so they match they metadata's row order
ordered_columns <- rownames(meta_data_df)

# Reorder the count matrix columns to match the metadata row order. This ensures that each count column corresponds to the correct metadata row (same sample, same position).
# count_df[rows , columns], there is nothing before the comma to keep all rows
missing_count_samples <- setdiff(ordered_columns, colnames(count_df))
if (length(missing_count_samples) > 0L) {
  stop(
    "Metadata samples are missing from the count matrix: ",
    paste(missing_count_samples, collapse = ", ")
  )
}
extra_count_columns <- setdiff(colnames(count_df), ordered_columns)
if (length(extra_count_columns) > 0L) {
  warning(
    "Count columns not present in metadata will be excluded: ",
    paste(extra_count_columns, collapse = ", ")
  )
}
count_df <- count_df[, ordered_columns, drop = FALSE]

# Verify that the count matrix column names and metadata row names are identical and in exactly the same order.
# Expected output: TRUE.
# Are the sample names across the top of the count matrix exactly the same as the sample names down the side of the metadata, in exactly the same order?
identical(colnames(count_df), rownames(meta_data_df))

# --------------------------------------------------------------Step3A Define the design formula ---------------------------------------------------------------

# Inspect the age column to understand how the data was imported. AGE was initially imported as character data rather than numeric.
summary(meta_data_df$AGE)

# Identify the unique values present in the age column. This helps identify unusual entries or non-numeric values.
unique(meta_data_df$AGE)

# Convert AGE from character to numeric. This is necessary because age is a continuous numerical variable. Entries such as "not applicable" will be converted to NA.
meta_data_df$AGE <- as.numeric(meta_data_df$AGE)

# Summarise age separately for each diagnostic group. This allows us to compare the age distributions of Alzheimer's disease and control samples.
aggregate(AGE ~ diagnosis, data = meta_data_df, summary)

# --------------------------------------------------------------Step3B The design formula ---------------------------------------------------------------

# Define the explanatory variables included in the DESeq2 model.
# AGE and sex are included as covariates to account for their potential influence on gene expression.
# Diagnosis is the primary variable of interest.

design_formula <- ~ AGE + sex + diagnosis

# --------------------------------------------------------------Step3C Exclude Samples with Missing Covariate Information ---------------------------------------------------------------

# Identify samples with missing age or sex information. These samples cannot be included in a model containing. AGE and sex as explanatory variables.

incomplete_samples <- rownames(meta_data_df)[
  is.na(meta_data_df$AGE) | is.na(meta_data_df$sex) | is.na(meta_data_df$diagnosis)
]

# Remove incomplete samples from the metadata.
meta_data_df <- meta_data_df[
  !rownames(meta_data_df) %in% incomplete_samples,
]

# Remove the corresponding sample columns from the count matrix. Both datasets must contain exactly the same samples.
count_df <- count_df[
  ,
  !colnames(count_df) %in% incomplete_samples
]

# Confirm that the count matrix and metadata remain aligned.
identical(colnames(count_df), rownames(meta_data_df))


# Check the updated dimensions.
dim(count_df)
dim(meta_data_df)

# --------------------------------------------------------------Step3D Finalise Metadata Variables for DESeq2 ---------------------------------------------------------------

# Remove unused factor levels, if any categories are empty
meta_data_df$sex <- droplevels(meta_data_df$sex)
meta_data_df$diagnosis <- droplevels(meta_data_df$diagnosis)

# Set control as the reference diagnostic group.
# R puts categories in alphabetical order and treats the first as the baseline. "Alzheimer's disease" comes before "control" alphabetically
# so without this line AD would be the baseline and all fold changes would flip sign. With it, control is the baseline, so a positive fold change means "higher in AD".
meta_data_df$diagnosis <- relevel(
  meta_data_df$diagnosis,
  ref = "control"
)

print(names(meta_data_df))
print(all.vars(design_formula))
missing_design_columns <- setdiff(all.vars(design_formula), names(meta_data_df))
print(missing_design_columns)
if (length(missing_design_columns) > 0L) {
  stop(
    "Design variable(s) missing from metadata: ",
    paste(missing_design_columns, collapse = ", ")
  )
}

# Build the DESeqDataSet using the updated design.
dds <- DESeqDataSetFromMatrix(
  countData = count_df, # the raw counts genes x samples
  colData = meta_data_df, # the sample info, age, sex, diagnosis
  design = design_formula
)

levels(colData(dds)$sex)

mm <- model.matrix(~ AGE + sex + diagnosis, data = as.data.frame(colData(dds)))

qr(mm)$rank
ncol(mm)
# --------------------------------------------------------------Step 4 Filter Genes with Very Low Counts ---------------------------------------------------------------

# Retain genes with at least 10 raw counts in at least 70 samples. This is a
# per-gene sample-count threshold, not a total-count threshold.
# Record the number of genes before filtering
genes_before <- nrow(dds)

# Apply the low-count filter
# keep a gene only if it has atleast 10 reads in atleast 70 samples
keep <- rowSums(counts(dds) >= 10) >= 70
dds <- dds[keep, ]

# Record the number of genes after filtering
genes_after <- nrow(dds)

# Calculate how many genes were removed
genes_removed <- genes_before - genes_after

genes_before
genes_after
genes_removed

# Low-count filtering was performed using a total raw count threshold of greater than equal to 10 across at least 70 samples. 
# This removed 18,158 genes, retaining 21,218 genes.
# The purpose was to remove genes with very limited count evidence before downstream differential expression analysis.

# -------------------------------------------------------------- Step 5 Normalization Using Size Factors ---------------------------------------------------------------

# Estimate a size factor for each sample. Size factors account for differences in sequencing depth and library composition between samples.
# DESeq2 uses the median-of-ratios method to estimate these factors from the gene count matrix.
# The estimated size factors are stored in the DESeqDataSet object.
dds <- DESeq(dds)

# Extract the estimated size factor for each sample. Each sample receives one scaling factor.
# Values greater than 1 indicate a sample with a larger estimated library size relative to the reference.
# Values smaller than 1 indicate a smaller estimated library size relative to the reference.
sizeFactors(dds)

# Calculate the total raw counts for each sample. counts(dds) extracts the raw gene count matrix.
# colSums() adds all gene counts within each sample column. These totals represent the raw counts remaining after the low-count gene filtering, before normalization.
colSums(counts(dds))

# Calculate the total normalized counts for each sample. normalized=TRUE instructs DESeq2 to divide each raw gene count by its corresponding sample size factor.
# This allows us to inspect the count totals after accounting for differences between samples.
colSums(counts(dds, normalized = TRUE))

# Display the first six genes and their raw counts. This provides a preview of the original count values.
head(counts(dds))

# Display the first six genes and their normalized counts. Comparing these outputs illustrates the effect of applying the estimated size factors.
head(counts(dds, normalized = TRUE))

# Keep normalized counts as a matrix for calculations. Use a separate data frame
# only for export so the numeric matrix is not overwritten or renamed.
normalized_count_matrix <- counts(dds, normalized = TRUE)
normalized_count_export <- data.frame(
  entrez_gene_id = rownames(normalized_count_matrix),
  as.data.frame(normalized_count_matrix, check.names = FALSE),
  check.names = FALSE
)
write.csv(
  normalized_count_export,
  file = file.path(outpath, "normalized_counts.csv"),
  row.names = FALSE
)

# Calculate the mean and variance across samples for each gene.
mean_normalized_count <- rowMeans(normalized_count_matrix)
variance_normalized_count <- matrixStats::rowVars(normalized_count_matrix)
mean_variance_data <- data.frame(
  entrez_gene_id = rownames(normalized_count_matrix),
  mean_normalized_count = mean_normalized_count,
  variance_normalized_count = variance_normalized_count
)
head(mean_variance_data)

# Mean-versus-variance plot of normalized counts. The red line is the Poisson
# reference (variance equals mean); RNA-seq data commonly show overdispersion.
mean_variance_plot <- ggplot(
  mean_variance_data,
  aes(x = mean_normalized_count, y = variance_normalized_count)
) +
  geom_point(alpha = 0.3, size = 0.8) +
  geom_abline(slope = 1, intercept = 0, colour = "red") +
  scale_x_log10() +
  scale_y_log10() +
  labs(
    title = "Mean versus variance of normalized counts",
    x = "Mean normalized count",
    y = "Variance of normalized counts"
  ) +
  theme_minimal()

ggsave(
  filename = file.path(outpath, "Mean_vs_Variance.png"),
  plot = mean_variance_plot,
  width = 8,
  height = 6,
  dpi = 150
)
# Mean-variance relationship of normalised counts on log-log axes. The red line shows the Poisson expectation (variance = mean). 
# All genes lie above this line, with the gap increasing with mean expression, indicating overdispersion and supporting the use of a negative binomial model

# -------------------------------------------------------------- Step 6 Estimate gene-wise dispersion ---------------------------------------------------------------

# The DESeq() call above has already estimated gene-wise dispersions, fitted the
# mean-dispersion trend, and moderated estimates. Plot those fitted estimates.

# Save the dispersion estimates plot as a PNG image.
png(glue("{outpath}/Dispersion_estimates_plots.png"),
    width = 800, height = 600)

# Visualise gene-wise dispersion estimates, the fitted trend,
# and the final MAP dispersion estimates.
plotDispEsts(dds)

# Close the graphics device and save the plot.
dev.off()

# Gene-wise dispersion estimates were calculated using maximum-likelihood-based estimation. 
# A mean–dispersion relationship was subsequently fitted across genes, followed by maximum a posteriori estimation to moderate gene-wise dispersion estimates towards the fitted trend. 
# The dispersion plot demonstrated a decreasing trend in dispersion with increasing mean normalized expression, with the final estimates generally moderated towards the fitted curve.


# Apply the variance stabilizing transformation to the filtered and normalized DESeq2 dataset.
# VST reduces the dependence of expression variability on the mean expression level, making the data more 
# suitable for exploratory analyses such as PCA, clustering and heatmaps.
# blind = FALSE allows the transformation to take the experimental design into account when estimating the dispersion trend.
# The transformed expression values are stored in a new object  called 'vsd'. The original DESeq2 object 'dds' remains unchanged.
vsd <- vst(dds, blind = FALSE)

# Extract the transformed gene expression matrix from the VST object.
# Rows represent genes and columns represent individual samples.
vsd_matrix <- assay(vsd)

# Check the dimensions of the transformed expression matrix.
# This should show the number of retained genes and 288 samples.
dim(vsd_matrix)

# Inspect the first few rows and columns to examine the transformed expression values.
vsd_matrix[1:5, 1:5]

# Convert the transformed expression matrix into a data frame.
# Gene identifiers are added as a separate column to preserve the identity of each gene when exporting the data.
vsd_df <- as.data.frame(vsd_matrix)
vsd_df$GeneID <- rownames(vsd_df)

# Export the transformed expression matrix as a tsv file.
# This file can later be used during machine-learning preparation.

write.table(
  vsd_matrix,
  file = glue("{outpath}/VST_transformed_counts.tsv"),
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

# -------------------------------------------------------------- Step 7 Exploratory plots ---------------------------------------------------------------
# 7.1 PCA: diagnosis is colour and sex is point shape

pca_data <- plotPCA(
  vsd,
  intgroup = c("diagnosis", "sex"),
  returnData = TRUE
)
percent_variance <- round(100 * attr(pca_data, "percentVar"))

pca_plot <- ggplot(
  pca_data,
  aes(x = PC1, y = PC2, colour = diagnosis, shape = sex)
) +
  geom_point(size = 3) +
  theme_minimal() +
  labs(
    title = "PCA of variance-stabilized expression",
    x = paste0("PC1 (", percent_variance[1], "%)"),
    y = paste0("PC2 (", percent_variance[2], "%)"),
    colour = "Diagnosis",
    shape = "Sex"
  )

ggsave(
  filename = file.path(outpath, "PCA_plot_diagnosis.png"),
  plot = pca_plot,
  width = 8,
  height = 6,
  dpi = 150
)

# 7.2 Sample-to-sample Pearson correlation heatmap
# Define the diagnosis annotation used in the sample heatmaps.
# Order samples by diagnosis: controls first, Alzheimer's disease second
sample_diagnosis <- as.character(
  colData(dds)[colnames(vsd_matrix), "diagnosis"]
)

sample_order <- order(
  factor(
    sample_diagnosis,
    levels = c("control", "Alzheimer's disease")
  )
)

ordered_samples <- colnames(vsd_matrix)[sample_order]

# Number of control samples, used to separate the groups visually
control_n <- sum(sample_diagnosis == "control")


annotation_col <- meta_data_df[, "diagnosis", drop = FALSE]
annotation_col <- annotation_col[colnames(vsd_matrix), , drop = FALSE]
stopifnot(identical(rownames(annotation_col), colnames(vsd_matrix)))

annotation_colors <- list(
  diagnosis = c(
    "control" = "#33A02C",
    "Alzheimer's disease" = "#6A3D9A"
  )
)

# Calculate pairwise Pearson correlations between samples.
correlation_matrix <- cor(vsd_matrix, method = "pearson")
annotation_col <- annotation_col[colnames(correlation_matrix), , drop = FALSE]
stopifnot(identical(rownames(annotation_col), colnames(correlation_matrix)))
# Reorder rows and columns by diagnosis
correlation_matrix_ordered <- correlation_matrix[
  ordered_samples,
  ordered_samples
]

# Reorder annotations to match the correlation matrix
annotation_col_ordered <- annotation_col[ordered_samples, , drop = FALSE]
annotation_row_ordered <- annotation_col_ordered

png(
  filename = file.path(outpath, "Correlation_Heatmap.png"),
  width = 1000,
  height = 900
)

pheatmap(
  correlation_matrix_ordered,
  annotation_col = annotation_col_ordered,
  annotation_row = annotation_row_ordered,
  annotation_colors = annotation_colors,
  annotation_names_col = FALSE,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  gaps_row = control_n,
  gaps_col = control_n,
  show_rownames = FALSE,
  show_colnames = FALSE,
  main = "Sample-to-sample Pearson correlation"
)

dev.off()

# 7.3 Heatmap of the 100 most variable genes
# Convert each gene's expression values to row-wise z-scores for heatmap display.
# Genes with zero variance have undefined z-scores and are shown as zero.
zscore_rows <- function(x) {
  z <- sweep(x, 1, rowMeans(x), FUN = "-")
  z <- sweep(z, 1, matrixStats::rowSds(x), FUN = "/")
  z[!is.finite(z)] <- 0
  z
}

gene_variances <- matrixStats::rowVars(vsd_matrix)
names(gene_variances) <- rownames(vsd_matrix)
number_top_variable <- min(100L, length(gene_variances))
top_variable_ids <- names(
  sort(gene_variances, decreasing = TRUE)
)[seq_len(number_top_variable)]

z_top_variable <- zscore_rows(
  vsd_matrix[top_variable_ids, , drop = FALSE]
)
z_top_variable <- pmin(pmax(z_top_variable, -3), 3)

# Reorder samples by diagnosis
z_top_variable_ordered <- z_top_variable[
  ,
  ordered_samples,
  drop = FALSE
]

png(
  filename = file.path(outpath, "Top100_Variable_Genes_Heatmap.png"),
  width = 1400,
  height = 900
)

pheatmap(
  z_top_variable_ordered,
  show_rownames = FALSE,
  show_colnames = FALSE,
  scale = "none",
  annotation_col = annotation_col_ordered,
  annotation_colors = annotation_colors,
  annotation_names_col = FALSE,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  gaps_col = control_n,
  treeheight_row = 30,
  treeheight_col = 0,
  main = "Top 100 most variable genes by diagnosis"
)

dev.off()

# -------------------------------------------------------------- Step 8 Differential expression and gene-symbol annotation---------------------------------------------------------------

# Compare Alzheimer's disease with control. Because control is the reference, positive log2 fold changes indicate higher expression in Alzheimer's disease.

contrast <- c("diagnosis", "Alzheimer's disease", "control")
results_unshrunken <- results(
  dds,
  contrast = contrast,
  pAdjustMethod = "BH",
  alpha = 0.05
)

# Adaptive shrinkage gives more stable fold-change estimates for genes with less precise estimates. The original DESeq2 log2FoldChange remains available.
results_shrunken <- lfcShrink(
  dds,
  contrast = contrast,
  res = results_unshrunken,
  type = "ashr"
)

# Map Entrez Gene IDs to symbols with the installed Bioconductor annotation package. A single symbol is used only when exactly one unique symbol is
# returned. Ambiguous and unmapped IDs get a blank symbol and an explicit status; no replacement ID or symbol is guessed. For final nomenclature checks, compare against the current HGNC
# approved-symbol dataset.
annotate_entrez_ids <- function(entrez_ids) {
  entrez_ids <- as.character(entrez_ids)
  keys_to_lookup <- unique(entrez_ids[!is.na(entrez_ids) & nzchar(entrez_ids)])

  annotation <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = keys_to_lookup,
    keytype = "ENTREZID",
    columns = "SYMBOL"
  )
  annotation <- annotation[
    !is.na(annotation$SYMBOL) & nzchar(annotation$SYMBOL),
    c("ENTREZID", "SYMBOL"),
    drop = FALSE
  ]

  symbols_by_id <- split(
    as.character(annotation$SYMBOL),
    as.character(annotation$ENTREZID)
  )
  candidate_symbols <- lapply(entrez_ids, function(id) {
    candidates <- symbols_by_id[[id]]
    if (is.null(candidates)) {
      return(character())
    }
    sort(unique(candidates[!is.na(candidates) & nzchar(candidates)]))
  })

  mapping_status <- vapply(candidate_symbols, function(candidates) {
    if (length(candidates) == 0L) {
      "unmapped"
    } else if (length(candidates) == 1L) {
      "mapped"
    } else {
      "ambiguous"
    }
  }, character(1))

  gene_symbol <- vapply(candidate_symbols, function(candidates) {
    if (length(candidates) == 1L) candidates[[1]] else NA_character_
  }, character(1))

  data.frame(
    gene_symbol = gene_symbol,
    entrez_gene_id = entrez_ids,
    mapping_status = mapping_status,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

results_df <- as.data.frame(results_unshrunken)
results_df$lfcShrink <- results_shrunken$log2FoldChange
gene_annotation <- annotate_entrez_ids(rownames(results_df))
results_df$gene_symbol <- gene_annotation$gene_symbol
results_df$entrez_gene_id <- gene_annotation$entrez_gene_id
results_df$mapping_status <- gene_annotation$mapping_status

# Put the annotation fields first. All DESeq2 result values remain in the table.
result_columns <- c(
  "gene_symbol",
  "entrez_gene_id",
  "mapping_status",
  setdiff(names(results_df), c("gene_symbol", "entrez_gene_id", "mapping_status"))
)
results_df <- results_df[, result_columns, drop = FALSE]

# Significance follows the Methods: padj < 0.05 and absolute unshrunken
# log2 fold change > 1. Missing adjusted p-values are not called significant.
results_df$significant <- ifelse(
  !is.na(results_df$padj) &
    results_df$padj < 0.05 &
    abs(results_df$log2FoldChange) > 1,
  "Yes",
  "No"
)

message("Differential-expression summary:")
print(summary(results_unshrunken))
message("Gene-symbol mapping status:")
print(table(results_df$mapping_status, useNA = "ifany"))

# Save the complete table with explicit gene-symbol and original Entrez-ID columns. This avoids a blank first-column header in the exported CSV.
write.csv(
  results_df,
  file = file.path(outpath, "DESeq2_results_all.csv"),
  row.names = FALSE,
  na = ""
)

# Sort significant genes by adjusted p-value, then by absolute fold change. This ordering is also used to select the top 10 genes for the heatmap.
results_significant <- results_df[
  results_df$significant == "Yes",
  ,
  drop = FALSE
]
results_significant <- results_significant[
  order(
    results_significant$padj,
    -abs(results_significant$log2FoldChange)
  ),
  ,
  drop = FALSE
]

write.csv(
  results_significant,
  file = file.path(outpath, "DESeq2_results_significant.csv"),
  row.names = FALSE,
  na = ""
)

# -------------------------------------------------------------- Step 9 Differential-expression plots---------------------------------------------------------------

# 9.1 MA plot of shrunken fold changes
png(
  filename = file.path(outpath, "MA_plot.png"),
  width = 800,
  height = 600
)
plotMA(results_shrunken, alpha = 0.05, ylim = c(-2, 2))
dev.off()

# 9.2 Volcano plot. Use adjusted p-values and the same significance labels as the exported results table.
volcano_data <- results_df[!is.na(results_df$padj), , drop = FALSE]
volcano_data$minus_log10_padj <- -log10(
  pmax(volcano_data$padj, .Machine$double.xmin)
)

volcano_plot <- ggplot(
  volcano_data,
  aes(
    x = log2FoldChange,
    y = minus_log10_padj,
    colour = significant
  )
) +
  geom_point(size = 0.8, alpha = 0.6) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  scale_colour_manual(values = c("No" = "grey70", "Yes" = "red")) +
  labs(
    title = "Differential expression: Alzheimer's disease versus control",
    x = "Unshrunken log2 fold change",
    y = "-log10(adjusted p-value)",
    colour = NULL
  ) +
  theme_minimal()

ggsave(
  filename = file.path(outpath, "Volcano_plot.png"),
  plot = volcano_plot,
  width = 8,
  height = 6,
  dpi = 150
)

# 9.3 Heatmap of up to 10 significant genes. The label includes the Entrez ID even when a symbol is available, so the identifier is never lost.
# Unmapped genes remain labelled by Entrez ID.
if (nrow(results_significant) > 0L) {
  top_significant <- head(results_significant, 10L)
  top_significant_ids <- top_significant$entrez_gene_id

  top_significant_matrix <- vsd_matrix[
    top_significant_ids,
    ,
    drop = FALSE
  ]
  z_top_significant <- zscore_rows(top_significant_matrix)
  z_top_significant <- pmin(pmax(z_top_significant, -3), 3)

  symbol_or_id <- ifelse(
    top_significant$mapping_status == "mapped",
    top_significant$gene_symbol,
    top_significant$entrez_gene_id
  )
  rownames(z_top_significant) <- paste0(
    symbol_or_id,
    " (Entrez ",
    top_significant$entrez_gene_id,
    ")"
  )

  write.csv(
    as.data.frame(z_top_significant, check.names = FALSE),
    file = file.path(outpath, "Top10_significant_Genes_Zscores.csv"),
    row.names = TRUE
  )

# Reorder samples by diagnosis
z_top_significant_ordered <- z_top_significant[
  ,
  ordered_samples,
  drop = FALSE
]

png(
  filename = file.path(outpath, "Top10_significant_Genes_Heatmap.png"),
  width = 1400,
  height = 600
)

pheatmap(
  z_top_significant_ordered,
  show_rownames = TRUE,
  show_colnames = FALSE,
  scale = "none",
  annotation_col = annotation_col_ordered,
  annotation_colors = annotation_colors,
  annotation_names_col = FALSE,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  gaps_col = control_n,
  treeheight_row = 30,
  treeheight_col = 0,
  main = "Top significant genes by diagnosis"
)

dev.off()

} else {
  warning(
    "No genes met both significance criteria; the top-10 heatmap was not created."
  )
}

# -------------------------------------------------------------- Step 10 Record software versions---------------------------------------------------------------
# Save package and R version details so the analysis environment can be documented alongside the output files.
capture.output(
  sessionInfo(),
  file = file.path(outpath, "sessionInfo.txt")
)

message("Analysis script finished. Results were written to: ", outpath)
