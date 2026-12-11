# Load the required libraries
# These packages provide the functions used for differential expression analysis, data manipulation, visualisation and gene annotation.
library(DESeq2)      # Differential expression analysis of RNA-seq count data
library(ggplot2)     # Data visualisation and plotting
library(pheatmap)    # Generation of heatmaps
library(glue)        # Dynamic construction of strings and file paths
library(dplyr)       # Data manipulation and organisation
library(matrixStats) # Statistical functions for matrix-based data
library(AnnotationDbi) # Interface for accessing Bioconductor annotation databases
library(org.Hs.eg.db)  # Human gene annotation database

# Define the location of the Desktop directory.
desktop_path <- "/mnt/c/Users/Bhovisha/OneDrive/Desktop"
# Construct the path to the main project directory.
project_dir <- glue("{desktop_path}/rnaseq-ml-alzheimers")

# Specify the directory containing the raw gene count data.
count_file_path <- glue("{project_dir}/raw_data/Study1_gene_counts")

# Specify the gene count file name.
count_file <- "Study1_gene_counts"

# Specify the path to the sample metadata file.
meta_data <- glue("{project_dir}/raw_data/Study1_MetaData.csv")

# Specify the directory in which DESeq2 results and associated outputs will be stored.
outpath <- glue("{project_dir}/analysis/DES/")

# Check whether the output directory exists. If it does not exist, create it.
if (!dir.exists(outpath)) {
  dir.create(outpath)
}

# Check whether the gene count file exists at the specified location.
file.exists(file.path(count_file_path, count_file))

# Check whether the metadata file exists.
file.exists(meta_data)

# Confirm that the output directory exists.
dir.exists(outpath)

# -------------------------------------------------------------- Step0 Loading and Cleaning Count Data ---------------------------------------------------------------
# Import the gene count file. Each row represents a gene, while the columns contain the corresponding read counts for individual samples.
count_df <- read.delim(glue("{count_file_path}/{count_file}"))

# Inspect the first six rows to examine the structure and contents of the imported count data.
head(count_df)

# Display the column names to identify gene annotation fields and sample-specific count columns.
colnames(count_df)

# Assign the gene identifiers as row names. This allows each row to be identified by its corresponding GeneID.
rownames(count_df) <- count_df$GeneID

# Remove the GeneID column because the identifiers are now stored as row names.
count_df$GeneID <- NULL

# Generate descriptive summaries of the count data, including minimum, maximum, median and mean values for each sample.
summary(count_df)

# -------------------------------------------------------------- Step 1: Loading and Preparing Metadata ---------------------------------------------------------------
# Import the sample metadata.
# The metadata file is semicolon-delimited rather than comma-delimited;
# read.csv2() uses a semicolon as its default field separator.
# stringsAsFactors = FALSE prevents character columns from being
# automatically converted into factors during import.
meta_data_df <- read.csv2(meta_data, stringsAsFactors = FALSE)

# Convert sex into a factor. This identifies sex as a categorical variable rather than continuous or ordinary character data.
meta_data_df$sex <- factor(meta_data_df$sex)

# Convert diagnosis into a factor. This allows diagnosis groups to be treated as categorical levels in the downstream DESeq2 analysis.
meta_data_df$diagnosis <- factor(meta_data_df$diagnosis)

# Assign GEO sample accession identifiers as metadata row names. These GSM identifiers correspond to the sample identifiers used as column names in the gene count matrix.
rownames(meta_data_df) <- meta_data_df$GEO_Accession..exp.

# Remove the GEO accession column after transferring its values to the metadata row names.
meta_data_df$GEO_Accession..exp. <- NULL

# -------------------------------------------------------------- Step 2: Matching Count Data to Metadata ---------------------------------------------------------------
# Extract the sample identifiers from the metadata row names.
# These identifiers will be used to arrange the count matrix columns in the same order as the metadata rows.
ordered_columns <- rownames(meta_data_df)

# Identify metadata samples that do not have a corresponding column in the gene count matrix.
# setdiff() returns identifiers present in the metadata but absent from the count matrix.
missing_count_samples <- setdiff(ordered_columns, colnames(count_df))

# Stop execution if any metadata samples are missing from the count matrix.
# This prevents the analysis from proceeding with unmatched sample information.
if (length(missing_count_samples) > 0L) {
  stop(
    "Metadata samples are missing from the count matrix: ",
    paste(missing_count_samples, collapse = ", ")
  )
}

# Identify count matrix columns that do not have corresponding entries in the metadata.
# These samples cannot be included in the analysis because they lack matching sample information.
extra_count_columns <- setdiff(colnames(count_df), ordered_columns)

# Issue a warning if additional count matrix columns are present. These columns will be excluded when the count matrix is reordered.
if (length(extra_count_columns) > 0L) {
  warning(
    "Count columns not present in metadata will be excluded: ",
    paste(extra_count_columns, collapse = ", ")
  )
}

# Reorder the count matrix columns to match the metadata row order.
# In R, matrix indexing follows the format [rows, columns].
# Leaving the row position blank retains all genes, while ordered_columns specifies the required sample column order.
# drop = FALSE preserves the matrix/data-frame structure, even if only one sample column is retained.
count_df <- count_df[, ordered_columns, drop = FALSE]

# Verify that the count matrix column names and metadata row names contain identical sample identifiers in exactly the same order.
# identical() returns TRUE only when both sequences match exactly. This confirms that each sample's gene counts correspond to its correct metadata information.
identical(colnames(count_df), rownames(meta_data_df))

# -------------------------------------------------------------- Step3A Define the design formula ---------------------------------------------------------------
# Inspect the age column to examine how the data was imported.
# AGE was initially imported as character data rather than numeric.
summary(meta_data_df$AGE)

# Identify the unique values present in the age column.
# This helps detect unusual entries, missing-value labels or non-numeric values.
unique(meta_data_df$AGE)

# Convert AGE from character to numeric.
# Age is a continuous numerical variable and must be stored as numeric for inclusion as a covariate in the DESeq2 design formula.
# Non-numeric entries, such as "not applicable", are converted to NA.
meta_data_df$AGE <- as.numeric(meta_data_df$AGE)

# Summarise age separately for each diagnostic group. This provides an overview of the age distribution within the Alzheimer's disease and control groups.
aggregate(AGE ~ diagnosis, data = meta_data_df, summary)

# -------------------------------------------------------------- Step3B The design formula ---------------------------------------------------------------
# Define the explanatory variables included in the DESeq2 model.
# AGE and sex are included as covariates to account for their potential associations with gene expression.
# Diagnosis is the primary variable of interest and the main comparison in the differential expression analysis.
design_formula <- ~ AGE + sex + diagnosis

# -------------------------------------------------------------- Step3C Exclude Samples with Missing Covariate Information ---------------------------------------------------------------
# Identify samples with missing information for AGE, sex or diagnosis. Complete information for all three variables is required because they are included in the design formula.

incomplete_samples <- rownames(meta_data_df)[
  is.na(meta_data_df$AGE) | is.na(meta_data_df$sex) | is.na(meta_data_df$diagnosis)
]

# Exclude samples with incomplete covariate information from the metadata.
meta_data_df <- meta_data_df[
  !rownames(meta_data_df) %in% incomplete_samples,
]

# Remove the corresponding sample columns from the count matrix. The count matrix and metadata must contain the same samples to ensure that each sample's counts are matched to its metadata.
count_df <- count_df[
  ,
  !colnames(count_df) %in% incomplete_samples
]

# Confirm that the count matrix column names and metadata row names remain identical and in the same order.
identical(colnames(count_df), rownames(meta_data_df))

# Check the updated dimensions of both datasets. The count matrix dimensions represent genes x samples. The metadata dimensions represent samples x metadata variables.
dim(count_df)
dim(meta_data_df)

# -------------------------------------------------------------- Step3D Finalise Metadata Variables for DESeq2 ---------------------------------------------------------------
# Remove unused factor levels following sample exclusion. This ensures that only diagnostic and sex categories represented in the retained dataset remain as factor levels.
meta_data_df$sex <- droplevels(meta_data_df$sex)
meta_data_df$diagnosis <- droplevels(meta_data_df$diagnosis)

# Set control as the reference diagnostic group. By default, R may arrange factor levels alphabetically. Explicitly setting control as the reference ensures that the
# differential expression comparison is interpreted relative to controls. Consequently, a positive log2 fold change for diagnosis indicates higher expression in the Alzheimer's disease group relative to controls.
meta_data_df$diagnosis <- relevel(
  meta_data_df$diagnosis,
  ref = "control"
)

# Display the metadata column names to inspect the available variables.
print(names(meta_data_df))

# Display the variables specified in the DESeq2 design formula.
print(all.vars(design_formula))

# Identify any design variables that are not present in the metadata. setdiff() returns variables included in the design formula but absent from the metadata column names.
missing_design_columns <- setdiff(all.vars(design_formula), names(meta_data_df))
print(missing_design_columns)

# Stop execution if any explanatory variable required by the design formula is missing from the metadata.
if (length(missing_design_columns) > 0L) {
  stop(
    "Design variable(s) missing from metadata: ",
    paste(missing_design_columns, collapse = ", ")
  )
}

# Construct the DESeqDataSet object using the filtered count matrix, corresponding sample metadata and specified design formula.
# This object provides the input structure required for DESeq2 analysis.
dds <- DESeqDataSetFromMatrix(
  countData = count_df, # Raw gene-level counts arranged as genes x samples
  colData = meta_data_df, # Sample metadata, including age, sex and diagnosis
  design = design_formula # Model formula specifying the explanatory variables
)

# Inspect the factor levels for sex in the constructed DESeqDataSet.
levels(colData(dds)$sex)

# Generate the model matrix corresponding to the specified explanatory variables. The model matrix represents how the covariates and factor levels are encoded for the statistical model.
mm <- model.matrix(~ AGE + sex + diagnosis, data = as.data.frame(colData(dds)))

# Determine the rank of the model matrix. The rank represents the number of linearly independent columns.
qr(mm)$rank

# Determine the total number of columns in the model matrix.
ncol(mm)

# Confirm that the model matrix has full column rank.
# Full rank indicates that the model matrix columns are linearly independent, allowing the specified model coefficients to be estimated.
# Execution stops if the model matrix is not full rank.
stopifnot(qr(mm)$rank == ncol(mm))

# -------------------------------------------------------------- Step 4 Filter Genes with Very Low Counts ---------------------------------------------------------------
# Retain genes with at least 10 raw counts in at least 70 samples.
# This is a per-gene sample-count threshold rather than a total-count threshold.

# Record the number of genes present before filtering.
genes_before <- nrow(dds)

# Apply the low-count filter. A gene is retained only if its raw count is at least 10 in 70 or more samples.
keep <- rowSums(counts(dds) >= 10) >= 70
dds <- dds[keep, ]

# Record the number of genes remaining after filtering.
genes_after <- nrow(dds)

# Calculate the number of genes removed during filtering.
genes_removed <- genes_before - genes_after

# Display the gene counts before and after filtering, together with the total number of genes removed.
genes_before
genes_after
genes_removed

# Low-count filtering was performed by retaining genes with at least
# 10 raw counts in at least 70 samples.
# This removed 18,158 genes, retaining 21,218 genes.
# The purpose of this filtering step was to remove genes with very limited count evidence before downstream differential expression analysis.

# -------------------------------------------------------------- Step 5 Normalization Using Size Factors ---------------------------------------------------------------
# Estimate a size factor for each sample to account for differences in sequencing depth and library composition.
# DESeq2 estimates size factors using the median-of-ratios method, which calculates scaling factors based on the relative gene counts across samples.
# The estimated size factors are stored within the DESeqDataSet object.
dds <- DESeq(dds)

# Extract the estimated size factor for each sample.
# Each sample receives an individual scaling factor used during normalization.
# Values greater than 1 indicate a larger estimated library size relative to the reference, while values smaller than 1 indicate a smaller estimated library size.
sizeFactors(dds)

# Calculate the total raw counts for each sample.
# counts(dds) extracts the raw gene count matrix, while colSums() calculates the sum of gene counts within each sample column.
# These totals represent the raw counts remaining after low-count filtering, before normalization is applied.
colSums(counts(dds))

# Calculate the total normalized counts for each sample.
# normalized = TRUE instructs DESeq2 to divide each raw gene count by its corresponding sample-specific size factor.
# This provides an overview of count totals after accounting for differences in sequencing depth and library composition.
colSums(counts(dds, normalized = TRUE))

# Display the first six genes and their raw count values.
# This provides a preview of the original, unnormalized gene counts.
head(counts(dds))

# Display the first six genes and their normalized count values.
# Comparing the raw and normalized counts illustrates the effect of applying the estimated sample-specific size factors.
head(counts(dds, normalized = TRUE))

# Extract the normalized counts and retain them as a matrix for downstream calculations.
# Create a separate data frame for export to preserve the original numeric matrix.
normalized_count_matrix <- counts(dds, normalized = TRUE)

# Construct an export data frame containing the gene identifiers alongside the normalized counts for each sample.
# check.names = FALSE preserves the original sample column names.
normalized_count_export <- data.frame(
  entrez_gene_id = rownames(normalized_count_matrix),
  as.data.frame(normalized_count_matrix, check.names = FALSE),
  check.names = FALSE
)

# Export the normalized count data as a CSV file.
# row.names = FALSE prevents the gene identifiers from being written as an additional row-name column because they are already included in the entrez_gene_id column.
write.csv(
  normalized_count_export,
  file = file.path(outpath, "normalized_counts.csv"),
  row.names = FALSE
)

# Calculate the mean normalized count for each gene across all samples.
# rowMeans() calculates the average expression value across each gene's sample counts.
mean_normalized_count <- rowMeans(normalized_count_matrix)

# Calculate the variance of normalized counts for each gene across all samples.
# rowVars() calculates the variance across the sample values for each gene.
variance_normalized_count <- matrixStats::rowVars(normalized_count_matrix)

# Combine the gene identifiers, mean normalized counts and variances into a single data frame for inspection and visualisation.
mean_variance_data <- data.frame(
  entrez_gene_id = rownames(normalized_count_matrix),
  mean_normalized_count = mean_normalized_count,
  variance_normalized_count = variance_normalized_count
)

# Inspect the first six rows of the mean-variance summary data.
head(mean_variance_data)

# Generate a mean-versus-variance plot using normalized gene counts.
# Each point represents an individual gene, with its mean normalized count plotted against its variance across samples.
# The red diagonal line represents the Poisson reference, where variance equals mean.
# RNA-seq count data commonly exhibit overdispersion, where variance exceeds the mean.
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

# Save the mean-versus-variance plot as a PNG image.
ggsave(
  filename = file.path(outpath, "Mean_vs_Variance.png"),
  plot = mean_variance_plot,
  width = 8,
  height = 6,
  dpi = 150
)

# The mean-variance relationship is displayed on logarithmic axes.
# The red diagonal line represents the Poisson expectation (variance = mean).
# Genes positioned above this reference line exhibit variance greater than their mean, indicating overdispersion in the normalized count data.
# This supports the use of a negative binomial distribution for modelling
# RNA-seq count variability during differential expression analysis.

# -------------------------------------------------------------- Step 6 Estimate gene-wise dispersion ---------------------------------------------------------------
# The DESeq() function called in Step 5 has already performed dispersion estimation.
# This includes estimating gene-wise dispersions, fitting the mean-dispersion relationship and calculating moderated dispersion estimates.
# The following code visualises these estimated dispersions.

# Open a PNG graphics device to save the dispersion estimates plot.
png(glue("{outpath}/Dispersion_estimates_plots.png"),
    width = 800, height = 600)

# Visualise the gene-wise dispersion estimates, fitted mean-dispersion trend and final moderated dispersion estimates.
plotDispEsts(dds)

# Close the graphics device to complete and save the plot.
dev.off()

# Gene-wise dispersion estimates were obtained during DESeq2 model fitting.
# A mean-dispersion relationship was fitted across genes, followed by maximum a posteriori (MAP) estimation to moderate gene-wise dispersion estimates towards the fitted trend.
# The dispersion plot demonstrated a decreasing trend in dispersion with increasing mean normalized expression, with the final estimates generally moderated towards the fitted curve.

# Apply the variance stabilizing transformation (VST) to the filtered and normalized DESeq2 dataset.
# VST reduces the dependence of expression variance on the mean expression level, making transformed values more suitable for exploratory analyses
# such as principal component analysis (PCA), clustering and heatmaps. blind = FALSE allows the transformation to use the experimental design
# when estimating the dispersion trend. The transformed data are stored in a new object called 'vsd', leaving the original DESeq2 object 'dds' unchanged.
vsd <- vst(dds, blind = FALSE)

# Extract the transformed gene expression matrix from the VST object.
# Rows represent genes and columns represent individual samples.
vsd_matrix <- assay(vsd)

# Inspect the dimensions of the transformed expression matrix.
# The output represents the number of retained genes and the number of samples.
dim(vsd_matrix)

# Display the first five genes and first five samples to inspect the transformed expression values.
vsd_matrix[1:5, 1:5]

# Convert the transformed expression matrix into a data frame.
# Add the gene identifiers as a separate column to retain gene identity when working with or exporting the transformed expression data.
vsd_df <- as.data.frame(vsd_matrix)
vsd_df$GeneID <- rownames(vsd_df)

# Export the variance-stabilized expression matrix as a tab-separated file.
# This transformed dataset can subsequently be used during exploratory analysis and machine-learning data preparation.
write.table(
  vsd_matrix,
  file = glue("{outpath}/VST_transformed_counts.tsv"),
  sep = "\t",
  quote = FALSE,
  col.names = NA
)
# -------------------------------------------------------------- Step 7 Exploratory plots ---------------------------------------------------------------
# 7.1 PCA: diagnosis is colour and sex is point shape

# Perform principal component analysis (PCA) using the variance-stabilised expression data.
# intgroup specifies the sample metadata variables to be included in the returned PCA data.
# returnData = TRUE returns the PCA coordinates and associated sample information for use in custom ggplot visualisation.
pca_data <- plotPCA(
  vsd,
  intgroup = c("diagnosis", "sex"),
  returnData = TRUE
)

# Extract the percentage of total variance explained by each principal component.
# The percentVar attribute contains the proportion of variance explained by each component; multiplying by 100 converts these values into percentages.
# round() rounds the percentages to the nearest whole number.
percent_variance <- round(100 * attr(pca_data, "percentVar"))

# Construct the PCA scatter plot. PC1 and PC2 represent the first two principal components.
# Samples are coloured according to diagnosis and distinguished by point shape according to sex.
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

# Save the PCA plot as a PNG image.
ggsave(
  filename = file.path(outpath, "PCA_plot_diagnosis.png"),
  plot = pca_plot,
  width = 8,
  height = 6,
  dpi = 150
)

# 7.2 Sample-to-sample Pearson correlation heatmap
# Extract the diagnosis information for each sample in the same order as the columns of the variance-stabilized expression matrix.
# This annotation will be used to identify the diagnostic groups in the sample-to-sample correlation heatmap.
sample_diagnosis <- as.character(
  colData(dds)[colnames(vsd_matrix), "diagnosis"]
)

# Generate an ordering of samples based on diagnosis.
# Controls are placed first, followed by Alzheimer's disease samples.
# factor() explicitly specifies the desired diagnostic group order.
sample_order <- order(
  factor(
    sample_diagnosis,
    levels = c("control", "Alzheimer's disease")
  )
)

# Apply the calculated sample order to the expression matrix column names.
ordered_samples <- colnames(vsd_matrix)[sample_order]

# Calculate the number of control samples.
# This value is used to insert a visual separation between the control and Alzheimer's disease groups in the heatmap.
control_n <- sum(sample_diagnosis == "control")


# Extract diagnosis information from the metadata for sample annotation.
# drop = FALSE preserves the data frame structure when selecting a single column.
annotation_col <- meta_data_df[, "diagnosis", drop = FALSE]

# Reorder the annotation data to match the sample order in the VST matrix.
annotation_col <- annotation_col[colnames(vsd_matrix), , drop = FALSE]

# Verify that the annotation row names correspond exactly to the VST matrix column names and are in the same order.
stopifnot(identical(rownames(annotation_col), colnames(vsd_matrix)))

# Define the colours used to represent each diagnostic group in the heatmap annotation bars.
annotation_colors <- list(
  diagnosis = c(
    "control" = "#33A02C",
    "Alzheimer's disease" = "#6A3D9A"
  )
)

# Calculate pairwise Pearson correlation coefficients between all samples.
# Each correlation is calculated using the variance-stabilized expression profiles of two samples across the retained genes.
# The resulting matrix describes the similarity of gene expression patterns between every pair of samples.
correlation_matrix <- cor(vsd_matrix, method = "pearson")

# Reorder the sample annotations to match the correlation matrix dimensions.
annotation_col <- annotation_col[colnames(correlation_matrix), , drop = FALSE]

# Confirm that the annotation rows and correlation matrix columns contain identical sample identifiers in the same order.
stopifnot(identical(rownames(annotation_col), colnames(correlation_matrix)))

# Reorder the rows and columns of the correlation matrix according to diagnosis.
# This places controls first and Alzheimer's disease samples second, allowing the diagnostic groups to be visually distinguished.
correlation_matrix_ordered <- correlation_matrix[
  ordered_samples,
  ordered_samples
]

# Reorder the column annotations to match the reordered correlation matrix.
# The same diagnosis annotations are used for both rows and columns because the matrix represents pairwise sample correlations.
annotation_col_ordered <- annotation_col[ordered_samples, , drop = FALSE]
annotation_row_ordered <- annotation_col_ordered

# Open a PNG graphics device to save the sample correlation heatmap.
png(
  filename = file.path(outpath, "Correlation_Heatmap.png"),
  width = 1000,
  height = 900
)

# Generate the sample-to-sample Pearson correlation heatmap.
# Each cell represents the Pearson correlation coefficient between a pair of samples.
# Row and column clustering are disabled to preserve the predefined diagnostic group ordering.
# gaps_row and gaps_col insert visual separators after the control samples.
# Sample identifiers are hidden to improve the overall presentation.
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

# Close the graphics device to complete and save the heatmap.
dev.off()

# 7.3 Heatmap of the 100 most variable genes
# Define a function to calculate row-wise z-scores for gene expression values.
# Each gene is standardised independently by subtracting its mean expression across samples and dividing by its standard deviation.
# This allows relative expression patterns to be compared across samples for each gene, rather than comparing absolute expression levels between genes.
# Genes with zero variance produce undefined z-scores; these are replaced with zero.
zscore_rows <- function(x) {
  z <- sweep(x, 1, rowMeans(x), FUN = "-")
  z <- sweep(z, 1, matrixStats::rowSds(x), FUN = "/")
  z[!is.finite(z)] <- 0
  z
}

# Calculate the expression variance of each gene across all samples.
# Genes with higher variance exhibit greater variability in their variance-stabilised expression values across the dataset.
gene_variances <- matrixStats::rowVars(vsd_matrix)

# Assign gene identifiers as names to the corresponding variance values.
# This allows the selected variance values to be linked back to their genes.
names(gene_variances) <- rownames(vsd_matrix)

# Determine how many genes will be selected for the heatmap.
# A maximum of 100 genes is selected, or fewer if fewer genes are available.
number_top_variable <- min(100L, length(gene_variances))

# Rank genes according to their expression variance and select the genes with the highest variance.
# These genes are selected based on variability, not differential expression significance.
top_variable_ids <- names(
  sort(gene_variances, decreasing = TRUE)
)[seq_len(number_top_variable)]

# Extract the expression values for the selected variable genes and calculate row-wise z-scores for heatmap visualisation.
z_top_variable <- zscore_rows(
  vsd_matrix[top_variable_ids, , drop = FALSE]
)

# Restrict z-score values to the range of -3 to +3.
# This limits the influence of extreme values on the heatmap colour scale while retaining the relative expression patterns.
z_top_variable <- pmin(pmax(z_top_variable, -3), 3)

# Reorder the selected gene expression matrix according to diagnosis.
# Controls are placed first, followed by Alzheimer's disease samples.
z_top_variable_ordered <- z_top_variable[
  ,
  ordered_samples,
  drop = FALSE
]

# Open a PNG graphics device to save the top variable genes heatmap.
png(
  filename = file.path(outpath, "Top100_Variable_Genes_Heatmap.png"),
  width = 1400,
  height = 900
)

# Generate a heatmap displaying the 100 most variable genes.
# Rows represent genes and columns represent individual samples.
# Row clustering groups genes with similar expression patterns.
# Column clustering is disabled to preserve the predefined diagnostic group order.
# The column annotations identify the diagnosis of each sample.
# A visual gap separates the control and Alzheimer's disease samples.
# The heatmap displays row-wise z-scores rather than absolute expression values.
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

# Close the graphics device to complete and save the heatmap.
dev.off()

# -------------------------------------------------------------- Step 8 Differential expression and gene-symbol annotation---------------------------------------------------------------
# Define the differential expression comparison between Alzheimer's disease and control samples.
# Control is the reference diagnostic group; therefore, positive log2 fold changes indicate higher expression in Alzheimer's disease, while negative values indicate lower expression relative to controls.
contrast <- c("diagnosis", "Alzheimer's disease", "control")

# Extract the differential expression results using the specified contrast.
# pAdjustMethod = "BH" applies the Benjamini-Hochberg procedure to control the false discovery rate (FDR) when adjusting for multiple hypothesis testing.
# alpha = 0.05 specifies the adjusted p-value threshold used by DESeq2 when identifying statistically significant results.
# These results contain the original, unshrunken log2 fold-change estimates.
results_unshrunken <- results(
  dds,
  contrast = contrast,
  pAdjustMethod = "BH",
  alpha = 0.05
)

# Apply adaptive shrinkage to the estimated log2 fold changes.
# The ashr method provides more stable fold-change estimates, particularly for genes with less precise estimates or low information.
# The shrunken estimates are stored separately, preserving the original unshrunken DESeq2 log2 fold changes.
results_shrunken <- lfcShrink(
  dds,
  contrast = contrast,
  res = results_unshrunken,
  type = "ashr"
)

# Define a function to map Entrez Gene identifiers to their corresponding gene symbols using the installed Bioconductor human annotation database.
# A gene symbol is assigned only when exactly one unique symbol is returned.
# Unmapped and ambiguously mapped identifiers receive an NA gene symbol and an explicit mapping status.
# No replacement identifiers or symbols are inferred or assigned.
# Final gene nomenclature can be checked against the current HGNC approved-symbol dataset.
annotate_entrez_ids <- function(entrez_ids) {

# Convert the supplied Entrez Gene identifiers to character format.
entrez_ids <- as.character(entrez_ids)

# Identify unique, non-missing and non-empty identifiers for annotation lookup.
# This avoids unnecessary repeated queries for the same Entrez Gene ID.
keys_to_lookup <- unique(entrez_ids[!is.na(entrez_ids) & nzchar(entrez_ids)])

# Retrieve gene-symbol annotations for the specified Entrez Gene identifiers.
# AnnotationDbi::select() queries the org.Hs.eg.db database using ENTREZID as the key type and returns the corresponding SYMBOL annotations.
annotation <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = keys_to_lookup,
  keytype = "ENTREZID",
  columns = "SYMBOL"
)

# Retain only annotation records containing valid, non-empty gene symbols.
# Keep the Entrez Gene ID and corresponding gene symbol columns.
annotation <- annotation[
  !is.na(annotation$SYMBOL) & nzchar(annotation$SYMBOL),
  c("ENTREZID", "SYMBOL"),
  drop = FALSE
]

# Group the retrieved gene symbols according to their Entrez Gene identifiers.
# This allows each identifier to be evaluated for unique, ambiguous or missing symbol mappings.
symbols_by_id <- split(
  as.character(annotation$SYMBOL),
  as.character(annotation$ENTREZID)
)

# Retrieve the candidate gene symbols associated with each original identifier.
# Duplicate symbols are removed, and only valid non-empty symbols are retained.
candidate_symbols <- lapply(entrez_ids, function(id) {
  candidates <- symbols_by_id[[id]]
  if (is.null(candidates)) {
    return(character())
  }
  sort(unique(candidates[!is.na(candidates) & nzchar(candidates)]))
})

# Assign a mapping status to each Entrez Gene identifier.
# "unmapped" indicates that no valid gene symbol was retrieved.
# "mapped" indicates that exactly one unique gene symbol was retrieved.
# "ambiguous" indicates that multiple unique gene symbols were retrieved.
mapping_status <- vapply(candidate_symbols, function(candidates) {
  if (length(candidates) == 0L) {
    "unmapped"
  } else if (length(candidates) == 1L) {
    "mapped"
  } else {
    "ambiguous"
  }
}, character(1))

# Assign a gene symbol only when exactly one unique candidate is available.
# Identifiers with zero or multiple candidate symbols receive NA.
gene_symbol <- vapply(candidate_symbols, function(candidates) {
  if (length(candidates) == 1L) candidates[[1]] else NA_character_
}, character(1))

# Construct and return a data frame containing the gene symbol,
# original Entrez Gene identifier and corresponding mapping status.
data.frame(
  gene_symbol = gene_symbol,
  entrez_gene_id = entrez_ids,
  mapping_status = mapping_status,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
}
# Convert the unshrunken DESeq2 results into a data frame for annotation and subsequent filtering, visualisation and export.
results_df <- as.data.frame(results_unshrunken)

# Add the shrunken log2 fold-change estimates as a separate column.
# This preserves both the original unshrunken estimates and the adaptive-shrinkage estimates in the results table.
results_df$lfcShrink <- results_shrunken$log2FoldChange

# Map the Entrez Gene identifiers to gene symbols and retrieve the corresponding mapping status.
gene_annotation <- annotate_entrez_ids(rownames(results_df))

# Add the annotated gene symbols to the differential expression results.
results_df$gene_symbol <- gene_annotation$gene_symbol

# Retain the original Entrez Gene identifiers as an explicit column.
results_df$entrez_gene_id <- gene_annotation$entrez_gene_id

# Add the annotation mapping status for each gene.
results_df$mapping_status <- gene_annotation$mapping_status

# Reorganise the results table so that the gene annotation fields appear first, followed by all remaining DESeq2 result columns.
# This retains the complete set of differential expression statistics while making gene identification information easier to access.
result_columns <- c(
  "gene_symbol",
  "entrez_gene_id",
  "mapping_status",
  setdiff(names(results_df), c("gene_symbol", "entrez_gene_id", "mapping_status"))
)
results_df <- results_df[, result_columns, drop = FALSE]

# Classify genes according to the predefined significance criteria.
# A gene is classified as significant only when both conditions are met: adjusted p-value (padj) < 0.05 and absolute unshrunken log2 fold change > 1.
# Genes with missing adjusted p-values are not classified as significant.
results_df$significant <- ifelse(
  !is.na(results_df$padj) &
    results_df$padj < 0.05 &
    abs(results_df$log2FoldChange) > 1,
  "Yes",
  "No"
)

# Display a summary of the unshrunken differential expression results.
message("Differential-expression summary:")
print(summary(results_unshrunken))

# Display the number of genes in each gene-symbol mapping category.
# This provides an overview of successfully mapped, unmapped and ambiguously mapped Entrez Gene identifiers.
message("Gene-symbol mapping status:")
print(table(results_df$mapping_status, useNA = "ifany"))

# Export the complete differential expression results table.
# The table includes gene symbols, original Entrez Gene identifiers, mapping status, unshrunken and shrunken fold changes, statistical results and significance classifications.
# Explicit gene identifier columns ensure that gene identities are retained.
# na = "" exports missing values as blank cells.
write.csv(
  results_df,
  file = file.path(outpath, "DESeq2_results_all.csv"),
  row.names = FALSE,
  na = ""
)

# Extract genes meeting both predefined significance criteria.
# Genes that do not meet both criteria are excluded from this table.
results_significant <- results_df[
  results_df$significant == "Yes",
  ,
  drop = FALSE
]

# Sort significant genes by adjusted p-value in ascending order.
# Where adjusted p-values are equal, genes are ordered by decreasing absolute unshrunken log2 fold change.
# This ordering is also used to select the top 10 genes for the heatmap.
results_significant <- results_significant[
  order(
    results_significant$padj,
    -abs(results_significant$log2FoldChange)
  ),
  ,
  drop = FALSE
]

# Export the filtered and ordered significant differential expression results.
write.csv(
  results_significant,
  file = file.path(outpath, "DESeq2_results_significant.csv"),
  row.names = FALSE,
  na = ""
)

# -------------------------------------------------------------- Step 9 Gene-to-gene correlation analysis ---------------------------------------------------------------
# Use the existing VST matrix to calculate Pearson correlations between the expression profiles of all significant DEGs.
# Obtain diagnosis information for the samples in the VST matrix.
# Reorder metadata to match the VST matrix sample columns.
gene_correlation_diagnosis <- meta_data_df[
  colnames(vsd_matrix),
  "diagnosis"
]

# Explicitly assign sample IDs as names to the diagnosis vector.
names(gene_correlation_diagnosis) <- colnames(vsd_matrix)

# Verify that all VST samples have corresponding metadata.
stopifnot(
  all(colnames(vsd_matrix) %in% rownames(meta_data_df))
)

# Confirm that diagnosis information is aligned with the VST matrix.
stopifnot(
  identical(names(gene_correlation_diagnosis), colnames(vsd_matrix))
)

# Inspect diagnostic group counts.
print(table(gene_correlation_diagnosis, useNA = "ifany"))

# Extract the Entrez Gene identifiers used as row names in the VST matrix.
gene_correlation_ids <- as.character(results_significant$entrez_gene_id)

# Check that every significant DEG has one non-missing, non-empty, unique identifier.
if (
  length(gene_correlation_ids) != nrow(results_significant) ||
    anyNA(gene_correlation_ids) ||
    any(!nzchar(gene_correlation_ids))
) {
  stop("Each significant DEG must have a non-missing Entrez Gene identifier.")
}
if (anyDuplicated(gene_correlation_ids)) {
  stop("Duplicate Entrez Gene identifiers were found among the significant DEGs.")
}

# Confirm that every significant DEG is present in the existing VST expression matrix.
missing_gene_correlation_ids <- setdiff(
  gene_correlation_ids,
  rownames(vsd_matrix)
)
if (length(missing_gene_correlation_ids) > 0L) {
  stop(
    "Significant DEG identifiers missing from vsd_matrix: ",
    paste(missing_gene_correlation_ids, collapse = ", ")
  )
}

# Extract all significant DEG expression profiles while retaining the sample columns and gene rows.
gene_correlation_expression <- vsd_matrix[
  gene_correlation_ids,
  ,
  drop = FALSE
]

# Confirm that there are enough samples and that the expression values support finite Pearson correlations.
if (ncol(gene_correlation_expression) < 3L) {
  stop("At least three samples are required for the gene-to-gene correlation analysis.")
}
if (any(!is.finite(gene_correlation_expression))) {
  stop("The selected VST expression matrix contains missing or non-finite values.")
}
gene_expression_sd <- apply(gene_correlation_expression, 1L, stats::sd)
if (any(!is.finite(gene_expression_sd) | gene_expression_sd == 0)) {
  stop("At least one significant DEG has no finite expression variance across samples.")
}

# Calculate pairwise Pearson correlations between gene expression profiles across samples.
# Transposing the matrix makes genes the variables and samples the observations for cor().
gene_correlation_matrix <- stats::cor(
  t(gene_correlation_expression),
  method = "pearson"
)

# Verify the expected square matrix dimensions and finite correlation values.
if (
  !identical(
    dim(gene_correlation_matrix),
    c(length(gene_correlation_ids), length(gene_correlation_ids))
  ) ||
    any(!is.finite(gene_correlation_matrix))
) {
  stop("The gene correlation matrix has unexpected dimensions or non-finite values.")
}

# Label each matrix row and column with the gene symbol, when uniquely mapped, and its Entrez Gene ID.
# Entrez Gene IDs are retained in every label so that genes remain identifiable when symbols are unavailable.
gene_correlation_labels <- ifelse(
  results_significant$mapping_status == "mapped" &
    !is.na(results_significant$gene_symbol) &
    nzchar(results_significant$gene_symbol),
  paste0(results_significant$gene_symbol, " (", gene_correlation_ids, ")"),
  paste0("Entrez ", gene_correlation_ids)
)
dimnames(gene_correlation_matrix) <- list(
  gene_correlation_labels,
  gene_correlation_labels
)

# Export the full Pearson correlation matrix as a CSV file.
write.csv(
  gene_correlation_matrix,
  file = file.path(outpath, "Significant_DEGs_Gene_Correlation_Matrix.csv"),
  row.names = TRUE,
  na = ""
)

# Cluster genes using correlation distance (1 - Pearson r) and average linkage.
# The same tree is used for rows and columns because this is a symmetric gene-by-gene matrix.
gene_correlation_distance <- stats::as.dist(1 - gene_correlation_matrix)
gene_correlation_tree <- stats::hclust(
  gene_correlation_distance,
  method = "average"
)

# Save the clustered gene-to-gene correlation heatmap as a PNG image.
png(
  filename = file.path(outpath, "Significant_DEGs_Gene_Correlation_Heatmap.png"),
  width = 3000,
  height = 3000,
  res = 300
)

# Rows and columns represent significant DEGs; colours show Pearson correlation coefficients from -1 to +1.
# Gene labels include Entrez Gene IDs. Both axes retain the average-linkage clustered order, while the dendrograms are hidden to reduce visual clutter.
pheatmap(
  gene_correlation_matrix,
  color = grDevices::colorRampPalette(
    c("#2166AC", "#F7F7F7", "#B2182B")
  )(100),
  breaks = seq(-1, 1, length.out = 101L),
  cluster_rows = gene_correlation_tree,
  cluster_cols = gene_correlation_tree,
  treeheight_row = 0,
  treeheight_col = 0,
  clustering_method = "average",
  border_color = NA,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize = 6,
  fontsize_row = 4,
  fontsize_col = 4,
  angle_col = 90,
  main = "Pearson correlation among significant DEGs"
)

# Close the graphics device to complete and save the heatmap.
dev.off()

message(
  "Gene-to-gene correlation matrix: ",
  nrow(gene_correlation_matrix), " DEGs x ",
  ncol(gene_correlation_matrix), " DEGs across ",
  ncol(gene_correlation_expression), " samples."
)


# Obtain the diagnosis information for the samples in the VST matrix.
# Reorder the metadata to match the VST matrix sample columns exactly.

# Define the two diagnostic groups.
diagnostic_groups <- c("control", "Alzheimer's disease")

# Calculate and save a separate correlation matrix and heatmap for each group.
for (group in diagnostic_groups) {

  # Identify the samples belonging to the current diagnostic group.
  group_samples <- names(gene_correlation_diagnosis)[
    gene_correlation_diagnosis == group
  ]

  # Extract expression values for the same significant DEGs,
  # restricted to samples belonging to the current group.
  group_expression <- gene_correlation_expression[
    ,
    group_samples,
    drop = FALSE
  ]

  # Check that sufficient samples are available.
  if (ncol(group_expression) < 3L) {
    stop("Insufficient samples for correlation analysis in: ", group)
  }

  # Calculate Pearson correlations between the 148 significant DEGs.
  group_correlation_matrix <- stats::cor(
    t(group_expression),
    method = "pearson"
  )

  # Retain the same gene labels used in the combined heatmap.
  dimnames(group_correlation_matrix) <- list(
    gene_correlation_labels,
    gene_correlation_labels
  )

  # Cluster genes using correlation distance and average linkage.
  group_correlation_distance <- stats::as.dist(
    1 - group_correlation_matrix
  )

  group_correlation_tree <- stats::hclust(
    group_correlation_distance,
    method = "average"
  )

  # Create a filename-safe group label.
  group_filename <- if (group == "control") {
    "Control"
  } else {
    "Alzheimers_Disease"
  }

  # Export the group-specific correlation matrix.
  write.csv(
    group_correlation_matrix,
    file = file.path(
      outpath,
      paste0(group_filename, "_Significant_DEGs_Correlation_Matrix.csv")
    ),
    row.names = TRUE,
    na = ""
  )

  # Save the group-specific correlation heatmap.
  png(
    filename = file.path(
      outpath,
      paste0(group_filename, "_Significant_DEGs_Correlation_Heatmap.png")
    ),
    width = 3000,
    height = 3000,
    res = 300
  )

  pheatmap(
    group_correlation_matrix,
    color = grDevices::colorRampPalette(
      c("#2166AC", "#F7F7F7", "#B2182B")
    )(100),
    breaks = seq(-1, 1, length.out = 101L),
    cluster_rows = group_correlation_tree,
    cluster_cols = group_correlation_tree,
    treeheight_row = 0,
    treeheight_col = 0,
    clustering_method = "average",
    border_color = NA,
    show_rownames = TRUE,
    show_colnames = TRUE,
    fontsize = 6,
    fontsize_row = 4,
    fontsize_col = 4,
    angle_col = 90,
    main = paste(
      "Pearson correlation among significant DEGs:",
      group
    )
  )

  dev.off()

  message(
    group, ": ",
    nrow(group_correlation_matrix), " DEGs across ",
    ncol(group_expression), " samples."
  )
}

# -------------------------------------------------------------- Step 10 Differential-expression plots---------------------------------------------------------------
# 10.1 MA plot of shrunken fold changes
# Open a PNG graphics device to save the MA plot.
png(
  filename = file.path(outpath, "MA_plot.png"),
  width = 800,
  height = 600
)

# Generate an MA plot using the shrunken log2 fold-change estimates.
# The x-axis represents the mean of normalized counts, while the y-axis represents the shrunken log2 fold change.
# alpha = 0.05 specifies the adjusted p-value threshold for highlighting statistically significant genes.
# ylim restricts the displayed log2 fold-change range to -2 and +2.
plotMA(results_shrunken, alpha = 0.05, ylim = c(-2, 2))

# Close the graphics device to complete and save the MA plot.
dev.off()

# 10.2 Volcano plot. Use adjusted p-values and the same significance labels as the exported results table.
# Retain genes with available adjusted p-values for volcano plot visualisation.
# Genes with missing adjusted p-values cannot be positioned meaningfully on the adjusted p-value axis and are therefore excluded.
volcano_data <- results_df[!is.na(results_df$padj), , drop = FALSE]

# Calculate the negative base-10 logarithm of the adjusted p-values.
# This transformation makes smaller adjusted p-values appear higher on the volcano plot, making stronger statistical evidence easier to visualise.
# pmax() prevents taking the logarithm of zero by imposing the smallest positive floating-point value as a lower limit.
volcano_data$minus_log10_padj <- -log10(
  pmax(volcano_data$padj, .Machine$double.xmin)
)

# Construct the volcano plot.
# The x-axis represents the unshrunken log2 fold change, while the y-axis represents the negative log10-transformed adjusted p-value.
# Points are coloured according to the significance classification already assigned in the complete results table.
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

# Save the volcano plot as a PNG image.
ggsave(
  filename = file.path(outpath, "Volcano_plot.png"),
  plot = volcano_plot,
  width = 8,
  height = 6,
  dpi = 150
)

# 10.3 Heatmap of up to 10 significant genes. The label includes the Entrez ID even when a symbol is available, so the identifier is never lost.
# Unmapped genes remain labelled by Entrez ID.
# Generate the top significant genes heatmap only when at least one gene meets both predefined significance criteria.
if (nrow(results_significant) > 0L) {

# Select up to 10 significant genes from the ordered results table.
# Genes are selected according to adjusted p-value, followed by absolute unshrunken log2 fold change.
  top_significant <- head(results_significant, 10L)

# Extract the original Entrez Gene identifiers for the selected genes.
  top_significant_ids <- top_significant$entrez_gene_id

# Extract the corresponding variance-stabilized expression values from the VST matrix.
  top_significant_matrix <- vsd_matrix[
    top_significant_ids,
    ,
    drop = FALSE
  ]

  # Calculate row-wise z-scores to standardise the expression values of each selected gene across samples.
  z_top_significant <- zscore_rows(top_significant_matrix)

# Restrict z-score values to the range of -3 to +3 to limit the influence of extreme values on the heatmap colour scale.
  z_top_significant <- pmin(pmax(z_top_significant, -3), 3)

# Determine the display label for each selected gene. Successfully mapped genes are labelled using their gene symbols. Unmapped or ambiguously mapped genes retain their Entrez Gene identifiers.
  symbol_or_id <- ifelse(
    top_significant$mapping_status == "mapped",
    top_significant$gene_symbol,
    top_significant$entrez_gene_id
  )

# Construct row labels containing the selected gene symbol or Entrez ID, together with the original Entrez Gene identifier.
# This ensures that the original identifier remains visible even when a gene symbol is available.
  rownames(z_top_significant) <- paste0(
    symbol_or_id,
    " (Entrez ",
    top_significant$entrez_gene_id,
    ")"
  )

# Export the row-wise z-scores for the selected significant genes. This provides a separate record of the transformed expression values used to generate the heatmap.
  write.csv(
    as.data.frame(z_top_significant, check.names = FALSE),
    file = file.path(outpath, "Top10_significant_Genes_Zscores.csv"),
    row.names = TRUE
  )

# Reorder samples according to diagnosis. Controls are placed first, followed by Alzheimer's disease samples.
  z_top_significant_ordered <- z_top_significant[
    ,
    ordered_samples,
    drop = FALSE
  ]

# Open a PNG graphics device to save the top significant genes heatmap.
  png(
    filename = file.path(outpath, "Top10_significant_Genes_Heatmap.png"),
    width = 1400,
    height = 600
  )

# Generate a heatmap displaying the expression patterns of up to 10 significant genes across all samples.
# Rows represent selected genes and columns represent individual samples.Row clustering groups genes with similar expression patterns.
# Column clustering is disabled to preserve the predefined diagnostic order. Row-wise z-scores are displayed rather than absolute expression values.
# Diagnosis annotations identify the diagnostic group of each sample. A visual gap separates the control and Alzheimer's disease samples.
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

# Close the graphics device to complete and save the heatmap.
  dev.off()

} else {

# Issue a warning if no genes meet both significance criteria. In this situation, the top significant genes heatmap cannot be generated.
  warning(
    "No genes met both significance criteria; the top-10 heatmap was not created."
  )
}

# -------------------------------------------------------------- Step 11 Record software versions---------------------------------------------------------------
# Capture the R session information, including the R version, operating system details and versions of loaded packages.
# Saving this information supports reproducibility by documenting the software environment used to perform the analysis.
capture.output(
  sessionInfo(),
  file = file.path(outpath, "sessionInfo.txt")
)

# Display a completion message and the directory containing the analysis outputs.
message("Analysis script finished. Results were written to: ", outpath)
