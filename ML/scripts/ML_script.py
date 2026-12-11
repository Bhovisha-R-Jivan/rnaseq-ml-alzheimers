
# MACHINE LEARNING PIPELINE
# Alzheimer's Disease Classification Using DEGs and Variable Genes
# Dataset: GSE125583
# Expression data: VST-transformed gene expression matrix
# Feature sets: V1 = 148 DEGs; V2 = top 500 variable VST genes
# Classification: Alzheimer's disease vs neurologically normal controls
# IMPORTANT METHODOLOGICAL NOTE:
# V1 uses DEGs selected from the full cohort before splitting, so V1 remains exploratory.
# V2 ranks variable genes using training samples only, without diagnosis labels.
# The VST matrix itself was produced for the full cohort, so V2 also has a limitation.
# Both versions include age as a numeric predictor and sex as a categorical predictor.
# Diagnosis remains the classification target.
# New ML outputs are written directly under ML/v1 and ML/v2.
# Each version folder contains its own tables, figures, and saved models.

#------------------------------------------------------------------------------ STEP 1: IMPORT LIBRARIES ------------------------------------------------------------------------------

# Data manipulation and numerical operations
import pandas as pd
import numpy as np

# File and directory management
from pathlib import Path

# Model persistence: saving and loading trained machine learning models
import joblib

# Data visualisation
import matplotlib.pyplot as plt

# Machine learning: data splitting
from sklearn.model_selection import train_test_split

# Machine learning: preprocessing and pipelines
from sklearn.compose import ColumnTransformer
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import OneHotEncoder, StandardScaler
from sklearn.pipeline import Pipeline

# Machine learning: classification algorithms
from sklearn.linear_model import LogisticRegression
from sklearn.svm import SVC
from sklearn.ensemble import RandomForestClassifier

# Machine learning: evaluation metrics and visualisation
from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    precision_score,
    recall_score,
    f1_score,
    roc_auc_score,
    confusion_matrix,
    classification_report,
    ConfusionMatrixDisplay,
    RocCurveDisplay
)

# Gradient boosting classifier
from xgboost import XGBClassifier

#------------------------------------------------------------------------------ STEP 2: DEFINE PROJECT DIRECTORIES ------------------------------------------------------------------------------

# Set the main project directory.
# Path() provides an operating-system-independent way of constructing paths.
PROJECT_DIR = Path(
    "/mnt/c/Users/Bhovisha/OneDrive/Desktop/rnaseq-ml-alzheimers/ML"
)

# Define directories for input and processed data.
RAW_DATA_DIR = PROJECT_DIR / "data" / "raw"
PROCESSED_DATA_DIR = PROJECT_DIR / "data" / "processed"

# Define directories for analysis outputs.
RESULTS_DIR = PROJECT_DIR / "results"

# Store the two new model versions directly in the ML project folder.
# The original results/ folder remains in use for aligned data and DEG annotation.
V1_RESULTS_DIR = RESULTS_DIR / "v1"
V1_TABLES_DIR = V1_RESULTS_DIR / "tables"
V1_FIGURES_DIR = V1_RESULTS_DIR / "figures"
V1_MODELS_DIR = V1_RESULTS_DIR / "models"
V2_RESULTS_DIR = RESULTS_DIR / "v2"
V2_TABLES_DIR = V2_RESULTS_DIR / "tables"
V2_FIGURES_DIR = V2_RESULTS_DIR / "figures"
V2_MODELS_DIR = V2_RESULTS_DIR / "models"

# Create output directories if they do not already exist.
# exist_ok=True prevents an error if a directory already exists.
for directory in [
    PROCESSED_DATA_DIR,
    V1_RESULTS_DIR,
    V1_TABLES_DIR,
    V1_FIGURES_DIR,
    V1_MODELS_DIR,
    V2_RESULTS_DIR,
    V2_TABLES_DIR,
    V2_FIGURES_DIR,
    V2_MODELS_DIR,
]:
    directory.mkdir(parents=True, exist_ok=True)

#------------------------------------------------------------------------------ STEP 3: LOAD RAW DATA ------------------------------------------------------------------------------

# Define the paths to the raw VST expression matrix and sample metadata.
VST_FILE = RAW_DATA_DIR / "VST_transformed_counts.tsv"
METADATA_FILE = RAW_DATA_DIR / "Study1_MetaData.csv"

# Load the VST-transformed gene expression matrix.
# sep="\t" specifies tab-separated values.
# index_col=0 uses the first column as the gene identifier.
vst_data = pd.read_csv(
    VST_FILE,
    sep="\t",
    index_col=0
)

# Load the sample metadata.
# The metadata file uses semicolons as delimiters.
metadata = pd.read_csv(
    METADATA_FILE,
    sep=";"
)

# Inspect the dimensions of both datasets.
print("\nRAW DATA DIMENSIONS")
print("VST matrix dimensions:", vst_data.shape)
print("Metadata dimensions:", metadata.shape)

# Inspect the first ten sample identifiers in the expression matrix.
print("\nFirst 10 VST sample identifiers:")
print(vst_data.columns.tolist()[:10])

# Inspect the available metadata columns.
print("\nMetadata columns:")
print(metadata.columns.tolist())

# Inspect the distribution of diagnostic groups.
print("\nOriginal diagnosis distribution:")
print(metadata["diagnosis"].value_counts())

# Inspect the distribution of biological sex.
print("\nOriginal categorical predictor distribution:")
print(metadata["sex"].value_counts())

# Inspect the age variable.
print("\nOriginal age summary:")
print(metadata["AGE"].describe())

#------------------------------------------------------------------------------ STEP 4: MATCH AND ALIGN SAMPLE METADATA ------------------------------------------------------------------------------

# The VST matrix contains expression measurements for individual samples.
# The metadata contains the corresponding sample characteristics.
# Both datasets must contain the same samples before machine learning.
# The GEO accession is used as the sample identifier.

SAMPLE_ID_COLUMN = "GEO_Accession (exp)"

# Identify metadata samples that are absent from the VST matrix.
missing_samples = metadata.loc[
    ~metadata[SAMPLE_ID_COLUMN].isin(vst_data.columns)
].copy()

# Retain only metadata records corresponding to samples in the VST matrix.
matched_metadata = metadata.loc[
    metadata[SAMPLE_ID_COLUMN].isin(vst_data.columns)
].copy()

# Report the results of sample matching.
print("\nSAMPLE MATCHING")
print("VST samples:", vst_data.shape[1])
print("Original metadata samples:", metadata.shape[0])
print("Matched metadata samples:", matched_metadata.shape[0])

print("\nMetadata records excluded during matching:")
print(
    missing_samples[
        [SAMPLE_ID_COLUMN, "diagnosis", "AGE", "sex"]
    ].to_string(index=False)
)

# Inspect the diagnosis distribution after matching.
print("\nDiagnosis distribution after matching:")
print(matched_metadata["diagnosis"].value_counts())

# Check for missing values in relevant metadata variables.
print("\nMissing metadata values before conversion:")
print(
    matched_metadata[
        ["diagnosis", "AGE", "sex"]
    ].isnull().sum()
)

# Convert age to numeric values.
# errors="coerce" converts any non-numeric entries into NaN.
matched_metadata["AGE"] = pd.to_numeric(
    matched_metadata["AGE"],
    errors="coerce"
)

# Inspect the converted age variable.
print("\nAge data type:", matched_metadata["AGE"].dtype)
print("Missing age values:", matched_metadata["AGE"].isna().sum())

# Set the GEO accession as the metadata index.
matched_metadata = matched_metadata.set_index(
    SAMPLE_ID_COLUMN
)

# Reorder metadata rows to match the exact sample order of the VST matrix.
matched_metadata = matched_metadata.loc[vst_data.columns]

# Confirm that both datasets now have identical sample ordering.
sample_order_matches = (
    list(vst_data.columns) == list(matched_metadata.index)
)

print("\nSample alignment check:")
print("VST sample order matches metadata:", sample_order_matches)

#------------------------------------------------------------------------------ STEP 5: VALIDATE AND SAVE ALIGNED DATASETS ------------------------------------------------------------------------------

# Confirm the expected dimensions of the expression matrix and metadata.
assert vst_data.shape == (21218, 288), (
    "Unexpected VST matrix dimensions"
)

assert matched_metadata.shape[0] == 288, (
    "Unexpected metadata sample count"
)

# Confirm identical sample ordering.
assert sample_order_matches, (
    "Sample alignment failed"
)

# Confirm that gene identifiers and sample identifiers are unique.
assert vst_data.index.is_unique, (
    "Duplicate gene identifiers detected"
)

assert vst_data.columns.is_unique, (
    "Duplicate VST sample identifiers detected"
)

assert matched_metadata.index.is_unique, (
    "Duplicate metadata sample identifiers detected"
)

# Save the aligned expression matrix.
vst_data.to_csv(
    PROCESSED_DATA_DIR / "aligned_vst_matrix.csv"
)

# Save the aligned metadata.
matched_metadata.to_csv(
    PROCESSED_DATA_DIR / "aligned_sample_metadata.csv"
)

print("\nAll raw data alignment and validation checks passed.")
print("Aligned datasets saved successfully.")

#------------------------------------------------------------------------------ STEP 6: LOAD DESEQ2 RESULTS AND SELECT DEG FEATURES ------------------------------------------------------------------------------

# Define paths to the processed expression matrix and metadata.
VST_FILE = PROCESSED_DATA_DIR / "aligned_vst_matrix.csv"
METADATA_FILE = PROCESSED_DATA_DIR / "aligned_sample_metadata.csv"

# Define the path to the significant DESeq2 results workbook.
DEG_FILE = Path(
    "/mnt/c/Users/Bhovisha/OneDrive/Desktop/"
    "rnaseq-ml-alzheimers/analysis/DES/"
    "DESeq2_results_significant.xlsx"
)

# Load the aligned datasets.
# index_col=0 restores the gene and sample identifiers as indices.
vst_data = pd.read_csv(
    VST_FILE,
    index_col=0
)

metadata = pd.read_csv(
    METADATA_FILE,
    index_col=0
)

# Load the significant DEGs from the Excel workbook.
deg_data = pd.read_excel(DEG_FILE)

# Extract unique, non-missing Entrez Gene IDs.
# Entrez IDs are used because they are the identifiers shared by the DESeq2 results and the VST expression matrix.
deg_ids = deg_data["entrez_gene_id"].dropna().unique()

# Identify DEG identifiers that cannot be found in the VST matrix.
unmatched_ids = set(deg_ids) - set(vst_data.index)

# Report identifier matching results.
print("\nDEG IDENTIFIER MATCHING")
print("Total unique DEG identifiers:", len(deg_ids))
print("Unmatched DEG identifiers:", len(unmatched_ids))

# Stop execution if any DEG identifiers are missing.
assert len(unmatched_ids) == 0, (
    "Some DEG identifiers were not found in the VST matrix"
)

# Extract expression measurements for the selected DEGs.
# The .loc operation selects genes by their Entrez Gene IDs.
deg_features = vst_data.loc[deg_ids].copy()

# Validate the extracted expression measurements.
assert not deg_features.isna().any().any(), (
    "Missing expression values detected"
)

assert np.isfinite(deg_features.to_numpy()).all(), (
    "Infinite expression values detected"
)

print("DEG expression values validation passed.")

# Transpose the expression matrix.
# Original orientation: genes × samples.
# Machine learning orientation: samples × genes.
deg_features = deg_features.T

# Validate the dimensions of the DEG feature matrix.
print("\nDEG FEATURE MATRIX")
print("Matrix dimensions:", deg_features.shape)
print("Unique gene features:", deg_features.columns.nunique())
print("Number of samples:", deg_features.shape[0])

assert deg_features.shape == (288, 148), (
    "Unexpected DEG feature matrix dimensions"
)

# Confirm that the sample order matches the metadata.
assert deg_features.index.equals(metadata.index), (
    "DEG feature and metadata sample alignment failed"
)

print("DEG feature matrix validation passed.")

#------------------------------------------------------------------------------ STEP 7: INSPECT AND SAVE DEG ANNOTATION ------------------------------------------------------------------------------

# Extract relevant biological and statistical information from the DEG table.
# The annotation table contains gene symbols, Entrez IDs, fold changes, adjusted p-values and the direction of differential expression.
deg_summary = deg_data[
    [
        "gene_symbol",
        "entrez_gene_id",
        "log2FoldChange",
        "padj",
        "down/upregulated"
    ]
].copy()

# Sort genes by adjusted p-value.
# Smaller adjusted p-values indicate stronger statistical evidence against the null hypothesis of no differential expression.
deg_summary = deg_summary.sort_values("padj")

# Display the ten most statistically significant genes.
print("\nTOP 10 SIGNIFICANT DEGs")
print(
    deg_summary.head(10).to_string(index=False)
)

# Summarise the direction of differential expression.
# Unmapped genes may not have a corresponding up/down classification.
print("\nDifferential expression summary:")
print(deg_summary["down/upregulated"].value_counts())

print(
    "\nGenes without a direction classification:",
    deg_summary["down/upregulated"].isna().sum()
)

# Describe the distribution of log2 fold changes.
print("\nLog2 fold change summary:")
print(deg_summary["log2FoldChange"].describe())

# Save the selected DEG expression matrix.
deg_features.to_csv(
    PROCESSED_DATA_DIR / "deg_feature_matrix.csv"
)

# Save the corresponding gene annotation table.
deg_summary.to_csv(
    V1_TABLES_DIR / "deg_feature_annotation.csv",
    index=False
)

print("\nDEG feature matrix and annotation saved.")

#------------------------------------------------------------------------------ STEP 8: DEFINE AND ENCODE DIAGNOSIS LABELS ------------------------------------------------------------------------------

# Retrieve the diagnosis information from the aligned metadata.
# Standardise text by removing surrounding whitespace and converting all characters to lowercase.
diagnosis = (
    metadata["diagnosis"]
    .astype(str)
    .str.strip()
    .str.lower()
)

# Encode diagnosis as a binary classification outcome.
# Control = 0
# Alzheimer's disease = 1
y = diagnosis.map({
    "control": 0,
    "alzheimer's disease": 1
})

# Validate the diagnosis encoding.
# These assertions ensure that no unexpected diagnosis categories have been silently converted into control samples.
assert y.notna().all(), (
    "Unexpected or missing diagnosis labels"
)

assert y.nunique() == 2, (
    "Expected exactly two diagnosis groups"
)

# Display the encoded diagnosis distribution.
print("\nENCODED DIAGNOSIS DISTRIBUTION")
print(y.value_counts())

# Display the correspondence between original and encoded labels.
print("\nDiagnosis encoding:")
print(
    pd.DataFrame({
        "Original diagnosis": metadata["diagnosis"],
        "Encoded diagnosis": y
    }).drop_duplicates()
)

#------------------------------------------------------------------------------ STEP 9: PREPARE MODEL PREDICTORS AND CREATE ONE SHARED TRAIN/TEST SPLIT ------------------------------------------------------------------------------

# Step 8 has already converted the diagnosis to the binary outcome:
# Control = 0 and Alzheimer's disease = 1. Check that its sample order is
# still aligned with the metadata before making a split.
assert y.index.equals(metadata.index), (
    "Diagnosis labels and metadata sample alignment failed"
)

assert y.notna().all() and y.nunique() == 2, (
    "Unexpected or missing diagnosis labels"
)

print("\nENCODED DIAGNOSIS DISTRIBUTION")
print(y.map({0: "Control", 1: "Alzheimer's disease"}).value_counts())

# Sex is a categorical predictor, not a numeric measurement.
# Standardise the text labels so values such as "Female" and "female" are
# treated as the same category.
sex = (
    metadata["sex"]
    .astype("string")
    .str.strip()
    .str.lower()
)

# Missing or blank sex values should be resolved before model fitting.
assert sex.notna().all(), (
    "Missing sex values detected"
)

assert not sex.eq("").any(), (
    "Blank sex values detected"
)

assert sex.nunique() >= 2, (
    "Expected at least two sex categories"
)

sex.name = "sex"

# Keep age numeric. Missing values are imputed from training samples inside
# each model pipeline so test samples do not influence imputation.
age = pd.to_numeric(
    metadata["AGE"],
    errors="coerce"
).replace([np.inf, -np.inf], np.nan)
assert age.notna().any(), (
    "No valid age values are available for machine-learning predictors"
)
age.name = "age"

print("\nCATEGORICAL PREDICTOR LEVELS")
print(sex.value_counts())

# Split the sample IDs once, then use these same samples for both versions.
# This makes the V1 and V2 results directly comparable on the same test set.
# stratify=y keeps approximately the same AD/control proportions in each subset.
sample_ids = metadata.index.to_numpy()

train_sample_ids, test_sample_ids = train_test_split(
    sample_ids,
    test_size=0.20,
    random_state=42,
    stratify=y.loc[sample_ids].to_numpy()
)
assert age.loc[train_sample_ids].notna().any(), (
    "No non-missing training ages are available for imputation"
)

y_train = y.loc[train_sample_ids]
y_test = y.loc[test_sample_ids]

print("\nSHARED TRAIN/TEST SPLIT")
print("Training samples:", len(train_sample_ids))
print("Testing samples:", len(test_sample_ids))
print("Training diagnosis counts:")
print(y_train.map({0: "Control", 1: "Alzheimer's disease"}).value_counts())
print("Testing diagnosis counts:")
print(y_test.map({0: "Control", 1: "Alzheimer's disease"}).value_counts())

# Save one audit table showing the diagnosis, sex, and split assignment for
# every sample. This table is shared by V1 and V2 because they use one split.
# The V1 and V2 output folders were created in Step 2.

training_sample_id_set = set(train_sample_ids)

split_summary = pd.DataFrame({
    "Sample_ID": sample_ids,
    "Subset": [
        "Training" if sample_id in training_sample_id_set else "Testing"
        for sample_id in sample_ids
    ],
    "Diagnosis": y.loc[sample_ids].map({
        0: "Control",
        1: "Alzheimer's disease"
    }).to_numpy(),
    "Age": age.loc[sample_ids].to_numpy(),
    "Categorical_predictor": sex.loc[sample_ids].to_numpy()
})

# Save a copy of the shared split table in each version's tables folder so
# the contents of V1 and V2 can be reviewed independently.
split_summary.to_csv(
    V1_TABLES_DIR / "shared_train_test_split.csv",
    index=False
)

split_summary.to_csv(
    V2_TABLES_DIR / "shared_train_test_split.csv",
    index=False
)

# Save counts by diagnosis, sex, and split. This helps check that both
# categories are represented in the training and test sets.
sample_counts = (
    split_summary
    .groupby(["Diagnosis", "Categorical_predictor", "Subset"], observed=False)
    .size()
    .rename("N")
    .reset_index()
)

sample_counts.to_csv(
    V1_TABLES_DIR / "sample_counts_by_diagnosis_sex_and_split.csv",
    index=False
)

sample_counts.to_csv(
    V2_TABLES_DIR / "sample_counts_by_diagnosis_sex_and_split.csv",
    index=False
)

#------------------------------------------------------------------------------ STEP 10: PREPARE THE TWO GENE FEATURE SETS ------------------------------------------------------------------------------

# V1 uses the 148 significant DEGs already selected in Step 6.
# The features are gene-expression measurements; age and sex will be added separately.
v1_gene_features = deg_features.copy()

# V2 uses the most variable genes across the training samples.
# The ranking uses VST expression values only and does not use diagnosis labels.
# The held-out test samples are not used to rank or choose the genes.
TOP_N_VARIABLE_GENES = 500

training_vst_expression = vst_data.loc[:, train_sample_ids]

training_gene_variance = training_vst_expression.var(
    axis=1,
    ddof=1
)

# Remove any genes whose variance could not be calculated, then select the
# requested number with the largest variance. If fewer genes are available,
# the script uses all genes with valid variance values.
training_gene_variance = (
    training_gene_variance
    .replace([np.inf, -np.inf], np.nan)
    .dropna()
    .sort_values(ascending=False)
)

number_of_variable_genes = min(
    TOP_N_VARIABLE_GENES,
    len(training_gene_variance)
)

assert number_of_variable_genes > 0, (
    "No genes with valid training-set variance were found"
)

variable_gene_variance = training_gene_variance.head(
    number_of_variable_genes
)

variable_gene_ids = variable_gene_variance.index.tolist()

# The saved VST matrix has genes in rows and samples in columns. Transpose the
# selected genes so machine learning receives samples in rows and genes in columns.
v2_gene_features = vst_data.loc[variable_gene_ids].T.copy()

# Use string gene IDs as column labels. This also lets scikit-learn select the
# gene columns by name while selecting the "sex" column separately.
v1_gene_features.columns = v1_gene_features.columns.map(str)
v2_gene_features.columns = v2_gene_features.columns.map(str)

# Confirm that both feature matrices have the same sample order as the metadata.
assert v1_gene_features.index.equals(metadata.index), (
    "V1 DEG features and metadata sample alignment failed"
)

assert v2_gene_features.index.equals(metadata.index), (
    "V2 variable-gene features and metadata sample alignment failed"
)

# Save the V2 feature list and the training-set variance used to rank each gene.
v2_results_dir = V2_RESULTS_DIR
v2_tables_dir = v2_results_dir / "tables"
v2_tables_dir.mkdir(parents=True, exist_ok=True)

pd.DataFrame({
    "Entrez_ID": variable_gene_variance.index.astype(str),
    "Training_VST_variance": variable_gene_variance.to_numpy()
}).to_csv(
    v2_tables_dir / "selected_variable_genes.csv",
    index=False
)

print("\nFEATURE SET SIZES")
print("V1 DEG genes:", v1_gene_features.shape[1])
print("V2 top variable genes:", v2_gene_features.shape[1])
print("Age and sex are included as demographic predictors in both versions.")

#------------------------------------------------------------------------------ STEP 11: DEFINE PREPROCESSING PIPELINES AND CLASSIFIERS ------------------------------------------------------------------------------

# A ColumnTransformer applies the correct preprocessing to each predictor type:
# - Gene expression and age are standardised for Logistic Regression and SVM.
# - Sex is one-hot encoded as a category.
# - Tree models receive numeric predictors without scaling, but still encode sex.
#
# Because the transformer is part of a Pipeline, it is fitted using the training
# samples only. The same learned imputation, scaling, and sex encoding are then applied to test samples.
def make_preprocessor(gene_columns, scale_gene_expression):
    """Create training-only preprocessing for gene, age, and categorical sex inputs."""
    gene_transformer = (
        StandardScaler()
        if scale_gene_expression
        else "passthrough"
    )

    age_transformer = Pipeline([
        ("imputer", SimpleImputer(strategy="median")),
        (
            "scaler",
            StandardScaler() if scale_gene_expression else "passthrough"
        )
    ])
    return ColumnTransformer(
        transformers=[
            (
                "gene_expression",
                gene_transformer,
                gene_columns
            ),
            (
                "age_numeric",
                age_transformer,
                ["age"]
            ),
            (
                "sex_category",
                OneHotEncoder(
                    handle_unknown="ignore",
                    drop="if_binary"
                ),
                ["sex"]
            )
        ],
        remainder="drop"
    )


def make_classifiers(gene_columns):
    """Build the same four classifier types for either feature version."""

    # Logistic Regression and SVM benefit from scaled gene expression.
    # Random Forest and XGBoost are tree-based, so their gene columns are not scaled.
    models = {
        "Logistic Regression": Pipeline([
            (
                "preprocessing",
                make_preprocessor(gene_columns, scale_gene_expression=True)
            ),
            (
                "classifier",
                LogisticRegression(
                    max_iter=2000,
                    class_weight="balanced",
                    random_state=42
                )
            )
        ]),

        "SVM": Pipeline([
            (
                "preprocessing",
                make_preprocessor(gene_columns, scale_gene_expression=True)
            ),
            (
                "classifier",
                SVC(
                    # probability=True enables predict_proba for ROC-AUC and
                    # sample-level AD scores. In newer scikit-learn releases,
                    # this setting may display a deprecation warning but still runs.
                    probability=True,
                    class_weight="balanced",
                    random_state=42
                )
            )
        ]),

        "Random Forest": Pipeline([
            (
                "preprocessing",
                make_preprocessor(gene_columns, scale_gene_expression=False)
            ),
            (
                "classifier",
                RandomForestClassifier(
                    n_estimators=500,
                    class_weight="balanced",
                    random_state=42,
                    n_jobs=-1
                )
            )
        ]),

        "XGBoost": Pipeline([
            (
                "preprocessing",
                make_preprocessor(gene_columns, scale_gene_expression=False)
            ),
            (
                "classifier",
                XGBClassifier(
                    n_estimators=300,
                    max_depth=3,
                    learning_rate=0.03,
                    subsample=0.8,
                    colsample_bytree=0.8,
                    eval_metric="logloss",
                    random_state=42,
                    n_jobs=-1
                )
            )
        ])
    }

    return models

#------------------------------------------------------------------------------ STEP 12: TRAIN AND EVALUATE BOTH MODEL VERSIONS ------------------------------------------------------------------------------

# This function runs the same modelling and evaluation steps for V1 and V2.
# It keeps their outputs in separate folders to avoid overwriting the older
# no-sex baseline files in results/tables, results/figures, or results/models.
def run_ml_version(
    version_name,
    feature_set_name,
    gene_features,
    sex_feature,
    age_feature,
    y_labels,
    training_ids,
    testing_ids
):
    """Fit four models for one feature set and save their tables and models."""

    # The calls below pass "v1" or "v2", so each folder is placed directly
    # under the ML project directory (PROJECT_DIR / version_name).
    version_dir = RESULTS_DIR / version_name
    tables_dir = version_dir / "tables"
    figures_dir = version_dir / "figures"
    models_dir = version_dir / "models"

    # Create one output folder for each version, with its own tables, figures,
    # and saved fitted models.
    for directory in [tables_dir, figures_dir, models_dir]:
        directory.mkdir(parents=True, exist_ok=True)

    # Add age and sex as predictor columns. Age stays numeric; sex remains categorical.
    # OneHotEncoder inside each model pipeline converts it to numeric indicators.
    X = gene_features.copy()
    X["age"] = age_feature.astype(float)
    X["sex"] = sex_feature.astype(str)

    # Keep a list of gene columns so the ColumnTransformer can scale or pass
    # them through while treating the sex column separately.
    gene_columns = [
        column
        for column in X.columns
        if column not in {"age", "sex"}
    ]

    X_train = X.loc[training_ids]
    X_test = X.loc[testing_ids]
    y_train_local = y_labels.loc[training_ids]
    y_test_local = y_labels.loc[testing_ids]

    models = make_classifiers(gene_columns)

    # Store the scores, reports, confusion matrices, and sample-level predictions
    # so the summary tables and figures can be created from the same test results.
    model_results = []
    model_predictions = {}
    predictions_table = pd.DataFrame({
        "Actual_Diagnosis": y_test_local.map({
            0: "Control",
            1: "Alzheimer's disease"
        }),
        "Age": age_feature.loc[testing_ids],
        "Categorical_predictor": sex_feature.loc[testing_ids]
    })

    for model_name, model in models.items():
        print(f"\nTRAINING {version_name}: {model_name}")

        # The entire pipeline is fitted on training samples only.
        model.fit(X_train, y_train_local)

        # Class predictions use the estimator's default decision threshold.
        predicted_class = model.predict(X_test)

        # Probability for class 1 (AD) supports ROC curves and ROC-AUC.
        predicted_probability = model.predict_proba(X_test)[:, 1]

        model_predictions[model_name] = {
            "predictions": predicted_class,
            "probabilities": predicted_probability
        }

        # Save the fitted pipeline, including its preprocessing steps.
        # This keeps the learned gene scaling and sex encoding with the model.
        model_filename = model_name.lower().replace(" ", "_") + ".joblib"
        joblib.dump(
            model,
            models_dir / model_filename
        )

        # Calculate test-set metrics. Precision, recall, and F1 use AD (class 1)
        # as the positive class, matching the interpretation in the report.
        model_results.append({
            "Version": version_name,
            "Feature_set": feature_set_name,
            "Model": model_name,
            "Number_of_genes": len(gene_columns),
            "Accuracy": accuracy_score(y_test_local, predicted_class),
            "Balanced_accuracy": balanced_accuracy_score(
                y_test_local,
                predicted_class
            ),
            "Precision_AD": precision_score(
                y_test_local,
                predicted_class,
                zero_division=0
            ),
            "Recall_AD": recall_score(
                y_test_local,
                predicted_class,
                zero_division=0
            ),
            "F1_AD": f1_score(
                y_test_local,
                predicted_class,
                zero_division=0
            ),
            "ROC_AUC": roc_auc_score(
                y_test_local,
                predicted_probability
            )
        })

        # Save the per-class report so performance on controls and AD can be
        # viewed separately, along with macro and support-weighted averages.
        report = classification_report(
            y_test_local,
            predicted_class,
            labels=[0, 1],
            target_names=["Control", "Alzheimer's disease"],
            zero_division=0,
            output_dict=True
        )

        pd.DataFrame(report).transpose().to_csv(
            tables_dir / f"{model_name.lower().replace(' ', '_')}_classification_report.csv"
        )

        # Save the confusion matrix as counts. Rows are actual groups; columns
        # are predicted groups. The order is Control (0), then AD (1).
        confusion_counts = confusion_matrix(
            y_test_local,
            predicted_class,
            labels=[0, 1]
        )

        confusion_table = pd.DataFrame(
            confusion_counts,
            index=["Actual_Control", "Actual_AD"],
            columns=["Predicted_Control", "Predicted_AD"]
        )

        confusion_table.to_csv(
            tables_dir / f"{model_name.lower().replace(' ', '_')}_confusion_matrix.csv"
        )

        # Add the per-sample predictions and AD probabilities to one table.
        model_prefix = model_name.lower().replace(" ", "_")
        predictions_table[f"{model_prefix}_prediction"] = predicted_class
        predictions_table[f"{model_prefix}_probability_AD"] = predicted_probability

        print("Confusion matrix (actual rows, predicted columns):")
        print(confusion_counts)

    # Save one row per classifier with all model-level test metrics.
    results_df = pd.DataFrame(model_results)
    results_df.to_csv(
        tables_dir / "model_comparison.csv",
        index=False
    )

    # Preserve sample IDs as a named column for convenient review.
    predictions_table.index.name = "Sample_ID"
    predictions_table.to_csv(
        tables_dir / "test_set_predictions.csv"
    )

    print(f"\n{version_name.upper()} PERFORMANCE SUMMARY")
    print(results_df.round(3).to_string(index=False))

    # Return the results and probabilities so Step 13 can generate figures
    # without refitting any model.
    return {
        "version_name": version_name,
        "feature_set_name": feature_set_name,
        "version_dir": version_dir,
        "figures_dir": figures_dir,
        "results_df": results_df,
        "predictions": model_predictions,
        "y_test": y_test_local
    }


# Run V1 with the 148 significant DEGs, age, and sex.
# The DEG set was identified using the full cohort upstream, so V1 inherits
# that feature-selection limitation and should be described as exploratory.
v1_results = run_ml_version(
    version_name="v1",
    feature_set_name="148 DEGs",
    gene_features=v1_gene_features,
    sex_feature=sex,
    age_feature=age,
    y_labels=y,
    training_ids=train_sample_ids,
    testing_ids=test_sample_ids
)

# Run V2 with the top 500 variable VST genes, age, and sex.
# The variance ranking is computed from training-sample expression only and
# does not use the diagnosis labels. The VST matrix itself was prepared from
# the full cohort, so this reduces, but does not remove, all leakage concerns.
v2_results = run_ml_version(
    version_name="v2",
    feature_set_name=f"Top {number_of_variable_genes} variable genes",
    gene_features=v2_gene_features,
    sex_feature=sex,
    age_feature=age,
    y_labels=y,
    training_ids=train_sample_ids,
    testing_ids=test_sample_ids
)

#------------------------------------------------------------------------------ STEP 13: GENERATE ROC, CONFUSION MATRIX, AND PERFORMANCE FIGURES ------------------------------------------------------------------------------

# Create the same set of figures for V1 and V2. Each version's figures are
# saved in its own folder so the two feature sets are easy to compare.
for version_results in [v1_results, v2_results]:
    figures_dir = version_results["figures_dir"]
    results_df = version_results["results_df"]
    y_test_local = version_results["y_test"]
    model_predictions = version_results["predictions"]
    feature_set_name = version_results["feature_set_name"]

    # ROC curve comparison: each model's curve traces the true-positive and
    # false-positive rates across possible decision thresholds.
    fig, ax = plt.subplots(figsize=(9, 7))

    for model_name, prediction_data in model_predictions.items():
        RocCurveDisplay.from_predictions(
            y_test_local,
            prediction_data["probabilities"],
            name=model_name,
            ax=ax
        )

    # The diagonal line shows the reference performance of random ranking.
    ax.plot(
        [0, 1],
        [0, 1],
        linestyle="--",
        color="grey",
        label="Random classifier"
    )
    ax.set_title(
        f"ROC Curves - {feature_set_name}",
        fontsize=14,
        fontweight="bold"
    )
    ax.set_xlabel("False Positive Rate")
    ax.set_ylabel("True Positive Rate")
    ax.legend(loc="lower right")
    ax.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(
        figures_dir / "roc_curves.png",
        dpi=300,
        bbox_inches="tight"
    )
    plt.close(fig)

    # Generate one confusion-matrix figure for each classifier.
    for model_name, prediction_data in model_predictions.items():
        fig, ax = plt.subplots(figsize=(7, 6))
        ConfusionMatrixDisplay.from_predictions(
            y_test_local,
            prediction_data["predictions"],
            labels=[0, 1],
            display_labels=["Control", "Alzheimer's disease"],
            cmap="Blues",
            values_format="d",
            ax=ax,
            colorbar=False
        )
        ax.set_title(
            f"{model_name} - {feature_set_name}",
            fontsize=13,
            fontweight="bold"
        )
        plt.tight_layout()
        filename = model_name.lower().replace(" ", "_")
        plt.savefig(
            figures_dir / f"{filename}_confusion_matrix.png",
            dpi=300,
            bbox_inches="tight"
        )
        plt.close(fig)

    # The grouped bar chart shows a small set of complementary metrics.
    # Precision and recall remain available in the model_comparison.csv table.
    performance_columns = {
        "Accuracy": "Accuracy",
        "Balanced_accuracy": "Balanced accuracy",
        "F1_AD": "F1 (AD)",
        "ROC_AUC": "ROC-AUC"
    }

    performance_data = (
        results_df
        .set_index("Model")[list(performance_columns)]
        .rename(columns=performance_columns)
    )

    ax = performance_data.plot(
        kind="bar",
        figsize=(11, 7),
        width=0.8
    )
    ax.set_title(
        f"Machine Learning Performance - {feature_set_name}",
        fontsize=14,
        fontweight="bold"
    )
    ax.set_ylabel("Performance score")
    ax.set_xlabel("Classifier")
    ax.set_ylim(0, 1)
    ax.legend(title="Metric")
    ax.tick_params(axis="x", rotation=0)
    ax.grid(axis="y", alpha=0.3)
    plt.tight_layout()
    plt.savefig(
        figures_dir / "model_performance.png",
        dpi=300,
        bbox_inches="tight"
    )
    plt.close()

# Combine the two four-model comparison tables into a single eight-row table.
combined_model_comparison = pd.concat(
    [v1_results["results_df"], v2_results["results_df"]],
    ignore_index=True
)

combined_model_comparison.to_csv(
    RESULTS_DIR / "v1_v2_model_comparison.csv",
    index=False
)

#------------------------------------------------------------------------------ STEP 14: FINAL OUTPUT SUMMARY ------------------------------------------------------------------------------

print("\n" + "=" * 75)
print("RNA-seq AND MACHINE LEARNING PIPELINE COMPLETED")
print("=" * 75)

print("\nFeature versions:")
print("V1: 148 significant DEGs")
print(
    f"V2: top {number_of_variable_genes} most variable VST genes"
)

print("\nDataset and split:")
print("Total samples:", len(sample_ids))
print("Training samples:", len(train_sample_ids))
print("Testing samples:", len(test_sample_ids))
print("Categorical predictor levels:", sorted(sex.unique().tolist()))

print("\nClassifiers run for each version:")
print("- Logistic Regression")
print("- SVM")
print("- Random Forest")
print("- XGBoost")

print("\nModel output folders:")
print(V1_RESULTS_DIR)
print(V2_RESULTS_DIR)

print("\nCombined V1/V2 comparison:")
print(
    combined_model_comparison[
        [
            "Version",
            "Model",
            "Accuracy",
            "Balanced_accuracy",
            "Precision_AD",
            "Recall_AD",
            "F1_AD",
            "ROC_AUC"
        ]
    ].round(3).to_string(index=False)
)

print("\nINTERPRETATION NOTES:")
print(
    "V1 uses DEGs selected from the full cohort before the split, so it remains exploratory."
)
print(
    "V2 ranks genes using training samples only, but its precomputed VST matrix was made from the full cohort."
)
print(
    "Only one test split was used; treat the scores as exploratory estimates, not final clinical performance."
)

print("\nPipeline execution finished.")
print("=" * 75)
