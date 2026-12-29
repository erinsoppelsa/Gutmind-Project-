# =============================================================================
# WALLEN DATA PREPARATION
#
# This script reads subject metadata and microbiome relative abundances,
# reshapes them so that each row represents one subject, performs basic
# quality checks, and selects species detected in at least 20% of subjects.
#
# This is a data-preparation step: the script does not remove subjects,
# impute missing values, or build a network.
# This workflow assumes the Wallen-only Parkinson's disease scope and the
# use of this 724-subject dataset have been approved for the course project.
# =============================================================================

# STEP 1: WORKING RESEARCH QUESTION AND VARIABLE ROLES
#
# Working question:
# Which conditional relationships are observed between prevalent gut
# microbial species, Parkinson's disease (PD) status, and selected
# demographic, clinical, dietary, and technical variables in the Wallen
# cohort, and which relationships remain stable across network methods and
# bootstrap resamples?
#
# Case_status is the disease-status node (PD or Control); species are the
# microbial nodes; the selected metadata are potential explanatory or
# technical nodes. This is an observational analysis: network edges do not
# by themselves prove that a variable causes another one.
#
# The candidate variable list below is provisional. In particular,
# constipation and laxative use may be consequences or symptoms of PD, not
# conventional pre-disease confounders. Their role must be considered when
# interpreting the graph and when planning sensitivity analyses.

# The packages used to read Excel files and manipulate tables must be
# installed beforehand with install.packages(). library() loads them into
# the current R session.
library(readxl)
library(dplyr)
library(tidyr)

# Path to the Excel workbook.
# Run the script from the folder containing
# Source_Data_24Oct2022.xlsx.
f <- "Source_Data_24Oct2022.xlsx"

# Read the sheet containing one row per subject and the subject's
# clinical/demographic variables. sample_name is the subject/sample ID.
metadata <- read_excel(f, sheet = "subject_metadata")

# Read the MetaPhlAn relative-abundance sheet.
# In the original sheet, taxa are rows and samples are columns. The first
# column, clade_name, contains each taxon's name.
microbes <- read_excel(f, sheet = "metaphlan_rel_ab")

# Keep rows corresponding to species.
# grepl() searches each taxon name for a text pattern:
#   - "s__[^|]+$" matches names ending with a species name after s__ ;
#   - !grepl("t__", ...) excludes strain-level rows.
# The ! operator means "not", so names containing t__ are excluded.
species_rows <- microbes %>%
  filter(
    grepl("s__[^|]+$", clade_name),
    !grepl("t__", clade_name)
  )

# Convert the data from wide format to long format:
#   - each sample column becomes a row;
#   - clade_name identifies the taxon and abundance contains its value.
# Each abundance cell becomes a sample_name / taxon / abundance record.
# clade_name is retained to identify the taxon.
species_matrix <- species_rows %>%
  pivot_longer(
    -clade_name,
    names_to = "sample_name",
    values_to = "abundance"
  ) %>%
  # Convert back to wide format, now with one row per subject and one column
  # per species. The cell values are the relative abundances.
  pivot_wider(
    names_from = clade_name,
    values_from = abundance
  )

# Check that each sheet has unique sample IDs and that both sheets contain
# exactly the same set of subjects. These checks prevent duplicated or
# silently unmatched subjects during the join.
if (anyDuplicated(metadata$sample_name)) {
  stop("Duplicate sample_name values found in subject_metadata.")
}

if (anyDuplicated(species_matrix$sample_name)) {
  stop("Duplicate sample_name values found in the species table.")
}

if (!setequal(metadata$sample_name, species_matrix$sample_name)) {
  stop("The subject IDs do not match between the metadata and species sheets.")
}

# Join the metadata and abundance tables by matching sample_name.
# inner_join() keeps only IDs that occur in both tables. It does not remove
# subjects because other columns contain missing values. In this workbook,
# all 724 subjects are matched across the two sheets.
data <- inner_join(metadata, species_matrix, by = "sample_name")

# Print basic dimensions to check that reading and joining produced the
# expected sizes. nrow() counts rows (subjects); ncol() counts columns
# (variables).
cat("Métadonnées :", nrow(metadata), "sujets\n")
# species_matrix also contains sample_name, so subtract one to count only
# the species columns.
cat("Espèces :", ncol(species_matrix) - 1, "\n")
cat("Données fusionnées :", nrow(data), "sujets\n")

# METADATA QUALITY CHECKS
# The following operations describe the data; they do not remove subjects
# or correct/impute missing values.

# Count subjects in each Case_status category (PD and Control).
# useNA = "ifany" also displays an NA category if missing values are present.
cat("\nStatut des sujets :\n")
print(table(metadata$Case_status, useNA = "ifany"))

# Calculate the proportion of missing values in each column.
# is.na() returns TRUE for missing values; colMeans() calculates the
# proportion of TRUE values in each column. sort() orders the proportions
# from highest to lowest, and head(..., 10) displays the first ten.
cat("\nVariables avec le plus de valeurs manquantes :\n")
print(head(sort(colMeans(is.na(metadata)), decreasing = TRUE), 10))

# Get the species column names from species_matrix.
# setdiff() removes sample_name because it is an ID, not a microbial
# abundance measurement.
species_names <- setdiff(names(species_matrix), "sample_name")

# Calculate each species' prevalence: the proportion of subjects whose
# relative abundance for that species is greater than zero.
# as.matrix() converts the abundance columns to a numeric matrix; colMeans()
# then calculates the proportion of TRUE values in each species column.
# na.rm = TRUE ignores any missing values in this calculation.
# arrange(desc(...)) orders species from most to least prevalent.
species_prevalence <- tibble(
  Species = species_names,
  Prevalence = colMeans(
    as.matrix(species_matrix[, species_names]) > 0,
    na.rm = TRUE
  )
) %>%
  arrange(desc(Prevalence))

# Keep species detected in at least 20% of subjects.
# Prevalence is a proportion between 0 and 1, so 0.20 means 20%.
# This filter is based on detection frequency, not on PD status.
species_keep <- species_prevalence %>%
  filter(Prevalence >= 0.20)

# Print the number of species that pass the prevalence threshold.
cat("\nEspèces présentes chez au moins 20 % des sujets :",
    nrow(species_keep), "\n")

# Build a candidate table containing:
#   1. all metadata columns, including sample_name;
#   2. only the species columns listed in species_keep.
# all_of() selects columns using the names supplied in a character vector.
# No subjects are removed here. This is still a candidate dataset: clinical
# variables must be selected before proceeding to network analysis.
data_candidates <- data %>%
  select(all_of(names(metadata)), all_of(species_keep$Species))

# Print the candidate table's dimensions (number of subjects × number of
# columns). The column count includes the sample_name ID.
cat("\nDimensions du jeu candidat :",
    nrow(data_candidates), "sujets ×",
    ncol(data_candidates), "colonnes\n")

# METADATA VARIABLE SUMMARY
# Create a summary table with one row for each metadata column.
metadata_summary <- tibble(
  # The variable/column name.
  Variable = names(metadata),
  # The column's first R class, for example numeric or character.
  Type = vapply(metadata, function(x) class(x)[1], character(1)),
  # Percentage of missing values, rounded to one decimal place.
  Missing_pct = round(
    vapply(metadata, function(x) mean(is.na(x)) * 100, numeric(1)),
    1
  ),
  # Number of distinct, non-missing values.
  Nb_valeurs_distinctes = vapply(
    metadata,
    function(x) dplyr::n_distinct(x, na.rm = TRUE),
    integer(1)
  )
)

# Print every row of the summary to inspect each variable's type, missingness,
# and number of distinct values.
print(metadata_summary, n = Inf)


# Inspect the distributions of categorical candidate variables
categorical_vars <- c(
  "Case_status",
  "Sex",
  "Constipation",
  "Antibiotics_current",
  "Antibiotics_past_3_months",
  "Laxatives",
  "Bristol_stool_chart",
  "collection_method"
)

for (v in categorical_vars) {
  cat("\n---", v, "---\n")
  print(sort(table(metadata[[v]], useNA = "ifany"), decreasing = TRUE))
}

# Inspect the ranges and missing values of numeric candidate variables
numeric_vars <- c(
  "Age_at_collection",
  "BMI",
  "total_sequences"
)

for (v in numeric_vars) {
  cat("\n---", v, "---\n")
  print(summary(metadata[[v]]))
}

# STEP 2: DESCRIBE IMPORTANT VARIABLES WITHIN EACH DISEASE GROUP
# Overall summaries can hide differences between PD and Control subjects.
# The following summaries are descriptive only; they are not significance
# tests and do not establish that a variable confounds the PD association.
group_summary <- metadata %>%
  group_by(Case_status) %>%
  summarise(
    n = n(),
    female_n = sum(Sex == "F", na.rm = TRUE),
    female_pct = round(mean(Sex == "F", na.rm = TRUE) * 100, 1),
    age_median = median(Age_at_collection, na.rm = TRUE),
    BMI_median = median(BMI, na.rm = TRUE),
    .groups = "drop"
  )

cat("\nGroup-specific demographic summaries:\n")
print(group_summary)

# Show counts, including missing values, and percentages among observed
# responses for relevant binary, ordinal, and dietary metadata.
diet_vars <- grep("^How_often_do_you_eat_", names(metadata), value = TRUE)

grouped_categorical_vars <- c(
  "Constipation",
  "Bristol_stool_chart",
  "Laxatives",
  "Antibiotics_current",
  "Antibiotics_past_3_months",
  "Probiotic",
  diet_vars
)

for (v in grouped_categorical_vars) {
  cat("\n---", v, "by Case_status: counts (including missing) ---\n")
  print(table(metadata$Case_status, metadata[[v]], useNA = "ifany"))

  cat("---", v, "by Case_status: row percentages among observed values ---\n")
  observed_table <- table(metadata$Case_status, metadata[[v]], useNA = "no")
  print(round(prop.table(observed_table, margin = 1) * 100, 1))
}

# STEP 3: DEFINE A PROVISIONAL ANALYSIS TABLE AND PREPROCESS VARIABLE TYPES
#
# Retain the disease status, core demographic variables, selected gut-health
# and medication variables, all available diet-frequency variables, and a
# log-transformed sequencing-depth measure. The 141 species passing the
# >=20% prevalence filter are also retained.
#
# collection_method is not included as a network node because only five
# subjects have the "swab" category; its distribution is still reported
# above as a technical limitation. sample_name is retained only as an ID.

binary_vars <- c(
  "Constipation",
  "Laxatives",
  "Antibiotics_current",
  "Antibiotics_past_3_months",
  "Probiotic"
)

analysis_metadata_vars <- c(
  "Case_status",
  "Age_at_collection",
  "Sex",
  "BMI",
  binary_vars,
  "Bristol_stool_chart",
  diet_vars,
  "log10_total_sequences"
)

# Create typed candidate data without deleting rows or imputing missing data:
#   - binary variables are factors with explicit N/Y ordering;
#   - Bristol stool scores are represented as an ordered scale from 1 to 7;
#   - food-frequency responses are ordered from least to most frequent;
#   - sequencing depth is log10-transformed because its raw values span a
#     wide range and are right-skewed.
# Relative-abundance columns are kept numeric and unchanged here. Their
# zero-handling/compositional transformation must be specified for the
# network methods in the next stage.
analysis_candidates <- data %>%
  mutate(
    Case_status = factor(Case_status, levels = c("Control", "PD")),
    Sex = factor(Sex, levels = c("F", "M")),
    across(all_of(binary_vars), ~ factor(.x, levels = c("N", "Y"))),
    Bristol_stool_chart = ordered(
      as.character(Bristol_stool_chart),
      levels = as.character(1:7)
    ),
    across(
      all_of(diet_vars),
      ~ ordered(
        as.character(.x),
        levels = c(
          "Less than once a month or never",
          "Few times a month",
          "Few times a week",
          "At least once a day"
        )
      )
    ),
    log10_total_sequences = log10(total_sequences)
  ) %>%
  select(
    sample_name,
    all_of(analysis_metadata_vars),
    all_of(species_keep$Species)
  )

# Count the actual network nodes separately from the sample ID.
analysis_node_names <- setdiff(names(analysis_candidates), "sample_name")

cat("\nProvisional candidate table:",
    nrow(analysis_candidates), "subjects ×",
    length(analysis_node_names), "network variables (plus sample ID)\n")

# Missing values are deliberately preserved in analysis_candidates. This
# diagnostic estimates how many subjects would remain under listwise
# complete-case analysis for this exact variable set; it does not remove
# subjects from the candidate table.
complete_case_rows <- complete.cases(
  analysis_candidates[, analysis_node_names]
)

complete_case_summary <- analysis_candidates %>%
  mutate(is_complete_case = complete_case_rows) %>%
  group_by(Case_status) %>%
  summarise(
    total = n(),
    complete = sum(is_complete_case),
    complete_pct = round(mean(is_complete_case) * 100, 1),
    .groups = "drop"
  )

cat("\nComplete-case retention by disease group (diagnostic only):\n")
print(complete_case_summary)
cat("Total complete cases:", sum(complete_case_rows), "of",
    nrow(analysis_candidates), "\n")

# STEP 4: BUILD A NETWORK-READY DATASET
#
# This step does not fit a network or select features using PD status. It
# preserves the 141 prevalent species and a smaller set of core metadata
# variables, then creates a compositional transformation for the species.
core_network_metadata_vars <- c(
  "Case_status",
  "Age_at_collection",
  "Sex",
  "BMI",
  "Constipation",
  "Laxatives",
  "Antibiotics_current",
  "Antibiotics_past_3_months",
  "Probiotic",
  "Bristol_stool_chart",
  "log10_total_sequences"
)

network_core <- analysis_candidates %>%
  select(
    sample_name,
    all_of(core_network_metadata_vars),
    all_of(species_keep$Species)
  )

# Microbiome abundances are compositional. A small pseudocount prevents
# taking the logarithm of zero. CLR replaces each raw abundance with the
# logarithm of that abundance relative to the geometric mean of the row.
# It is an additional candidate preprocessing step, not yet a confirmed
# choice for the final network method.
species_matrix_keep <- as.matrix(
  network_core[, species_keep$Species, drop = FALSE]
)

is_present <- species_matrix_keep > 0
pseudocount <- 1e-6
species_for_clr <- species_matrix_keep
species_for_clr[species_for_clr == 0] <- pseudocount

species_clr <- sweep(
  log(species_for_clr),
  1,
  rowMeans(log(species_for_clr)),
  "-"
)
colnames(species_clr) <- paste0(
  "CLR__",
  species_keep$Species
)

# Complete-case filtering is used only for this explicit, smaller network
# candidate set. Missing values will not be silently imputed.
network_node_names <- setdiff(
  names(network_core),
  "sample_name"
)
network_complete_rows <- complete.cases(
  network_core[, network_node_names]
)

network_ready <- bind_cols(
  network_core[network_complete_rows, network_node_names],
  as_tibble(species_clr[network_complete_rows, ], .name_repair = "minimal")
) %>%
  mutate(
    sample_name = network_core$sample_name[network_complete_rows]
  ) %>%
  select(sample_name, everything())

# Remove the original raw species columns before saving the CLR table.
network_ready <- network_ready %>%
  select(
    sample_name,
    all_of(core_network_metadata_vars),
    starts_with("CLR__")
  )

# Check that the CLR matrix is finite and that no zero-valued species entered
# the network under a positive artificial value.
if (any(!is.finite(as.matrix(
  network_ready[, grep("^CLR__", names(network_ready))]
)))) {
  stop("Non-finite CLR abundance values were produced.")
}

cat("\nNetwork-ready dataset:",
    nrow(network_ready), "subjects ×",
    ncol(network_ready) - 1, "variables\n")

network_ready %>%
  group_by(Case_status) %>%
  summarise(
    subjects = n(),
    .groups = "drop"
  ) %>%
  print()

cat("\nCaution:",
    ncol(species_clr), "CLR species plus",
    length(core_network_metadata_vars),
    "core metadata variables produce",
    ncol(species_clr) + length(core_network_metadata_vars),
    "features.\n")
cat("This is a high-dimensional setting; network sparsity and bootstrap",
    "stability are required before interpretation.\n")

# Save an R-native object for analysis and a text table for inspection.
saveRDS(network_ready, "Wallen_network_ready.rds")
write.csv(
  network_ready,
  "Wallen_network_ready.csv",
  row.names = FALSE,
  na = ""
)