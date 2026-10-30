
# =============================================================================
# Script: 02_characterize_credible_sets.R
# Project: CAD Regulatory Variant Prioritization
#
# Purpose:
#   Import and validate the Aragam et al. (2022) CAD fine-mapping workbook.
#   Clean explanatory footnote rows, characterize region-to-variant coverage,
#   and export validated cohort tables and a reconciliation summary.
#
# Input:
#   data/raw/credible_sets_only.xlsx
#
# Outputs:
#   data/processed/fine_mapped_regions_clean.csv
#   data/processed/credible_sets_clean.csv
#   results/tables/region_variant_reconciliation.csv
#
# Notes:
#   - Source workbook is not modified.
#   - No PPA-based or biological filtering is performed here.
#   - Region 888's supplied lead-variant entry is retained.
# =============================================================================


# 1. Project setup ------------------------------------------------------------

# This script assumes it is run from the project root.
project_root <- getwd()

input_file <- file.path(
  project_root, "data", "raw", "credible_sets_only.xlsx"
)

processed_dir <- file.path(project_root, "data", "processed")
tables_dir <- file.path(project_root, "results", "tables")

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(input_file)) {
  stop("Input workbook not found: ", input_file)
}

if (!requireNamespace("readxl", quietly = TRUE)) {
  stop(
    "Package 'readxl' is unavailable. ",
    "Install it through renv before running this script."
  )
}


# 2. Import source worksheets -------------------------------------------------

credible_sets_raw <- readxl::read_excel(
  input_file,
  sheet = "credible sets",
  skip = 2
)

fine_mapped_regions_raw <- readxl::read_excel(
  input_file,
  sheet = "fine-mapped regions",
  skip = 2
)

cat("Source workbook imported successfully.\n")
cat("Credible-set rows:", nrow(credible_sets_raw), "\n")
cat("Region worksheet rows:", nrow(fine_mapped_regions_raw), "\n")


# 3. Clean region-level table -------------------------------------------------

# The source worksheet contains a blank row and two explanatory footnote rows.
# Retain rows whose FGWAS_region value is a numeric region identifier.

region_id_valid <- grepl(
  "^[0-9]+$",
  fine_mapped_regions_raw$FGWAS_region
)

fine_mapped_regions_clean <- fine_mapped_regions_raw[
  !is.na(region_id_valid) & region_id_valid,
]

# Convert the identifier to integer for consistent joins.
fine_mapped_regions_clean$FGWAS_region <- as.integer(
  fine_mapped_regions_clean$FGWAS_region
)

# Validate region identifiers.
if (anyDuplicated(fine_mapped_regions_clean$FGWAS_region)) {
  stop("Duplicate FGWAS_region identifiers found in region table.")
}

if (nrow(fine_mapped_regions_clean) != 127L) {
  stop(
    "Expected 127 region records after cleaning, but found ",
    nrow(fine_mapped_regions_clean), "."
  )
}

cat("Clean region records:", nrow(fine_mapped_regions_clean), "\n")


# 4. Clean variant-level table ------------------------------------------------

credible_sets_clean <- credible_sets_raw

# Ensure region identifiers are valid numeric strings before conversion.
variant_region_valid <- grepl(
  "^[0-9]+$",
  credible_sets_clean$FGWAS_region
)

if (anyNA(variant_region_valid) || !all(variant_region_valid)) {
  stop("Unexpected nonnumeric or missing region identifiers in credible sets.")
}

credible_sets_clean$FGWAS_region <- as.integer(
  credible_sets_clean$FGWAS_region
)

if (!is.numeric(credible_sets_clean$PPA)) {
  stop("PPA column is not numeric.")
}

if (anyNA(credible_sets_clean$PPA)) {
  stop("Missing PPA values found in credible-set table.")
}

if (any(credible_sets_clean$PPA < 0 |
        credible_sets_clean$PPA > 1)) {
  stop("PPA values outside the expected range [0, 1].")
}

if (nrow(credible_sets_clean) != 1514L) {
  stop(
    "Expected 1,514 supplied credible-set rows, but found ",
    nrow(credible_sets_clean), "."
  )
}

cat("Credible-set variant rows:", nrow(credible_sets_clean), "\n")


# 5. Reconcile region-level and variant-level records ------------------------

region_ids <- fine_mapped_regions_clean$FGWAS_region
variant_region_ids <- unique(credible_sets_clean$FGWAS_region)

# Regions represented in the credible-set table.
regions_with_variants <- intersect(region_ids, variant_region_ids)

# Region-level records without supplied variant-level rows.
regions_without_variants <- setdiff(region_ids, variant_region_ids)

# Credible-set region IDs without a matching region-level record.
unmatched_variant_regions <- setdiff(variant_region_ids, region_ids)

if (length(unmatched_variant_regions) > 0L) {
  warning(
    "Credible-set region IDs without matching region records: ",
    paste(unmatched_variant_regions, collapse = ", ")
  )
}

cat("Distinct region IDs in region table:", length(region_ids), "\n")
cat("Distinct region IDs in credible sets:", length(variant_region_ids), "\n")
cat("Regions with supplied variants:", length(regions_with_variants), "\n")
cat("Regions without supplied variants:", length(regions_without_variants), "\n")


# 6. Create region-to-variant reconciliation table ---------------------------

variant_counts <- as.data.frame(
  table(credible_sets_clean$FGWAS_region),
  stringsAsFactors = FALSE
)

names(variant_counts) <- c("FGWAS_region", "Supplied_variant_rows")
variant_counts$FGWAS_region <- as.integer(variant_counts$FGWAS_region)
variant_counts$Supplied_variant_rows <- as.integer(
  variant_counts$Supplied_variant_rows
)

reconciliation <- merge(
  fine_mapped_regions_clean[
    , c("FGWAS_region", "LocusName",
        "Variants_in_95%_credible_set", "BestSNP_PPA",
        "Most_enriched_tissue", "HUVEC"),
    drop = FALSE
  ],
  variant_counts,
  by = "FGWAS_region",
  all.x = TRUE,
  sort = TRUE
)

reconciliation$Supplied_variant_rows[
  is.na(reconciliation$Supplied_variant_rows)
] <- 0L

reconciliation$Has_supplied_credible_set <- (
  reconciliation$Supplied_variant_rows > 0L
)

# Flag differences for review rather than automatically treating them as errors.
reconciliation$Reported_vs_supplied_count_difference <- (
  reconciliation[["Variants_in_95%_credible_set"]] -
    reconciliation$Supplied_variant_rows
)

write.csv(
  reconciliation,
  file.path(tables_dir, "region_variant_reconciliation.csv"),
  row.names = FALSE,
  na = ""
)


# 7. Export cleaned tables ----------------------------------------------------

write.csv(
  fine_mapped_regions_clean,
  file.path(processed_dir, "fine_mapped_regions_clean.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  credible_sets_clean,
  file.path(processed_dir, "credible_sets_clean.csv"),
  row.names = FALSE,
  na = ""
)


# 8. Report summary and key checks --------------------------------------------

cat("\n--- Validation summary ---\n")
cat("Clean region records:", nrow(fine_mapped_regions_clean), "\n")
cat("Distinct clean region IDs:",
    length(unique(fine_mapped_regions_clean$FGWAS_region)), "\n")
cat("Credible-set variant rows:", nrow(credible_sets_clean), "\n")
cat("Regions with supplied variants:", length(regions_with_variants), "\n")
cat("Regions without supplied variants:",
    length(regions_without_variants), "\n")
cat("Unmatched variant-region IDs:",
    length(unmatched_variant_regions), "\n")

cat("\nOutput files written:\n")
cat(" - data/processed/fine_mapped_regions_clean.csv\n")
cat(" - data/processed/credible_sets_clean.csv\n")
cat(" - results/tables/region_variant_reconciliation.csv\n")

cat("\nReview the reconciliation table for differences between reported\n")
cat("credible-set sizes and supplied variant-row counts. These differences\n")
cat("may reflect the source workbook's reporting rules and should be\n")
cat("investigated before being interpreted as errors.\n")
