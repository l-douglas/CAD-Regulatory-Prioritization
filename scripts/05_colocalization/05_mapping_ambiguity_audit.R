
# =============================================================================
# Script 05: GWAS Variant Mapping Ambiguity Audit
#
# Purpose:
#   Consolidate GWAS-to-dbSNP candidate mappings and bulk annotation results.
#   Preserve all candidate rsIDs while explicitly identifying ambiguous
#   mappings for downstream evidence integration and prioritization.
#
# Inputs:
#   - Original GWAS-to-dbSNP mapping results
#   - Bulk dbSNP annotation candidate-level comparison
#   - Bulk dbSNP annotation marker-level summary
#
# Outputs:
#   - Candidate-level mapping audit table
#   - Marker-level mapping status summary
#   - Mapping audit QC summaries
#
# =============================================================================


# -----------------------------------------------------------------------------
# 1. Project setup
# -----------------------------------------------------------------------------

project_root <- normalizePath(".", mustWork = TRUE)

if (!dir.exists(file.path(project_root, "data"))) {
  stop("Project root not detected. Run this script from the project root.")
}

library(data.table)


# -----------------------------------------------------------------------------
# 2. Input paths
# -----------------------------------------------------------------------------

mapping_file <- file.path(
  project_root,
  "data/interim/dbsnp_mapping/regional_gwas_dbsnp_mapping_long.tsv"
)

bulk_candidate_file <- file.path(
  project_root,
  "data/interim/colocalization/variant_mapping/",
  "bulk_vcf_annotation_production/",
  "candidate_rsID_bulk_annotation_comparison.tsv"
)

bulk_marker_file <- file.path(
  project_root,
  "data/interim/colocalization/variant_mapping/",
  "bulk_vcf_annotation_production/",
  "marker_level_bulk_annotation_summary.tsv"
)



# -----------------------------------------------------------------------------
# 3. Verify input files
# -----------------------------------------------------------------------------

input_files <- c(
  mapping_file,
  bulk_candidate_file,
  bulk_marker_file
)

missing_files <- input_files[!file.exists(input_files)]

if (length(missing_files) > 0) {
  stop(
    "The following input files were not found:\n",
    paste(missing_files, collapse = "\n")
  )
}

cat("\nAll input files were found.\n")



# -----------------------------------------------------------------------------
# 4. Inspect input schemas
# -----------------------------------------------------------------------------

mapping_preview <- fread(
  mapping_file,
  nrows = 5
)

bulk_candidate_preview <- fread(
  bulk_candidate_file,
  nrows = 5
)

bulk_marker_preview <- fread(
  bulk_marker_file,
  nrows = 5
)

cat("\nOriginal mapping columns:\n")
print(names(mapping_preview))

cat("\nBulk candidate annotation columns:\n")
print(names(bulk_candidate_preview))

cat("\nBulk marker summary columns:\n")
print(names(bulk_marker_preview))

cat("\nOriginal mapping preview:\n")
print(mapping_preview)

cat("\nBulk candidate annotation preview:\n")
print(bulk_candidate_preview)

cat("\nBulk marker summary preview:\n")
print(bulk_marker_preview)



# -----------------------------------------------------------------------------
# 5. Load mapping and bulk annotation data
# -----------------------------------------------------------------------------

mapping_data <- fread(mapping_file)

bulk_candidate_data <- fread(
  bulk_candidate_file
)

bulk_marker_data <- fread(
  bulk_marker_file
)

cat("\nInput record counts:\n")

cat(
  "Original mapping records:",
  nrow(mapping_data),
  "\n"
)

cat(
  "Bulk candidate annotation records:",
  nrow(bulk_candidate_data),
  "\n"
)

cat(
  "Bulk marker summary records:",
  nrow(bulk_marker_data),
  "\n"
)


# -----------------------------------------------------------------------------
# 6. Isolate ambiguous source mappings
# -----------------------------------------------------------------------------

# Identify the GWAS markers included in the bulk annotation.
annotated_markers <- unique(bulk_marker_data$MarkerName)

# Retain the original mapping records for these markers.
ambiguous_mapping_data <- mapping_data[
  MarkerName %in% annotated_markers
]

# Count distinct candidate relationships.
candidate_relationships <- unique(
  ambiguous_mapping_data[, .(MarkerName, rsID)]
)

cat("\nAmbiguous mapping subset:\n")
cat("Original mapping records for annotated markers:",
    nrow(ambiguous_mapping_data), "\n")
cat("Distinct MarkerName-rsID relationships:",
    nrow(candidate_relationships), "\n")
cat("Distinct annotated markers:",
    uniqueN(candidate_relationships$MarkerName), "\n")

# Check whether any candidate relationship appears more than once.
duplicate_candidate_relationships <- ambiguous_mapping_data[
  ,
  .N,
  by = .(MarkerName, rsID)
][N > 1]

cat("Duplicated MarkerName-rsID relationships:",
    nrow(duplicate_candidate_relationships), "\n")



# -----------------------------------------------------------------------------
# 7. Validate candidate-set agreement and annotation integrity
# -----------------------------------------------------------------------------

# The original mapping is the authoritative source of candidate relationships.
source_candidate_relationships <- unique(
  ambiguous_mapping_data[, .(MarkerName, rsID)]
)

# Extract the candidate relationships returned by bulk annotation.
annotated_candidate_relationships <- unique(
  bulk_candidate_data[, .(MarkerName, rsID)]
)

# Identify source candidates missing from the annotation output.
source_candidates_missing <- fsetdiff(
  source_candidate_relationships,
  annotated_candidate_relationships
)

# Identify annotated candidates that were not in the original source.
unexpected_annotated_candidates <- fsetdiff(
  annotated_candidate_relationships,
  source_candidate_relationships
)

# Confirm annotation-level identity and candidate-return checks.
identity_check_failures <- bulk_candidate_data[
  is.na(row_identity_match) | row_identity_match != TRUE
]

candidate_return_failures <- bulk_candidate_data[
  is.na(candidate_rsID_returned) |
    candidate_rsID_returned != TRUE
]

# Summarize the validation results.
cat("\nCandidate-set and annotation validation:\n")
cat("Source candidate relationships:",
    nrow(source_candidate_relationships), "\n")
cat("Annotated candidate relationships:",
    nrow(annotated_candidate_relationships), "\n")
cat("Source candidates missing from annotation:",
    nrow(source_candidates_missing), "\n")
cat("Unexpected annotated candidates:",
    nrow(unexpected_annotated_candidates), "\n")
cat("Identity check failures:",
    nrow(identity_check_failures), "\n")
cat("Candidate-return check failures:",
    nrow(candidate_return_failures), "\n")

# Stop if any validation check fails.
if (
  nrow(source_candidates_missing) > 0 ||
  nrow(unexpected_annotated_candidates) > 0 ||
  nrow(identity_check_failures) > 0 ||
  nrow(candidate_return_failures) > 0
) {
  stop("Candidate mapping or bulk annotation validation failed.")
}

cat("\nAll candidate-set and annotation checks passed.\n")



# -----------------------------------------------------------------------------
# 8. Build candidate-level mapping audit
# -----------------------------------------------------------------------------

# Summarize annotation checks for each candidate relationship.
candidate_annotation_checks <- bulk_candidate_data[
  ,
  .(
    n_annotation_records = .N,
    row_identity_match = all(row_identity_match %in% TRUE),
    candidate_rsID_returned = all(candidate_rsID_returned %in% TRUE)
  ),
  by = .(MarkerName, rsID)
]

# Join annotation checks to the original candidate mapping records.
candidate_mapping_audit <- merge(
  ambiguous_mapping_data,
  candidate_annotation_checks,
  by = c("MarkerName", "rsID"),
  all.x = TRUE,
  sort = FALSE
)

# Add an explicit mapping classification.
candidate_counts <- candidate_relationships[
  ,
  .(n_candidate_rsIDs = uniqueN(rsID)),
  by = MarkerName
]

candidate_mapping_audit <- merge(
  candidate_mapping_audit,
  candidate_counts,
  by = "MarkerName",
  all.x = TRUE,
  sort = FALSE
)

candidate_mapping_audit[
  ,
  mapping_status := fifelse(
    n_candidate_rsIDs == 1,
    "unique_mapping",
    "ambiguous_mapping"
  )
]

cat("\nCandidate-level audit:\n")
cat("Rows:", nrow(candidate_mapping_audit), "\n")
cat("Markers:", uniqueN(candidate_mapping_audit$MarkerName), "\n")


# -----------------------------------------------------------------------------
# 9. Build marker-level mapping summary
# -----------------------------------------------------------------------------

# Summarize original candidate relationships by GWAS marker.
marker_mapping_summary <- candidate_relationships[
  ,
  .(
    n_candidate_rsIDs = uniqueN(rsID),
    candidate_rsIDs = paste(sort(unique(rsID)), collapse = ";")
  ),
  by = MarkerName
]

# Classify each marker by the number of candidate rsIDs.
marker_mapping_summary[
  ,
  mapping_status := fifelse(
    n_candidate_rsIDs == 1,
    "unique_mapping",
    "ambiguous_mapping"
  )
]

# Add the bulk annotation summary for each marker.
marker_mapping_summary <- merge(
  marker_mapping_summary,
  bulk_marker_data,
  by = "MarkerName",
  all.x = TRUE,
  sort = FALSE
)

# Check whether annotation coverage matches the source candidate count.
marker_mapping_summary[
  ,
  candidate_set_agreement := (
    n_candidate_rsIDs == n_candidates_returned &
      n_candidates_not_returned == 0 &
      n_candidates_without_valid_response == 0
  )
]

cat("\nMarker-level summary:\n")
cat("Markers:", nrow(marker_mapping_summary), "\n")
cat("Unique mappings:",
    sum(marker_mapping_summary$mapping_status == "unique_mapping"),
    "\n")
cat("Ambiguous mappings:",
    sum(marker_mapping_summary$mapping_status == "ambiguous_mapping"),
    "\n")


# -----------------------------------------------------------------------------
# 10. Save audit outputs and QC summary
# -----------------------------------------------------------------------------

# Define the output directory.
audit_output_dir <- file.path(
  project_root,
  "data/interim/colocalization/variant_mapping/",
  "mapping_ambiguity_audit"
)

# Create the directory if it does not already exist.
dir.create(
  audit_output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Define output paths.
candidate_audit_output <- file.path(
  audit_output_dir,
  "candidate_mapping_audit.tsv"
)

marker_summary_output <- file.path(
  audit_output_dir,
  "marker_mapping_summary.tsv"
)

qc_summary_output <- file.path(
  audit_output_dir,
  "mapping_audit_qc_summary.tsv"
)

# Write the candidate-level and marker-level tables.
fwrite(
  candidate_mapping_audit,
  candidate_audit_output,
  sep = "\t"
)

fwrite(
  marker_mapping_summary,
  marker_summary_output,
  sep = "\t"
)

# Create a compact QC summary.
qc_summary <- data.table(
  check = c(
    "source_candidate_relationship_count",
    "annotated_candidate_relationship_count",
    "source_marker_count",
    "candidate_set_agreement",
    "annotation_identity_checks",
    "annotation_candidate_return_checks"
  ),
  expected = c(
    11211,
    11211,
    5603,
    "PASS",
    "PASS",
    "PASS"
  ),
  observed = c(
    nrow(source_candidate_relationships),
    nrow(annotated_candidate_relationships),
    uniqueN(candidate_relationships$MarkerName),
    ifelse(
      nrow(source_candidates_missing) == 0 &&
        nrow(unexpected_annotated_candidates) == 0,
      "PASS",
      "FAIL"
    ),
    ifelse(nrow(identity_check_failures) == 0, "PASS", "FAIL"),
    ifelse(nrow(candidate_return_failures) == 0, "PASS", "FAIL")
  )
)

# Write the QC summary.
fwrite(
  qc_summary,
  qc_summary_output,
  sep = "\t"
)

cat("\nAudit outputs saved:\n")
cat(candidate_audit_output, "\n")
cat(marker_summary_output, "\n")
cat(qc_summary_output, "\n")


