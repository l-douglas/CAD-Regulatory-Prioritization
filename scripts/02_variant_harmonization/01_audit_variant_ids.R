
# Audit variant identifiers in the supplied CAD credible sets
# Input: data/processed/credible_sets_clean.csv
# Output: results/tables/variant_id_audit.csv

input_file <- file.path("data", "processed", "credible_sets_clean.csv")

if (!file.exists(input_file)) {
  stop("Input file not found: ", input_file)
}

credible_sets <- read.csv(
  input_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Check that the expected identifier column is present.
if (!"rsID" %in% names(credible_sets)) {
  stop("Expected column 'rsID' was not found.")
}

rsid <- trimws(as.character(credible_sets$rsID))

missing_id <- is.na(rsid) | rsid == ""
standard_rsid <- !missing_id & grepl("^rs[0-9]+$", rsid)

# Summarize the identifiers before attempting coordinate mapping.
audit <- data.frame(
  Metric = c(
    "Total variant records",
    "Missing or blank identifiers",
    "Standard rsID-format records",
    "Nonstandard identifier records",
    "Distinct nonmissing identifiers",
    "Records with a repeated identifier",
    "Distinct FGWAS regions"
  ),
  Value = c(
    nrow(credible_sets),
    sum(missing_id),
    sum(standard_rsid),
    sum(!missing_id & !standard_rsid),
    length(unique(rsid[!missing_id])),
    sum(duplicated(rsid[!missing_id])),
    length(unique(credible_sets$FGWAS_region))
  )
)

print(audit)

# Inspect any identifiers that need special handling.
nonstandard_ids <- unique(rsid[!missing_id & !standard_rsid])
print(nonstandard_ids)

# Extract fields from position-based variant identifiers.
# This parses the format; it does not validate the genome assembly.

position_ids <- data.frame(
  rsID = nonstandard_ids,
  stringsAsFactors = FALSE
)

pattern <- "^([0-9]+):([0-9]+)_([ACGTN]+)_([ACGTN]+)$"

matches <- regmatches(
  position_ids$rsID,
  regexec(pattern, position_ids$rsID)
)

position_ids$Chromosome <- vapply(
  matches, function(x) if (length(x) == 5) x[2] else NA_character_,
  character(1)
)

position_ids$Position <- vapply(
  matches, function(x) if (length(x) == 5) x[3] else NA_character_,
  character(1)
)

position_ids$REF <- vapply(
  matches, function(x) if (length(x) == 5) x[4] else NA_character_,
  character(1)
)

position_ids$ALT <- vapply(
  matches, function(x) if (length(x) == 5) x[5] else NA_character_,
  character(1)
)

print(position_ids)

# Save the summary.
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

write.csv(
  audit,
  "results/tables/variant_id_audit.csv",
  row.names = FALSE
)
