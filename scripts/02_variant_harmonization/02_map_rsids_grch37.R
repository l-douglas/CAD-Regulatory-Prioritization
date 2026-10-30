
# ============================================================
# Script: 02_map_rsids_grch37.R
# Project: CAD Regulatory Variant Prioritization
#
# Purpose:
# Map rsIDs in the Aragam et al. (2022) CAD credible sets
# to GRCh37 coordinates using the Ensembl GRCh37 REST API.
#
# Also parse position-based variant identifiers already
# containing chromosome, position, REF, and ALT information.
#
# Inputs:
#   data/processed/credible_sets_clean.csv
#
# Outputs:
#   data/interim/ensembl_grch37_raw/
#   data/processed/variant_mappings_grch37.csv
#   results/tables/variant_mapping_qc.csv
#
# ============================================================


# 1. SETUP ----------------------------------------------------

input_file <- file.path(
  "data", "processed", "credible_sets_clean.csv"
)

raw_output_dir <- file.path(
  "data", "interim", "ensembl_grch37_raw"
)

processed_output_dir <- file.path(
  "data", "processed"
)

results_output_dir <- file.path(
  "results", "tables"
)

dir.create(raw_output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(processed_output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_output_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(input_file)) {
  stop("Input file not found: ", input_file)
}

if (!requireNamespace("httr2", quietly = TRUE)) {
  stop("Package 'httr2' is not installed.")
}

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("Package 'jsonlite' is not installed.")
}


# 2. IMPORT AND VALIDATE INPUT -------------------------------

credible_sets <- read.csv(
  input_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (!all(c("FGWAS_region", "rsID", "PPA") %in% names(credible_sets))) {
  stop("Input file is missing one or more expected columns.")
}

credible_sets$rsID <- trimws(as.character(credible_sets$rsID))

if (any(is.na(credible_sets$rsID) | credible_sets$rsID == "")) {
  stop("Missing or blank variant identifiers detected.")
}

if (anyDuplicated(credible_sets$rsID) > 0) {
  stop("Repeated variant identifiers detected. Review before mapping.")
}

if (nrow(credible_sets) != 1514) {
  warning("Expected 1,514 records; found ", nrow(credible_sets), ".")
}


# 3. SEPARATE IDENTIFIER TYPES -------------------------------

is_rsid <- grepl("^rs[0-9]+$", credible_sets$rsID)

rsids <- unique(credible_sets$rsID[is_rsid])

position_ids <- credible_sets[!is_rsid, , drop = FALSE]

message("Total records: ", nrow(credible_sets))
message("Standard rsIDs: ", length(rsids))
message("Position-based identifiers: ", nrow(position_ids))


# 4. CONFIGURE ENSEMBL GRCh37 API ----------------------------

server <- "https://grch37.rest.ensembl.org"

endpoint <- paste0(
  server,
  "/variation/homo_sapiens"
)

batch_size <- 200

batches <- split(
  rsids,
  ceiling(seq_along(rsids) / batch_size)
)

message("Number of API batches: ", length(batches))


# 5. RETRIEVE AND SAVE RAW API RESPONSES ---------------------

raw_responses <- vector("list", length(batches))

for (i in seq_along(batches)) {
  
  message(
    "Submitting batch ",
    i, " of ", length(batches),
    " (", length(batches[[i]]), " rsIDs)"
  )
  
  response <- httr2::request(endpoint) |>
    httr2::req_method("POST") |>
    httr2::req_headers(
      Accept = "application/json"
    ) |>
    httr2::req_body_json(
      list(ids = as.list(batches[[i]]))
    ) |>
    httr2::req_retry(
      max_tries = 4,
      retry_on_failure = TRUE
    ) |>
    httr2::req_perform()
  
  status <- httr2::resp_status(response)
  
  if (status != 200) {
    stop(
      "Ensembl API request failed for batch ",
      i, ". HTTP status: ", status
    )
  }
  
  response_text <- httr2::resp_body_string(response)
  
  # Save raw JSON response for reproducibility.
  raw_file <- file.path(
    raw_output_dir,
    sprintf("ensembl_batch_%02d.json", i)
  )
  
  writeLines(response_text, raw_file)
  
  raw_responses[[i]] <- jsonlite::fromJSON(
    response_text,
    simplifyVector = FALSE
  )
  
  # Brief pause between requests.
  Sys.sleep(0.5)
}


# 6. COMBINE RAW API RESULTS ---------------------------------

ensembl_results <- unlist(
  raw_responses,
  recursive = FALSE
)

# Ensure results are named by their original rsID.
if (is.null(names(ensembl_results))) {
  stop("Could not recover rsID names from API responses.")
}


# 7. EXTRACT ALL RETURNED MAPPINGS ---------------------------

mapping_rows <- list()

row_counter <- 1

for (rsid in names(ensembl_results)) {
  
  variant_record <- ensembl_results[[rsid]]
  
  mappings <- variant_record$mappings
  
  if (is.null(mappings) || length(mappings) == 0) {
    mapping_rows[[row_counter]] <- data.frame(
      rsID = rsid,
      Mapping_index = NA_integer_,
      Assembly = NA_character_,
      Chromosome = NA_character_,
      Start = NA_integer_,
      End = NA_integer_,
      Allele_string = NA_character_,
      Strand = NA_integer_,
      Mapping_status = "No mapping returned",
      stringsAsFactors = FALSE
    )
    
    row_counter <- row_counter + 1
    next
  }
  
  for (j in seq_along(mappings)) {
    
    mapping <- mappings[[j]]
    
    mapping_rows[[row_counter]] <- data.frame(
      rsID = rsid,
      Mapping_index = j,
      Assembly = if (is.null(mapping$assembly_name)) NA_character_ else mapping$assembly_name,
      Chromosome = if (is.null(mapping$seq_region_name)) NA_character_ else mapping$seq_region_name,
      Start = if (is.null(mapping$start)) NA_integer_ else as.integer(mapping$start),
      End = if (is.null(mapping$end)) NA_integer_ else as.integer(mapping$end),
      Allele_string = if (is.null(mapping$allele_string)) NA_character_ else mapping$allele_string,
      Strand = if (is.null(mapping$strand)) NA_integer_ else as.integer(mapping$strand),
      Mapping_status = "Mapped",
      stringsAsFactors = FALSE
    )
    
    row_counter <- row_counter + 1
  }
}

rsid_mappings <- do.call(rbind, mapping_rows)


# 8. PARSE POSITION-BASED IDENTIFIERS ------------------------

position_pattern <- "^([0-9]+):([0-9]+)_([ACGTN]+)_([ACGTN]+)$"

position_matches <- regmatches(
  position_ids$rsID,
  regexec(position_pattern, position_ids$rsID)
)

position_parsed <- data.frame(
  rsID = position_ids$rsID,
  Mapping_index = 1L,
  Assembly = "GRCh37",
  Chromosome = vapply(
    position_matches,
    function(x) if (length(x) == 5) x[2] else NA_character_,
    character(1)
  ),
  Start = as.integer(vapply(
    position_matches,
    function(x) if (length(x) == 5) x[3] else NA_character_,
    character(1)
  )),
  End = as.integer(vapply(
    position_matches,
    function(x) if (length(x) == 5) x[3] else NA_character_,
    character(1)
  )),
  REF = vapply(
    position_matches,
    function(x) if (length(x) == 5) x[4] else NA_character_,
    character(1)
  ),
  ALT = vapply(
    position_matches,
    function(x) if (length(x) == 5) x[5] else NA_character_,
    character(1)
  ),
  Strand = NA_integer_,
  Mapping_status = "Parsed from identifier",
  stringsAsFactors = FALSE
)

if (any(is.na(position_parsed$Chromosome))) {
  stop("One or more position-based identifiers could not be parsed.")
}


# 9. COMBINE MAPPING RESULTS ---------------------------------

rsid_mappings$REF <- NA_character_
rsid_mappings$ALT <- NA_character_

# Retain the complete allele string without assuming its order
# represents a simple REF/ALT pair.

combined_mappings <- rbind(
  rsid_mappings[, names(position_parsed)],
  position_parsed
)

# Add original PPA and FGWAS region information.
combined_mappings <- merge(
  combined_mappings,
  credible_sets[, c("rsID", "FGWAS_region", "PPA")],
  by = "rsID",
  all = TRUE,
  sort = FALSE
)

combined_mappings$Assembly_verified <- (
  combined_mappings$Assembly == "GRCh37"
)


# 10. QUALITY CONTROL ----------------------------------------

mapping_counts <- aggregate(
  Mapping_index ~ rsID,
  data = rsid_mappings,
  FUN = function(x) sum(!is.na(x))
)

names(mapping_counts)[2] <- "Number_of_mappings"

qc <- data.frame(
  Metric = c(
    "Total credible-set records",
    "rsIDs submitted",
    "Position-based identifiers",
    "rsIDs with at least one mapping",
    "rsIDs with no mapping",
    "rsIDs with multiple mappings",
    "Position identifiers parsed",
    "Mappings not labeled GRCh37"
  ),
  Value = c(
    nrow(credible_sets),
    length(rsids),
    nrow(position_parsed),
    sum(mapping_counts$Number_of_mappings >= 1),
    sum(mapping_counts$Number_of_mappings == 0),
    sum(mapping_counts$Number_of_mappings > 1),
    nrow(position_parsed),
    sum(
      !is.na(rsid_mappings$Assembly) &
        rsid_mappings$Assembly != "GRCh37"
    )
  )
)

print(qc)


# 11. EXPORT OUTPUTS -----------------------------------------

write.csv(
  combined_mappings,
  file.path(
    processed_output_dir,
    "variant_mappings_grch37.csv"
  ),
  row.names = FALSE
)

write.csv(
  qc,
  file.path(
    results_output_dir,
    "variant_mapping_qc.csv"
  ),
  row.names = FALSE
)

message("GRCh37 mapping workflow completed.")
