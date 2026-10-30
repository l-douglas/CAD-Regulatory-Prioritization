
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



# 6. RESOLVE ORIGINAL IDs TO ENSEMBL RECORDS ------------------

# Collect all records returned by Ensembl.
# The record name may differ from the original submitted rsID
# when dbSNP identifiers have been merged.

ensembl_records <- list()

for (i in seq_along(raw_responses)) {
  
  batch <- raw_responses[[i]]
  
  for (record_key in names(batch)) {
    
    variant_record <- batch[[record_key]]
    
    record_name <- if (is.null(variant_record$name)) {
      record_key
    } else {
      variant_record$name
    }
    
    ensembl_records[[length(ensembl_records) + 1]] <- list(
      record_key = record_key,
      record_name = record_name,
      batch = i,
      record = variant_record
    )
  }
}

message("Ensembl records retrieved: ", length(ensembl_records))


# Match each original submitted rsID to an Ensembl record.

identifier_reconciliation <- data.frame(
  Original_rsID = rsids,
  Ensembl_rsID = NA_character_,
  Resolution_status = NA_character_,
  Match_count = integer(length(rsids)),
  stringsAsFactors = FALSE
)

# Preserve the original rsIDs as the names of this list.
# This allows Section 7 to continue using the original IDs.

ensembl_results <- setNames(
  vector("list", length(rsids)),
  rsids
)

for (i in seq_along(rsids)) {
  
  original_id <- rsids[i]
  
  # First, look for a direct record-name or record-key match.
  direct_matches <- which(vapply(
    ensembl_records,
    function(x) {
      identical(x$record_key, original_id) ||
        identical(x$record_name, original_id)
    },
    logical(1)
  ))
  
  # If no direct match exists, search the synonym fields.
  synonym_matches <- which(vapply(
    ensembl_records,
    function(x) {
      
      synonyms <- unlist(
        x$record$synonyms,
        use.names = FALSE
      )
      
      original_id %in% synonyms
    },
    logical(1)
  ))
  
  if (length(direct_matches) == 1) {
    
    selected_index <- direct_matches[1]
    
    identifier_reconciliation$Ensembl_rsID[i] <-
      ensembl_records[[selected_index]]$record_name
    
    identifier_reconciliation$Resolution_status[i] <-
      "Direct match"
    
    identifier_reconciliation$Match_count[i] <- 1L
    
    ensembl_results[[original_id]] <-
      ensembl_records[[selected_index]]$record
    
  } else if (length(direct_matches) > 1) {
    
    identifier_reconciliation$Resolution_status[i] <-
      "Multiple direct matches"
    
    identifier_reconciliation$Match_count[i] <-
      length(direct_matches)
    
  } else if (length(synonym_matches) == 1) {
    
    selected_index <- synonym_matches[1]
    
    identifier_reconciliation$Ensembl_rsID[i] <-
      ensembl_records[[selected_index]]$record_name
    
    identifier_reconciliation$Resolution_status[i] <-
      "Resolved via synonym"
    
    identifier_reconciliation$Match_count[i] <- 1L
    
    ensembl_results[[original_id]] <-
      ensembl_records[[selected_index]]$record
    
  } else if (length(synonym_matches) > 1) {
    
    identifier_reconciliation$Resolution_status[i] <-
      "Multiple synonym matches"
    
    identifier_reconciliation$Match_count[i] <-
      length(synonym_matches)
    
  } else {
    
    identifier_reconciliation$Resolution_status[i] <-
      "Unresolved"
    
    identifier_reconciliation$Match_count[i] <- 0L
  }
}


# Export identifier reconciliation for review.

write.csv(
  identifier_reconciliation,
  file.path(
    results_output_dir,
    "rsid_identifier_reconciliation.csv"
  ),
  row.names = FALSE
)


# Summarize identifier resolution.

print(table(identifier_reconciliation$Resolution_status))

message(
  "Original rsIDs submitted: ", length(rsids),
  "\nResolved directly: ",
  sum(identifier_reconciliation$Resolution_status == "Direct match"),
  "\nResolved through synonyms: ",
  sum(identifier_reconciliation$Resolution_status == "Resolved via synonym"),
  "\nUnresolved: ",
  sum(identifier_reconciliation$Resolution_status == "Unresolved")
)




# 7. EXTRACT ALL RETURNED MAPPINGS ---------------------------

mapping_rows <- list()

row_counter <- 1

for (original_id in rsids) {
  
  # Retrieve the Ensembl record associated with the original ID.
  variant_record <- ensembl_results[[original_id]]
  
  # Retrieve the corresponding Ensembl record name.
  reconciliation_index <- match(
    original_id,
    identifier_reconciliation$Original_rsID
  )
  
  ensembl_id <- identifier_reconciliation$Ensembl_rsID[
    reconciliation_index
  ]
  
  resolution_status <- identifier_reconciliation$Resolution_status[
    reconciliation_index
  ]
  
  # Handle identifiers that Ensembl could not resolve.
  if (is.null(variant_record)) {
    
    mapping_rows[[row_counter]] <- data.frame(
      rsID = original_id,
      Ensembl_rsID = NA_character_,
      Mapping_index = NA_integer_,
      Assembly = NA_character_,
      Chromosome = NA_character_,
      Start = NA_integer_,
      End = NA_integer_,
      Allele_string = NA_character_,
      Strand = NA_integer_,
      Mapping_status = "Unresolved identifier",
      stringsAsFactors = FALSE
    )
    
    row_counter <- row_counter + 1
    next
  }
  
  # Extract genomic mappings from the Ensembl record.
  mappings <- variant_record$mappings
  
  # Handle recognized identifiers without genomic mappings.
  if (is.null(mappings) || length(mappings) == 0) {
    
    mapping_rows[[row_counter]] <- data.frame(
      rsID = original_id,
      Ensembl_rsID = ensembl_id,
      Mapping_index = NA_integer_,
      Assembly = NA_character_,
      Chromosome = NA_character_,
      Start = NA_integer_,
      End = NA_integer_,
      Allele_string = NA_character_,
      Strand = NA_integer_,
      Mapping_status = "No genomic mapping returned",
      stringsAsFactors = FALSE
    )
    
    row_counter <- row_counter + 1
    next
  }
  
  # Extract each genomic mapping separately.
  for (j in seq_along(mappings)) {
    
    mapping <- mappings[[j]]
    
    mapping_rows[[row_counter]] <- data.frame(
      rsID = original_id,
      Ensembl_rsID = ensembl_id,
      Mapping_index = j,
      Assembly = if (is.null(mapping$assembly_name)) {
        NA_character_
      } else {
        mapping$assembly_name
      },
      Chromosome = if (is.null(mapping$seq_region_name)) {
        NA_character_
      } else {
        mapping$seq_region_name
      },
      Start = if (is.null(mapping$start)) {
        NA_integer_
      } else {
        as.integer(mapping$start)
      },
      End = if (is.null(mapping$end)) {
        NA_integer_
      } else {
        as.integer(mapping$end)
      },
      Allele_string = if (is.null(mapping$allele_string)) {
        NA_character_
      } else {
        mapping$allele_string
      },
      Strand = if (is.null(mapping$strand)) {
        NA_integer_
      } else {
        as.integer(mapping$strand)
      },
      Mapping_status = "Mapped",
      stringsAsFactors = FALSE
    )
    
    row_counter <- row_counter + 1
  }
}

# Combine all extracted mapping records.
rsid_mappings <- do.call(rbind, mapping_rows)

# Reset row names.
rownames(rsid_mappings) <- NULL

message("rsID mapping records extracted: ", nrow(rsid_mappings))
message(
  "Distinct original rsIDs represented: ",
  length(unique(rsid_mappings$rsID))
)




# 8. PARSE POSITION-BASED IDENTIFIERS ------------------------

position_pattern <- "^([0-9]+):([0-9]+)_([ACGTN]+)_([ACGTN]+)$"

position_matches <- regmatches(
  position_ids$rsID,
  regexec(position_pattern, position_ids$rsID)
)

position_parsed <- data.frame(
  rsID = position_ids$rsID,
  Ensembl_rsID = NA_character_,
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
  
  Allele_string = NA_character_,
  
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

message(
  "Position-based identifiers successfully parsed: ",
  nrow(position_parsed)
)




# 9. COMBINE MAPPING RESULTS ---------------------------------

# Add REF and ALT columns to the Ensembl mapping results.
# Ensembl allele information is retained separately in Allele_string.

rsid_mappings$REF <- NA_character_
rsid_mappings$ALT <- NA_character_

# Combine Ensembl-resolved rsIDs and position-based variants.
combined_mappings <- rbind(
  rsid_mappings,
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

# Indicate whether the assembly is explicitly labeled GRCh37.
combined_mappings$Assembly_verified <- (
  combined_mappings$Assembly == "GRCh37"
)

# Reset row names.
rownames(combined_mappings) <- NULL

message(
  "Total combined mapping records: ",
  nrow(combined_mappings)
)

message(
  "Distinct original variant identifiers: ",
  length(unique(combined_mappings$rsID))
)




# 10. QUALITY CONTROL ----------------------------------------

# Count genomic mappings for each successfully mapped original rsID.

mapping_counts <- aggregate(
  Mapping_index ~ rsID,
  data = rsid_mappings[
    rsid_mappings$Mapping_status == "Mapped",
  ],
  FUN = function(x) sum(!is.na(x))
)

names(mapping_counts)[2] <- "Number_of_mappings"

# Identify original rsIDs with at least one genomic mapping.

mapped_ids <- unique(
  rsid_mappings$rsID[
    rsid_mappings$Mapping_status == "Mapped"
  ]
)

# Identify unresolved original rsIDs.

unresolved_ids <- identifier_reconciliation$Original_rsID[
  identifier_reconciliation$Resolution_status == "Unresolved"
]

# Count identifier-resolution categories.

direct_matches <- sum(
  identifier_reconciliation$Resolution_status == "Direct match"
)

synonym_matches <- sum(
  identifier_reconciliation$Resolution_status == "Resolved via synonym"
)

# Count multiple-mapped identifiers.

multiple_mapped_ids <- sum(
  mapping_counts$Number_of_mappings > 1
)

# Count mappings not labeled GRCh37.

non_grch37_mappings <- sum(
  !is.na(rsid_mappings$Assembly) &
    rsid_mappings$Assembly != "GRCh37"
)

# Compile QC summary.

qc <- data.frame(
  Metric = c(
    "Total credible-set records",
    "rsIDs submitted",
    "Position-based identifiers",
    "Ensembl records retrieved",
    "rsIDs resolved directly",
    "rsIDs resolved through synonyms",
    "rsIDs with at least one genomic mapping",
    "Unresolved rsIDs",
    "rsIDs with multiple genomic mappings",
    "Total Ensembl genomic mapping records",
    "Position identifiers parsed",
    "Mappings not labeled GRCh37"
  ),
  
  Value = c(
    nrow(credible_sets),
    length(rsids),
    nrow(position_ids),
    length(ensembl_records),
    direct_matches,
    synonym_matches,
    length(mapped_ids),
    length(unresolved_ids),
    multiple_mapped_ids,
    sum(mapping_counts$Number_of_mappings),
    nrow(position_parsed),
    non_grch37_mappings
  )
)

print(qc)




# 11. EXPORT OUTPUTS -----------------------------------------

# 1. Export the complete variant mapping table.

write.csv(
  combined_mappings,
  file.path(
    processed_output_dir,
    "variant_mappings_grch37.csv"
  ),
  row.names = FALSE,
  na = ""
)


# 2. Export the identifier reconciliation table.

write.csv(
  identifier_reconciliation,
  file.path(
    results_output_dir,
    "rsid_identifier_reconciliation.csv"
  ),
  row.names = FALSE,
  na = ""
)


# 3. Export the mapping quality-control summary.

write.csv(
  qc,
  file.path(
    results_output_dir,
    "variant_mapping_qc.csv"
  ),
  row.names = FALSE,
  na = ""
)


# Confirm successful export.

message("GRCh37 mapping workflow completed.")

message(
  "Mapping table: ",
  file.path(
    processed_output_dir,
    "variant_mappings_grch37.csv"
  )
)

message(
  "Identifier reconciliation: ",
  file.path(
    results_output_dir,
    "rsid_identifier_reconciliation.csv"
  )
)

message(
  "QC summary: ",
  file.path(
    results_output_dir,
    "variant_mapping_qc.csv"
  )
)


message("GRCh37 mapping workflow completed.")
