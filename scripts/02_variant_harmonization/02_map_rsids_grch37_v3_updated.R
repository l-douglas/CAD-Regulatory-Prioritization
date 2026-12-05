
# ============================================================
# Script: 02_map_rsids_grch37_v3.R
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




# 6B. RESOLVE REMAINING IDs THROUGH dbSNP ---------------------

ncbi_server <- "https://api.ncbi.nlm.nih.gov/variation/v0"

# Track additional dbSNP information separately from Ensembl.
identifier_reconciliation$dbSNP_current_rsID <- NA_character_
identifier_reconciliation$dbSNP_merge_status <- NA_character_

dbsnp_mappings <- list()

unresolved_indices <- which(
  identifier_reconciliation$Resolution_status == "Unresolved"
)

for (i in unresolved_indices) {
  
  original_id <- identifier_reconciliation$Original_rsID[i]
  
  message("Checking dbSNP merge history for ", original_id)
  
  # Retrieve the original RefSNP record.
  original_response <- httr2::request(
    paste0(
      ncbi_server,
      "/refsnp/",
      sub("^rs", "", original_id)
    )
  ) |>
    httr2::req_headers(Accept = "application/json") |>
    httr2::req_retry(max_tries = 4) |>
    httr2::req_perform()
  
  original_record <- jsonlite::fromJSON(
    httr2::resp_body_string(original_response),
    simplifyVector = FALSE
  )
  
  # Confirm that the original record has merge information.
  merged_data <- original_record$merged_snapshot_data
  
  if (is.null(merged_data) ||
      is.null(merged_data$merged_into) ||
      length(merged_data$merged_into) != 1) {
    
    identifier_reconciliation$dbSNP_merge_status[i] <-
      "No unique merge destination"
    
    next
  }
  
  current_id <- paste0(
    "rs",
    merged_data$merged_into[[1]]
  )
  
  # Retrieve the current RefSNP record.
  current_response <- httr2::request(
    paste0(
      ncbi_server,
      "/refsnp/",
      sub("^rs", "", current_id)
    )
  ) |>
    httr2::req_headers(Accept = "application/json") |>
    httr2::req_retry(max_tries = 4) |>
    httr2::req_perform()
  
  current_record <- jsonlite::fromJSON(
    httr2::resp_body_string(current_response),
    simplifyVector = FALSE
  )
  
  if (is.null(current_record$primary_snapshot_data)) {
    
    identifier_reconciliation$dbSNP_merge_status[i] <-
      "Destination is not a primary record"
    
    next
  }
  
  # Find the chromosome-level GRCh37 placement.
  placements <- current_record$primary_snapshot_data$placements_with_allele
  
  grch37_indices <- which(vapply(
    placements,
    function(p) {
      
      annotations <- p$placement_annot$seq_id_traits_by_assembly
      
      any(vapply(
        annotations,
        function(a) {
          identical(a$assembly_name, "GRCh37.p13") &&
            isTRUE(a$is_chromosome) &&
            !isTRUE(a$is_alt) &&
            !isTRUE(a$is_patch)
        },
        logical(1)
      ))
    },
    logical(1)
  ))
  
  if (length(grch37_indices) != 1) {
    
    identifier_reconciliation$dbSNP_merge_status[i] <-
      "No unique chromosome-level GRCh37 placement"
    
    next
  }
  
  placement <- placements[[grch37_indices]]
  
  alleles <- lapply(
    placement$alleles,
    function(a) a$allele$spdi
  )
  
  # Identify the reference and alternate alleles.
  reference_indices <- which(vapply(
    alleles,
    function(a) {
      identical(a$deleted_sequence, a$inserted_sequence)
    },
    logical(1)
  ))
  
  alternate_indices <- which(vapply(
    alleles,
    function(a) {
      !identical(a$deleted_sequence, a$inserted_sequence)
    },
    logical(1)
  ))
  
  if (length(reference_indices) != 1 ||
      length(alternate_indices) != 1) {
    
    identifier_reconciliation$dbSNP_merge_status[i] <-
      "Unable to identify unique REF/ALT alleles"
    
    next
  }
  
  ref_spdi <- alleles[[reference_indices]]
  alt_spdi <- alleles[[alternate_indices]]
  
  # Verify that both alleles describe the same variant position.
  if (!identical(ref_spdi$position, alt_spdi$position) ||
      !identical(ref_spdi$deleted_sequence, alt_spdi$deleted_sequence) ||
      !identical(ref_spdi$seq_id, alt_spdi$seq_id)) {
    
    identifier_reconciliation$dbSNP_merge_status[i] <-
      "Inconsistent allele representations"
    
    next
  }
  
  # Convert SPDI zero-based position to one-based coordinates.
  start_position <- as.integer(ref_spdi$position) + 1L
  
  end_position <- as.integer(
    ref_spdi$position + nchar(ref_spdi$deleted_sequence)
  )
  
  chromosome <- sub(
    "^NC_0*([0-9]+)\\..*$",
    "\\1",
    placement$seq_id
  )
  
  dbsnp_mappings[[length(dbsnp_mappings) + 1]] <- data.frame(
    rsID = original_id,
    Ensembl_rsID = NA_character_,
    dbSNP_current_rsID = current_id,
    Mapping_index = 1L,
    Assembly = "GRCh37",
    Chromosome = chromosome,
    Start = start_position,
    End = end_position,
    Allele_string = paste(
      ref_spdi$deleted_sequence,
      alt_spdi$inserted_sequence,
      sep = "/"
    ),
    REF = ref_spdi$deleted_sequence,
    ALT = alt_spdi$inserted_sequence,
    Strand = 1L,
    Mapping_status = "Resolved via dbSNP merge",
    stringsAsFactors = FALSE
  )
  
  identifier_reconciliation$Ensembl_rsID[i] <- NA_character_
  identifier_reconciliation$dbSNP_current_rsID[i] <- current_id
  identifier_reconciliation$Resolution_status[i] <-
    "Resolved via dbSNP merge"
  
  identifier_reconciliation$dbSNP_merge_status[i] <-
    "Resolved with GRCh37 chromosome placement"
  
  message(original_id, " resolved to ", current_id)
  
  Sys.sleep(0.5)
}

# Combine dbSNP mapping records.
if (length(dbsnp_mappings) > 0) {
  dbsnp_mappings <- do.call(rbind, dbsnp_mappings)
} else {
  dbsnp_mappings <- data.frame()
}

message(
  "Resolved through dbSNP: ",
  sum(identifier_reconciliation$Resolution_status ==
        "Resolved via dbSNP merge")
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
  if (is.null(variant_record) &&
      resolution_status == "Resolved via dbSNP merge") {
    
    # This identifier was resolved through dbSNP.
    # Its genomic mapping will be added in Section 9.
    next
    
  } else if (is.null(variant_record)) {
    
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

# Add REF, ALT, and dbSNP identifier columns to Ensembl mappings.

rsid_mappings$REF <- NA_character_
rsid_mappings$ALT <- NA_character_
rsid_mappings$dbSNP_current_rsID <- NA_character_

# Add dbSNP identifier column to position-based mappings.

position_parsed$dbSNP_current_rsID <- NA_character_

# Standardize column order across all three mapping sources.

mapping_columns <- c(
  "rsID",
  "Ensembl_rsID",
  "dbSNP_current_rsID",
  "Mapping_index",
  "Assembly",
  "Chromosome",
  "Start",
  "End",
  "Allele_string",
  "REF",
  "ALT",
  "Strand",
  "Mapping_status"
)

rsid_mappings <- rsid_mappings[, mapping_columns]
position_parsed <- position_parsed[, mapping_columns]
dbsnp_mappings <- dbsnp_mappings[, mapping_columns]

# Combine Ensembl, dbSNP, and position-based mappings.

combined_mappings <- rbind(
  rsid_mappings,
  dbsnp_mappings,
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
  combined_mappings$rsID[
    combined_mappings$Mapping_status %in% c(
      "Mapped",
      "Resolved via dbSNP merge",
      "Parsed from identifier"
    )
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

dbsnp_matches <- sum(
  identifier_reconciliation$Resolution_status ==
    "Resolved via dbSNP merge"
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
    "rsIDs resolved through dbSNP merges",
    "rsIDs with at least one genomic mapping or parsed position",
    "Unresolved rsIDs",
    "rsIDs with multiple Ensembl genomic mappings",
    "Total Ensembl genomic mapping records",
    "dbSNP genomic mapping records",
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
    dbsnp_matches,
    length(mapped_ids),
    length(unresolved_ids),
    multiple_mapped_ids,
    sum(mapping_counts$Number_of_mappings),
    nrow(dbsnp_mappings),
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


# 12. CREATE PRIMARY-CHROMOSOME MAPPING TABLE -----------------

# Retain primary chromosome mappings for overlap with the GRCh37
# regulatory intervals. Alternate loci and patch sequences remain
# preserved in the complete mapping table exported above.

primary_chromosomes <- c(as.character(1:22), "X", "Y", "MT")

variant_mappings_primary <- combined_mappings[
  !is.na(combined_mappings$Chromosome) &
    combined_mappings$Chromosome %in% primary_chromosomes,
  ,
  drop = FALSE
]

variant_mappings_primary <- variant_mappings_primary[
  order(variant_mappings_primary$rsID),
  ,
  drop = FALSE
]

# Identify insertion-style representations. Ensembl can represent
# insertions with an empty reference allele (e.g., -/C), for which
# End is one base less than Start. Preserve these coordinates as
# returned; do not convert them into artificial one-base intervals.
insertion_style <- !is.na(variant_mappings_primary$Allele_string) &
  grepl("^-/", trimws(variant_mappings_primary$Allele_string))

# Validate mapping completeness, uniqueness, assembly, and coordinates.
if (anyDuplicated(variant_mappings_primary$rsID)) {
  stop("More than one primary-chromosome mapping exists for at least one variant.")
}

if (!setequal(variant_mappings_primary$rsID, credible_sets$rsID)) {
  missing_primary_ids <- setdiff(
    credible_sets$rsID,
    variant_mappings_primary$rsID
  )
  extra_primary_ids <- setdiff(
    variant_mappings_primary$rsID,
    credible_sets$rsID
  )

  stop(
    "Primary-chromosome mapping inventory does not match the credible sets. ",
    "Missing variants: ", length(missing_primary_ids),
    "; extra variants: ", length(extra_primary_ids), "."
  )
}

if (any(
  is.na(variant_mappings_primary$Start) |
    is.na(variant_mappings_primary$End) |
    variant_mappings_primary$Start < 1
)) {
  stop("Missing or invalid genomic coordinates detected.")
}

if (any(
  variant_mappings_primary$End[insertion_style] !=
    variant_mappings_primary$Start[insertion_style] - 1
)) {
  stop("Insertion-style records do not have the expected End = Start - 1 relationship.")
}

if (any(
  variant_mappings_primary$End[!insertion_style] <
    variant_mappings_primary$Start[!insertion_style]
)) {
  stop("Non-insertion records contain reversed genomic coordinates.")
}

if (any(variant_mappings_primary$Assembly != "GRCh37")) {
  stop("Non-GRCh37 records found in the primary-chromosome mapping table.")
}

# Summarize the primary-chromosome mapping results.
cat("\nPrimary-chromosome mapping summary:\n")
cat("Mapping records: ", nrow(variant_mappings_primary), "\n", sep = "")
cat(
  "Unique variants: ",
  length(unique(variant_mappings_primary$rsID)),
  "\n",
  sep = ""
)
cat(
  "Insertion-style records (End = Start - 1): ",
  sum(insertion_style),
  "\n",
  sep = ""
)
cat(
  "Excluded noncanonical/unmapped records: ",
  nrow(combined_mappings) - nrow(variant_mappings_primary),
  "\n",
  sep = ""
)

# Export the analysis-ready primary-chromosome mapping table.
write.csv(
  variant_mappings_primary,
  file.path(
    processed_output_dir,
    "variant_mappings_grch37_primary.csv"
  ),
  row.names = FALSE,
  na = ""
)

message(
  "Primary-chromosome mapping table: ",
  file.path(
    processed_output_dir,
    "variant_mappings_grch37_primary.csv"
  )
)
message("GRCh37 mapping workflow completed successfully.")
