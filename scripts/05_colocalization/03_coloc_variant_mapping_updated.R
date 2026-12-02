# =============================================================================
# Script 03: Colocalization Variant Mapping and Harmonization
#
# Purpose:
#   Audit GWAS-to-dbSNP variant mappings and identify ambiguous or duplicated
#   variant identities before preparing colocalization inputs.
#
# Inputs:
#   - GWAS-to-dbSNP mapping results
#   - QC-filtered GWAS/eQTL associations
#
# Outputs:
#   - Mapping QC summaries
#   - Harmonized variant mapping table
#   - Unresolved mapping records
#
# =============================================================================


# -----------------------------------------------------------------------------
# 1. Project setup
# -----------------------------------------------------------------------------

project_root <- normalizePath(".", mustWork = TRUE)

if (!dir.exists(file.path(project_root, "data"))) {
  stop("Project root not detected. Run this script from the project root.")
}

library(jsonlite)

# -----------------------------------------------------------------------------
# 2. Input paths
# -----------------------------------------------------------------------------

mapping_file <- file.path(
  project_root,
  "data/interim/dbsnp_mapping/regional_gwas_dbsnp_mapping_long.tsv"
)

coloc_ready_file <- file.path(
  project_root,
  "data/interim/colocalization/coloc_ready_associations.tsv"
)


# -----------------------------------------------------------------------------
# 3. Verify input files
# -----------------------------------------------------------------------------

input_files <- c(
  mapping_file,
  coloc_ready_file
)

missing_files <- input_files[!file.exists(input_files)]

if (length(missing_files) > 0) {
  stop(
    "The following input files were not found:\n",
    paste(missing_files, collapse = "\n")
  )
}


# -----------------------------------------------------------------------------
# 4. Inspect input schemas
# -----------------------------------------------------------------------------

library(data.table)

mapping_preview <- fread(
  mapping_file,
  nrows = 5
)

coloc_preview <- fread(
  coloc_ready_file,
  nrows = 5
)

#cat("\nMapping file columns:\n")
#print(names(mapping_preview))

#cat("\nMapping file preview:\n")
#print(mapping_preview)

#cat("\nColocalization-ready file columns:\n")
#print(names(coloc_preview))

#cat("\nColocalization-ready file preview:\n")
#print(coloc_preview)


# -----------------------------------------------------------------------------
# 5. Load and audit GWAS-to-dbSNP mapping relationships
# -----------------------------------------------------------------------------

mapping_data <- fread(mapping_file)

# Confirm required mapping fields are present
required_mapping_columns <- c(
  "MarkerName",
  "CHR",
  "BP",
  "Allele1",
  "Allele2",
  "rsID",
  "REF",
  "ALT",
  "VC"
)

missing_mapping_columns <- setdiff(
  required_mapping_columns,
  names(mapping_data)
)

if (length(missing_mapping_columns) > 0) {
  stop(
    "Required mapping columns are missing: ",
    paste(missing_mapping_columns, collapse = ", ")
  )
}


# -----------------------------------------------------------------------------
# 6. Basic mapping inventory
# -----------------------------------------------------------------------------

mapping_inventory <- data.table(
  metric = c(
    "Total mapping records",
    "Unique GWAS MarkerName values",
    "Unique dbSNP rsIDs",
    "Unique MarkerName-rsID pairs",
    "Exact duplicate mapping records",
    "Records with missing MarkerName",
    "Records with missing rsID"
  ),
  value = c(
    nrow(mapping_data),
    uniqueN(mapping_data$MarkerName),
    uniqueN(mapping_data$rsID),
    uniqueN(mapping_data[, .(MarkerName, rsID)]),
    nrow(mapping_data) - nrow(unique(mapping_data)),
    sum(is.na(mapping_data$MarkerName)),
    sum(is.na(mapping_data$rsID))
  )
)

cat("\nMapping inventory:\n")
print(mapping_inventory)


# -----------------------------------------------------------------------------
# 7. Identify one-to-many GWAS variant mappings
# -----------------------------------------------------------------------------

marker_mapping_counts <- mapping_data[
  !is.na(MarkerName) & !is.na(rsID),
  .(n_rsIDs = uniqueN(rsID)),
  by = MarkerName
]

one_to_many_markers <- marker_mapping_counts[
  n_rsIDs > 1
]

cat("\nGWAS MarkerName values mapping to multiple rsIDs:\n")
print(nrow(one_to_many_markers))


# -----------------------------------------------------------------------------
# 8. Identify many-to-one rsID mappings
# -----------------------------------------------------------------------------

rsid_mapping_counts <- mapping_data[
  !is.na(MarkerName) & !is.na(rsID),
  .(n_MarkerNames = uniqueN(MarkerName)),
  by = rsID
]

many_to_one_rsIDs <- rsid_mapping_counts[
  n_MarkerNames > 1
]

cat("\nrsIDs associated with multiple GWAS MarkerName values:\n")
print(nrow(many_to_one_rsIDs))


# -----------------------------------------------------------------------------
# 9. Save mapping audit outputs
# -----------------------------------------------------------------------------

mapping_audit_dir <- file.path(
  project_root,
  "data/interim/colocalization/variant_mapping"
)

dir.create(
  mapping_audit_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

fwrite(
  mapping_inventory,
  file.path(mapping_audit_dir, "mapping_inventory.tsv"),
  sep = "\t"
)

fwrite(
  one_to_many_markers,
  file.path(mapping_audit_dir, "one_to_many_marker_mappings.tsv"),
  sep = "\t"
)

fwrite(
  many_to_one_rsIDs,
  file.path(mapping_audit_dir, "many_to_one_rsid_mappings.tsv"),
  sep = "\t"
)

cat(
  "\nMapping audit outputs written to:\n",
  mapping_audit_dir,
  "\n"
)

# -----------------------------------------------------------------------------
# 10. Characterize one-to-many MarkerName mappings
# -----------------------------------------------------------------------------

# Retain all candidate dbSNP records for affected GWAS variants
one_to_many_details <- mapping_data[
  MarkerName %chin% one_to_many_markers$MarkerName
]

# Summarize the candidate mappings for each affected MarkerName
one_to_many_summary <- one_to_many_details[
  ,
  .(
    n_rsIDs = uniqueN(rsID),
    n_chromosomes = uniqueN(CHR),
    n_positions = uniqueN(paste(CHR, BP, sep = ":")),
    n_ref_alt_pairs = uniqueN(paste(REF, ALT, sep = "_")),
    n_variant_classes = uniqueN(VC),
    candidate_rsIDs = paste(sort(unique(rsID)), collapse = ";")
  ),
  by = MarkerName
]

# Classify whether candidate rsIDs agree on chromosome and position
one_to_many_summary[
  ,
  same_chromosome := n_chromosomes == 1
]

one_to_many_summary[
  ,
  same_position := n_positions == 1
]

cat("\nOne-to-many mapping characteristics:\n")

print(
  one_to_many_summary[
    ,
    .(
      n_affected_markers = .N,
      same_chromosome = sum(same_chromosome),
      same_position = sum(same_position),
      multiple_positions = sum(n_positions > 1),
      multiple_ref_alt_pairs = sum(n_ref_alt_pairs > 1),
      multiple_variant_classes = sum(n_variant_classes > 1)
    )]
)

cat("\nDistribution of candidate rsID counts per MarkerName:\n")

print(
  one_to_many_summary[
    ,
    .N,
    by = n_rsIDs
  ][order(n_rsIDs)]
)

# Save detailed candidate mappings and their summary
fwrite(
  one_to_many_details,
  file.path(
    mapping_audit_dir,
    "one_to_many_mapping_details.tsv"
  ),
  sep = "\t"
)

fwrite(
  one_to_many_summary,
  file.path(
    mapping_audit_dir,
    "one_to_many_mapping_summary.tsv"
  ),
  sep = "\t"
)

cat(
  "\nDetailed one-to-many mapping files written to:\n",
  mapping_audit_dir,
  "\n"
)


# -----------------------------------------------------------------------------
# 10. Compare GWAS alleles with dbSNP REF/ALT
# -----------------------------------------------------------------------------

# Create an order-independent representation of each allele pair.
# This accommodates effect/non-effect allele order differences.

normalize_allele_pair <- function(allele_a, allele_b) {
  paste(
    pmin(allele_a, allele_b),
    pmax(allele_a, allele_b),
    sep = "/"
  )
}

one_to_many_details[
  ,
  gwas_allele_pair := normalize_allele_pair(
    Allele1,
    Allele2
  )
]

one_to_many_details[
  ,
  dbsnp_allele_pair := normalize_allele_pair(
    REF,
    ALT
  )
]

# Direct allele-pair match, ignoring allele order
one_to_many_details[
  ,
  direct_allele_match :=
    !is.na(gwas_allele_pair) &
    !is.na(dbsnp_allele_pair) &
    gwas_allele_pair == dbsnp_allele_pair
]

# Summarize the number of direct matches among candidate rsIDs
one_to_many_allele_summary <- one_to_many_details[
  ,
  .(
    n_candidate_rsIDs = uniqueN(rsID),
    n_direct_allele_matches = uniqueN(
      rsID[direct_allele_match]
    ),
    any_direct_match = any(direct_allele_match),
    all_candidates_match = all(direct_allele_match),
    candidate_rsIDs = paste(
      sort(unique(rsID)),
      collapse = ";"
    ),
    matching_rsIDs = paste(
      sort(unique(rsID[direct_allele_match])),
      collapse = ";"
    )
  ),
  by = MarkerName
]

cat("\nOne-to-many allele-pair matching summary:\n")

print(
  one_to_many_allele_summary[
    ,
    .(
      n_affected_markers = .N,
      markers_with_one_direct_match =
        sum(n_direct_allele_matches == 1),
      markers_with_multiple_direct_matches =
        sum(n_direct_allele_matches > 1),
      markers_with_no_direct_match =
        sum(n_direct_allele_matches == 0)
    )]
)

cat("\nDistribution of direct allele matches per MarkerName:\n")

print(
  one_to_many_allele_summary[
    ,
    .N,
    by = n_direct_allele_matches
  ][order(n_direct_allele_matches)]
)

# Save allele comparison outputs
fwrite(
  one_to_many_details,
  file.path(
    mapping_audit_dir,
    "one_to_many_allele_comparison.tsv"
  ),
  sep = "\t"
)

fwrite(
  one_to_many_allele_summary,
  file.path(
    mapping_audit_dir,
    "one_to_many_allele_summary.tsv"
  ),
  sep = "\t"
)


# -----------------------------------------------------------------------------
# 11. Inspect candidate rsIDs with identical GWAS allele pairs
# -----------------------------------------------------------------------------

# Count distinct genomic allele representations for each MarkerName
one_to_many_representation_summary <- one_to_many_details[
  ,
  .(
    n_candidate_rsIDs = uniqueN(rsID),
    n_unique_ref_alt_pairs = uniqueN(
      paste(REF, ALT, sep = "/")
    ),
    n_unique_unordered_allele_pairs = uniqueN(
      dbsnp_allele_pair
    ),
    candidate_rsIDs = paste(
      sort(unique(rsID)),
      collapse = ";"
    )
  ),
  by = MarkerName
]

cat("\nCandidate representation summary:\n")

print(
  one_to_many_representation_summary[
    ,
    .(
      n_markers = .N,
      same_unordered_alleles =
        sum(n_unique_unordered_allele_pairs == 1),
      multiple_unordered_alleles =
        sum(n_unique_unordered_allele_pairs > 1),
      multiple_ref_alt_orientations =
        sum(n_unique_ref_alt_pairs > 1)
    )]
)


# Show a small sample of candidate mappings for manual inspection
sample_markers <- one_to_many_summary[
  order(MarkerName),
  head(MarkerName, 10)
]

sample_mapping_records <- one_to_many_details[
  MarkerName %chin% sample_markers,
  .(
    MarkerName,
    CHR,
    BP,
    Allele1,
    Allele2,
    rsID,
    REF,
    ALT,
    VC
  )
][order(MarkerName, rsID)]

cat("\nSample candidate mappings:\n")
print(sample_mapping_records)


# Save representation summary and sample
fwrite(
  one_to_many_representation_summary,
  file.path(
    mapping_audit_dir,
    "one_to_many_representation_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  sample_mapping_records,
  file.path(
    mapping_audit_dir,
    "one_to_many_candidate_sample.tsv"
  ),
  sep = "\t"
)



# -------------------------------------------------------------------------
# Section 10: Candidate-aware GRCh37 variant mapping resolution
# -----------------------------------------------------------------------------
# Resolve candidate rsIDs against current NCBI RefSNP records and compare their
# GRCh37 VCF representations with the original GWAS marker.
#
# Design:
#   * The original dbSNP mapping input is never modified.
#   * Each unique candidate rsID is queried once for its RefSNP record.
#   * SPDI-to-VCF responses are cached separately.
#   * The cache makes interrupted runs resumable.
#   * Candidate resolution is joined back to every MarkerName-rsID mapping.
#   * Multiple rsIDs do not reduce GWAS evidence when all candidates agree
#     with the original GWAS position and unordered allele pair.

dbsnp_cache_dir <- file.path(
  mapping_audit_dir,
  "ncbi_variation_api_cache"
)

dir.create(
  dbsnp_cache_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Cache successful responses. Failed requests are not cached, so reruns retry.
fetch_json_cached <- function(url, cache_file) {

  if (file.exists(cache_file)) {
    return(readRDS(cache_file))
  }

  Sys.sleep(1.1)

  response <- tryCatch(
    jsonlite::fromJSON(url, simplifyVector = FALSE),
    error = function(e) {
      warning("NCBI API request failed: ", conditionMessage(e))
      NULL
    }
  )

  if (!is.null(response)) {
    saveRDS(response, cache_file)
  }

  response
}

fetch_refsnp_record <- function(rsID) {

  rsID_number <- sub("^rs", "", rsID)

  cache_file <- file.path(
    dbsnp_cache_dir,
    paste0("refsnp_", rsID_number, ".rds")
  )

  url <- paste0(
    "https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/",
    rsID_number
  )

  fetch_json_cached(url, cache_file)
}

fetch_spdi_vcf_fields <- function(spdi) {

  cache_name <- paste0(
    "vcf_",
    gsub("[^A-Za-z0-9]", "_", spdi),
    ".rds"
  )

  cache_file <- file.path(dbsnp_cache_dir, cache_name)

  url <- paste0(
    "https://api.ncbi.nlm.nih.gov/variation/v0/spdi/",
    URLencode(spdi, reserved = TRUE),
    "/vcf_fields"
  )

  response <- fetch_json_cached(url, cache_file)

  if (is.null(response) || is.null(response$data)) {
    return(NULL)
  }

  response$data
}

# Return all convertible GRCh37 alleles for one rsID, without restricting
# chromosome here. The original mapping's chromosome/position/alleles are
# compared downstream. This allows one cached rsID result to serve all markers.

fetch_candidate_grch37_vcf <- function(rsID) {

  record <- fetch_refsnp_record(rsID)

  if (is.null(record) || is.null(record$primary_snapshot_data)) {
    return(data.table(rsID = rsID, api_status = "record_unavailable"))
  }

  placements <- record$primary_snapshot_data$placements_with_allele
  vcf_results <- list()
  saw_grch37_placement <- FALSE
  saw_conversion_failure <- FALSE

  for (placement in placements) {

    assembly_traits <- placement$placement_annot$seq_id_traits_by_assembly

    assembly_names <- vapply(
      assembly_traits,
      function(x) if (is.null(x$assembly_name)) "" else x$assembly_name,
      character(1)
    )

    if (!any(grepl("GRCh37", assembly_names, ignore.case = TRUE))) {
      next
    }

    saw_grch37_placement <- TRUE

    for (allele in placement$alleles) {

      spdi_fields <- allele$allele$spdi
      deleted_sequence <- spdi_fields$deleted_sequence
      inserted_sequence <- spdi_fields$inserted_sequence

      # Skip the identity/reference allele; convert each sequence-changing
      # allele to VCF using NCBI's canonical conversion endpoint.
      if (identical(deleted_sequence, inserted_sequence)) {
        next
      }

      spdi <- paste(
        spdi_fields$seq_id,
        spdi_fields$position,
        deleted_sequence,
        inserted_sequence,
        sep = ":"
      )

      vcf_fields <- fetch_spdi_vcf_fields(spdi)

      if (is.null(vcf_fields)) {
        saw_conversion_failure <- TRUE
        next
      }

      vcf_results[[length(vcf_results) + 1L]] <- data.table(
        rsID = rsID,
        seq_id = vcf_fields$chrom,
        pos = as.integer(vcf_fields$pos),
        ref = vcf_fields$ref,
        alt = vcf_fields$alt,
        spdi = spdi,
        api_status = "ok"
      )
    }
  }

  if (length(vcf_results) > 0L) {
    return(unique(rbindlist(vcf_results, fill = TRUE)))
  }

  if (!saw_grch37_placement) {
    return(data.table(rsID = rsID, api_status = "no_grch37_placement"))
  }

  if (saw_conversion_failure) {
    return(data.table(rsID = rsID, api_status = "vcf_conversion_failed"))
  }

  data.table(rsID = rsID, api_status = "no_convertible_grch37_allele")
}


# -------------------------------------------------------------------------
# 10A. Build a unique candidate rsID lookup and resolve each rsID once
# -------------------------------------------------------------------------

candidate_rsids <- sort(unique(
  one_to_many_details[!is.na(rsID), rsID]
))

cat(
  "\nUnique candidate rsIDs to resolve: ",
  length(candidate_rsids),
  "\nCached RefSNP records: ",
  sum(file.exists(file.path(
    dbsnp_cache_dir,
    paste0("refsnp_", sub("^rs", "", candidate_rsids), ".rds")
  ))),
  "\n",
  sep = ""
)

# This is deliberately a unique-rsID loop, not a MarkerName-rsID loop.
# If interrupted, rerun the script: completed API calls are read from cache.
candidate_vcf_lookup <- rbindlist(
  lapply(seq_along(candidate_rsids), function(i) {

    rsID <- candidate_rsids[i]

    if (i %% 100L == 0L || i == 1L || i == length(candidate_rsids)) {
      message(
        "Resolving candidate rsID ",
        i, " / ", length(candidate_rsids), ": ", rsID
      )
    }

    fetch_candidate_grch37_vcf(rsID)
  }),
  fill = TRUE
)

fwrite(
  candidate_vcf_lookup,
  file.path(mapping_audit_dir, "candidate_grch37_vcf_check.tsv"),
  sep = "\t"
)


# -------------------------------------------------------------------------
# 10B. Compare every candidate's GRCh37 VCF alleles to its GWAS marker
# -------------------------------------------------------------------------

# Keep a unique mapping row for each MarkerName-rsID pair.
candidate_mapping_keys <- unique(
  one_to_many_details[
    !is.na(MarkerName) & !is.na(rsID),
    .(MarkerName, CHR, BP, Allele1, Allele2, rsID)
  ]
)

# Join the cached rsID-level VCF records to the original marker mapping.
candidate_results <- merge(
  candidate_mapping_keys,
  candidate_vcf_lookup,
  by = "rsID",
  all.x = TRUE,
  allow.cartesian = TRUE
)

candidate_results[, position_match :=
  !is.na(pos) &
  seq_id == sprintf("NC_%06d.10", as.integer(CHR)) &
  pos == as.integer(BP)
]

candidate_results[, allele_pair_match :=
  !is.na(ref) & !is.na(alt) &
  normalize_allele_pair(ref, alt) ==
    normalize_allele_pair(Allele1, Allele2)
]

candidate_results[, candidate_match :=
  position_match %in% TRUE & allele_pair_match %in% TRUE
]

fwrite(
  candidate_results,
  file.path(mapping_audit_dir, "one_to_many_candidate_grch37_comparison.tsv"),
  sep = "\t"
)


# -------------------------------------------------------------------------
# 10C. Candidate-level and MarkerName-level classifications
# -------------------------------------------------------------------------

# A candidate rsID may have more than one GRCh37 alternate allele/placement.
# It is considered resolved only when an exact GWAS marker match is observed.
# A candidate with a successful API record but no exact match is a disagreement;
# missing/failed API information is unresolved.

candidate_summary <- candidate_results[
  ,
  .(
    n_vcf_records = .N,
    n_exact_matches = sum(candidate_match %in% TRUE),
    candidate_status = if (any(candidate_match %in% TRUE)) {
      "matches_gwas_variant"
    } else if (all(api_status == "ok")) {
      "no_exact_match"
    } else {
      "unresolved"
    }
  ),
  by = .(MarkerName, rsID)
]

marker_resolution_summary <- candidate_summary[
  ,
  .(
    n_candidate_rsIDs = uniqueN(rsID),
    n_candidates_matching = sum(candidate_status == "matches_gwas_variant"),
    n_candidates_disagreeing = sum(candidate_status == "no_exact_match"),
    n_candidates_unresolved = sum(candidate_status == "unresolved"),
    mapping_class = if (
      all(candidate_status == "matches_gwas_variant")
    ) {
      "allele_consistent_multiple_rsIDs"
    } else if (
      any(candidate_status == "unresolved")
    ) {
      "unresolved"
    } else {
      "candidate_disagreement"
    }
  ),
  by = MarkerName
]

fwrite(
  candidate_summary,
  file.path(mapping_audit_dir, "one_to_many_candidate_summary.tsv"),
  sep = "\t"
)

fwrite(
  marker_resolution_summary,
  file.path(mapping_audit_dir, "one_to_many_resolution_summary.tsv"),
  sep = "\t"
)

resolution_counts <- marker_resolution_summary[
  ,
  .(n_markers = .N),
  by = mapping_class
][order(mapping_class)]

fwrite(
  resolution_counts,
  file.path(mapping_audit_dir, "one_to_many_resolution_counts.tsv"),
  sep = "\t"
)


# -------------------------------------------------------------------------
# 10D. Reconfirm the representative marker using the full lookup
# -------------------------------------------------------------------------

resolution_test_marker <- "10:11336960_C_CTT"

representative_check <- candidate_results[
  MarkerName == resolution_test_marker,
  .(
    MarkerName, rsID, pos, ref, alt,
    position_match, allele_pair_match, candidate_match, api_status
  )
]

representative_summary <- marker_resolution_summary[
  MarkerName == resolution_test_marker
]

fwrite(
  representative_check,
  file.path(mapping_audit_dir, "representative_marker_grch37_vcf_check.tsv"),
  sep = "\t"
)

fwrite(
  representative_summary,
  file.path(mapping_audit_dir, "representative_marker_resolution_summary.tsv"),
  sep = "\t"
)

cat("\nCandidate-aware GRCh37 mapping audit completed.\n")
cat("\nMarker-level classification counts:\n")
print(resolution_counts)

cat("\nRepresentative marker check:\n")
print(representative_check)
print(representative_summary)
