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
# -------------------------------------------------------------------------

# This section checks candidate rsIDs against current NCBI RefSNP records.
# It compares the GRCh37 VCF representation with the original GWAS marker.
#
# The original dbSNP mapping file is not modified.
# API responses are cached locally to avoid repeated requests.

dbsnp_cache_dir <- file.path(
  mapping_audit_dir,
  "ncbi_variation_api_cache"
)

dir.create(
  dbsnp_cache_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Retrieve and cache an NCBI JSON response.
# NCBI recommends limiting Variation API requests to approximately
# one request per second.

fetch_json_cached <- function(url, cache_file) {
  
  if (file.exists(cache_file)) {
    return(readRDS(cache_file))
  }
  
  Sys.sleep(1.1)
  
  response <- tryCatch(
    jsonlite::fromJSON(
      url,
      simplifyVector = FALSE
    ),
    error = function(e) {
      warning(
        "NCBI API request failed: ",
        conditionMessage(e)
      )
      NULL
    }
  )
  
  if (!is.null(response)) {
    saveRDS(response, cache_file)
  }
  
  response
}


# Retrieve the current RefSNP record for an rsID.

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


# Convert a GRCh37 SPDI allele representation to VCF fields.
# The result contains chromosome accession, position, REF, and ALT.

fetch_spdi_vcf_fields <- function(spdi) {
  
  cache_name <- paste0(
    "vcf_",
    gsub("[^A-Za-z0-9]", "_", spdi),
    ".rds"
  )
  
  cache_file <- file.path(
    dbsnp_cache_dir,
    cache_name
  )
  
  encoded_spdi <- URLencode(
    spdi,
    reserved = TRUE
  )
  
  url <- paste0(
    "https://api.ncbi.nlm.nih.gov/variation/v0/spdi/",
    encoded_spdi,
    "/vcf_fields"
  )
  
  response <- fetch_json_cached(
    url,
    cache_file
  )
  
  if (is.null(response) || is.null(response$data)) {
    return(NULL)
  }
  
  response$data
}


# Retrieve the GRCh37 VCF representation for a candidate rsID.
#
# The expected chromosome is supplied from the original GWAS mapping.
# This avoids accidentally comparing a placement on another chromosome
# or assembly.

fetch_candidate_grch37_vcf <- function(rsID, expected_chr) {
  
  record <- fetch_refsnp_record(rsID)
  
  if (is.null(record) ||
      is.null(record$primary_snapshot_data)) {
    
    return(data.table(
      rsID = rsID,
      api_status = "record_unavailable"
    ))
  }
  
  placements <- record$primary_snapshot_data$placements_with_allele
  
  expected_seq_id <- sprintf(
    "NC_%06d.10",
    as.integer(expected_chr)
  )
  
  matching_placements <- list()
  
  for (placement in placements) {
    
    assembly_traits <-
      placement$placement_annot$seq_id_traits_by_assembly
    
    assembly_names <- vapply(
      assembly_traits,
      function(x) {
        if (is.null(x$assembly_name)) {
          ""
        } else {
          x$assembly_name
        }
      },
      character(1)
    )
    
    is_grch37 <- any(
      grepl("GRCh37", assembly_names, ignore.case = TRUE)
    )
    
    if (is_grch37 &&
        identical(placement$seq_id, expected_seq_id)) {
      
      matching_placements[[length(matching_placements) + 1]] <-
        placement
    }
  }
  
  if (length(matching_placements) == 0) {
    
    return(data.table(
      rsID = rsID,
      api_status = "no_matching_grch37_placement"
    ))
  }
  
  vcf_results <- list()
  
  for (placement in matching_placements) {
    
    for (allele in placement$alleles) {
      
      spdi_fields <- allele$allele$spdi
      
      deleted_sequence <- spdi_fields$deleted_sequence
      inserted_sequence <- spdi_fields$inserted_sequence
      
      # Identity alleles represent no sequence change.
      # We only need to convert non-identity alleles.
      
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
        next
      }
      
      vcf_results[[length(vcf_results) + 1]] <- data.table(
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
  
  if (length(vcf_results) == 0) {
    
    return(data.table(
      rsID = rsID,
      api_status = "no_convertible_grch37_allele"
    ))
  }
  
  rbindlist(
    vcf_results,
    fill = TRUE
  )
}


# -------------------------------------------------------------------------
# Initial test: the representative marker already inspected manually
# -------------------------------------------------------------------------

resolution_test_marker <- "10:11336960_C_CTT"

test_mapping <- one_to_many_details[
  MarkerName == resolution_test_marker
]

if (nrow(test_mapping) == 0) {
  stop(
    "Representative marker was not found in one_to_many_details."
  )
}


# Retrieve and compare each candidate rsID for this marker.

candidate_results <- rbindlist(
  lapply(seq_len(nrow(test_mapping)), function(i) {
    
    mapping_row <- test_mapping[i]
    
    candidate_vcf <- fetch_candidate_grch37_vcf(
      rsID = mapping_row$rsID,
      expected_chr = mapping_row$CHR
    )
    
    candidate_vcf[, `:=`(
      MarkerName = mapping_row$MarkerName,
      GWAS_CHR = mapping_row$CHR,
      GWAS_BP = mapping_row$BP,
      GWAS_Allele1 = mapping_row$Allele1,
      GWAS_Allele2 = mapping_row$Allele2
    )]
    
    if ("pos" %in% names(candidate_vcf)) {
      
      candidate_vcf[, position_match :=
                      seq_id == sprintf("NC_%06d.10", GWAS_CHR) &
                      pos == GWAS_BP
      ]
      
      candidate_vcf[, allele_pair_match :=
                      normalize_allele_pair(ref, alt) ==
                      normalize_allele_pair(
                        GWAS_Allele1,
                        GWAS_Allele2
                      )
      ]
      
      candidate_vcf[, candidate_match :=
                      position_match & allele_pair_match
      ]
      
    } else {
      
      candidate_vcf[, `:=`(
        position_match = NA,
        allele_pair_match = NA,
        candidate_match = NA
      )]
    }
    
    candidate_vcf
  }),
  fill = TRUE
)


# Candidate-level classification.
# If a candidate has multiple alternate alleles, it is considered
# a match when at least one allele matches the original GWAS marker.

candidate_summary <- candidate_results[
  ,
  .(
    candidate_status = if (
      any(candidate_match %in% TRUE)
    ) {
      "matches_gwas_variant"
    } else if (
      all(api_status == "ok")
    ) {
      "no_exact_match"
    } else {
      "unresolved"
    },
    n_vcf_alleles_checked = .N
  ),
  by = .(MarkerName, rsID)
]


# Marker-level classification.
# All candidate rsIDs must independently match the GWAS position
# and unordered allele pair for the marker to be allele-consistent.

marker_resolution_summary <- candidate_summary[
  ,
  .(
    n_candidate_rsIDs = .N,
    n_candidates_matching = sum(
      candidate_status == "matches_gwas_variant"
    ),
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


# Save the detailed and summary results.

fwrite(
  candidate_results,
  file.path(
    mapping_audit_dir,
    "representative_marker_grch37_vcf_check.tsv"
  ),
  sep = "\t"
)

fwrite(
  candidate_summary,
  file.path(
    mapping_audit_dir,
    "representative_marker_candidate_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  marker_resolution_summary,
  file.path(
    mapping_audit_dir,
    "representative_marker_resolution_summary.tsv"
  ),
  sep = "\t"
)

cat(
  "\nCandidate-aware GRCh37 mapping check completed.\n"
)

print(marker_resolution_summary)
