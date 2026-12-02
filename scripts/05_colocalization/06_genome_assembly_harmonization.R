
# -----------------------------------------------------------------------------
# Step 1. Inspect CAD credible-set and GRCh37 mapping representations
# -----------------------------------------------------------------------------

library(data.table)

credible_set_file <- file.path(
  "data", "processed", "credible_sets_clean.csv"
)

mapping_file <- file.path(
  "data", "processed", "variant_mappings_grch37.csv"
)

if (!file.exists(credible_set_file)) {
  stop("Credible-set file not found: ", credible_set_file)
}

if (!file.exists(mapping_file)) {
  stop("GRCh37 mapping file not found: ", mapping_file)
}

credible_sets <- fread(credible_set_file)
variant_mappings <- fread(mapping_file)

# Inspect table structure.
cat("\nCredible-set columns:\n")
print(names(credible_sets))

cat("\nGRCh37 mapping columns:\n")
print(names(variant_mappings))

# Summarize source credible-set identifiers.
cat("\nCredible-set inventory:\n")
cat("Records:", nrow(credible_sets), "\n")
cat("Unique rsID/variant identifiers:",
    uniqueN(credible_sets$rsID), "\n")
cat("Regions:", uniqueN(credible_sets$FGWAS_region), "\n")
cat("Missing PPA:", sum(is.na(credible_sets$PPA)), "\n")

# Summarize mapping multiplicity.
if ("rsID" %in% names(variant_mappings)) {
  
  mapping_counts <- variant_mappings[
    ,
    .(n_mapping_records = .N),
    by = rsID
  ]
  
  cat("\nGRCh37 mapping inventory:\n")
  cat("Mapping records:", nrow(variant_mappings), "\n")
  cat("Unique identifiers:", uniqueN(variant_mappings$rsID), "\n")
  cat("Identifiers with multiple mapping records:",
      sum(mapping_counts$n_mapping_records > 1), "\n")
  
  cat("\nIdentifiers with the greatest number of mapping records:\n")
  print(
    mapping_counts[
      order(-n_mapping_records)
    ][1:min(10, .N)]
  )
}

# Preview source and mapping records.
cat("\nCredible-set preview:\n")
print(head(credible_sets, 6))

cat("\nGRCh37 mapping preview:\n")
print(head(variant_mappings, 6))



# ============================================================
# Section 4: Characterize GRCh37 variant mapping records
# ============================================================

# Purpose:
#   - Summarize mapping multiplicity for CAD credible-set variants
#   - Identify variants with multiple mapping records
#   - Preserve all mapping records for subsequent review
#   - Establish a mapping-status baseline for harmonization

# ------------------------------------------------------------
# 4.1 Define input paths
# ------------------------------------------------------------

credible_sets_file <- file.path(
  "data",
  "processed",
  "credible_sets_clean.csv"
)

mapping_file <- file.path(
  "data",
  "processed",
  "variant_mappings_grch37.csv"
)

# Confirm that both inputs exist before proceeding
stopifnot(file.exists(credible_sets_file))
stopifnot(file.exists(mapping_file))


# ------------------------------------------------------------
# 4.2 Load inputs
# ------------------------------------------------------------

credible_sets <- readr::read_csv(
  credible_sets_file,
  show_col_types = FALSE
)

grch37_mappings <- readr::read_csv(
  mapping_file,
  show_col_types = FALSE
)

# Inspect dimensions and column names
dim(credible_sets)
names(credible_sets)

dim(grch37_mappings)
names(grch37_mappings)

# ------------------------------------------------------------
# 4.2.1 Diagnose readr parsing warnings
# ------------------------------------------------------------

credible_set_parse_problems <- readr::problems(
  credible_sets
)

mapping_parse_problems <- readr::problems(
  grch37_mappings
)

credible_set_parse_problems
mapping_parse_problems

# ------------------------------------------------------------
# 4.3 Validate required columns
# ------------------------------------------------------------

required_credible_columns <- c(
  "rsID",
  "PPA",
  "FGWAS_region"
)

required_mapping_columns <- c(
  "rsID",
  "Assembly",
  "Chromosome",
  "Start",
  "End",
  "REF",
  "ALT",
  "Mapping_status",
  "Assembly_verified"
)

stopifnot(
  all(required_credible_columns %in% names(credible_sets))
)

stopifnot(
  all(required_mapping_columns %in% names(grch37_mappings))
)


# ------------------------------------------------------------
# 4.4 Standardize rsID fields for joining
# ------------------------------------------------------------

credible_sets <- credible_sets |>
  dplyr::mutate(
    rsID = as.character(rsID)
  )

grch37_mappings <- grch37_mappings |>
  dplyr::mutate(
    rsID = as.character(rsID)
  )

# Check for missing identifiers
sum(is.na(credible_sets$rsID))
sum(is.na(grch37_mappings$rsID))


# ------------------------------------------------------------
# 4.5 Confirm credible-set variant inventory
# ------------------------------------------------------------

credible_variant_summary <- credible_sets |>
  dplyr::summarise(
    n_records = dplyr::n(),
    n_unique_rsID = dplyr::n_distinct(rsID),
    n_missing_rsID = sum(is.na(rsID)),
    n_regions = dplyr::n_distinct(FGWAS_region),
    n_missing_PPA = sum(is.na(PPA))
  )

credible_variant_summary


# ------------------------------------------------------------
# 4.6 Summarize mapping multiplicity per rsID
# ------------------------------------------------------------

mapping_multiplicity <- grch37_mappings |>
  dplyr::filter(!is.na(rsID)) |>
  dplyr::count(
    rsID,
    name = "n_mapping_records"
  )

# Distribution of mapping records per rsID
mapping_multiplicity_distribution <- mapping_multiplicity |>
  dplyr::count(
    n_mapping_records,
    name = "n_variants"
  ) |>
  dplyr::arrange(n_mapping_records)

mapping_multiplicity_distribution


# ------------------------------------------------------------
# 4.7 Summarize mappings for the CAD credible-set variants
# ------------------------------------------------------------

cad_mapping_multiplicity <- credible_sets |>
  dplyr::distinct(rsID) |>
  dplyr::left_join(
    mapping_multiplicity,
    by = "rsID"
  ) |>
  dplyr::mutate(
    n_mapping_records = dplyr::coalesce(
      n_mapping_records,
      0L
    ),
    mapping_multiplicity = dplyr::case_when(
      n_mapping_records == 0 ~ "No mapping record",
      n_mapping_records == 1 ~ "Single mapping record",
      n_mapping_records > 1  ~ "Multiple mapping records"
    )
  )

# Summarize the CAD-specific mapping distribution
cad_mapping_multiplicity_summary <- cad_mapping_multiplicity |>
  dplyr::count(
    mapping_multiplicity,
    name = "n_variants"
  )

cad_mapping_multiplicity_summary


# ------------------------------------------------------------
# 4.8 Identify CAD variants with multiple mapping records
# ------------------------------------------------------------

cad_variants_multiple_mappings <- cad_mapping_multiplicity |>
  dplyr::filter(n_mapping_records > 1) |>
  dplyr::arrange(
    dplyr::desc(n_mapping_records),
    rsID
  )

# Preview variants requiring further mapping review
cad_variants_multiple_mappings |>
  dplyr::slice_head(n = 20)


# ------------------------------------------------------------
# 4.9 Summarize mapping status and assembly verification
# ------------------------------------------------------------

cad_mapping_records <- grch37_mappings |>
  dplyr::semi_join(
    credible_sets |> dplyr::distinct(rsID),
    by = "rsID"
  )

mapping_status_summary <- cad_mapping_records |>
  dplyr::count(
    Mapping_status,
    name = "n_records"
  )

assembly_verification_summary <- cad_mapping_records |>
  dplyr::count(
    Assembly,
    Assembly_verified,
    name = "n_records"
  )

mapping_status_summary
assembly_verification_summary


# ------------------------------------------------------------
# 4.10 Check for duplicate rsID-mapping relationships
# ------------------------------------------------------------

duplicate_mapping_relationships <- grch37_mappings |>
  dplyr::count(
    rsID,
    Mapping_index,
    name = "n_records"
  ) |>
  dplyr::filter(n_records > 1)

duplicate_mapping_relationships


# ------------------------------------------------------------
# 4.11 Save section outputs
# ------------------------------------------------------------

harmonization_output_dir <- file.path(
  "data",
  "interim",
  "colocalization",
  "variant_mapping",
  "genome_assembly_harmonization"
)

dir.create(
  harmonization_output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

readr::write_tsv(
  cad_mapping_multiplicity,
  file.path(
    harmonization_output_dir,
    "cad_variant_mapping_multiplicity.tsv"
  )
)

readr::write_tsv(
  cad_variants_multiple_mappings,
  file.path(
    harmonization_output_dir,
    "cad_variants_multiple_grch37_mappings.tsv"
  )
)

readr::write_tsv(
  mapping_status_summary,
  file.path(
    harmonization_output_dir,
    "grch37_mapping_status_summary.tsv"
  )
)

readr::write_tsv(
  assembly_verification_summary,
  file.path(
    harmonization_output_dir,
    "grch37_assembly_verification_summary.tsv"
  )
)

readr::write_tsv(
  duplicate_mapping_relationships,
  file.path(
    harmonization_output_dir,
    "duplicate_mapping_relationships.tsv"
  )
)



# ============================================================
# Section 5: Build CAD variant harmonization strategy table
# ============================================================

# Purpose:
#   - Create one row per CAD credible-set variant
#   - Summarize GRCh37 mapping information without expanding
#     variants with multiple mapping records
#   - Document the planned matching/reconciliation approach
#   - Preserve ambiguity for downstream review


# ------------------------------------------------------------
# 5.1 Summarize mapping information by CAD rsID
# ------------------------------------------------------------

cad_mapping_summary <- cad_mapping_records |>
  dplyr::group_by(rsID) |>
  dplyr::summarise(
    n_mapping_records = dplyr::n(),
    
    # Number of distinct coordinate/allele representations
    n_distinct_loci = dplyr::n_distinct(
      Chromosome,
      Start,
      End,
      REF,
      ALT
    ),
    
    # Preserve all observed mapping statuses
    mapping_statuses = paste(
      sort(unique(Mapping_status)),
      collapse = "; "
    ),
    
    # Preserve all observed assemblies
    mapping_assemblies = paste(
      sort(unique(Assembly)),
      collapse = "; "
    ),
    
    # All records must be verified for this to be TRUE
    all_assembly_verified = all(
      Assembly_verified %in% TRUE
    ),
    
    .groups = "drop"
  )


# ------------------------------------------------------------
# 5.2 Join mapping summary to the CAD credible-set variants
# ------------------------------------------------------------

cad_harmonization_strategy <- credible_sets |>
  dplyr::distinct(
    rsID,
    PPA,
    FGWAS_region
  ) |>
  dplyr::left_join(
    cad_mapping_summary,
    by = "rsID"
  ) |>
  dplyr::mutate(
    n_mapping_records = dplyr::coalesce(
      n_mapping_records,
      0L
    ),
    
    n_distinct_loci = dplyr::coalesce(
      n_distinct_loci,
      0L
    ),
    
    mapping_statuses = dplyr::coalesce(
      mapping_statuses,
      "No mapping record"
    ),
    
    mapping_assemblies = dplyr::coalesce(
      mapping_assemblies,
      "Not available"
    ),
    
    all_assembly_verified = dplyr::coalesce(
      all_assembly_verified,
      FALSE
    )
  )


# ------------------------------------------------------------
# 5.3 Assign mapping review categories
# ------------------------------------------------------------

cad_harmonization_strategy <- cad_harmonization_strategy |>
  dplyr::mutate(
    mapping_review_category = dplyr::case_when(
      n_mapping_records == 0 ~
        "No mapping record",
      
      n_mapping_records == 1 ~
        "Single mapping record",
      
      n_mapping_records > 1 &
        n_distinct_loci == 1 ~
        "Multiple records; one distinct locus",
      
      n_mapping_records > 1 &
        n_distinct_loci > 1 ~
        "Multiple records; multiple distinct loci",
      
      TRUE ~
        "Review required"
    )
  )


# ------------------------------------------------------------
# 5.4 Document the planned harmonization approach
# ------------------------------------------------------------

cad_harmonization_strategy <- cad_harmonization_strategy |>
  dplyr::mutate(
    primary_matching_strategy =
      "Match CAD and eQTL variants by rsID",
    
    fallback_strategy =
      "Investigate unmatched rsIDs using coordinates and alleles",
    
    coordinate_reconciliation_status =
      dplyr::case_when(
        n_mapping_records == 0 ~
          "Requires investigation",
        
        n_mapping_records > 1 &
          n_distinct_loci > 1 ~
          "Retain ambiguity; review if relevant",
        
        TRUE ~
          "Not required at initial matching stage"
      ),
    
    harmonization_decision =
      "Retain GRCh37 CAD mapping; do not convert coordinates preemptively"
  )


# ------------------------------------------------------------
# 5.5 Validate table structure
# ------------------------------------------------------------

# Exactly one row per CAD credible-set rsID
stopifnot(
  nrow(cad_harmonization_strategy) == 1514
)

stopifnot(
  dplyr::n_distinct(
    cad_harmonization_strategy$rsID
  ) == 1514
)

# Confirm no missing CAD identifiers
stopifnot(
  sum(is.na(cad_harmonization_strategy$rsID)) == 0
)


# ------------------------------------------------------------
# 5.6 Summarize strategy table
# ------------------------------------------------------------

harmonization_strategy_summary <- cad_harmonization_strategy |>
  dplyr::count(
    mapping_review_category,
    coordinate_reconciliation_status,
    name = "n_variants"
  )

harmonization_strategy_summary


# Review variants requiring special attention
cad_harmonization_strategy |>
  dplyr::filter(
    mapping_review_category != "Single mapping record"
  ) |>
  dplyr::arrange(
    dplyr::desc(n_mapping_records),
    rsID
  ) |>
  dplyr::select(
    rsID,
    PPA,
    FGWAS_region,
    n_mapping_records,
    n_distinct_loci,
    mapping_statuses,
    mapping_assemblies,
    mapping_review_category,
    coordinate_reconciliation_status
  ) |>
  dplyr::slice_head(n = 25)


# ------------------------------------------------------------
# 5.7 Save strategy table and summary
# ------------------------------------------------------------

readr::write_tsv(
  cad_harmonization_strategy,
  file.path(
    harmonization_output_dir,
    "cad_variant_harmonization_strategy.tsv"
  )
)

readr::write_tsv(
  harmonization_strategy_summary,
  file.path(
    harmonization_output_dir,
    "harmonization_strategy_summary.tsv"
  )
)
