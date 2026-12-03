
# 07_define_colocalization_regions.R
#
# Purpose:
#   Define and validate the CAD FGWAS region inventory for downstream
#   colocalization analysis.
#
# Inputs:
#   - Original FGWAS region definitions
#   - Clean CAD credible-set variants
#   - Regional GWAS association data
#   - Regional GWAS-eQTL coverage summary
#
# Outputs:
#   - Region-level inventory
#   - Region-level validation summary
#
# Important:
#   Regions are defined from the original FGWAS intervals.
#   Lack of eQTL evidence does not exclude a region from the
#   overall CAD assessment.


# ------------------------------------------------------------
# 1. Load packages and define paths
# ------------------------------------------------------------

library(data.table)

project_dir <- normalizePath(
  getwd(),
  winslash = "/",
  mustWork = TRUE
)

if (!file.exists(file.path(project_dir, "renv.lock"))) {
  stop("Please run this script from the project root directory.")
}

# Input files

credible_sets_file <- file.path(
  project_dir,
  "data/processed/credible_sets_clean.csv"
)

regional_gwas_file <- file.path(
  project_dir,
  "data/interim/aragam_regional_gwas",
  "aragam_cad_gwas_regional_associations.csv"
)

eqtl_coverage_file <- file.path(
  project_dir,
  "data/interim/regional_gwas_eqtl",
  "regional_gwas_eqtl_coverage.tsv"
)

fine_mapped_regions_file <- file.path(
  project_dir,
  "data/processed/fine_mapped_regions_clean.csv"
)

input_files <- c(
  fine_mapped_regions_file,
  credible_sets_file,
  regional_gwas_file,
  eqtl_coverage_file
)

missing_input_files <- input_files[!file.exists(input_files)]

if (length(missing_input_files) > 0L) {
  stop(
    "The following required input files are missing:\n",
    paste(missing_input_files, collapse = "\n")
  )
}

# Output directory

output_dir <- file.path(
  project_dir,
  "data/interim/colocalization"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ------------------------------------------------------------
# 2. Load region and evidence sources
# ------------------------------------------------------------

credible_sets <- fread(credible_sets_file)

regional_gwas <- fread(regional_gwas_file)

eqtl_coverage <- fread(eqtl_coverage_file)

fine_mapped_regions <- fread(fine_mapped_regions_file)

# ------------------------------------------------------------
# 3. Inspect and validate source structures
# ------------------------------------------------------------

check_required_columns <- function(data, required_columns, data_name) {
  missing_columns <- setdiff(required_columns, names(data))
  
  if (length(missing_columns) > 0L) {
    stop(
      "Missing required columns in ", data_name, ":\n",
      paste(missing_columns, collapse = ", ")
    )
  }
}

check_required_columns(
  fine_mapped_regions,
  c(
    "FGWAS_region",
    "Chr",
    "Region_start",
    "Region_end",
    "Lead_variant_rsID",
    "LocusName",
    "BestSNP_PPA",
    "Variants_in_95%_credible_set"
  ),
  "fine_mapped_regions"
)

check_required_columns(
  credible_sets,
  c("FGWAS_region", "rsID", "PPA"),
  "credible_sets"
)

check_required_columns(
  regional_gwas,
  c("FGWAS_region", "MarkerName", "CHR", "BP"),
  "regional_gwas"
)

check_required_columns(
  eqtl_coverage,
  c(
    "FGWAS_region",
    "n_mapped_variants",
    "n_unmapped_variants",
    "n_eqtl_matched_variants",
    "n_rsIDs",
    "n_genes",
    "n_association_records"
  ),
  "eqtl_coverage"
)

normalize_chr <- function(x) {
  x <- tolower(trimws(as.character(x)))
  sub("^chr", "", x)
}

cat("\nCredible-set data\n")
cat("-----------------\n")
cat("Rows:", nrow(credible_sets), "\n")
cat("Columns:\n")
print(names(credible_sets))

cat("\nRegional GWAS data\n")
cat("------------------\n")
cat("Rows:", nrow(regional_gwas), "\n")
cat("Columns:\n")
print(names(regional_gwas))

cat("\neQTL coverage data\n")
cat("------------------\n")
cat("Rows:", nrow(eqtl_coverage), "\n")
cat("Columns:\n")
print(names(eqtl_coverage))


# -------------------------------------------------------------------------
# 4. Validate the authoritative FGWAS region definitions
# -------------------------------------------------------------------------

# Retain the original source coordinates and selected metadata.
# The 95% credible-set count is a source-provided annotation.
region_definitions <- fine_mapped_regions[
  ,
  .(
    FGWAS_region,
    CHR = Chr,
    Region_start,
    Region_end,
    Lead_variant_rsID,
    LocusName,
    BestSNP_PPA,
    n_variants_in_95pct_credible_set =
      `Variants_in_95%_credible_set`
  )
]

# Basic structural checks.
if (anyNA(region_definitions$FGWAS_region)) {
  stop("Missing FGWAS_region IDs in the region definitions.")
}

if (anyDuplicated(region_definitions$FGWAS_region)) {
  stop("Duplicate FGWAS_region definitions detected.")
}

if (anyNA(region_definitions[, .(CHR, Region_start, Region_end)])) {
  stop("Missing chromosome or interval coordinates.")
}

if (any(region_definitions$Region_start > region_definitions$Region_end)) {
  stop("At least one region has start > end.")
}

expected_region_count <- 127L

if (nrow(region_definitions) != expected_region_count) {
  stop(
    "Expected ",
    expected_region_count,
    " original FGWAS regions; found ",
    nrow(region_definitions),
    ". Review the source region definitions before proceeding."
  )
}

cat("\nRegion definition validation\n")
cat("---------------------------\n")
cat("Number of regions:", nrow(region_definitions), "\n")
cat("Unique region IDs:", uniqueN(region_definitions$FGWAS_region), "\n")
cat("Chromosomes represented:", uniqueN(region_definitions$CHR), "\n")


# -------------------------------------------------------------------------
# 5. Summarize credible-set evidence by region
# -------------------------------------------------------------------------

credible_set_summary <- credible_sets[
  !is.na(FGWAS_region),
  .(
    n_credible_variants = .N,
    max_credible_variant_PPA = max(PPA, na.rm = TRUE)
  ),
  by = FGWAS_region
]

# Record credible-set variants whose source region assignment is missing.
n_credible_variants_missing_region <- credible_sets[
  is.na(FGWAS_region),
  .N
]

cat("\nCredible-set summary\n")
cat("-------------------\n")
cat("Variants with assigned regions:",
    sum(credible_set_summary$n_credible_variants), "\n")
cat("Variants with missing region assignment:",
    n_credible_variants_missing_region, "\n")


# -------------------------------------------------------------------------
# 6. Summarize the original regional GWAS records
# -------------------------------------------------------------------------

regional_gwas_summary <- regional_gwas[
  ,
  .(
    n_gwas_records = .N,
    n_gwas_markers = uniqueN(MarkerName),
    n_gwas_chromosomes = uniqueN(CHR),
    gwas_marker_start = min(BP, na.rm = TRUE),
    gwas_marker_end = max(BP, na.rm = TRUE)
  ),
  by = FGWAS_region
]

# A region should be represented on one chromosome in this source.
multi_chromosome_gwas_regions <- regional_gwas_summary[
  n_gwas_chromosomes > 1
]

if (nrow(multi_chromosome_gwas_regions) > 0L) {
  warning(
    "Some FGWAS regions contain GWAS markers on multiple chromosomes. ",
    "Review regional_gwas_summary."
  )
}

# Compare the chromosome recorded in the regional GWAS
# with the chromosome in the authoritative region definitions.

regional_gwas_chr_audit <- merge(
  regional_gwas[
    ,
    .(
      FGWAS_region,
      gwas_chr = normalize_chr(CHR)
    )
  ],
  region_definitions[
    ,
    .(
      FGWAS_region,
      source_chr = normalize_chr(CHR)
    )
  ],
  by = "FGWAS_region",
  all.x = TRUE,
  sort = FALSE
)

regional_gwas_chr_summary <- regional_gwas_chr_audit[
  ,
  .(
    n_gwas_chromosomes_matching_source =
      uniqueN(gwas_chr[
        !is.na(gwas_chr) &
          !is.na(source_chr) &
          gwas_chr == source_chr
      ]),
    
    n_gwas_chromosomes_mismatching_source =
      uniqueN(gwas_chr[
        !is.na(gwas_chr) &
          !is.na(source_chr) &
          gwas_chr != source_chr
      ])
  ),
  by = FGWAS_region
]


# -------------------------------------------------------------------------
# 7. Assemble the one-row-per-region inventory
# -------------------------------------------------------------------------

# Rename overlapping GWAS summary fields to distinguish them from
# the corresponding fields in the eQTL coverage table.
regional_gwas_summary[
  ,
  n_original_gwas_records := n_gwas_records
]

region_inventory <- copy(region_definitions)

region_inventory <- merge(
  region_inventory,
  credible_set_summary,
  by = "FGWAS_region",
  all.x = TRUE,
  sort = FALSE
)

region_inventory <- merge(
  region_inventory,
  regional_gwas_chr_summary,
  by = "FGWAS_region",
  all.x = TRUE,
  sort = FALSE
)

region_inventory <- merge(
  region_inventory,
  regional_gwas_summary[
    ,
    .(
      FGWAS_region,
      n_original_gwas_records,
      n_gwas_markers,
      n_gwas_chromosomes,
      gwas_marker_start,
      gwas_marker_end
    )
  ],
  by = "FGWAS_region",
  all.x = TRUE,
  sort = FALSE
)

region_inventory <- merge(
  region_inventory,
  eqtl_coverage,
  by = "FGWAS_region",
  all.x = TRUE,
  sort = FALSE
)

setorder(region_inventory, FGWAS_region)

cat("\nAssembled region inventory\n")
cat("-------------------------\n")
cat("Rows:", nrow(region_inventory), "\n")
cat("Unique regions:", uniqueN(region_inventory$FGWAS_region), "\n")

if (nrow(region_inventory) != nrow(region_definitions)) {
  stop("Inventory row count differs from the source region definitions.")
}

if (anyDuplicated(region_inventory$FGWAS_region)) {
  stop("The assembled inventory contains duplicate region IDs.")
}

cat("\nGWAS chromosome consistency audit\n")
cat("--------------------------------\n")

print(
  region_inventory[
    ,
    .(
      n_regions = .N,
      n_regions_with_chromosome_mismatch =
        sum(
          n_gwas_chromosomes_mismatching_source > 0,
          na.rm = TRUE
        )
    )
  ]
)

cat("\nRegions with GWAS chromosome mismatches:\n")

print(
  region_inventory[
    n_gwas_chromosomes_mismatching_source > 0,
    .(
      FGWAS_region,
      CHR,
      n_gwas_chromosomes_matching_source,
      n_gwas_chromosomes_mismatching_source
    )
  ]
)


# -------------------------------------------------------------------------
# 8. Audit source-table coverage
# -------------------------------------------------------------------------

region_source_coverage <- region_inventory[
  ,
  .(
    FGWAS_region,
    has_gwas_summary = !is.na(n_original_gwas_records),
    has_eqtl_coverage_record = !is.na(n_association_records),
    n_original_gwas_records,
    n_gwas_markers,
    n_eqtl_matched_variants,
    n_association_records
  )
]

cat("\nRegional source coverage\n")
cat("-----------------------\n")

print(
  region_source_coverage[
    ,
    .(
      n_regions = .N,
      n_with_gwas_summary = sum(has_gwas_summary),
      n_without_gwas_summary = sum(!has_gwas_summary),
      n_with_eqtl_coverage_record = sum(has_eqtl_coverage_record),
      n_without_eqtl_coverage_record = sum(!has_eqtl_coverage_record)
    )
  ])

cat("\nRegions without a GWAS summary:\n")
print(region_source_coverage[has_gwas_summary == FALSE])

cat("\nRegions without an eQTL coverage record:\n")
print(
  region_source_coverage[
    has_eqtl_coverage_record == FALSE
  ]
)


# -------------------------------------------------------------------------
# 9. Compare source-reported and cleaned credible-set counts
# -------------------------------------------------------------------------

credible_set_count_audit <- region_inventory[
  ,
  .(
    FGWAS_region,
    source_95pct_credible_set_count =
      n_variants_in_95pct_credible_set,
    cleaned_credible_set_count = n_credible_variants
  )
]

credible_set_count_audit[
  ,
  count_difference :=
    cleaned_credible_set_count - source_95pct_credible_set_count
]

cat("\nCredible-set count comparison\n")
cat("----------------------------\n")

print(
  credible_set_count_audit[
    ,
    .(
      n_regions_compared = .N,
      n_matching_counts = sum(
        count_difference == 0,
        na.rm = TRUE
      ),
      n_differing_counts = sum(
        count_difference != 0,
        na.rm = TRUE
      ),
      n_missing_source_counts = sum(
        is.na(source_95pct_credible_set_count)
      ),
      n_missing_cleaned_counts = sum(
        is.na(cleaned_credible_set_count)
      )
    )]
)

cat("\nRegions with differing counts:\n")
print(
  credible_set_count_audit[
    !is.na(count_difference) & count_difference != 0
  ]
)



# -------------------------------------------------------------------------
# 10. Audit GWAS marker representation within source intervals
# -------------------------------------------------------------------------

region_coordinate_audit <- region_inventory[
  !is.na(gwas_marker_start) & !is.na(gwas_marker_end),
  .(
    FGWAS_region,
    CHR,
    Region_start,
    Region_end,
    gwas_marker_start,
    gwas_marker_end,
    n_gwas_chromosomes
  )
]

region_coordinate_audit[
  ,
  markers_within_source_interval :=
    gwas_marker_start >= Region_start &
    gwas_marker_end <= Region_end
]

cat("\nGWAS marker coordinate audit\n")
cat("----------------------------\n")

print(
  region_coordinate_audit[
    ,
    .(
      n_regions_with_gwas_markers = .N,
      n_marker_spans_within_interval =
        sum(markers_within_source_interval, na.rm = TRUE),
      n_marker_spans_outside_interval =
        sum(!markers_within_source_interval, na.rm = TRUE),
      n_multi_chromosome_regions =
        sum(n_gwas_chromosomes > 1, na.rm = TRUE)
    )]
)

cat("\nRegions with marker spans outside source intervals:\n")
print(
  region_coordinate_audit[
    markers_within_source_interval == FALSE
  ]
)


# -------------------------------------------------------------------------
# 11. Focused review of previously identified regions
# -------------------------------------------------------------------------

regions_of_interest <- c(817L, 1090L, 1091L)

print(
  region_inventory[
    FGWAS_region %in% regions_of_interest,
    .(
      FGWAS_region,
      CHR,
      Region_start,
      Region_end,
      Lead_variant_rsID,
      BestSNP_PPA,
      n_variants_in_95pct_credible_set,
      n_credible_variants,
      n_original_gwas_records,
      n_gwas_markers,
      n_mapped_variants,
      n_unmapped_variants,
      n_eqtl_matched_variants,
      n_rsIDs,
      n_genes,
      n_association_records
    )
  ]
)


# Inspect the original region metadata for the nine regions.
fine_mapped_regions[
  FGWAS_region %in% c(
    235L, 307L, 501L, 888L, 1438L,
    1832L, 2033L, 2109L, 2219L
  ),
  .(
    FGWAS_region,
    Chr,
    Region_start,
    Region_end,
    Lead_variant_rsID,
    BestSNP_PPA,
    `Variants_in_95%_credible_set`
  )
]

# Check whether any credible-set rows exist under these region IDs.
credible_sets[
  FGWAS_region %in% c(
    235L, 307L, 501L, 888L, 1438L,
    1832L, 2033L, 2109L, 2219L
  ),
  .(
    FGWAS_region,
    rsID,
    PPA
  )
]


# -------------------------------------------------------------------------
# 12. Annotate credible-set reporting status
# -------------------------------------------------------------------------

# Default status for regions with assigned credible-set variants.
region_inventory[
  ,
  credible_set_reporting := "variants_present"
]

# Regions with no variants assigned to their FGWAS_region in the
# cleaned credible-set table.
region_inventory[
  is.na(n_credible_variants),
  credible_set_reporting :=
    "incomplete_reporting_no_assigned_variants"
]

# Identify credible-set variants with missing region assignments.
credible_variants_missing_region <- credible_sets[
  is.na(FGWAS_region),
  .(rsID, PPA)
]

# Match any such variant to a region's reported lead variant.
missing_assignment_lead_matches <- region_inventory[
  Lead_variant_rsID %in% credible_variants_missing_region$rsID,
  .(FGWAS_region, Lead_variant_rsID)
]

# Preserve the special case where the lead variant is present in the
# credible-set table but its source region assignment is missing.
if (nrow(missing_assignment_lead_matches) > 0L) {
  region_inventory[
    FGWAS_region %in%
      missing_assignment_lead_matches$FGWAS_region,
    credible_set_reporting :=
      "lead_variant_present_region_assignment_missing"
  ]
}

cat("\nCredible-set reporting status\n")
cat("----------------------------\n")

print(
  region_inventory[
    ,
    .N,
    by = credible_set_reporting
  ][order(credible_set_reporting)]
)

cat("\nRegions with incomplete credible-set reporting:\n")
print(
  region_inventory[
    credible_set_reporting != "variants_present",
    .(
      FGWAS_region,
      Lead_variant_rsID,
      n_variants_in_95pct_credible_set,
      n_credible_variants,
      credible_set_reporting
    )
  ]
)

# -------------------------------------------------------------------------
# 13. Write region inventory and QC summary
# -------------------------------------------------------------------------

region_inventory_file <- file.path(
  output_dir,
  "colocalization_region_inventory.tsv"
)

region_qc_summary_file <- file.path(
  output_dir,
  "colocalization_region_inventory_qc.tsv"
)

fwrite(
  region_inventory,
  region_inventory_file,
  sep = "\t"
)

region_qc_summary <- data.table(
  metric = c(
    "original_regions",
    "regions_with_gwas_summary",
    "regions_with_eqtl_coverage_record",
    "regions_with_matched_eqtl_variants",
    "regions_with_eqtl_association_records",
    "regions_with_credible_set_variants",
    "regions_with_incomplete_credible_set_reporting",
    "regions_with_gwas_chromosome_mismatch",
    "regions_with_multiple_gwas_chromosomes",
    "regions_with_gwas_markers_outside_source_interval"
  ),
  value = c(
    nrow(region_inventory),
    sum(!is.na(region_inventory$n_original_gwas_records)),
    sum(!is.na(region_inventory$n_association_records)),
    sum(region_inventory$n_eqtl_matched_variants > 0, na.rm = TRUE),
    sum(region_inventory$n_association_records > 0, na.rm = TRUE),
    sum(!is.na(region_inventory$n_credible_variants)),
    sum(
      region_inventory$credible_set_reporting != "variants_present"
    ),
    sum(
      region_inventory$n_gwas_chromosomes_mismatching_source > 0,
      na.rm = TRUE
    ),
    sum(region_inventory$n_gwas_chromosomes > 1, na.rm = TRUE),
    sum(
      region_coordinate_audit$markers_within_source_interval == FALSE,
      na.rm = TRUE
    )
  )
)

fwrite(
  region_qc_summary,
  region_qc_summary_file,
  sep = "\t"
)

cat("\nSaved region inventory:\n", region_inventory_file, "\n")
cat("\nSaved QC summary:\n", region_qc_summary_file, "\n")
