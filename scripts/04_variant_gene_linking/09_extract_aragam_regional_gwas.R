# 09_extract_aragam_regional_gwas.R
#
# Extract complete Aragam et al. (2022) CAD GWAS summary
# statistics within the original FGWAS fine-mapped regions.
#
# Genome assembly: GRCh37
# Region coordinates: original FGWAS boundaries

library(data.table)
library(readxl)

# ------------------------------------------------------------
# 1. Define project paths
# ------------------------------------------------------------

project_dir <- getwd()

required_inputs <- c(
  file.path(project_dir, "data/raw/credible_sets_only.xlsx"),
  file.path(project_dir, "data/external/aragam_2022/CAD_GWAS_primary_discovery_meta.tsv")
)

if (!all(file.exists(required_inputs))) {
  stop(
    "Project directory does not appear to be the project root. ",
    "Set the working directory to the project root before running this script."
  )
}

regions_file <- file.path(
  project_dir,
  "data/raw/credible_sets_only.xlsx"
)

gwas_file <- file.path(
  project_dir,
  "data/external/aragam_2022/CAD_GWAS_primary_discovery_meta.tsv"
)

output_dir <- file.path(
  project_dir,
  "data/interim/aragam_regional_gwas"
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 2. Load and clean FGWAS region definitions
# ------------------------------------------------------------

regions_raw <- read_excel(
  regions_file,
  sheet = "fine-mapped regions",
  col_names = FALSE
)

region_headers <- as.character(
  unlist(regions_raw[3, ], use.names = FALSE)
)

regions <- as.data.table(
  regions_raw[4:nrow(regions_raw), ]
)

setnames(regions, region_headers)

# Retain rows containing numeric FGWAS region identifiers
regions <- regions[
  grepl("^\\d+$", trimws(FGWAS_region))
]

# Convert essential fields to numeric types
regions[, `:=`(
  FGWAS_region = as.integer(FGWAS_region),
  Chr = as.integer(Chr),
  Region_start = as.integer(Region_start),
  Region_end = as.integer(Region_end)
)]

# Retain the fields needed for extraction
regions <- regions[
  ,
  .(FGWAS_region, Chr, Region_start, Region_end)
]

setorder(regions, Chr, Region_start)

# ------------------------------------------------------------
# 3. Validate region definitions
# ------------------------------------------------------------

stopifnot(
  nrow(regions) == 127,
  uniqueN(regions$FGWAS_region) == 127,
  !anyNA(regions),
  all(regions$Region_start <= regions$Region_end)
)

print(regions)

# ------------------------------------------------------------
# 4. Inspect GWAS summary-statistics structure
# ------------------------------------------------------------

gwas_header <- names(
  fread(gwas_file, nrows = 0)
)

print(gwas_header)

required_columns <- c(
  "MarkerName",
  "CHR",
  "BP",
  "Allele1",
  "Allele2",
  "Effect",
  "StdErr",
  "P-value",
  "Cases",
  "Effective_Cases",
  "N",
  "Meta_analysis"
)

stopifnot(all(required_columns %in% gwas_header))

# Read a small sample
gwas_sample <- fread(
  gwas_file,
  nrows = 10000,
  select = required_columns
)

# Inspect chromosome and position fields
print(gwas_sample[, .(
  chromosome_min = min(CHR, na.rm = TRUE),
  chromosome_max = max(CHR, na.rm = TRUE),
  position_min = min(BP, na.rm = TRUE),
  position_max = max(BP, na.rm = TRUE),
  missing_chromosome = sum(is.na(CHR)),
  missing_position = sum(is.na(BP))
)])

# Inspect chromosome representation
print(gwas_sample[, .N, by = CHR][order(CHR)])

# Inspect marker identifiers
print(head(gwas_sample[, .(MarkerName, CHR, BP, Allele1, Allele2)]))

# ------------------------------------------------------------
# 5. Load GWAS summary statistics
# ------------------------------------------------------------

gwas_columns <- c(
  "MarkerName",
  "CHR",
  "BP",
  "Allele1",
  "Allele2",
  "Freq1",
  "Effect",
  "StdErr",
  "P-value",
  "Cases",
  "Effective_Cases",
  "N",
  "Meta_analysis"
)

gwas <- fread(
  gwas_file,
  select = gwas_columns,
  showProgress = TRUE
)

cat("GWAS records loaded:", nrow(gwas), "\n")

# ------------------------------------------------------------
# 6. Prepare interval tables
# ------------------------------------------------------------

# Use consistent column names for the region intervals
region_intervals <- regions[
  ,
  .(
    FGWAS_region,
    CHR = Chr,
    start = Region_start,
    end = Region_end
  )
]

# Create point intervals for GWAS variants
gwas_intervals <- gwas[
  !is.na(CHR) & !is.na(BP),
  .(
    MarkerName,
    CHR,
    BP,
    Allele1,
    Allele2,
    Freq1,
    Effect,
    StdErr,
    `P-value`,
    Cases,
    Effective_Cases,
    N,
    Meta_analysis,
    start = BP,
    end = BP
  )
]

# Set keys required by foverlaps()
setkey(
  region_intervals,
  CHR,
  start,
  end
)

setkey(
  gwas_intervals,
  CHR,
  start,
  end
)

# ------------------------------------------------------------
# 7. Match variants to FGWAS regions
# ------------------------------------------------------------

regional_gwas <- foverlaps(
  gwas_intervals,
  region_intervals,
  by.x = c("CHR", "start", "end"),
  by.y = c("CHR", "start", "end"),
  type = "within",
  nomatch = 0L
)

# Retain the desired output fields
regional_gwas <- regional_gwas[
  ,
  .(
    FGWAS_region,
    MarkerName,
    CHR,
    BP,
    Allele1,
    Allele2,
    Freq1,
    Effect,
    StdErr,
    `P-value`,
    Cases,
    Effective_Cases,
    N,
    Meta_analysis
  )
]

# ------------------------------------------------------------
# 8. Write extracted associations
# ------------------------------------------------------------

output_file <- file.path(
  output_dir,
  "aragam_cad_gwas_regional_associations.csv"
)

fwrite(regional_gwas, output_file)

cat("Regional associations extracted:", nrow(regional_gwas), "\n")
cat("Unique variants:", uniqueN(regional_gwas$MarkerName), "\n")
cat("Unique FGWAS regions:", uniqueN(regional_gwas$FGWAS_region), "\n")


# ------------------------------------------------------------
# 9. Assess regional extraction coverage
# ------------------------------------------------------------

# Number of variants in each region
region_counts <- regional_gwas[
  ,
  .(
    n_associations = .N,
    n_unique_variants = uniqueN(MarkerName)
  ),
  by = FGWAS_region
][order(FGWAS_region)]

print(summary(region_counts$n_associations))
print(region_counts)

# Check for missing regions
missing_regions <- setdiff(
  regions$FGWAS_region,
  regional_gwas$FGWAS_region
)

print(missing_regions)

# Identify variants assigned to multiple regions
variant_region_counts <- regional_gwas[
  ,
  .(
    n_regions = uniqueN(FGWAS_region),
    regions = paste(sort(unique(FGWAS_region)), collapse = ", ")
  ),
  by = MarkerName
]

print(
  variant_region_counts[n_regions > 1]
)

# Check missingness in essential GWAS fields
regional_gwas[
  ,
  lapply(
    .SD,
    function(x) sum(is.na(x))
  ),
  .SDcols = c(
    "FGWAS_region",
    "MarkerName",
    "CHR",
    "BP",
    "Allele1",
    "Allele2",
    "Effect",
    "StdErr",
    "P-value",
    "Cases",
    "N"
  )
]

# ------------------------------------------------------------
# 10. Final extraction integrity checks
# ------------------------------------------------------------

# Check duplicate variant identifiers in the regional data
regional_gwas[
  ,
  .N,
  by = MarkerName
][N > 1]

# Confirm that each extracted variant falls within its
# assigned original FGWAS interval
integrity_check <- merge(
  regional_gwas,
  regions,
  by = "FGWAS_region"
)

integrity_check[
  ,
  .(
    n_records = .N,
    outside_region = sum(
      CHR != Chr |
        BP < Region_start |
        BP > Region_end
    )
  )
]

# Chromosome distribution of extracted associations
regional_gwas[
  ,
  .(
    n_associations = .N,
    n_unique_variants = uniqueN(MarkerName)
  ),
  by = CHR
][order(CHR)]

# ------------------------------------------------------------
# 11. Save extraction QC summary
# ------------------------------------------------------------

out_of_region_records <- merge(
  regional_gwas,
  regions,
  by = "FGWAS_region"
)[
  ,
  sum(
    CHR != Chr |
      BP < Region_start |
      BP > Region_end
  )
]

qc_summary <- data.table(
  metric = c(
    "regions_defined",
    "regions_with_variants",
    "regional_associations",
    "unique_variants",
    "variants_assigned_to_multiple_regions",
    "out_of_region_records"
  ),
  value = c(
    nrow(regions),
    uniqueN(regional_gwas$FGWAS_region),
    nrow(regional_gwas),
    uniqueN(regional_gwas$MarkerName),
    sum(variant_region_counts$n_regions > 1),
    out_of_region_records
  )
)

fwrite(
  qc_summary,
  file.path(
    project_dir,
    "results/tables/aragam_regional_gwas_qc.csv"
  )
)

fwrite(
  region_counts,
  file.path(
    project_dir,
    "results/tables/aragam_regional_gwas_region_counts.csv"
  )
)

print(qc_summary)

