# ============================================================
# 08_aragam_gwas_inventory.R
# Inventory of Aragam et al. (2022) CAD GWAS summary statistics
# ============================================================

library(data.table)

# Project paths
project_root <- getwd()

gwas_file <- file.path(
  project_root,
  "data",
  "external",
  "aragam_2022",
  "CAD_GWAS_primary_discovery_meta.tsv"
)

# Verify that the file exists
stopifnot(file.exists(gwas_file))

# Inspect the column names without importing the full dataset
gwas_header <- fread(
  gwas_file,
  nrows = 0
)

names(gwas_header)

# Import the first 100,000 records
gwas_sample <- fread(
  gwas_file,
  nrows = 100000
)

# Inspect structure
str(gwas_sample)

# Inspect first few records
head(gwas_sample)

# Summarize numerical fields
summary(gwas_sample[, .(
  BP,
  Effect,
  StdErr,
  `P-value`,
  Freq1,
  Cases,
  Effective_Cases,
  N
)])

# Column classes
sapply(gwas_sample, class)

# Missing values per column
gwas_sample[, lapply(.SD, function(x) sum(is.na(x)))]

# Number of records and unique markers in sample
nrow(gwas_sample)
uniqueN(gwas_sample$MarkerName)

# Distribution of contributing meta-analysis sources
gwas_sample[, .N, by = Meta_analysis][order(-N)]

# Distribution of sample sizes
gwas_sample[, .(
  cases_min = min(Cases),
  cases_max = max(Cases),
  N_min = min(N),
  N_max = max(N),
  unique_case_counts = uniqueN(Cases),
  unique_total_sample_sizes = uniqueN(N)
)]

# Check for zero or extremely small p-values
gwas_sample[, .(
  zero_pvalues = sum(`P-value` == 0),
  minimum_pvalue = min(`P-value`),
  below_1e_300 = sum(`P-value` < 1e-300)
)]

gwas_sample[, case_fraction := Cases / N]

summary(gwas_sample$case_fraction)

gwas_sample[, .(
  min_fraction = min(case_fraction),
  median_fraction = median(case_fraction),
  mean_fraction = mean(case_fraction),
  max_fraction = max(case_fraction)
)]

# ============================================================
# Inspect Aragam fine-mapped region definitions
# ============================================================

library(readxl)
library(data.table)

workbook_file <- file.path(
  project_root,
  "data",
  "raw",
  "credible_sets_only.xlsx"
)

# Read the fine-mapped regions worksheet without headers
regions_raw <- read_excel(
  workbook_file,
  sheet = "fine-mapped regions",
  col_names = FALSE
)

# Inspect the first 10 rows and all columns
print(regions_raw[1:10, ], width = Inf)

# Inspect the worksheet dimensions
dim(regions_raw)

###
# Extract column names
region_headers <- as.character(
  unlist(regions_raw[3, ], use.names = FALSE)
)

# Extract data rows
regions <- as.data.table(
  regions_raw[4:nrow(regions_raw), ]
)

# Assign column names
setnames(regions, region_headers)

# Retain only rows with numeric region identifiers
regions <- regions[
  grepl("^\\d+$", trimws(FGWAS_region))
]

# Convert coordinate and identifier fields
regions[, `:=`(
  FGWAS_region = as.integer(FGWAS_region),
  Chr = as.integer(Chr),
  Region_start = as.integer(Region_start),
  Region_end = as.integer(Region_end)
)]

# Inspect dimensions and first records
dim(regions)
head(regions)

# Verify cleaned table
# Number of regions
nrow(regions)

# Number of unique region identifiers
uniqueN(regions$FGWAS_region)

# Check for missing values in essential fields
regions[, .(
  missing_region = sum(is.na(FGWAS_region)),
  missing_chr = sum(is.na(Chr)),
  missing_start = sum(is.na(Region_start)),
  missing_end = sum(is.na(Region_end))
)]

# Continue interval checks
# Count regions by chromosome
regions[, .N, by = Chr][order(Chr)]

# Calculate region widths
regions[, region_width := Region_end - Region_start]

summary(regions$region_width)

# Check for invalid intervals
regions[Region_start >= Region_end]

# Check for duplicate region identifiers
regions[, .N, by = FGWAS_region][N > 1]

# Compare every pair of regions on the same chromosome
region_pairs <- merge(
  regions[, .(
    Chr,
    region_1 = FGWAS_region,
    start_1 = Region_start,
    end_1 = Region_end
  )],
  regions[, .(
    Chr,
    region_2 = FGWAS_region,
    start_2 = Region_start,
    end_2 = Region_end
  )],
  by = "Chr",
  allow.cartesian = TRUE
)

# Retain each pair only once
region_pairs <- region_pairs[
  region_1 < region_2
]

# Inclusive-coordinate overlap:
# Both intervals include their start and end positions
overlaps_inclusive <- region_pairs[
  start_1 <= end_2 & end_1 >= start_2
]

# Positive-width overlap:
# Intervals that merely touch at a boundary are excluded
overlaps_positive <- region_pairs[
  start_1 < end_2 & end_1 > start_2
]

# Display results
overlaps_inclusive[
  order(Chr, start_1),
  .(Chr, region_1, region_2, start_1, end_1,
    start_2, end_2)
]

overlaps_positive[
  order(Chr, start_1),
  .(Chr, region_1, region_2, start_1, end_1,
    start_2, end_2)
]

