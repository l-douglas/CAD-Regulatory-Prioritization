
# 07_eqtl_variant_inventory.R
#
# Purpose:
#   Inventory the Hodonsky et al. (2024) coronary artery
#   mixQTL summary statistics.
#
# Initial tasks:
#   1. Identify chromosome-specific summary statistic files.
#   2. Record file sizes.
#   3. Inspect and compare file headers.
#
# Input:
#   data/external/hodonsky_2024/
#
# Output:
#   results/tables/eqtl_file_inventory.csv
#   results/tables/eqtl_header_inventory.csv


# ------------------------------------------------------------
# 1. Project and input paths
# ------------------------------------------------------------

project_root <- normalizePath(
  getwd(),
  winslash = "/",
  mustWork = TRUE
)

if (!file.exists(file.path(project_root, "renv.lock"))) {
  stop("Please run this script from the project root directory.")
}

eqtl_dir <- file.path(
  project_root,
  "data",
  "external",
  "hodonsky_2024",
  "UVA_coronary_mixQTL_sumstats_by_chromosome"
)

output_dir <- file.path(
  project_root,
  "results",
  "tables"
)

if (!dir.exists(eqtl_dir)) {
  stop("Could not locate the Hodonsky eQTL data directory.")
}

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ------------------------------------------------------------
# 2. Identify chromosome-specific files
# ------------------------------------------------------------

eqtl_files <- list.files(
  path = eqtl_dir,
  pattern = "^chr[0-9]+_mixQTL_UVA_coronary_sumstats\\.tsv\\.gz$",
  full.names = TRUE
)

if (length(eqtl_files) == 0) {
  stop("No chromosome-specific eQTL files were found.")
}

chromosome <- as.integer(
  sub("^chr([0-9]+)_.*$", "\\1", basename(eqtl_files))
)

eqtl_files <- eqtl_files[order(chromosome)]
chromosome <- sort(chromosome)

expected_chromosomes <- 1:22

missing_chromosomes <- setdiff(
  expected_chromosomes,
  chromosome
)

extra_chromosomes <- setdiff(
  chromosome,
  expected_chromosomes
)

if (length(missing_chromosomes) > 0) {
  warning(
    "Missing chromosome files: ",
    paste(missing_chromosomes, collapse = ", ")
  )
}

if (length(extra_chromosomes) > 0) {
  warning(
    "Unexpected chromosome files: ",
    paste(extra_chromosomes, collapse = ", ")
  )
}


# ------------------------------------------------------------
# 3. Record file metadata
# ------------------------------------------------------------

file_sizes <- file.info(eqtl_files)$size

file_inventory <- data.frame(
  chromosome = chromosome,
  file_name = basename(eqtl_files),
  file_size_bytes = file_sizes,
  file_size_GB = round(file_sizes / 1e9, 3),
  stringsAsFactors = FALSE
)

write.csv(
  file_inventory,
  file.path(output_dir, "eqtl_file_inventory.csv"),
  row.names = FALSE
)


# ------------------------------------------------------------
# 4. Inspect compressed file headers
# ------------------------------------------------------------

read_eqtl_header <- function(file) {
  
  con <- gzfile(file, open = "rt")
  
  on.exit(close(con))
  
  header_line <- readLines(
    con,
    n = 1,
    warn = FALSE
  )
  
  if (length(header_line) == 0) {
    stop("Empty file or missing header: ", basename(file))
  }
  
  strsplit(
    header_line,
    "\t",
    fixed = TRUE
  )[[1]]
}

headers <- lapply(
  eqtl_files,
  read_eqtl_header
)

reference_header <- headers[[1]]

header_matches <- vapply(
  headers,
  identical,
  logical(1),
  y = reference_header
)

header_inventory <- data.frame(
  chromosome = chromosome,
  file_name = basename(eqtl_files),
  number_of_columns = lengths(headers),
  header_matches_reference = header_matches,
  column_names = vapply(
    headers,
    function(x) paste(x, collapse = ";"),
    character(1)
  ),
  stringsAsFactors = FALSE
)

write.csv(
  header_inventory,
  file.path(output_dir, "eqtl_header_inventory.csv"),
  row.names = FALSE
)


# ------------------------------------------------------------
# 5. Print inventory summary
# ------------------------------------------------------------

cat("\nHodonsky et al. (2024) eQTL inventory\n")
cat("--------------------------------------\n")

cat("Chromosome files identified:", length(eqtl_files), "\n")

cat(
  "Total compressed file size (GB):",
  round(sum(file_sizes) / 1e9, 3),
  "\n"
)

cat(
  "All headers consistent:",
  all(header_matches),
  "\n"
)

cat("\nReference header:\n")
print(reference_header)

cat("\nFile inventory:\n")
print(file_inventory)

cat("\nHeader comparison:\n")
print(header_inventory[, c(
  "chromosome",
  "number_of_columns",
  "header_matches_reference"
)])

cat("\nInventory complete.\n")



# ------------------------------------------------------------
# 5. Characterize chromosome 1 association statistics
# ------------------------------------------------------------

library(data.table)

chr1_file <- eqtl_files[chromosome == 1]

if (length(chr1_file) != 1) {
  stop("Could not uniquely identify the chromosome 1 file.")
}

chr1 <- fread(
  cmd = paste("gzip -dc", shQuote(chr1_file)),
  sep = "\t",
  header = TRUE,
  showProgress = TRUE
)

cat("\nChromosome 1 association inventory\n")
cat("-----------------------------------\n")

cat("Total association records:", nrow(chr1), "\n")
cat("Unique Ensembl gene IDs:", uniqueN(chr1$gene), "\n")
cat("Unique gene symbols:", uniqueN(chr1$gene_name), "\n")
cat("Unique variant identifiers:", uniqueN(chr1$variant), "\n")


# ------------------------------------------------------------
# 6. Missingness in association statistics
# ------------------------------------------------------------

stat_columns <- c(
  "pval.trc",
  "stat.trc",
  "stat_type.trc",
  "bhat.trc",
  "se.trc",
  "pval.asc",
  "stat.asc",
  "stat_type.asc",
  "bhat.asc",
  "se.asc",
  "pval.meta",
  "stat.meta",
  "bhat.meta",
  "se.meta",
  "method.meta"
)

missingness <- data.table(
  column = stat_columns,
  missing_records = vapply(
    chr1[, ..stat_columns],
    function(x) sum(is.na(x)),
    numeric(1)
  )
)

missingness[, missing_percent :=
              round(100 * missing_records / nrow(chr1), 3)
]

cat("\nMissingness by statistical field:\n")
print(missingness)


# ------------------------------------------------------------
# 7. Association method distributions
# ------------------------------------------------------------

cat("\nMeta-analysis method distribution:\n")
print(chr1[, .N, by = method.meta][order(-N)])

cat("\nTRC statistic type distribution:\n")
print(chr1[, .N, by = stat_type.trc][order(-N)])

cat("\nASC statistic type distribution:\n")
print(chr1[, .N, by = stat_type.asc][order(-N)])


# ------------------------------------------------------------
# 8. Verify relationship between method and missingness
# ------------------------------------------------------------

chr1[, `:=`(
  trc_available = !is.na(pval.trc),
  asc_available = !is.na(pval.asc),
  meta_available = !is.na(pval.meta)
)]

cat("\nTRC and ASC availability:\n")
print(
  chr1[, .N, by = .(trc_available, asc_available)]
  [order(trc_available, asc_available)]
)

cat("\nMeta-analysis method by TRC/ASC availability:\n")
print(
  chr1[, .N, by = .(
    method.meta,
    trc_available,
    asc_available,
    meta_available
  )][order(method.meta)]
)


# ------------------------------------------------------------
# 9. Inspect records with both methods available
#    but no combined meta-analysis method
# ------------------------------------------------------------

cat("\nExamples: TRC reported despite both methods available\n")

print(
  chr1[
    trc_available == TRUE &
      asc_available == TRUE &
      method.meta == "trc",
    .(
      gene,
      gene_name,
      variant,
      pval.trc,
      pval.asc,
      pval.meta,
      bhat.trc,
      bhat.asc,
      bhat.meta
    )
  ][1:10]
)

cat("\nExamples: ASC reported despite both methods available\n")

print(
  chr1[
    trc_available == TRUE &
      asc_available == TRUE &
      method.meta == "asc",
    .(
      gene,
      gene_name,
      variant,
      pval.trc,
      pval.asc,
      pval.meta,
      bhat.trc,
      bhat.asc,
      bhat.meta
    )
  ][1:10]
)

# ------------------------------------------------------------
# 10. Examine statistic types by reported meta method
# ------------------------------------------------------------

cat("\nTRC statistic type by reported method:\n")

print(
  chr1[
    ,
    .N,
    by = .(method.meta, stat_type.trc)
  ][order(method.meta, stat_type.trc)]
)

cat("\nASC statistic type by reported method:\n")

print(
  chr1[
    ,
    .N,
    by = .(method.meta, stat_type.asc)
  ][order(method.meta, stat_type.asc)]
)

cat("\nStatistic types among records with both methods available:\n")

print(
  chr1[
    trc_available & asc_available,
    .N,
    by = .(
      method.meta,
      stat_type.trc,
      stat_type.asc
    )
  ][order(method.meta, stat_type.trc, stat_type.asc)]
)



# ------------------------------------------------------------
# 11. Full 22-chromosome association inventory
# ------------------------------------------------------------

# Define statistical fields to characterize
stat_columns <- c(
  "pval.trc",
  "stat.trc",
  "stat_type.trc",
  "bhat.trc",
  "se.trc",
  "pval.asc",
  "stat.asc",
  "stat_type.asc",
  "bhat.asc",
  "se.asc",
  "pval.meta",
  "stat.meta",
  "bhat.meta",
  "se.meta",
  "method.meta"
)

# Initialize result containers
chromosome_summaries <- vector("list", length(eqtl_files))
missingness_results <- vector("list", length(eqtl_files))
method_results <- vector("list", length(eqtl_files))
stat_type_results <- vector("list", length(eqtl_files))
availability_results <- vector("list", length(eqtl_files))


# ------------------------------------------------------------
# Process each chromosome
# ------------------------------------------------------------

required_columns <- c(
  "gene",
  "gene_name",
  "variant",
  stat_columns
)

for (i in seq_along(eqtl_files)) {
  
  current_chr <- chromosome[i]
  
  cat(
    "\nProcessing chromosome",
    current_chr,
    "of 22...\n"
  )
  
  # Read one compressed chromosome file
  dt <- fread(
    cmd = paste("gzip -dc", shQuote(eqtl_files[i])),
    sep = "\t",
    header = TRUE,
    showProgress = TRUE
  )
  
  if (!all(required_columns %in% names(dt))) {
    stop("Unexpected column structure in: ", basename(eqtl_files[i]))
  }
  
  dt[, chromosome := current_chr]
  
  # Basic dataset dimensions
  chromosome_summaries[[i]] <- data.table(
    chromosome = current_chr,
    association_records = nrow(dt),
    unique_genes = uniqueN(dt$gene),
    unique_gene_symbols = uniqueN(dt$gene_name),
    unique_variants = uniqueN(dt$variant)
  )
  
  # Missingness by statistical field
  missingness_results[[i]] <- data.table(
    chromosome = current_chr,
    column = stat_columns,
    missing_records = vapply(
      dt[, ..stat_columns],
      function(x) sum(is.na(x)),
      numeric(1)
    )
  )
  
  missingness_results[[i]][
    ,
    missing_percent :=
      round(100 * missing_records / nrow(dt), 3)
  ]
  
  # Meta-analysis method distribution
  method_results[[i]] <- dt[
    ,
    .N,
    by = .(chromosome, method.meta)
  ]
  
  # TRC and ASC statistic-type distributions
  trc_stats <- dt[
    ,
    .N,
    by = stat_type.trc
  ][
    ,
    .(
      chromosome = current_chr,
      statistic_group = "TRC",
      statistic_type = stat_type.trc,
      N
    )
  ]
  
  asc_stats <- dt[
    ,
    .N,
    by = stat_type.asc
  ][
    ,
    .(
      chromosome = current_chr,
      statistic_group = "ASC",
      statistic_type = stat_type.asc,
      N
    )
  ]
  
  stat_type_results[[i]] <- rbind(
    trc_stats,
    asc_stats
  )
  
  # TRC / ASC availability combinations
  availability_results[[i]] <- dt[
    ,
    .N,
    by = .(
      chromosome,
      trc_available = !is.na(pval.trc),
      asc_available = !is.na(pval.asc),
      meta_available = !is.na(pval.meta)
    )
  ]
  
  # Release memory before next chromosome
  rm(dt)
  gc(verbose = FALSE)
  
}


# ------------------------------------------------------------
# Combine chromosome-level results
# ------------------------------------------------------------

chromosome_summary <- rbindlist(chromosome_summaries)
missingness_summary <- rbindlist(missingness_results)
method_summary <- rbindlist(method_results)
stat_type_summary <- rbindlist(stat_type_results)
availability_summary <- rbindlist(availability_results)


# ------------------------------------------------------------
# Save full inventory results
# ------------------------------------------------------------

fwrite(
  chromosome_summary,
  file.path(output_dir, "eqtl_chromosome_summary.csv")
)

fwrite(
  missingness_summary,
  file.path(output_dir, "eqtl_missingness_by_chromosome.csv")
)

fwrite(
  method_summary,
  file.path(output_dir, "eqtl_method_distribution.csv")
)

fwrite(
  stat_type_summary,
  file.path(output_dir, "eqtl_stat_type_distribution.csv")
)

fwrite(
  availability_summary,
  file.path(output_dir, "eqtl_method_availability.csv")
)


# ------------------------------------------------------------
# Print overall summary
# ------------------------------------------------------------

cat("\nFull eQTL dataset inventory\n")
cat("-----------------------------------\n")

cat(
  "Total association records:",
  sum(chromosome_summary$association_records),
  "\n"
)

cat(
  "Chromosomes processed:",
  nrow(chromosome_summary),
  "\n"
)

cat("\nAssociation records by chromosome:\n")
print(chromosome_summary)

cat("\nMeta-analysis method distribution:\n")
print(
  method_summary[
    ,
    .(records = sum(N)),
    by = method.meta
  ][order(-records)]
)

cat("\nInventory complete.\n")



# ------------------------------------------------------------
# 12. Global eQTL coverage and CAD variant overlap
# ------------------------------------------------------------

# Load CAD credible-set variants
cad_file <- file.path(
  project_root,
  "data",
  "processed",
  "credible_sets_clean.csv"
)

cad_variants <- fread(cad_file)

# Verify required columns
required_cad_columns <- c(
  "FGWAS_region",
  "rsID",
  "PPA"
)

if (!all(required_cad_columns %in% names(cad_variants))) {
  stop("Unexpected CAD credible-set file structure.")
}

# Remove duplicate CAD identifiers if present
cad_variants <- unique(
  cad_variants,
  by = "rsID"
)

# Store unique identifiers by chromosome
eqtl_gene_ids <- vector("list", length(eqtl_files))
eqtl_gene_symbols <- vector("list", length(eqtl_files))
eqtl_variant_ids <- vector("list", length(eqtl_files))

# Store global association-level missingness
global_missingness <- numeric(length(stat_columns))

total_records <- 0


# ------------------------------------------------------------
# Process chromosome files
# ------------------------------------------------------------

for (i in seq_along(eqtl_files)) {
  
  current_chr <- chromosome[i]
  
  cat(
    "\nExamining chromosome",
    current_chr,
    "of 22...\n"
  )
  
  # Read only required columns
  dt <- fread(
    cmd = paste("gzip -dc", shQuote(eqtl_files[i])),
    select = c(
      "gene",
      "gene_name",
      "variant",
      stat_columns
    ),
    showProgress = TRUE
  )
  
  total_records <- total_records + nrow(dt)
  
  # Collect unique identifiers
  eqtl_gene_ids[[i]] <- unique(dt$gene)
  
  eqtl_gene_symbols[[i]] <- unique(dt$gene_name)
  
  eqtl_variant_ids[[i]] <- unique(dt$variant)
  
  # Accumulate missingness counts
  global_missingness <- global_missingness +
    vapply(
      dt[, ..stat_columns],
      function(x) sum(is.na(x)),
      numeric(1)
    )
  
  rm(dt)
  gc(verbose = FALSE)
}


# ------------------------------------------------------------
# Calculate global unique counts
# ------------------------------------------------------------

all_eqtl_genes <- unique(
  unlist(eqtl_gene_ids, use.names = FALSE)
)

all_eqtl_symbols <- unique(
  unlist(eqtl_gene_symbols, use.names = FALSE)
)

all_eqtl_variants <- unique(
  unlist(eqtl_variant_ids, use.names = FALSE)
)

global_summary <- data.table(
  metric = c(
    "Total association records",
    "Unique Ensembl gene IDs",
    "Unique gene symbols",
    "Unique variant identifiers"
  ),
  value = c(
    total_records,
    length(all_eqtl_genes),
    length(all_eqtl_symbols),
    length(all_eqtl_variants)
  )
)


# ------------------------------------------------------------
# Match CAD variants against eQTL identifiers
# ------------------------------------------------------------

cad_variants[, eqtl_match :=
               rsID %chin% all_eqtl_variants
]

cad_overlap_summary <- cad_variants[
  ,
  .(
    total_CAD_variants = .N,
    variants_present_in_eQTL = sum(eqtl_match),
    variants_absent_from_eQTL = sum(!eqtl_match),
    percent_present = round(
      100 * mean(eqtl_match),
      2
    )
  )
]

# Stratify overlap by PPA
cad_overlap_by_ppa <- cad_variants[
  ,
  .(
    total_variants = .N,
    variants_present = sum(eqtl_match),
    percent_present = round(
      100 * mean(eqtl_match),
      2
    )
  ),
  by = cut(
    PPA,
    breaks = c(-Inf, 0.01, 0.05, 0.10, 0.50, 1),
    labels = c(
      "<=0.01",
      "0.01-0.05",
      "0.05-0.10",
      "0.10-0.50",
      "0.50-1.00"
    )
  )
]


# ------------------------------------------------------------
# Global missingness summary
# ------------------------------------------------------------

global_missingness_summary <- data.table(
  column = stat_columns,
  missing_records = global_missingness,
  missing_percent = round(
    100 * global_missingness / total_records,
    3
  )
)


# ------------------------------------------------------------
# Save results
# ------------------------------------------------------------

fwrite(
  global_summary,
  file.path(output_dir, "eqtl_global_summary.csv")
)

fwrite(
  cad_overlap_summary,
  file.path(output_dir, "cad_eqtl_variant_overlap.csv")
)

fwrite(
  cad_overlap_by_ppa,
  file.path(output_dir, "cad_eqtl_overlap_by_ppa.csv")
)

fwrite(
  global_missingness_summary,
  file.path(output_dir, "eqtl_global_missingness.csv")
)


# ------------------------------------------------------------
# Print results
# ------------------------------------------------------------

cat("\nGlobal eQTL dataset summary\n")
print(global_summary)

cat("\nCAD variant overlap\n")
print(cad_overlap_summary)

cat("\nCAD variant overlap by PPA\n")
print(cad_overlap_by_ppa)

cat("\nGlobal association missingness\n")
print(global_missingness_summary)

cat("\nGlobal coverage analysis complete.\n")


# ------------------------------------------------------------
# 13. Extract eQTL associations for CAD variants
# ------------------------------------------------------------

# Define CAD variant identifiers
cad_rsids <- cad_variants$rsID

# Columns required for the targeted analysis
eqtl_select_columns <- c(
  "gene",
  "gene_name",
  "variant",
  "pval.trc",
  "pval.asc",
  "pval.meta",
  "bhat.meta",
  "se.meta",
  "method.meta"
)

# Initialize storage
cad_eqtl_matches <- vector("list", length(eqtl_files))


# ------------------------------------------------------------
# Search each chromosome file
# ------------------------------------------------------------

for (i in seq_along(eqtl_files)) {
  
  current_chr <- chromosome[i]
  
  cat(
    "\nSearching chromosome",
    current_chr,
    "of 22...\n"
  )
  
  dt <- fread(
    cmd = paste("gzip -dc", shQuote(eqtl_files[i])),
    select = eqtl_select_columns,
    showProgress = TRUE
  )
  
  # Retain records corresponding to CAD variants
  matched <- dt[
    variant %chin% cad_rsids
  ]
  
  # Record chromosome
  if (nrow(matched) > 0) {
    matched[, chromosome := current_chr]
  }
  
  cad_eqtl_matches[[i]] <- matched
  
  cat(
    "Matching association records:",
    nrow(matched),
    "\n"
  )
  
  rm(dt, matched)
  gc(verbose = FALSE)
}


# ------------------------------------------------------------
# Combine chromosome-level matches
# ------------------------------------------------------------

cad_eqtl_matches <- rbindlist(
  cad_eqtl_matches,
  use.names = TRUE,
  fill = TRUE
)

# Add CAD fine-mapping information
cad_eqtl_matches <- merge(
  cad_eqtl_matches,
  cad_variants,
  by.x = "variant",
  by.y = "rsID",
  all.x = TRUE
)

setnames(
  cad_eqtl_matches,
  "variant",
  "rsID"
)

# Arrange columns and records
setcolorder(
  cad_eqtl_matches,
  c(
    "rsID",
    "FGWAS_region",
    "PPA",
    "chromosome",
    "gene",
    "gene_name",
    "pval.meta",
    "bhat.meta",
    "se.meta",
    "method.meta",
    "pval.trc",
    "pval.asc"
  )
)

setorder(
  cad_eqtl_matches,
  FGWAS_region,
  -PPA,
  rsID,
  pval.meta
)


# ------------------------------------------------------------
# Save complete association-level results
# ------------------------------------------------------------

fwrite(
  cad_eqtl_matches,
  file.path(
    output_dir,
    "cad_eqtl_association_matches.csv"
  )
)

cat(
  "\nTotal matching association records:",
  nrow(cad_eqtl_matches),
  "\n"
)

cat(
  "Unique CAD variants represented:",
  uniqueN(cad_eqtl_matches$rsID),
  "\n"
)



# ------------------------------------------------------------
# 15. Characterize association multiplicity
# ------------------------------------------------------------

# Number of association records and genes per CAD variant
variant_association_counts <- cad_eqtl_matches[
  ,
  .(
    n_association_records = .N,
    n_unique_genes = uniqueN(gene)
  ),
  by = rsID
]

# Distribution of association counts
cat("\nAssociation records per CAD variant:\n")

print(
  summary(variant_association_counts$n_association_records)
)

cat("\nUnique genes per CAD variant:\n")

print(
  summary(variant_association_counts$n_unique_genes)
)

# Frequency distribution of gene counts
cat("\nDistribution of unique genes per CAD variant:\n")

print(
  variant_association_counts[
    ,
    .N,
    by = n_unique_genes
  ][order(n_unique_genes)]
)

# Identify variants with the largest number of associated genes
cat("\nCAD variants with the most associated genes:\n")

print(
  variant_association_counts[
    order(-n_unique_genes)
  ][1:20]
)

# Global gene coverage among CAD-matched records
cat("\nUnique genes represented in CAD-matched records:\n")

cat(uniqueN(cad_eqtl_matches$gene), "\n")

cat("\nUnique gene symbols represented:\n")

cat(uniqueN(cad_eqtl_matches$gene_name), "\n")

# Save results
fwrite(
  variant_association_counts,
  file.path(
    output_dir,
    "cad_eqtl_association_multiplicity.csv"
  )
)


# --------------------------------------------------
# Association method distribution
# --------------------------------------------------

method_summary <- cad_eqtl_matches[
  ,
  .N,
  by = method.meta
][
  ,
  proportion := N / sum(N)
][order(-N)]

print(method_summary)


# --------------------------------------------------
# Missingness among CAD-matched associations
# --------------------------------------------------

fields_to_check <- c(
  "pval.meta",
  "bhat.meta",
  "se.meta",
  "pval.trc",
  "pval.asc"
)

missingness_summary <- data.table(
  field = fields_to_check,
  n_missing = vapply(
    fields_to_check,
    function(x) sum(is.na(cad_eqtl_matches[[x]])),
    integer(1)
  )
)

missingness_summary[
  ,
  pct_missing := 100 * n_missing / nrow(cad_eqtl_matches)
]

print(missingness_summary)


# --------------------------------------------------
# Selected-method p-value distribution
# --------------------------------------------------

valid_pvalues <- cad_eqtl_matches[
  !is.na(pval.meta),
  pval.meta
]

summary(valid_pvalues)

quantile(
  valid_pvalues,
  probs = c(0, 0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99, 1)
)


# --------------------------------------------------
# Counts at selected p-value thresholds
# --------------------------------------------------

pvalue_thresholds <- c(
  0.05,
  0.01,
  0.001,
  0.0001,
  5e-8
)

pvalue_summary <- data.table(
  threshold = pvalue_thresholds,
  n_associations = vapply(
    pvalue_thresholds,
    function(x) sum(valid_pvalues < x),
    integer(1)
  )
)

pvalue_summary[
  ,
  proportion := n_associations / length(valid_pvalues)
]

pvalue_summary[
  ,
  pct_associations := 100 * proportion
]

print(pvalue_summary)

cad_eqtl_matches <- fread(
  "results/tables/cad_eqtl_association_matches.csv"
)

# --------------------------------------------------
# Selected-method p-value distribution
# --------------------------------------------------

valid_pvalues <- cad_eqtl_matches[
  !is.na(pval.meta),
  pval.meta
]

summary(valid_pvalues)

quantile(
  valid_pvalues,
  probs = c(0, 0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99, 1)
)


# --------------------------------------------------
# Counts at selected p-value thresholds
# --------------------------------------------------

pvalue_thresholds <- c(
  0.05,
  0.01,
  0.001,
  0.0001,
  5e-8
)

pvalue_summary <- data.table(
  threshold = pvalue_thresholds,
  n_associations = vapply(
    pvalue_thresholds,
    function(x) sum(valid_pvalues < x),
    integer(1)
  )
)

pvalue_summary[
  ,
  proportion := n_associations / length(valid_pvalues)
]

pvalue_summary[
  ,
  pct_associations := 100 * proportion
]

print(pvalue_summary)

# --------------------------------------------------
# P-value distribution by selected method
# --------------------------------------------------

method_pvalue_summary <- cad_eqtl_matches[
  !is.na(pval.meta),
  .(
    n_associations = .N,
    median_pvalue = median(pval.meta),
    mean_pvalue = mean(pval.meta),
    n_nominally_significant = sum(pval.meta < 0.05),
    pct_nominally_significant = 100 * mean(pval.meta < 0.05)
  ),
  by = method.meta
][order(-n_associations)]

print(method_pvalue_summary)

# --------------------------------------------------
# Multiple-testing correction
# --------------------------------------------------

cad_eqtl_matches[
  ,
  p_adj_BH := p.adjust(pval.meta, method = "BH")
]

# Summarize adjusted p-values
summary(cad_eqtl_matches$p_adj_BH)

# Count associations meeting selected FDR thresholds
fdr_thresholds <- c(0.05, 0.10, 0.20)

fdr_summary <- data.table(
  FDR_threshold = fdr_thresholds,
  n_associations = vapply(
    fdr_thresholds,
    function(x) {
      sum(cad_eqtl_matches$p_adj_BH < x, na.rm = TRUE)
    },
    integer(1)
  )
)

fdr_summary[
  ,
  pct_associations := 100 * n_associations /
    sum(!is.na(cad_eqtl_matches$p_adj_BH))
]

print(fdr_summary)

# --------------------------------------------------
# FDR-significant associations by selected method
# --------------------------------------------------

method_fdr_summary <- cad_eqtl_matches[
  !is.na(p_adj_BH),
  .(
    n_associations = .N,
    n_FDR_05 = sum(p_adj_BH < 0.05),
    pct_FDR_05 = 100 * mean(p_adj_BH < 0.05),
    n_FDR_10 = sum(p_adj_BH < 0.10),
    pct_FDR_10 = 100 * mean(p_adj_BH < 0.10)
  ),
  by = method.meta
][order(-n_associations)]

print(method_fdr_summary)

# --------------------------------------------------
# Compare BH correction approaches
# --------------------------------------------------

valid_pvalues <- cad_eqtl_matches[
  !is.na(pval.meta),
  pval.meta
]

# Approach 1: Adjust across all 19,331 extracted records
# This reproduces the original calculation
p_adj_BH_all <- p.adjust(
  cad_eqtl_matches$pval.meta,
  method = "BH"
)

# Approach 2: Adjust across the 18,417 valid p-values
p_adj_BH_valid <- p.adjust(
  valid_pvalues,
  method = "BH"
)

# Compare numbers of significant associations
bh_comparison <- data.table(
  threshold = c(0.05, 0.10, 0.20),
  n_all_records = vapply(
    c(0.05, 0.10, 0.20),
    function(x) sum(p_adj_BH_all < x, na.rm = TRUE),
    integer(1)
  ),
  n_valid_only = vapply(
    c(0.05, 0.10, 0.20),
    function(x) sum(p_adj_BH_valid < x),
    integer(1)
  )
)

print(bh_comparison)

# Recalculate BH-adjusted p-values using valid associations only

cad_eqtl_matches[
  ,
  p_adj_BH := NA_real_
]

cad_eqtl_matches[
  !is.na(pval.meta),
  p_adj_BH := p.adjust(pval.meta, method = "BH")
]

# Extract FDR-significant associations
cad_eqtl_significant <- cad_eqtl_matches[
  !is.na(p_adj_BH) & p_adj_BH < 0.05
]

# Overall counts
cat("Significant associations:", nrow(cad_eqtl_significant), "\n")
cat("Unique CAD variants:", uniqueN(cad_eqtl_significant$rsID), "\n")
cat("Unique genes:", uniqueN(cad_eqtl_significant$gene), "\n")

# Significant associations per CAD variant
significant_variant_counts <- cad_eqtl_significant[
  ,
  .(
    n_significant_genes = uniqueN(gene)
  ),
  by = rsID
]

summary(significant_variant_counts$n_significant_genes)

# Significant associations per gene
significant_gene_counts <- cad_eqtl_significant[
  ,
  .(
    n_significant_variants = uniqueN(rsID)
  ),
  by = .(gene, gene_name)
]

summary(significant_gene_counts$n_significant_variants)

# Genes associated with the greatest number of CAD variants
significant_gene_counts[
  order(-n_significant_variants)
][1:20]

# --------------------------------------------------
# Significant associations by gene and CAD region
# --------------------------------------------------

gene_region_summary <- cad_eqtl_significant[
  ,
  .(
    n_variants = uniqueN(rsID),
    median_PPA = median(PPA),
    mean_PPA = mean(PPA),
    min_PPA = min(PPA),
    max_PPA = max(PPA)
  ),
  by = .(gene, gene_name, FGWAS_region)
][order(gene_name, FGWAS_region)]

# Examine FMC1 and TBX20
gene_region_summary[
  gene_name %in% c("FMC1", "TBX20")
]

# Number of distinct CAD regions represented per gene
gene_region_counts <- gene_region_summary[
  ,
  .(
    n_CAD_regions = uniqueN(FGWAS_region),
    n_significant_variants = sum(n_variants)
  ),
  by = .(gene, gene_name)
][order(-n_significant_variants)]

gene_region_counts[
  gene_name %in% c("FMC1", "TBX20")
]

credible_sets_clean <- fread(
  "data/processed/credible_sets_clean.csv"
)

region_ppa_summary <- credible_sets_clean[
  ,
  .(
    n_variants = uniqueN(rsID),
    total_PPA = sum(PPA),
    max_PPA = max(PPA),
    median_PPA = median(PPA)
  ),
  by = FGWAS_region
]

region_ppa_summary[
  FGWAS_region %in% c(2270, 2179)
]

significant_variant_ppa <- unique(
  cad_eqtl_significant[
    ,
    .(FGWAS_region, rsID, PPA)
  ]
)

significant_region_ppa <- significant_variant_ppa[
  ,
  .(
    n_significant_variants = .N,
    cumulative_PPA = sum(PPA),
    median_PPA = median(PPA)
  ),
  by = FGWAS_region
]

significant_region_ppa[
  FGWAS_region %in% c(2270, 2179)
]

# Examine all eQTL associations for the highest-PPA FMC1 variant

variant_mappings_grch37 <- fread(
  "data/processed/variant_mappings_grch37.csv"
)

# Inspect the variant
variant_mappings_grch37[
  rsID == "rs756142636"
]

cad_eqtl_matches[
  rsID == "rs756142636",
  .(
    rsID,
    gene_name,
    pval.meta,
    p_adj_BH,
    method.meta
  )
][order(pval.meta)]

target_rsids <- c("rs756142636", "rs5887949")

variant_search_results <- rbindlist(
  lapply(eqtl_files, function(f) {
    
    dt <- fread(
      f,
      select = c("gene", "gene_name", "variant")
    )
    
    matches <- dt[variant %in% target_rsids]
    
    if (nrow(matches) > 0) {
      matches[, source_file := basename(f)]
    }
    
    matches
  }),
  fill = TRUE
)

print(variant_search_results)

# ------------------------------------------------------------
# 1X. Save chromosome 1 inventory results
# ------------------------------------------------------------

chr1_summary <- data.table(
  chromosome = 1,
  association_records = nrow(chr1),
  unique_genes = uniqueN(chr1$gene),
  unique_gene_symbols = uniqueN(chr1$gene_name),
  unique_variants = uniqueN(chr1$variant)
)

fwrite(
  chr1_summary,
  file.path(output_dir, "eqtl_chr1_summary.csv")
)

fwrite(
  missingness,
  file.path(output_dir, "eqtl_chr1_missingness.csv")
)

fwrite(
  chr1[, .N, by = method.meta][order(-N)],
  file.path(output_dir, "eqtl_chr1_meta_method_counts.csv")
)

fwrite(
  chr1[, .N, by = stat_type.trc][order(-N)],
  file.path(output_dir, "eqtl_chr1_trc_stat_type_counts.csv")
)

fwrite(
  chr1[, .N, by = stat_type.asc][order(-N)],
  file.path(output_dir, "eqtl_chr1_asc_stat_type_counts.csv")
)

cat("\nChromosome 1 inventory complete.\n")
