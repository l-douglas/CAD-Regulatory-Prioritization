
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
