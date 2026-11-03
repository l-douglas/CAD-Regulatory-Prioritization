
# ============================================================
# 02_characterize_atac_peaks.R
#
# Purpose:
#   Characterize processed MACS2 ATAC-seq peak calls from
#   untreated, parental TeloHAEC samples.
#
# Input:
#   data/raw/regulatory/telohaec_atac/peaks/*.txt.gz
#
# Outputs:
#   results/tables/atac_peak_summary.csv
#   results/tables/atac_chromosome_distribution.csv
#
# Dependencies:
#   Base R only
# ============================================================


# 1. Project setup -------------------------------------------

project_root <- normalizePath(
  ".",
  winslash = "/",
  mustWork = TRUE
)

peak_dir <- file.path(
  project_root,
  "data/raw/regulatory/telohaec_atac/peaks"
)

output_dir <- file.path(
  project_root,
  "results/tables"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# 2. Identify input files ------------------------------------

peak_files <- list.files(
  path = peak_dir,
  pattern = "\\.txt\\.gz$",
  full.names = TRUE
)

if (length(peak_files) == 0) {
  stop("No compressed peak files found in: ", peak_dir)
}

cat("Peak files identified:", length(peak_files), "\n")


# 3. Define sample metadata ----------------------------------

sample_metadata <- data.frame(
  sample_id = c(
    "GSM6431135",
    "GSM6431136",
    "GSM6431137",
    "GSM6431150",
    "GSM6431151",
    "GSM6431152"
  ),
  preparation_group = c(
    0, 0, 0, 1, 1, 1
  ),
  replicate = c(
    1, 2, 3, 1, 2, 3
  ),
  stringsAsFactors = FALSE
)


# 4. Characterize individual peak files ---------------------

summary_list <- list()
chromosome_list <- list()

for (i in seq_along(peak_files)) {
  
  current_file <- peak_files[i]
  
  sample_id <- sub(
    "_.*$",
    "",
    basename(current_file)
  )
  
  cat("\nProcessing:", sample_id, "\n")
  
  # Read MACS2 header metadata
  con <- gzfile(current_file, open = "rt")
  
  header_lines <- readLines(
    con,
    n = 60,
    warn = FALSE
  )
  
  close(con)
  
  qvalue_header_note <- any(
    grepl(
      "qvalue will not be calculated",
      header_lines,
      ignore.case = TRUE
    )
  )
  
  # Read peak records.
  # MACS2 files contain comment lines and blank lines before
  # the tabular header. Whitespace separates the columns.
  
  peaks <- read.table(
    gzfile(current_file),
    header = TRUE,
    sep = "",
    comment.char = "#",
    blank.lines.skip = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    quote = "",
    fill = FALSE
  )
  
  # Confirm expected column structure
  expected_columns <- c(
    "chr",
    "start",
    "end",
    "length",
    "abs_summit",
    "pileup",
    "-log10(pvalue)",
    "fold_enrichment",
    "-log10(qvalue)",
    "name"
  )
  
  columns_match <- identical(
    names(peaks),
    expected_columns
  )
  
  # Convert coordinate and statistical fields to numeric
  numeric_columns <- c(
    "start",
    "end",
    "length",
    "abs_summit",
    "pileup",
    "-log10(pvalue)",
    "fold_enrichment",
    "-log10(qvalue)"
  )
  
  for (column in numeric_columns) {
    peaks[[column]] <- suppressWarnings(
      as.numeric(peaks[[column]])
    )
  }
  
  # Basic coordinate QC
  valid_coordinates <- (
    !is.na(peaks$start) &
      !is.na(peaks$end) &
      !is.na(peaks$length)
  )
  
  length_mismatches <- sum(
    valid_coordinates &
      (peaks$length != peaks$end - peaks$start + 1)
  )
  
  invalid_intervals <- sum(
    valid_coordinates &
      (peaks$start < 1 | peaks$end < peaks$start)
  )
  
  summit_outside_interval <- sum(
    !is.na(peaks$abs_summit) &
      !is.na(peaks$start) &
      !is.na(peaks$end) &
      (
        peaks$abs_summit < peaks$start |
          peaks$abs_summit > peaks$end
      )
  )
  
  # Statistical field checks
  qvalue_minus_one <- sum(
    peaks[["-log10(qvalue)"]] == -1,
    na.rm = TRUE
  )
  
  missing_pvalues <- sum(
    is.na(peaks[["-log10(pvalue)"]])
  )
  
  missing_qvalues <- sum(
    is.na(peaks[["-log10(qvalue)"]])
  )
  
  # Retrieve sample metadata
  metadata_index <- match(
    sample_id,
    sample_metadata$sample_id
  )
  
  if (is.na(metadata_index)) {
    preparation_group <- NA_integer_
    replicate <- NA_integer_
    warning("No sample metadata found for: ", sample_id)
  } else {
    preparation_group <- sample_metadata$preparation_group[
      metadata_index
    ]
    
    replicate <- sample_metadata$replicate[
      metadata_index
    ]
  }
  
  # Record sample-level summary
  summary_list[[sample_id]] <- data.frame(
    sample_id = sample_id,
    preparation_group = preparation_group,
    replicate = replicate,
    peak_count = nrow(peaks),
    column_count = ncol(peaks),
    columns_match_expected = columns_match,
    chromosome_count = length(unique(peaks$chr)),
    minimum_start = min(peaks$start, na.rm = TRUE),
    maximum_end = max(peaks$end, na.rm = TRUE),
    length_mismatches = length_mismatches,
    invalid_intervals = invalid_intervals,
    summit_outside_interval = summit_outside_interval,
    qvalue_header_note = qvalue_header_note,
    qvalue_minus_one = qvalue_minus_one,
    missing_pvalues = missing_pvalues,
    missing_qvalues = missing_qvalues,
    stringsAsFactors = FALSE
  )
  
  # Record chromosome-level peak counts
  chromosome_counts <- as.data.frame(
    table(peaks$chr),
    stringsAsFactors = FALSE
  )
  
  names(chromosome_counts) <- c(
    "chromosome",
    "peak_count"
  )
  
  chromosome_counts$sample_id <- sample_id
  
  chromosome_list[[sample_id]] <- chromosome_counts
  
  cat("  Peaks:", nrow(peaks), "\n")
  cat("  Columns:", ncol(peaks), "\n")
  cat("  Length mismatches:", length_mismatches, "\n")
}


# 5. Combine results -----------------------------------------

peak_summary <- do.call(
  rbind,
  summary_list
)

chromosome_distribution <- do.call(
  rbind,
  chromosome_list
)

rownames(peak_summary) <- NULL
rownames(chromosome_distribution) <- NULL


# 6. Save output tables --------------------------------------

write.csv(
  peak_summary,
  file.path(output_dir, "atac_peak_summary.csv"),
  row.names = FALSE
)

write.csv(
  chromosome_distribution,
  file.path(output_dir, "atac_chromosome_distribution.csv"),
  row.names = FALSE
)


# 7. Report completion ---------------------------------------

cat("\n========================================\n")
cat("ATAC-seq peak characterization complete\n")
cat("========================================\n")

cat(
  "Samples processed:",
  nrow(peak_summary),
  "\n"
)

cat(
  "Total peaks:",
  sum(peak_summary$peak_count),
  "\n"
)

cat(
  "Summary table:",
  file.path(output_dir, "atac_peak_summary.csv"),
  "\n"
)

cat(
  "Chromosome table:",
  file.path(output_dir, "atac_chromosome_distribution.csv"),
  "\n"
)
