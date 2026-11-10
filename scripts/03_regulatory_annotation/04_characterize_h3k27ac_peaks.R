# ============================================================
# 04_characterize_h3k27ac_peaks.R
#
# Purpose:
#   Characterize processed MACS2 H3K27ac ChIP-seq peak calls
#   from untreated, parental TeloHAEC samples.
#
# Input:
#   data/raw/regulatory/telohaec_h3k27ac/peaks/*.txt.gz
#
# Outputs:
#   To be determined following initial data inspection.
#
# Dependencies:
#   Base R initially; additional packages as needed.
# ============================================================


# 1. Project setup --------------------------------------------

project_root <- normalizePath(
  ".",
  winslash = "/",
  mustWork = TRUE
)

peak_dir <- file.path(
  project_root,
  "data/raw/regulatory/telohaec_h3k27ac/peaks"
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


# 2. Define H3K27ac ChIP sample metadata ----------------------

sample_metadata <- data.frame(
  sample_id = c(
    "GSM6431172",
    "GSM6431173",
    "GSM6431184",
    "GSM6431185"
  ),
  sample_name = c(
    "Telo_1_CHIP_2",
    "Telo_2_CHIP_2",
    "ChIP_Telo_ctrl_1_AGGTAAGG",
    "ChIP_Telo_ctrl_2_ACTGTATC"
  ),
  preparation_group = c(
    0, 0, 1, 1
  ),
  replicate = c(
    1, 2, 1, 2
  ),
  assay = rep(
    "H3K27ac ChIP",
    4
  ),
  stringsAsFactors = FALSE
)

print(sample_metadata)


# 3. Define associated INPUT sample metadata -----------------

input_metadata <- data.frame(
  sample_id = c(
    "GSM6431174",
    "GSM6431175"
  ),
  sample_name = c(
    "Telo_1_INPUT_2",
    "Telo_2_INPUT_2"
  ),
  preparation_group = c(
    0, 0
  ),
  replicate = c(
    1, 2
  ),
  assay = rep(
    "INPUT",
    2
  ),
  stringsAsFactors = FALSE
)

print(input_metadata)


# 4. Define input file paths ----------------------------------

sample_metadata$peak_file <- file.path(
  peak_dir,
  paste0(
    sample_metadata$sample_id,
    "_",
    sample_metadata$sample_name,
    ".sorted.unique_alignment_peaks.txt.gz"
  )
)

input_metadata$peak_file <- file.path(
  peak_dir,
  paste0(
    input_metadata$sample_id,
    "_",
    input_metadata$sample_name,
    ".sorted.unique_alignment_peaks.txt.gz"
  )
)

# Check that all expected files exist

sample_metadata$file_exists <- file.exists(
  sample_metadata$peak_file
)

input_metadata$file_exists <- file.exists(
  input_metadata$peak_file
)

print(
  sample_metadata[
    , c("sample_id", "peak_file", "file_exists")
  ]
)

print(
  input_metadata[
    , c("sample_id", "peak_file", "file_exists")
  ]
)

# Stop if any expected files are missing

if (!all(sample_metadata$file_exists)) {
  stop("One or more H3K27ac ChIP peak files could not be located.")
}

if (!all(input_metadata$file_exists)) {
  warning("One or more associated INPUT peak files could not be located.")
}


# 5. Load H3K27ac ChIP peak data ------------------------------

peak_data <- vector(
  "list",
  nrow(sample_metadata)
)

names(peak_data) <- sample_metadata$sample_id

for (i in seq_len(nrow(sample_metadata))) {
  
  sample_id <- sample_metadata$sample_id[i]
  peak_file <- sample_metadata$peak_file[i]
  
  message("Loading: ", sample_id)
  
  peak_data[[sample_id]] <- read.table(
    gzfile(peak_file),
    header = TRUE,
    sep = "",
    comment.char = "#",
    blank.lines.skip = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    quote = "",
    fill = FALSE
  )
  
  message("  Peaks loaded: ", nrow(peak_data[[sample_id]]))
  
}


# 6. Inspect imported peak data -------------------------------

# Examine the first sample
str(peak_data[[1]])

# Display the first few peak records
head(peak_data[[1]])

# Confirm column names across all samples
lapply(peak_data, names)


# 7. Coordinate and peak integrity checks ---------------------

qc_list <- list()

for (sample_id in names(peak_data)) {
  
  peaks <- peak_data[[sample_id]]
  
  # Check for missing coordinate values
  missing_coordinates <- sum(
    is.na(peaks$chr) |
      is.na(peaks$start) |
      is.na(peaks$end) |
      is.na(peaks$length) |
      is.na(peaks$abs_summit)
  )
  
  # Check whether reported peak lengths match coordinates
  length_mismatches <- sum(
    !is.na(peaks$start) &
      !is.na(peaks$end) &
      !is.na(peaks$length) &
      (
        peaks$length !=
          peaks$end - peaks$start + 1
      )
  )
  
  # Check for invalid genomic intervals
  invalid_intervals <- sum(
    !is.na(peaks$start) &
      !is.na(peaks$end) &
      (
        peaks$start < 1 |
          peaks$end < peaks$start
      )
  )
  
  # Check whether summits fall within their reported intervals
  summit_outside_interval <- sum(
    !is.na(peaks$abs_summit) &
      !is.na(peaks$start) &
      !is.na(peaks$end) &
      (
        peaks$abs_summit < peaks$start |
          peaks$abs_summit > peaks$end
      )
  )
  
  # Count unique chromosomes represented
  chromosome_count <- length(
    unique(peaks$chr)
  )
  
  # Store sample-level QC results
  qc_list[[sample_id]] <- data.frame(
    sample_id = sample_id,
    peak_count = nrow(peaks),
    missing_coordinates = missing_coordinates,
    length_mismatches = length_mismatches,
    invalid_intervals = invalid_intervals,
    summit_outside_interval = summit_outside_interval,
    chromosome_count = chromosome_count,
    stringsAsFactors = FALSE
  )
  
}

coordinate_qc <- do.call(
  rbind,
  qc_list
)

print(coordinate_qc)

# 8. Summarize peak widths and signal characteristics -------

summary_list <- list()

for (sample_id in names(peak_data)) {
  
  peaks <- peak_data[[sample_id]]
  
  summary_list[[sample_id]] <- data.frame(
    sample_id = sample_id,
    peak_count = nrow(peaks),
    
    mean_width = mean(peaks$length, na.rm = TRUE),
    median_width = median(peaks$length, na.rm = TRUE),
    sd_width = sd(peaks$length, na.rm = TRUE),
    min_width = min(peaks$length, na.rm = TRUE),
    max_width = max(peaks$length, na.rm = TRUE),
    
    mean_pileup = mean(peaks$pileup, na.rm = TRUE),
    median_pileup = median(peaks$pileup, na.rm = TRUE),
    
    mean_fold_enrichment = mean(
      peaks$fold_enrichment,
      na.rm = TRUE
    ),
    
    median_fold_enrichment = median(
      peaks$fold_enrichment,
      na.rm = TRUE
    ),
    
    mean_neg_log10_pvalue = mean(
      peaks[["-log10(pvalue)"]],
      na.rm = TRUE
    ),
    
    median_neg_log10_pvalue = median(
      peaks[["-log10(pvalue)"]],
      na.rm = TRUE
    ),
    
    mean_neg_log10_qvalue = mean(
      peaks[["-log10(qvalue)"]],
      na.rm = TRUE
    ),
    
    median_neg_log10_qvalue = median(
      peaks[["-log10(qvalue)"]],
      na.rm = TRUE
    ),
    
    stringsAsFactors = FALSE
  )
  
}

peak_summary <- do.call(
  rbind,
  summary_list
)

print(peak_summary)


# 9. Summarize chromosome distribution -----------------------

chromosome_list <- list()

for (sample_id in names(peak_data)) {
  
  peaks <- peak_data[[sample_id]]
  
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
  
}

chromosome_distribution <- do.call(
  rbind,
  chromosome_list
)

rownames(chromosome_distribution) <- NULL

print(head(chromosome_distribution))

# 10. Convert H3K27ac peak intervals to genomic ranges

peak_ranges <- lapply(peak_data, function(x) {
  makeGRangesFromDataFrame(
    x,
    keep.extra.columns = TRUE,
    seqnames.field = "chr",
    start.field = "start",
    end.field = "end",
    starts.in.df.are.0based = FALSE
  )
})

# 11. Calculate pairwise H3K27ac peak overlap

sample_pairs <- combn(names(peak_ranges), 2, simplify = FALSE)

pairwise_results <- lapply(sample_pairs, function(pair) {
  
  sample_1 <- pair[1]
  sample_2 <- pair[2]
  
  gr1 <- peak_ranges[[sample_1]]
  gr2 <- peak_ranges[[sample_2]]
  
  overlaps <- findOverlaps(
    gr1,
    gr2,
    ignore.strand = TRUE
  )
  
  query_hits <- queryHits(overlaps)
  subject_hits <- subjectHits(overlaps)
  
  overlapping_peaks_1 <- length(unique(query_hits))
  overlapping_peaks_2 <- length(unique(subject_hits))
  
  data.frame(
    sample_1 = sample_1,
    sample_2 = sample_2,
    peaks_1 = length(gr1),
    peaks_2 = length(gr2),
    overlapping_pairs = length(overlaps),
    overlapping_peaks_1 = overlapping_peaks_1,
    overlapping_peaks_2 = overlapping_peaks_2,
    proportion_1 = overlapping_peaks_1 / length(gr1),
    proportion_2 = overlapping_peaks_2 / length(gr2)
  )
})

pairwise_results <- do.call(rbind, pairwise_results)

print(pairwise_results)

# 12. Calculate pairwise genomic coverage Jaccard similarity

jaccard_results <- lapply(sample_pairs, function(pair) {
  
  sample_1 <- pair[1]
  sample_2 <- pair[2]
  
  gr1 <- reduce(peak_ranges[[sample_1]])
  gr2 <- reduce(peak_ranges[[sample_2]])
  
  shared_regions <- intersect(gr1, gr2)
  union_regions <- reduce(c(gr1, gr2))
  
  shared_bp <- sum(width(shared_regions))
  union_bp <- sum(width(union_regions))
  
  data.frame(
    sample_1 = sample_1,
    sample_2 = sample_2,
    shared_bp = shared_bp,
    union_bp = union_bp,
    jaccard_index = shared_bp / union_bp
  )
})

jaccard_results <- do.call(rbind, jaccard_results)

print(jaccard_results)

# 13. Characterize summit displacement between overlapping peaks

summit_results <- lapply(sample_pairs, function(pair) {
  
  sample_1 <- pair[1]
  sample_2 <- pair[2]
  
  peaks_1 <- peak_data[[sample_1]]
  peaks_2 <- peak_data[[sample_2]]
  
  overlaps <- findOverlaps(
    peak_ranges[[sample_1]],
    peak_ranges[[sample_2]],
    ignore.strand = TRUE
  )
  
  query_hits <- queryHits(overlaps)
  subject_hits <- subjectHits(overlaps)
  
  summit_distances <- abs(
    peaks_1$abs_summit[query_hits] -
      peaks_2$abs_summit[subject_hits]
  )
  
  data.frame(
    sample_1 = sample_1,
    sample_2 = sample_2,
    overlapping_pairs = length(summit_distances),
    median_summit_distance = median(summit_distances),
    mean_summit_distance = mean(summit_distances),
    q25_summit_distance = unname(
      quantile(summit_distances, 0.25)
    ),
    q75_summit_distance = unname(
      quantile(summit_distances, 0.75)
    ),
    q90_summit_distance = unname(
      quantile(summit_distances, 0.90)
    ),
    max_summit_distance = max(summit_distances)
  )
})

summit_results <- do.call(rbind, summit_results)

print(summit_results)

