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

# Load required packages
library(GenomicRanges)
library(IRanges)
library(S4Vectors)
library(XVector)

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

# 14. Calculate reciprocal overlap fractions for overlapping peak pairs

reciprocal_overlap_results <- lapply(sample_pairs, function(pair) {
  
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
  
  # Calculate the number of shared base pairs for each peak pair
  shared_width <- width(
    pintersect(
      gr1[query_hits],
      gr2[subject_hits]
    )
  )
  
  # Calculate the fraction of each peak covered by the other
  overlap_fraction_1 <- shared_width / width(gr1[query_hits])
  overlap_fraction_2 <- shared_width / width(gr2[subject_hits])
  
  data.frame(
    sample_1 = sample_1,
    sample_2 = sample_2,
    peak_index_1 = query_hits,
    peak_index_2 = subject_hits,
    shared_width = shared_width,
    overlap_fraction_1 = overlap_fraction_1,
    overlap_fraction_2 = overlap_fraction_2
  )
})

reciprocal_overlap_details <- do.call(
  rbind,
  reciprocal_overlap_results
)

# Summarize reciprocal overlap distributions
reciprocal_overlap_summary <- do.call(
  rbind,
  lapply(reciprocal_overlap_results, function(x) {
    
    data.frame(
      sample_1 = x$sample_1[1],
      sample_2 = x$sample_2[1],
      overlapping_pairs = nrow(x),
      
      median_fraction_1 = median(x$overlap_fraction_1),
      q25_fraction_1 = quantile(x$overlap_fraction_1, 0.25),
      q75_fraction_1 = quantile(x$overlap_fraction_1, 0.75),
      
      median_fraction_2 = median(x$overlap_fraction_2),
      q25_fraction_2 = quantile(x$overlap_fraction_2, 0.25),
      q75_fraction_2 = quantile(x$overlap_fraction_2, 0.75),
      
      reciprocal_25 = mean(
        x$overlap_fraction_1 >= 0.25 &
          x$overlap_fraction_2 >= 0.25
      ),
      
      reciprocal_50 = mean(
        x$overlap_fraction_1 >= 0.50 &
          x$overlap_fraction_2 >= 0.50
      ),
      
      reciprocal_75 = mean(
        x$overlap_fraction_1 >= 0.75 &
          x$overlap_fraction_2 >= 0.75
      )
    )
  })
)

print(reciprocal_overlap_summary)



# 15. Nearest-summit matching

nearest_summit_results <- lapply(sample_pairs, function(pair) {
  
  sample_1 <- pair[1]
  sample_2 <- pair[2]
  
  gr1 <- peak_ranges[[sample_1]]
  gr2 <- peak_ranges[[sample_2]]
  
  # Extract absolute summit positions
  summit_positions_1 <- mcols(gr1)$abs_summit
  summit_positions_2 <- mcols(gr2)$abs_summit
  
  # Construct single-base genomic ranges
  summit_1 <- GRanges(
    seqnames = seqnames(gr1),
    ranges = IRanges(start = summit_positions_1, width = 1)
  )
  
  summit_2 <- GRanges(
    seqnames = seqnames(gr2),
    ranges = IRanges(start = summit_positions_2, width = 1)
  )
  
  # Check chromosome representation
  setdiff(
    unique(as.character(seqnames(summit_1))),
    unique(as.character(seqnames(summit_2)))
  )
  
  setdiff(
    unique(as.character(seqnames(summit_2))),
    unique(as.character(seqnames(summit_1)))
  )
  
  # Find nearest summits in both directions
  nearest_2 <- nearest(
    summit_1,
    summit_2,
    select = "arbitrary",
    ignore.strand = TRUE
  )
  
  nearest_1 <- nearest(
    summit_2,
    summit_1,
    select = "arbitrary",
    ignore.strand = TRUE
  )
  
  # Validate summit coordinates
  stopifnot(
    length(summit_1) == length(gr1),
    length(summit_2) == length(gr2),
    all(start(summit_1) >= start(gr1)),
    all(start(summit_1) <= end(gr1)),
    all(start(summit_2) >= start(gr2)),
    all(start(summit_2) <= end(gr2))
  )
  
  
  # Calculate nearest-summit distances, preserving unmatched peaks
  
  valid_1_to_2 <- !is.na(nearest_2)
  valid_2_to_1 <- !is.na(nearest_1)
  
  distance_1_to_2 <- rep(NA_real_, length(gr1))
  distance_2_to_1 <- rep(NA_real_, length(gr2))
  
  distance_1_to_2[valid_1_to_2] <- distance(
    summit_1[valid_1_to_2],
    summit_2[nearest_2[valid_1_to_2]],
    ignore.strand = TRUE
  )
  
  distance_2_to_1[valid_2_to_1] <- distance(
    summit_2[valid_2_to_1],
    summit_1[nearest_1[valid_2_to_1]],
    ignore.strand = TRUE
  )
  
  # Identify mutual nearest-neighbor matches
  mutual_1_to_2 <- rep(NA, length(gr1))
  mutual_2_to_1 <- rep(NA, length(gr2))
  
  mutual_1_to_2[valid_1_to_2] <-
    nearest_1[nearest_2[valid_1_to_2]] ==
    which(valid_1_to_2)
  
  mutual_2_to_1[valid_2_to_1] <-
    nearest_2[nearest_1[valid_2_to_1]] ==
    which(valid_2_to_1)
  
  # Determine whether matched peak intervals overlap
  overlap_1_to_2 <- rep(NA, length(gr1))
  overlap_2_to_1 <- rep(NA, length(gr2))
  
  overlap_1_to_2[valid_1_to_2] <- overlapsAny(
    gr1[valid_1_to_2],
    gr2[nearest_2[valid_1_to_2]],
    ignore.strand = TRUE
  )
  
  overlap_2_to_1[valid_2_to_1] <- overlapsAny(
    gr2[valid_2_to_1],
    gr1[nearest_1[valid_2_to_1]],
    ignore.strand = TRUE
  )
  
  
  # Preserve each direction as a separate data frame
  list(
    sample_1_to_2 = data.frame(
      sample = sample_1,
      comparison_sample = sample_2,
      peak_index = seq_along(gr1),
      nearest_peak_index = nearest_2,
      distance = distance_1_to_2,
      mutual = mutual_1_to_2,
      interval_overlap = overlap_1_to_2
    ),
    
    sample_2_to_1 = data.frame(
      sample = sample_2,
      comparison_sample = sample_1,
      peak_index = seq_along(gr2),
      nearest_peak_index = nearest_1,
      distance = distance_2_to_1,
      mutual = mutual_2_to_1,
      interval_overlap = overlap_2_to_1
    )
  )
})

nearest_summit_summary <- do.call(
  rbind,
  lapply(nearest_summit_results, function(x) {
    
    d12 <- x$sample_1_to_2
    d21 <- x$sample_2_to_1
    
    data.frame(
      sample_1 = d12$sample[1],
      sample_2 = d21$sample[1],
      
      peaks_1 = nrow(d12),
      peaks_2 = nrow(d21),
      
      unmatched_1 = sum(is.na(d12$distance)),
      unmatched_2 = sum(is.na(d21$distance)),
      
      median_distance_1 = median(d12$distance, na.rm = TRUE),
      q25_distance_1 = quantile(d12$distance, 0.25, na.rm = TRUE),
      q75_distance_1 = quantile(d12$distance, 0.75, na.rm = TRUE),
      q90_distance_1 = quantile(d12$distance, 0.90, na.rm = TRUE),
      
      median_distance_2 = median(d21$distance, na.rm = TRUE),
      q25_distance_2 = quantile(d21$distance, 0.25, na.rm = TRUE),
      q75_distance_2 = quantile(d21$distance, 0.75, na.rm = TRUE),
      q90_distance_2 = quantile(d21$distance, 0.90, na.rm = TRUE),
      
      mutual_fraction_1 = mean(d12$mutual, na.rm = TRUE),
      mutual_fraction_2 = mean(d21$mutual, na.rm = TRUE),
      
      overlap_fraction_1 = mean(d12$interval_overlap, na.rm = TRUE),
      overlap_fraction_2 = mean(d21$interval_overlap, na.rm = TRUE)
    )
  })
)

print(nearest_summit_summary)


# 15.2 Nearest-summit distance threshold analysis

distance_thresholds <- c(100, 200, 500, 1000, 2000)

nearest_summit_threshold_summary <- do.call(
  rbind,
  lapply(nearest_summit_results, function(x) {
    
    summarize_direction <- function(df, direction) {
      
      valid <- !is.na(df$distance)
      
      threshold_results <- do.call(
        rbind,
        lapply(distance_thresholds, function(threshold) {
          
          within_threshold <- valid & df$distance <= threshold
          
          data.frame(
            threshold_bp = threshold,
            peaks_within_threshold = sum(within_threshold),
            fraction_all_peaks = mean(within_threshold),
            fraction_matched_peaks = if (any(valid)) {
              sum(within_threshold) / sum(valid)
            } else {
              NA_real_
            },
            mutual_fraction = if (any(within_threshold)) {
              mean(df$mutual[within_threshold], na.rm = TRUE)
            } else {
              NA_real_
            },
            interval_overlap_fraction = if (any(within_threshold)) {
              mean(df$interval_overlap[within_threshold], na.rm = TRUE)
            } else {
              NA_real_
            }
          )
        })
      )
      
      cbind(
        data.frame(
          sample = df$sample[1],
          comparison_sample = df$comparison_sample[1],
          direction = direction,
          total_peaks = nrow(df),
          matched_peaks = sum(valid),
          unmatched_peaks = sum(!valid)
        ),
        threshold_results
      )
    }
    
    rbind(
      summarize_direction(x$sample_1_to_2, "sample_1_to_2"),
      summarize_direction(x$sample_2_to_1, "sample_2_to_1")
    )
  })
)

nearest_summit_threshold_summary <-
  nearest_summit_threshold_summary[
    order(
      nearest_summit_threshold_summary$sample,
      nearest_summit_threshold_summary$comparison_sample,
      nearest_summit_threshold_summary$threshold_bp
    ),
  ]

print(nearest_summit_threshold_summary)

# 15.3 Prepare directional nearest-summit results

directional_nearest_results <- do.call(
  rbind,
  lapply(nearest_summit_results, function(x) {
    rbind(
      x$sample_1_to_2,
      x$sample_2_to_1
    )
  })
)

# Define preparation groups
sample_groups <- c(
  GSM6431172 = "Group0",
  GSM6431173 = "Group0",
  GSM6431184 = "Group1",
  GSM6431185 = "Group1"
)

# Organize per-peak distances by comparison sample

sample_support_data <- lapply(names(sample_groups), function(sample_id) {
  
  sample_results <- directional_nearest_results[
    directional_nearest_results$sample == sample_id,
  ]
  
  comparison_samples <- setdiff(names(sample_groups), sample_id)
  
  peak_count <- nrow(
    sample_results[sample_results$comparison_sample == comparison_samples[1], ]
  )
  
  support_data <- data.frame(
    peak_index = seq_len(peak_count)
  )
  
  for (comparison_id in comparison_samples) {
    
    comparison_results <- sample_results[
      sample_results$comparison_sample == comparison_id,
    ]
    
    support_data[[comparison_id]] <-
      comparison_results$distance[
        match(support_data$peak_index, comparison_results$peak_index)
      ]
  }
  
  support_data$sample <- sample_id
  support_data$group <- sample_groups[sample_id]
  
  support_data
})

names(sample_support_data) <- names(sample_groups)

# 15.4 Summarize replicate support across distance thresholds

replicate_support_summary <- do.call(
  rbind,
  lapply(names(sample_support_data), function(sample_id) {
    
    support_data <- sample_support_data[[sample_id]]
    
    peer_samples <- setdiff(names(sample_groups), sample_id)
    
    within_peer <- peer_samples[
      sample_groups[peer_samples] == sample_groups[sample_id]
    ]
    
    cross_peers <- peer_samples[
      sample_groups[peer_samples] != sample_groups[sample_id]
    ]
    
    within_distance <- support_data[[within_peer]]
    
    cross_distances <- as.matrix(
      support_data[, cross_peers, drop = FALSE]
    )
    
    do.call(
      rbind,
      lapply(distance_thresholds, function(threshold) {
        
        within_supported <-
          !is.na(within_distance) & within_distance <= threshold
        
        cross_supported <-
          !is.na(cross_distances) & cross_distances <= threshold
        
        cross_count <- rowSums(cross_supported)
        
        data.frame(
          sample = sample_id,
          group = sample_groups[sample_id],
          threshold_bp = threshold,
          
          total_peaks = nrow(support_data),
          
          within_group_supported = sum(within_supported),
          within_group_fraction = mean(within_supported),
          
          cross_group_supported_one_or_more = sum(cross_count >= 1),
          cross_group_fraction_one_or_more = mean(cross_count >= 1),
          
          cross_group_supported_both = sum(cross_count == 2),
          cross_group_fraction_both = mean(cross_count == 2),
          
          four_sample_supported = sum(
            within_supported & cross_count == 2
          ),
          four_sample_fraction = mean(
            within_supported & cross_count == 2
          )
        )
      })
    )
  })
)

print(replicate_support_summary)

get_directional_matches <- function(source_sample, comparison_sample) {
  
  for (result in nearest_summit_results) {
    
    d12 <- result$sample_1_to_2
    d21 <- result$sample_2_to_1
    
    if (
      d12$sample[1] == source_sample &&
      d12$comparison_sample[1] == comparison_sample
    ) {
      return(d12)
    }
    
    if (
      d21$sample[1] == source_sample &&
      d21$comparison_sample[1] == comparison_sample
    ) {
      return(d21)
    }
  }
  
  stop(
    paste(
      "Comparison not found:",
      source_sample,
      "to",
      comparison_sample
    )
  )
}

group1_samples <- c("GSM6431184", "GSM6431185")

group0_samples <- c("GSM6431172", "GSM6431173")

group1_support <- do.call(
  rbind,
  lapply(group1_samples, function(source_sample) {
    
    match_1172 <- get_directional_matches(
      source_sample,
      "GSM6431172"
    )
    
    match_1173 <- get_directional_matches(
      source_sample,
      "GSM6431173"
    )
    
    data.frame(
      sample = source_sample,
      peak_index = match_1172$peak_index,
      
      nearest_1172 = match_1172$nearest_peak_index,
      distance_1172 = match_1172$distance,
      mutual_1172 = match_1172$mutual,
      overlap_1172 = match_1172$interval_overlap,
      
      nearest_1173 = match_1173$nearest_peak_index,
      distance_1173 = match_1173$distance,
      mutual_1173 = match_1173$mutual,
      overlap_1173 = match_1173$interval_overlap
    )
  })
)

head(group1_support)

group0_1172_to_1173 <- get_directional_matches(
  "GSM6431172",
  "GSM6431173"
)

group0_1173_to_1172 <- get_directional_matches(
  "GSM6431173",
  "GSM6431172"
)

# Find the reciprocal Group 0 correspondence for each
# pair of Group 0 peak indices selected above.

group1_support$group0_mutual <- FALSE

valid <- !is.na(group1_support$nearest_1172) &
  !is.na(group1_support$nearest_1173)

idx_1172 <- match(
  group1_support$nearest_1172[valid],
  group0_1172_to_1173$peak_index
)

idx_1173 <- match(
  group1_support$nearest_1173[valid],
  group0_1173_to_1172$peak_index
)

group1_support$group0_mutual[valid] <-
  !is.na(idx_1172) &
  !is.na(idx_1173) &
  group0_1172_to_1173$nearest_peak_index[idx_1172] ==
  group1_support$nearest_1173[valid] &
  group0_1173_to_1172$nearest_peak_index[idx_1173] ==
  group1_support$nearest_1172[valid]

distance_thresholds <- c(100, 200, 500, 1000, 2000)

group1_coherence_summary <- do.call(
  rbind,
  lapply(group1_samples, function(source_sample) {
    
    sample_data <- group1_support[
      group1_support$sample == source_sample,
    ]
    
    do.call(
      rbind,
      lapply(distance_thresholds, function(threshold) {
        
        supported_1172 <- !is.na(sample_data$distance_1172) &
          sample_data$distance_1172 <= threshold
        
        supported_1173 <- !is.na(sample_data$distance_1173) &
          sample_data$distance_1173 <= threshold
        
        both_supported <- supported_1172 & supported_1173
        
        data.frame(
          sample = source_sample,
          threshold = threshold,
          total_peaks = nrow(sample_data),
          
          support_1172 = mean(supported_1172),
          support_1173 = mean(supported_1173),
          
          both_group0 = mean(both_supported),
          
          both_mutual = mean(
            both_supported &
              sample_data$mutual_1172 &
              sample_data$mutual_1173
          ),
          
          coherent_four_sample = mean(
            both_supported &
              sample_data$mutual_1172 &
              sample_data$mutual_1173 &
              sample_data$group0_mutual
          )
        )
      })
    )
  })
)

group1_coherence_summary

# Extract the four directional comparisons

group1_to_group0_matches <- list(
  GSM6431184_to_1172 = get_directional_matches(
    "GSM6431184", "GSM6431172"
  ),
  GSM6431184_to_1173 = get_directional_matches(
    "GSM6431184", "GSM6431173"
  ),
  GSM6431185_to_1172 = get_directional_matches(
    "GSM6431185", "GSM6431172"
  ),
  GSM6431185_to_1173 = get_directional_matches(
    "GSM6431185", "GSM6431173"
  )
)

summarize_assignment_uniqueness <- function(matches) {
  
  valid_matches <- matches[
    !is.na(matches$nearest_peak_index),
  ]
  
  assignment_counts <- table(
    valid_matches$nearest_peak_index
  )
  
  data.frame(
    source_sample = matches$sample[1],
    comparison_sample = matches$comparison_sample[1],
    
    source_peaks = nrow(matches),
    matched_source_peaks = nrow(valid_matches),
    
    unique_target_peaks = length(assignment_counts),
    
    target_reuse_fraction = mean(assignment_counts > 1),
    
    source_peaks_assigned_to_reused_targets =
      sum(assignment_counts[assignment_counts > 1]),
    
    max_assignments_to_one_target = max(assignment_counts),
    
    stringsAsFactors = FALSE
  )
}

assignment_uniqueness_summary <- do.call(
  rbind,
  lapply(
    group1_to_group0_matches,
    summarize_assignment_uniqueness
  )
)

assignment_uniqueness_summary

assignment_uniqueness_mutual <- do.call(
  rbind,
  lapply(
    group1_to_group0_matches,
    function(matches) {
      
      mutual_matches <- matches[
        !is.na(matches$nearest_peak_index) &
          matches$mutual,
      ]
      
      if (nrow(mutual_matches) == 0) {
        return(data.frame(
          source_sample = matches$sample[1],
          comparison_sample = matches$comparison_sample[1],
          mutual_source_peaks = 0,
          unique_target_peaks = 0,
          target_reuse_fraction = NA_real_,
          max_assignments_to_one_target = NA_integer_
        ))
      }
      
      summarize_assignment_uniqueness(mutual_matches)[
        ,
        c(
          "source_sample",
          "comparison_sample",
          "matched_source_peaks",
          "unique_target_peaks",
          "target_reuse_fraction",
          "max_assignments_to_one_target"
        )
      ]
    }
  )
)

assignment_uniqueness_mutual

coherent_uniqueness_summary <- do.call(
  rbind,
  lapply(group1_samples, function(source_sample) {
    
    sample_data <- group1_support[
      group1_support$sample == source_sample,
    ]
    
    do.call(
      rbind,
      lapply(distance_thresholds, function(threshold) {
        
        coherent <- 
          !is.na(sample_data$distance_1172) &
          !is.na(sample_data$distance_1173) &
          sample_data$distance_1172 <= threshold &
          sample_data$distance_1173 <= threshold &
          sample_data$mutual_1172 &
          sample_data$mutual_1173 &
          sample_data$group0_mutual
        
        data.frame(
          sample = source_sample,
          threshold = threshold,
          coherent_peaks = sum(coherent),
          coherent_fraction = mean(coherent)
        )
      })
    )
  })
)

coherent_uniqueness_summary

h3k27ac_ranges <- lapply(names(peak_data), function(sample) {
  
  peaks <- peak_data[[sample]]
  
  gr <- GRanges(
    seqnames = peaks$chr,
    ranges = IRanges(
      start = peaks$start + 1L,
      end = peaks$end
    )
  )
  
  # Merge overlapping or adjacent intervals within this sample
  reduce(gr)
})

names(h3k27ac_ranges) <- names(peak_data)

# Combine the four sample-specific GRanges objects
all_h3k27ac_ranges <- unlist(
  GRangesList(h3k27ac_ranges),
  use.names = FALSE
)

# Partition the combined genomic territory into
# non-overlapping segments
disjoint_regions <- disjoin(all_h3k27ac_ranges)

# Determine which samples cover each disjoint segment
support_matrix <- sapply(
  names(h3k27ac_ranges),
  function(sample) {
    overlapsAny(
      disjoint_regions,
      h3k27ac_ranges[[sample]]
    )
  }
)

colnames(support_matrix) <- names(h3k27ac_ranges)

sample_support <- rowSums(support_matrix)

group0_support <- rowSums(
  support_matrix[, c("GSM6431172", "GSM6431173")]
)

group1_support <- rowSums(
  support_matrix[, c("GSM6431184", "GSM6431185")]
)

h3k27ac_coverage_summary <- data.frame(
  support_category = c(
    "1 sample",
    "2 samples",
    "3 samples",
    "4 samples"
  ),
  regions = sapply(1:4, function(n) {
    sum(sample_support == n)
  }),
  genomic_bp = sapply(1:4, function(n) {
    sum(width(disjoint_regions)[sample_support == n])
  })
)

h3k27ac_coverage_summary$percentage <- 
  100 * h3k27ac_coverage_summary$genomic_bp /
  sum(h3k27ac_coverage_summary$genomic_bp)

h3k27ac_coverage_summary

h3k27ac_group_coverage <- data.frame(
  category = c(
    "Group 0 only",
    "Group 1 only",
    "Both groups"
  ),
  genomic_bp = c(
    sum(width(disjoint_regions)[
      group0_support > 0 & group1_support == 0
    ]),
    sum(width(disjoint_regions)[
      group1_support > 0 & group0_support == 0
    ]),
    sum(width(disjoint_regions)[
      group0_support > 0 & group1_support > 0
    ])
  )
)

h3k27ac_group_coverage$percentage <-
  100 * h3k27ac_group_coverage$genomic_bp /
  sum(h3k27ac_group_coverage$genomic_bp)

h3k27ac_group_coverage

h3k27ac_support_matrix <- matrix(
  0,
  nrow = 3,
  ncol = 3,
  dimnames = list(
    Group0 = c("0 samples", "1 sample", "2 samples"),
    Group1 = c("0 samples", "1 sample", "2 samples")
  )
)

for (i in 0:2) {
  for (j in 0:2) {
    
    h3k27ac_support_matrix[i + 1, j + 1] <-
      sum(
        width(disjoint_regions)[
          group0_support == i &
            group1_support == j
        ]
      )
  }
}

h3k27ac_support_matrix

h3k27ac_support_percentage <-
  100 * h3k27ac_support_matrix /
  sum(h3k27ac_support_matrix)

round(h3k27ac_support_percentage, 2)

# Add individual sample support
mcols(disjoint_regions) <- as.data.frame(support_matrix)

# Add preparation-group support counts
mcols(disjoint_regions)$group0_support <- group0_support
mcols(disjoint_regions)$group1_support <- group1_support

# Add total sample support
mcols(disjoint_regions)$total_support <- sample_support

# Create a support pattern identifier
support_pattern <- apply(
  support_matrix,
  1,
  function(x) paste0(as.integer(x), collapse = "")
)

mcols(disjoint_regions)$support_pattern <- support_pattern

# Split atomic intervals by their four-sample support pattern
regions_by_support <- split(
  disjoint_regions,
  support_pattern
)

# Reduce adjacent intervals within each support pattern
merged_by_support <- lapply(
  names(regions_by_support),
  function(pattern) {
    
    gr <- reduce(regions_by_support[[pattern]])
    
    # Recover sample-level support from the pattern
    support_values <- as.integer(
      strsplit(pattern, "")[[1]]
    )
    
    # Assign support metadata to merged intervals
    mcols(gr)$GSM6431172 <- support_values[1]
    mcols(gr)$GSM6431173 <- support_values[2]
    mcols(gr)$GSM6431184 <- support_values[3]
    mcols(gr)$GSM6431185 <- support_values[4]
    
    mcols(gr)$group0_support <- sum(support_values[1:2])
    mcols(gr)$group1_support <- sum(support_values[3:4])
    mcols(gr)$total_support <- sum(support_values)
    mcols(gr)$support_pattern <- pattern
    
    gr
  }
)

# Combine and sort the merged intervals
h3k27ac_consensus <- sort(
  do.call(c, merged_by_support)
)

# Compare interval counts and total genomic coverage
data.frame(
  representation = c("Atomic", "Merged"),
  intervals = c(
    length(disjoint_regions),
    length(h3k27ac_consensus)
  ),
  genomic_bp = c(
    sum(width(disjoint_regions)),
    sum(width(h3k27ac_consensus))
  )
)

# Summarize merged intervals by support pattern
h3k27ac_consensus_summary <- as.data.frame(
  table(mcols(h3k27ac_consensus)$support_pattern)
)

colnames(h3k27ac_consensus_summary) <- c(
  "support_pattern",
  "intervals"
)

h3k27ac_consensus_summary

# Export atomic intervals with annotations
write.table(
  as.data.frame(disjoint_regions),
  "results/tables/h3k27ac_atomic_intervals.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Export merged intervals with annotations
write.table(
  as.data.frame(h3k27ac_consensus),
  "results/tables/h3k27ac_consensus_intervals.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

