# ============================================================
# 03_compare_atac_peak_reproducibility.R
#
# Purpose:
# Compare pairwise reproducibility of TeloHAEC ATAC-seq
# peak calls across six untreated parental samples.
#
# Input:
# MACS2 peak files from GEO series GSE210489.
#
# Output:
# Pairwise peak overlap and reproducibility statistics.
# ============================================================


# 1. Project setup --------------------------------------------

project_root <- normalizePath(".", winslash = "/", mustWork = TRUE)

# 2. Sample metadata ------------------------------------------

sample_metadata <- data.frame(
  sample_id = c(
    "GSM6431135", "GSM6431136", "GSM6431137",
    "GSM6431150", "GSM6431151", "GSM6431152"
  ),
  preparation_group = c(0, 0, 0, 1, 1, 1),
  replicate = c(1, 2, 3, 1, 2, 3)
)

print(sample_metadata)


# 3. Input file paths -----------------------------------------

peak_dir <- file.path(
  project_root,
  "data/raw/regulatory/telohaec_atac/peaks"
)

sample_metadata$peak_file <- file.path(
  peak_dir,
  paste0(
    sample_metadata$sample_id,
    "_ATAC_",
    c(
      "Telo1_m3",
      "Telo2_m3",
      "Telo3_m3",
      "Telo_Ctrl_1_AAACGGTC",
      "Telo_Ctrl_2_GATCCAAA",
      "Telo_Ctrl_3_ATGATGAT"
    ),
    ".sorted.unique_alignment_peaks.txt.gz"
  )
)

# Check that all expected files exist
sample_metadata$file_exists <- file.exists(
  sample_metadata$peak_file
)

print(sample_metadata[, c("sample_id", "peak_file", "file_exists")])

# Stop if any input files are missing
if (!all(sample_metadata$file_exists)) {
  stop("One or more ATAC-seq peak files could not be located.")
}


# 4. Load ATAC-seq peak data ----------------------------------

peak_data <- vector("list", nrow(sample_metadata))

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


# 5. Inspect imported peak data -------------------------------

# Examine the first sample
str(peak_data[[1]])

# Display the first few peak records
head(peak_data[[1]])

# Confirm column names across all samples
lapply(peak_data, names)


# 6. Prepare peak intervals ------------------------------------

peak_intervals <- lapply(peak_data, function(x) {
  
  x[, c("chr", "start", "end")]
  
})

# Inspect the prepared intervals
str(peak_intervals[[1]])

head(peak_intervals[[1]])


# 7. Convert peak intervals to GenomicRanges objects -----------

gr1 <- makeGRangesFromDataFrame(
  peak_intervals[["GSM6431135"]],
  keep.extra.columns = FALSE,
  seqnames.field = "chr",
  start.field = "start",
  end.field = "end",
  starts.in.df.are.0based = FALSE
)

gr2 <- makeGRangesFromDataFrame(
  peak_intervals[["GSM6431136"]],
  keep.extra.columns = FALSE,
  seqnames.field = "chr",
  start.field = "start",
  end.field = "end",
  starts.in.df.are.0based = FALSE
)

# Inspect the resulting objects
gr1
gr2


# 8. Identify overlapping peaks -------------------------------

overlaps_12 <- findOverlaps(
  query = gr1,
  subject = gr2,
  type = "any",
  ignore.strand = TRUE
)

# Number of overlapping peak pairs
length(overlaps_12)

# Number of unique peaks in sample 1 with an overlap
length(unique(queryHits(overlaps_12)))

# Number of unique peaks in sample 2 with an overlap
length(unique(subjectHits(overlaps_12)))


# 9. Calculate pairwise overlap proportions -------------------

overlap_summary <- data.frame(
  sample_1 = "GSM6431135",
  sample_2 = "GSM6431136",
  peaks_1 = length(gr1),
  peaks_2 = length(gr2),
  overlapping_pairs = length(overlaps_12),
  overlapping_peaks_1 = length(unique(queryHits(overlaps_12))),
  overlapping_peaks_2 = length(unique(subjectHits(overlaps_12)))
)

overlap_summary$proportion_1 <- (
  overlap_summary$overlapping_peaks_1 /
    overlap_summary$peaks_1
)

overlap_summary$proportion_2 <- (
  overlap_summary$overlapping_peaks_2 /
    overlap_summary$peaks_2
)

print(overlap_summary)


# 10. Calculate genomic coverage and Jaccard index ------------

# Merge overlapping or adjacent intervals within each sample
reduced_gr1 <- reduce(gr1)
reduced_gr2 <- reduce(gr2)

# Calculate shared genomic coverage
shared_gr <- intersect(reduced_gr1, reduced_gr2)

# Calculate total genomic coverage represented by either sample
union_gr <- reduce(c(reduced_gr1, reduced_gr2))

# Sum the number of genomic bases
shared_bp <- sum(width(shared_gr))
union_bp <- sum(width(union_gr))

# Calculate Jaccard index
jaccard_index <- shared_bp / union_bp

# Display results
data.frame(
  shared_bp = shared_bp,
  union_bp = union_bp,
  jaccard_index = jaccard_index
)


# 11. Pairwise overlap and reciprocal-overlap function --------

compare_peak_sets <- function(gr1, gr2) {
  
  # Identify all overlapping peak pairs
  overlaps <- findOverlaps(
    query = gr1,
    subject = gr2,
    type = "any",
    ignore.strand = TRUE
  )
  
  # Extract the indices of overlapping peaks
  query_hits <- queryHits(overlaps)
  subject_hits <- subjectHits(overlaps)
  
  # Calculate the number of shared base pairs for each pair
  overlap_widths <- width(
    pintersect(
      gr1[query_hits],
      gr2[subject_hits]
    )
  )
  
  # Calculate reciprocal overlap fractions
  overlap_fraction_1 <- (
    overlap_widths / width(gr1[query_hits])
  )
  
  overlap_fraction_2 <- (
    overlap_widths / width(gr2[subject_hits])
  )
  
  # Store individual overlap relationships
  overlap_pairs <- data.frame(
    peak_1 = query_hits,
    peak_2 = subject_hits,
    width_1 = width(gr1[query_hits]),
    width_2 = width(gr2[subject_hits]),
    overlap_bp = overlap_widths,
    overlap_fraction_1 = overlap_fraction_1,
    overlap_fraction_2 = overlap_fraction_2
  )
  
  # Define reciprocal-overlap thresholds
  thresholds <- c(0.25, 0.50, 0.75)
  
  # Calculate summary statistics for each threshold
  threshold_summary <- do.call(
    rbind,
    lapply(thresholds, function(threshold) {
      
      qualifying_pairs <- (
        overlap_pairs$overlap_fraction_1 >= threshold &
          overlap_pairs$overlap_fraction_2 >= threshold
      )
      
      qualifying_peak_1 <- unique(
        overlap_pairs$peak_1[qualifying_pairs]
      )
      
      qualifying_peak_2 <- unique(
        overlap_pairs$peak_2[qualifying_pairs]
      )
      
      data.frame(
        threshold = threshold,
        qualifying_pairs = sum(qualifying_pairs),
        qualifying_peaks_1 = length(qualifying_peak_1),
        qualifying_peaks_2 = length(qualifying_peak_2),
        proportion_1 = length(qualifying_peak_1) / length(gr1),
        proportion_2 = length(qualifying_peak_2) / length(gr2)
      )
    })
  )
  
  # Calculate existing any-overlap statistics
  overlap_summary <- data.frame(
    peaks_1 = length(gr1),
    peaks_2 = length(gr2),
    overlapping_pairs = length(overlaps),
    overlapping_peaks_1 = length(unique(query_hits)),
    overlapping_peaks_2 = length(unique(subject_hits)),
    proportion_1 = length(unique(query_hits)) / length(gr1),
    proportion_2 = length(unique(subject_hits)) / length(gr2)
  )
  
  # Calculate genomic coverage and Jaccard index
  reduced_gr1 <- reduce(gr1)
  reduced_gr2 <- reduce(gr2)
  
  shared_gr <- intersect(reduced_gr1, reduced_gr2)
  union_gr <- reduce(c(reduced_gr1, reduced_gr2))
  
  shared_bp <- sum(width(shared_gr))
  union_bp <- sum(width(union_gr))
  
  overlap_summary$shared_bp <- shared_bp
  overlap_summary$union_bp <- union_bp
  overlap_summary$jaccard_index <- shared_bp / union_bp
  
  # Return detailed and summarized results
  list(
    overlap_summary = overlap_summary,
    threshold_summary = threshold_summary,
    overlap_pairs = overlap_pairs
  )
}



# 13. Generate all unique sample pairs ------------------------

sample_pairs <- combn(
  names(peak_ranges),
  2,
  simplify = FALSE
)

length(sample_pairs)


# 14. Compare all sample pairs

# Run each pairwise comparison once
pairwise_comparisons <- lapply(sample_pairs, function(pair) {
  compare_peak_sets(
    peak_ranges[[pair[1]]],
    peak_ranges[[pair[2]]]
  )
})

# Assign readable names to each comparison
names(pairwise_comparisons) <- vapply(
  sample_pairs,
  paste,
  collapse = "__",
  FUN.VALUE = character(1)
)

# Extract the overall overlap and Jaccard summaries
pairwise_results <- do.call(rbind, lapply(
  seq_along(pairwise_comparisons),
  function(i) {
    result <- pairwise_comparisons[[i]]$overlap_summary
    result$sample_1 <- sample_pairs[[i]][1]
    result$sample_2 <- sample_pairs[[i]][2]
    result
  }
))

# Extract reciprocal-overlap threshold summaries
threshold_results <- do.call(rbind, lapply(
  seq_along(pairwise_comparisons),
  function(i) {
    result <- pairwise_comparisons[[i]]$threshold_summary
    result$sample_1 <- sample_pairs[[i]][1]
    result$sample_2 <- sample_pairs[[i]][2]
    result
  }
))

# Extract individual overlapping peak relationships
overlap_pair_results <- do.call(rbind, lapply(
  seq_along(pairwise_comparisons),
  function(i) {
    result <- pairwise_comparisons[[i]]$overlap_pairs
    result$sample_1 <- sample_pairs[[i]][1]
    result$sample_2 <- sample_pairs[[i]][2]
    result
  }
))

# Inspect results
print(pairwise_results)
print(threshold_results)
head(overlap_pair_results)


# 15. Generate Jaccard similarity matrix ----------------------

# Initialize matrix with sample IDs as row and column names
sample_ids <- names(peak_ranges)

jaccard_matrix <- matrix(
  NA_real_,
  nrow = length(sample_ids),
  ncol = length(sample_ids),
  dimnames = list(sample_ids, sample_ids)
)

# Identical samples have a Jaccard index of 1
diag(jaccard_matrix) <- 1

# Populate matrix using pairwise comparison results
for (i in seq_len(nrow(pairwise_results))) {
  
  sample_1 <- pairwise_results$sample_1[i]
  sample_2 <- pairwise_results$sample_2[i]
  
  jaccard_matrix[sample_1, sample_2] <-
    pairwise_results$jaccard_index[i]
  
  jaccard_matrix[sample_2, sample_1] <-
    pairwise_results$jaccard_index[i]
}

# Display matrix
round(jaccard_matrix, 3)


# 16. Prepare Jaccard matrix for visualization ----------------

jaccard_df <- as.data.frame(
  as.table(jaccard_matrix)
)

# Preparation group colors
group_colors <- c(
  "Group 0" = "steelblue2",
  "Group 1" = "coral"
)

colnames(jaccard_df) <- c(
  "sample_1",
  "sample_2",
  "jaccard_index"
)

# Add preparation-group annotations
jaccard_df$group_1 <- ifelse(
  jaccard_df$sample_1 %in% sample_metadata$sample_id[
    sample_metadata$preparation_group == 0
  ],
  "Group 0",
  "Group 1"
)

jaccard_df$group_2 <- ifelse(
  jaccard_df$sample_2 %in% sample_metadata$sample_id[
    sample_metadata$preparation_group == 0
  ],
  "Group 0",
  "Group 1"
)

# Preparation group annotations
sample_groups <- data.frame(
  sample_id = sample_metadata$sample_id,
  preparation_group = factor(
    sample_metadata$preparation_group,
    levels = c(0, 1),
    labels = c("Group 0", "Group 1")
  )
)

sample_groups$sample_id <- factor(
  sample_groups$sample_id,
  levels = sample_metadata$sample_id
)


# 17. Generate Jaccard similarity heatmap ----------------------

jaccard_heatmap <- ggplot(
  jaccard_df,
  aes(x = sample_2, y = sample_1, fill = jaccard_index)
) +
  
  geom_tile(color = "white", linewidth = 0.4) +
  
  geom_text(
    aes(label = sprintf("%.3f", jaccard_index)),
    size = 4
  ) +
  
  scale_fill_gradient(
    low = "white",
    high = "steelblue4",
    limits = c(0.40, 1.00),
    breaks = seq(0.40, 1.00, by = 0.10),
    name = "Jaccard index"
  ) +
  
  coord_equal() +
  
  labs(
    title = "Jaccard similarity between ATAC-seq samples",
    subtitle = "Genomic coverage similarity based on peak intervals",
    x = "Sample",
    y = "Sample"
  ) +
  
  theme_minimal(base_size = 12) +
  
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    panel.grid = element_blank(),
    plot.title = element_text(
      face = "bold",
      size = 16
    ),
    legend.position = "right"
  )

# Display heatmap
print(jaccard_heatmap)

# Top annotation
top_annotation <- ggplot(
  sample_groups,
  aes(x = sample_id, y = 1, fill = preparation_group)
) +
  geom_tile() +
  scale_fill_manual(
    values = group_colors,
    name = "Preparation group"
  ) +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold")
  )

# Left annotation
left_annotation <- ggplot(
  sample_groups,
  aes(x = 1, y = sample_id, fill = preparation_group)
) +
  geom_tile() +
  scale_fill_manual(values = group_colors) +
  theme_void() +
  theme(legend.position = "none")


# Combine heatmap and preparation group annotations
jaccard_combined <- patchwork::wrap_plots(
  A = patchwork::plot_spacer(),
  B = top_annotation,
  C = left_annotation,
  D = jaccard_heatmap,
  design = "AB\nCD",
  widths = c(0.08, 1),
  heights = c(0.08, 1)
)

print(jaccard_combined)


ggsave(
  filename = file.path(
    project_root,
    "results/figures/atac_jaccard_similarity.png"
  ),
  plot = jaccard_combined,
  width = 11,
  height = 8,
  dpi = 300
)

ggsave(
  filename = file.path(
    project_root,
    "results/figures/atac_jaccard_similarity.png"
  ),
  plot = jaccard_combined,
  width = 11,
  height = 8,
  dpi = 300
)

# 18. Summarize MACS2 signal measurements

signal_summary <- do.call(rbind, lapply(
  names(peak_data),
  function(sample_id) {
    
    peaks <- peak_data[[sample_id]]
    
    data.frame(
      sample = sample_id,
      n_peaks = nrow(peaks),
      
      median_width = median(peaks$length),
      mean_width = mean(peaks$length),
      
      median_pileup = median(peaks$pileup),
      mean_pileup = mean(peaks$pileup),
      
      median_fold_enrichment = median(peaks$fold_enrichment),
      mean_fold_enrichment = mean(peaks$fold_enrichment),
      
      median_neg_log10_p = median(peaks$`-log10(pvalue)`),
      median_neg_log10_q = median(peaks$`-log10(qvalue)`)
    )
  }
))

print(signal_summary)


# 19. Correlation between peak width and signal measurements

signal_correlations <- do.call(rbind, lapply(
  names(peak_data),
  function(sample_id) {
    
    peaks <- peak_data[[sample_id]]
    
    data.frame(
      sample = sample_id,
      
      pileup = cor(
        peaks$length,
        peaks$pileup,
        method = "spearman"
      ),
      
      fold_enrichment = cor(
        peaks$length,
        peaks$fold_enrichment,
        method = "spearman"
      ),
      
      neg_log10_p = cor(
        peaks$length,
        peaks$`-log10(pvalue)`,
        method = "spearman"
      ),
      
      neg_log10_q = cor(
        peaks$length,
        peaks$`-log10(qvalue)`,
        method = "spearman"
      )
    )
  }
))

print(signal_correlations)


# 20. Summarize MACS2 tag counts and filtering

tag_summary <- data.frame(
  sample = c(
    "GSM6431135", "GSM6431136", "GSM6431137",
    "GSM6431150", "GSM6431151", "GSM6431152"
  ),
  total_tags = c(
    14040011, 6235212, 5743340,
    9296583, 10040501, 10901284
  ),
  filtered_tags = c(
    11404955, 5267848, 4863692,
    8013868, 8578349, 9304953
  ),
  redundant_rate = c(0.19, 0.16, 0.15, 0.14, 0.15, 0.15)
)

tag_summary$retained_fraction <-
  tag_summary$filtered_tags / tag_summary$total_tags

tag_summary$relative_filtered_tags <-
  tag_summary$filtered_tags / max(tag_summary$filtered_tags)

print(tag_summary)


# 21. Compare filtered tag counts with peak characteristics

peak_tag_comparison <- do.call(rbind, lapply(
  names(peak_data),
  function(sample_id) {
    
    peaks <- peak_data[[sample_id]]
    
    data.frame(
      sample = sample_id,
      filtered_tags = tag_summary$filtered_tags[
        match(sample_id, tag_summary$sample)
      ],
      n_peaks = nrow(peaks),
      median_width = median(peaks$length),
      median_pileup = median(peaks$pileup),
      median_fold_enrichment = median(peaks$fold_enrichment)
    )
  }
))

print(peak_tag_comparison)


# 22. Correlation between filtered tags and peak characteristics

tag_peak_correlations <- data.frame(
  measurement = c(
    "Number of peaks",
    "Median peak width",
    "Median pileup",
    "Median fold enrichment"
  ),
  spearman_rho = c(
    cor(peak_tag_comparison$filtered_tags,
        peak_tag_comparison$n_peaks,
        method = "spearman"),
    
    cor(peak_tag_comparison$filtered_tags,
        peak_tag_comparison$median_width,
        method = "spearman"),
    
    cor(peak_tag_comparison$filtered_tags,
        peak_tag_comparison$median_pileup,
        method = "spearman"),
    
    cor(peak_tag_comparison$filtered_tags,
        peak_tag_comparison$median_fold_enrichment,
        method = "spearman")
  )
)

print(tag_peak_correlations)

# 23. Compare peak signal distributions

library(ggplot2)
library(tidyr)
library(dplyr)

signal_distribution_data <- bind_rows(
  lapply(names(peak_data), function(sample_id) {
    
    peaks <- peak_data[[sample_id]]
    
    data.frame(
      sample = sample_id,
      pileup = peaks$pileup,
      fold_enrichment = peaks$fold_enrichment
    )
  })
)

# Reshape for plotting
signal_long <- signal_distribution_data %>%
  pivot_longer(
    cols = c(pileup, fold_enrichment),
    names_to = "measurement",
    values_to = "value"
  )

# Plot distributions
ggplot(
  signal_long,
  aes(x = value, color = sample)
) +
  geom_density(linewidth = 0.8) +
  facet_wrap(
    ~ measurement,
    scales = "free",
    ncol = 1
  ) +
  labs(
    title = "Distribution of ATAC-seq Peak Signal",
    x = "Signal measurement",
    y = "Density",
    color = "Sample"
  ) +
  theme_minimal()

# 24. Compare ATAC-seq preparation groups

group_summary <- do.call(rbind, lapply(
  c("Group 0", "Group 1"),
  function(group_name) {
    
    samples <- if (group_name == "Group 0") {
      c("GSM6431135", "GSM6431136", "GSM6431137")
    } else {
      c("GSM6431150", "GSM6431151", "GSM6431152")
    }
    
    group_data <- peak_tag_comparison[
      peak_tag_comparison$sample %in% samples, ]
    
    data.frame(
      group = group_name,
      n_samples = nrow(group_data),
      mean_filtered_tags = mean(group_data$filtered_tags),
      mean_n_peaks = mean(group_data$n_peaks),
      mean_peak_width = mean(group_data$median_width),
      mean_pileup = mean(group_data$median_pileup),
      mean_fold_enrichment = mean(group_data$median_fold_enrichment)
    )
  }
))

print(group_summary)

# 25. Summarize reciprocal-overlap support by sample

library(dplyr)

group0 <- c("GSM6431135", "GSM6431136", "GSM6431137")
group1 <- c("GSM6431150", "GSM6431151", "GSM6431152")

# Convert pairwise results into sample-level observations
sample_overlap_support <- bind_rows(
  threshold_results %>%
    transmute(
      threshold,
      sample = sample_1,
      other_sample = sample_2,
      proportion_supported = proportion_1
    ),
  
  threshold_results %>%
    transmute(
      threshold,
      sample = sample_2,
      other_sample = sample_1,
      proportion_supported = proportion_2
    )
) %>%
  mutate(
    comparison_type = ifelse(
      (sample %in% group0 & other_sample %in% group0) |
        (sample %in% group1 & other_sample %in% group1),
      "Within group",
      "Across groups"
    )
  )

# Summarize support for each sample
sample_overlap_summary <- sample_overlap_support %>%
  group_by(sample, threshold, comparison_type) %>%
  summarise(
    mean_support = mean(proportion_supported),
    min_support = min(proportion_supported),
    max_support = max(proportion_supported),
    .groups = "drop"
  )

print(sample_overlap_summary)


# 26. Calculate summit-to-summit distances --------------------

# Candidate distance thresholds for exploratory comparison
summit_thresholds <- c(100, 150, 250, 300)

# Initialize result lists
summit_distance_list <- list()
summit_summary_list <- list()

for (pair in sample_pairs) {
  
  sample_1 <- pair[1]
  sample_2 <- pair[2]
  
  # Identify overlapping peak pairs
  overlaps <- findOverlaps(
    query = peak_ranges[[sample_1]],
    subject = peak_ranges[[sample_2]],
    type = "any",
    ignore.strand = TRUE
  )
  
  # Retrieve corresponding peak indices
  query_indices <- queryHits(overlaps)
  subject_indices <- subjectHits(overlaps)
  
  # Calculate absolute summit-to-summit distances
  summit_1 <- peak_data[[sample_1]]$abs_summit[
    query_indices
  ]
  
  summit_2 <- peak_data[[sample_2]]$abs_summit[
    subject_indices
  ]
  
  summit_distance <- abs(summit_1 - summit_2)
  
  # Store individual overlapping peak-pair distances
  distance_data <- data.frame(
    sample_1 = sample_1,
    sample_2 = sample_2,
    peak_index_1 = query_indices,
    peak_index_2 = subject_indices,
    summit_distance = summit_distance
  )
  
  summit_distance_list[[paste(sample_1, sample_2, sep = "_")]] <-
    distance_data
  
  # Summarize distance distribution
  distance_summary <- data.frame(
    sample_1 = sample_1,
    sample_2 = sample_2,
    overlapping_pairs = length(summit_distance),
    median_distance = median(summit_distance),
    mean_distance = mean(summit_distance),
    percentile_25 = unname(quantile(summit_distance, 0.25)),
    percentile_75 = unname(quantile(summit_distance, 0.75)),
    percentile_90 = unname(quantile(summit_distance, 0.90)),
    percentile_95 = unname(quantile(summit_distance, 0.95)),
    maximum_distance = max(summit_distance)
  )
  
  # Calculate proportions within candidate thresholds
  for (threshold in summit_thresholds) {
    
    distance_summary[[paste0("within_", threshold, "bp")]] <-
      mean(summit_distance <= threshold)
    
  }
  
  summit_summary_list[[paste(sample_1, sample_2, sep = "_")]] <-
    distance_summary
}

# Combine individual distance records
summit_distance_results <- do.call(
  rbind,
  summit_distance_list
)

# Combine sample-pair summaries
summit_summary <- do.call(
  rbind,
  summit_summary_list
)

# Display results
print(summit_summary)

