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


# 1. Project setup -------------------------------------------------------------

project_root <- normalizePath(".", winslash = "/", mustWork = TRUE)

# Load required packages
library(GenomicRanges)
library(IRanges)
library(igraph)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

# 2. Sample metadata -----------------------------------------------------------

sample_metadata <- data.frame(
  sample_id = c(
    "GSM6431135", "GSM6431136", "GSM6431137",
    "GSM6431150", "GSM6431151", "GSM6431152"
  ),
  preparation_group = c(0, 0, 0, 1, 1, 1),
  replicate = c(1, 2, 3, 1, 2, 3)
)

print(sample_metadata)


# 3. Input file paths ----------------------------------------------------------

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


# 4. Load ATAC-seq peak data ---------------------------------------------------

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


# 5. Inspect imported peak data ------------------------------------------------

# Examine the first sample
str(peak_data[[1]])

# Display the first few peak records
head(peak_data[[1]])

# Confirm column names across all samples
lapply(peak_data, names)


# 6. Prepare peak intervals ----------------------------------------------------

peak_intervals <- lapply(peak_data, function(x) {
  
  x[, c("chr", "start", "end")]
  
})

# Inspect the prepared intervals
str(peak_intervals[[1]])

head(peak_intervals[[1]])


# 7. Convert peak intervals to GenomicRanges objects -----------

peak_ranges <- lapply(peak_intervals, function(x) {
  
  makeGRangesFromDataFrame(
    x,
    keep.extra.columns = FALSE,
    seqnames.field = "chr",
    start.field = "start",
    end.field = "end",
    starts.in.df.are.0based = FALSE
  )
  
})

# Confirm that all samples have matching peak counts

stopifnot(
  identical(
    vapply(peak_ranges, length, integer(1)),
    vapply(peak_data, nrow, integer(1))
  )
)
# Inspect the resulting objects
names(peak_ranges)
length(peak_ranges)
lapply(peak_ranges, length)

gr1 <- peak_ranges[["GSM6431135"]]
gr2 <- peak_ranges[["GSM6431136"]]

# 8. Identify overlapping peaks ------------------------------------------------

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


# 9. Calculate pairwise overlap proportions ------------------------------------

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


# 10. Calculate genomic coverage and Jaccard index -----------------------------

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


# 11. Pairwise overlap and reciprocal-overlap function -------------------------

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



# 12. Generate all unique sample pairs -----------------------------------------

sample_pairs <- combn(
  names(peak_ranges),
  2,
  simplify = FALSE
)

length(sample_pairs)


# 13. Compare all sample pairs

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


# 14. Generate Jaccard similarity matrix ---------------------------------------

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


# 15. Prepare Jaccard matrix for visualization ---------------------------------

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


# 16. Generate Jaccard similarity heatmap --------------------------------------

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


# 17. Summarize MACS2 signal measurements --------------------------------------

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


# 18. Correlation between peak width and signal measurements -------------------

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


# 19. Summarize MACS2 sequencing tag counts and filtering metrics --------------

# Summarize sample-level tag counts reported in the MACS2
# peak-file headers, including total tags, filtered tags,
# and the reported redundancy rate.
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


# 20. Compare filtered tag counts with peak characteristics --------------------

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


# 21. Correlation between filtered tags and peak characteristics ---------------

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

# 22. Compare peak signal distributions ----------------------------------------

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

# 23. Compare ATAC-seq preparation groups --------------------------------------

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

# 24. Summarize reciprocal-overlap support by sample ---------------------------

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


# 25. Calculate summit-to-summit distances -------------------------------------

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

# 26. Summarize pairwise summit-distance correspondence ------------------------

summit_comparison_summary <- summit_distance_results %>%
  group_by(sample_1, sample_2) %>%
  summarise(
    n_overlapping_pairs = n(),
    mean_distance = mean(summit_distance),
    median_distance = median(summit_distance),
    within_150bp = mean(summit_distance <= 150),
    within_250bp = mean(summit_distance <= 250),
    .groups = "drop"
  )

summit_comparison_summary

# 27. Summarize summit-distance correspondence by sample -----------------------

summit_sample_summary <- bind_rows(
  summit_comparison_summary %>%
    transmute(
      sample = sample_1,
      mean_distance,
      median_distance,
      within_150bp,
      within_250bp
    ),
  summit_comparison_summary %>%
    transmute(
      sample = sample_2,
      mean_distance,
      median_distance,
      within_150bp,
      within_250bp
    )
) %>%
  group_by(sample) %>%
  summarise(
    n_comparisons = n(),
    mean_distance = mean(mean_distance),
    mean_median_distance = mean(median_distance),
    mean_within_150bp = mean(within_150bp),
    mean_within_250bp = mean(within_250bp),
    .groups = "drop"
  ) %>%
  arrange(mean_distance)

summit_sample_summary

# 28. Classify directional and reciprocal overlap ------------------------------

overlap_pair_classification <- overlap_pair_results %>%
  mutate(
    overlap_category = case_when(
      overlap_fraction_1 >= 0.50 & overlap_fraction_2 >= 0.50 ~ "Both >=50%",
      overlap_fraction_1 >= 0.50 | overlap_fraction_2 >= 0.50 ~ "One >=50%",
      TRUE ~ "Neither >=50%"
    )
  )

# 29. Summarize directional and reciprocal overlap by comparison ---------------

overlap_comparison_summary <- overlap_pair_classification %>%
  group_by(sample_1, sample_2) %>%
  summarise(
    n_overlapping_pairs = n(),
    both_50 = mean(overlap_category == "Both >=50%"),
    one_50 = mean(overlap_category == "One >=50%"),
    neither_50 = mean(overlap_category == "Neither >=50%"),
    .groups = "drop"
  )

overlap_comparison_summary

# 30. Summarize directional overlap by sample ----------------------------------

overlap_sample_summary <- bind_rows(
  overlap_pair_classification %>%
    group_by(sample = sample_1) %>%
    summarise(
      both_50 = mean(overlap_fraction_1 >= 0.50 &
                       overlap_fraction_2 >= 0.50),
      sample_only_50 = mean(overlap_fraction_1 >= 0.50 &
                              overlap_fraction_2 < 0.50),
      partner_only_50 = mean(overlap_fraction_1 < 0.50 &
                               overlap_fraction_2 >= 0.50),
      neither_50 = mean(overlap_fraction_1 < 0.50 &
                          overlap_fraction_2 < 0.50),
      .groups = "drop"
    ),
  overlap_pair_classification %>%
    group_by(sample = sample_2) %>%
    summarise(
      both_50 = mean(overlap_fraction_1 >= 0.50 &
                       overlap_fraction_2 >= 0.50),
      sample_only_50 = mean(overlap_fraction_2 >= 0.50 &
                              overlap_fraction_1 < 0.50),
      partner_only_50 = mean(overlap_fraction_2 < 0.50 &
                               overlap_fraction_1 >= 0.50),
      neither_50 = mean(overlap_fraction_1 < 0.50 &
                          overlap_fraction_2 < 0.50),
      .groups = "drop"
    )
) %>%
  group_by(sample) %>%
  summarise(
    n_comparisons = n(),
    across(
      c(both_50, sample_only_50, partner_only_50, neither_50),
      mean
    ),
    .groups = "drop"
  )

overlap_sample_summary

# 31. Examine peak-width asymmetry and directional overlap ---------------------

overlap_width_analysis <- overlap_pair_classification %>%
  mutate(
    width_ratio = pmax(width_1, width_2) /
      pmin(width_1, width_2),
    
    narrower_peak = case_when(
      width_1 < width_2 ~ sample_1,
      width_2 < width_1 ~ sample_2,
      TRUE ~ "Equal widths"
    ),
    
    narrower_peak_passes = case_when(
      width_1 < width_2 ~ overlap_fraction_1 >= 0.50,
      width_2 < width_1 ~ overlap_fraction_2 >= 0.50,
      TRUE ~ NA
    )
  )

width_ratio_summary <- overlap_width_analysis %>%
  mutate(
    width_ratio_category = case_when(
      width_ratio < 1.25 ~ "Less than 1.25",
      width_ratio < 1.50 ~ "1.25–1.49",
      width_ratio < 2.00 ~ "1.50–1.99",
      TRUE ~ "2.00 or greater"
    )
  ) %>%
  group_by(width_ratio_category) %>%
  summarise(
    n_pairs = n(),
    mean_width_ratio = mean(width_ratio),
    narrower_peak_passes = mean(narrower_peak_passes, na.rm = TRUE),
    both_pass = mean(overlap_category == "Both >=50%"),
    one_pass = mean(overlap_category == "One >=50%"),
    neither_pass = mean(overlap_category == "Neither >=50%"),
    .groups = "drop"
  )

width_ratio_summary

# 32. Create summit-point ranges -----------------------------------------------

summit_ranges <- lapply(sample_ids, function(sample) {
  
  GRanges(
    seqnames = peak_data[[sample]]$chr,
    ranges = IRanges(
      start = peak_data[[sample]]$abs_summit,
      end = peak_data[[sample]]$abs_summit
    ),
    peak_index = seq_len(nrow(peak_data[[sample]]))
  )
  
})

names(summit_ranges) <- sample_ids

# Test summit proximity between the first two samples

sample_1 <- sample_ids[1]
sample_2 <- sample_ids[2]

summit_hits <- findOverlaps(
  summit_ranges[[sample_1]],
  summit_ranges[[sample_2]],
  maxgap = 251L,
  minoverlap = 0L,
  ignore.strand = TRUE
)

summit_matches <- data.frame(
  peak_index_1 = mcols(summit_ranges[[sample_1]])$peak_index[queryHits(summit_hits)],
  peak_index_2 = mcols(summit_ranges[[sample_2]])$peak_index[subjectHits(summit_hits)],
  summit_1 = start(summit_ranges[[sample_1]])[queryHits(summit_hits)],
  summit_2 = start(summit_ranges[[sample_2]])[subjectHits(summit_hits)]
)

summit_matches$summit_distance <- abs(
  summit_matches$summit_1 - summit_matches$summit_2
)

# Retain matches within exactly 250 bp
summit_matches <- summit_matches[
  summit_matches$summit_distance <= 250,
]

# Inspect results
summary(summit_matches$summit_distance)
nrow(summit_matches)
head(summit_matches)

# Summarize summit-distance thresholds

summit_thresholds <- c(25, 50, 100, 150, 200, 250)

summit_distance_summary <- data.frame(
  threshold = summit_thresholds,
  n_matches = sapply(
    summit_thresholds,
    function(x) sum(summit_matches$summit_distance <= x)
  )
)

summit_distance_summary$proportion <- (
  summit_distance_summary$n_matches / nrow(summit_matches)
)

summit_distance_summary

# Create summit-match subsets at 150 bp and 200 bp

summit_matches_150 <- summit_matches[
  summit_matches$summit_distance <= 150,
]

summit_matches_200 <- summit_matches[
  summit_matches$summit_distance <= 200,
]

# Compare the number of retained matches

data.frame(
  threshold = c(150, 200),
  n_matches = c(
    nrow(summit_matches_150),
    nrow(summit_matches_200)
  )
)

# Summarize multiple matches for each sample pair

summarize_multiple_matches <- function(matches, threshold) {
  
  sample_1_counts <- table(matches$peak_index_1)
  sample_2_counts <- table(matches$peak_index_2)
  
  data.frame(
    threshold = threshold,
    
    sample_1_peaks_matched = length(sample_1_counts),
    sample_1_multiple_matches = sum(sample_1_counts > 1),
    sample_1_multiple_proportion = mean(sample_1_counts > 1),
    
    sample_2_peaks_matched = length(sample_2_counts),
    sample_2_multiple_matches = sum(sample_2_counts > 1),
    sample_2_multiple_proportion = mean(sample_2_counts > 1)
  )
}

multiple_match_summary <- rbind(
  summarize_multiple_matches(summit_matches_150, 150),
  summarize_multiple_matches(summit_matches_200, 200)
)

multiple_match_summary

# 33. Combine summit positions across samples ----------------------------------

summit_data <- do.call(
  rbind,
  lapply(sample_ids, function(sample) {
    
    data.frame(
      sample_id = sample,
      peak_index = seq_len(nrow(peak_data[[sample]])),
      chr = peak_data[[sample]]$chr,
      summit = peak_data[[sample]]$abs_summit,
      start = peak_data[[sample]]$start,
      end = peak_data[[sample]]$end,
      width = peak_data[[sample]]$length,
      pileup = peak_data[[sample]]$pileup,
      fold_enrichment = peak_data[[sample]]$fold_enrichment
    )
    
  })
)

# Add preparation group information

summit_data$prep_group <- ifelse(
  summit_data$sample_id %in% c(
    "GSM6431135",
    "GSM6431136",
    "GSM6431137"
  ),
  "Group 0",
  "Group 1"
)

# Reset row names

rownames(summit_data) <- NULL

# Inspect combined dataset

dim(summit_data)
table(summit_data$sample_id)
table(summit_data$prep_group)
head(summit_data)


# 34. Construct cross-sample summit proximity graph ----------------------------

# Create genomic ranges for all summit positions

summit_gr <- GRanges(
  seqnames = summit_data$chr,
  ranges = IRanges(
    start = summit_data$summit,
    end = summit_data$summit
  )
)

# Identify summit pairs within 200 bp

summit_hits <- findOverlaps(
  summit_gr,
  summit_gr,
  maxgap = 200L,
  minoverlap = 0L,
  ignore.strand = TRUE
)

# Convert matches into vertex pairs
edge_indices <- cbind(
  queryHits(summit_hits),
  subjectHits(summit_hits)
)

# Retain only summit pairs within an exact 200 bp distance
edge_indices <- edge_indices[
  abs(
    summit_data$summit[edge_indices[, 1]] -
      summit_data$summit[edge_indices[, 2]]
  ) <= 200,
  ,
  drop = FALSE
]

# Retain only cross-sample pairs and remove duplicate/reversed edges
edge_indices <- edge_indices[
  edge_indices[, 1] < edge_indices[, 2] &
    summit_data$sample_id[edge_indices[, 1]] !=
    summit_data$sample_id[edge_indices[, 2]],
  ,
  drop = FALSE
]

# Construct graph with explicit original peak indices

summit_graph <- make_empty_graph(
  n = nrow(summit_data),
  directed = FALSE
)

summit_graph <- add_edges(
  summit_graph,
  as.vector(t(edge_indices))
)

# Identify connected components
component_results <- components(summit_graph)

# Associate component IDs with original peaks
summit_data$component_id <- component_results$membership

# Inspect graph and component counts
vcount(summit_graph)
ecount(summit_graph)
component_results$no

# Associate component IDs with original peaks
summit_data$component_id <- component_results$membership

# Inspect graph and component counts

vcount(summit_graph)
ecount(summit_graph)
components(summit_graph)$no

# 35. Characterize connected components ----------------------------------------

component_summary <- do.call(
  rbind,
  lapply(split(summit_data, summit_data$component_id), function(x) {
    
    data.frame(
      component_id = x$component_id[1],
      n_peaks = nrow(x),
      n_samples = length(unique(x$sample_id)),
      n_prep_groups = length(unique(x$prep_group)),
      summit_min = min(x$summit),
      summit_max = max(x$summit),
      summit_span = max(x$summit) - min(x$summit),
      genomic_start = min(x$start),
      genomic_end = max(x$end),
      genomic_span = max(x$end) - min(x$start) + 1
    )
    
  })
)

rownames(component_summary) <- NULL

# Inspect overall component characteristics

summary(component_summary$n_peaks)
summary(component_summary$n_samples)
summary(component_summary$summit_span)
summary(component_summary$genomic_span)

# Component support by number of samples

table(component_summary$n_samples)

# Largest components

component_summary <- component_summary[
  order(-component_summary$n_peaks),
]

head(component_summary, 20)

# Examine component summit-span thresholds

summit_span_thresholds <- c(200, 300, 500, 750, 1000)

summit_span_summary <- data.frame(
  threshold = summit_span_thresholds,
  n_components = sapply(
    summit_span_thresholds,
    function(x) sum(component_summary$summit_span > x)
  )
)

summit_span_summary$proportion <- (
  summit_span_summary$n_components /
    nrow(component_summary)
)

summit_span_summary

# Characterize components with summit spans exceeding 200 bp

large_components <- component_summary[
  component_summary$summit_span > 200,
]

summary(large_components$n_peaks)
table(large_components$n_samples)

# 36. Maximum-span consensus region construction -------------------------------

# Define maximum allowed distance between the first and last
# summit assigned to a consensus region.
max_summit_span <- 200L

# Sort peaks by connected component and genomic position.
summit_data_sorted <- summit_data[
  order(
    summit_data$component_id,
    summit_data$chr,
    summit_data$summit,
    summit_data$sample_id,
    summit_data$peak_index
  ),
]

# Initialize consensus-region assignments.
summit_data_sorted$consensus_region_id <- NA_integer_

# Assign consensus regions using a greedy, left-to-right approach.
region_id <- 0L
current_component <- NA_integer_
current_chr <- NA_character_
region_start_summit <- NA_integer_

for (i in seq_len(nrow(summit_data_sorted))) {
  
  current_peak <- summit_data_sorted[i, ]
  
  # Start a new region when:
  # 1. The connected component changes,
  # 2. The chromosome changes, or
  # 3. Adding the summit would exceed the maximum span.
  
  new_region <- (
    is.na(current_component) ||
      current_peak$component_id != current_component ||
      current_peak$chr != current_chr ||
      current_peak$summit - region_start_summit > max_summit_span
  )
  
  if (new_region) {
    region_id <- region_id + 1L
    current_component <- current_peak$component_id
    current_chr <- current_peak$chr
    region_start_summit <- current_peak$summit
  }
  
  summit_data_sorted$consensus_region_id[i] <- region_id
}

# Confirm that sample_id and peak_index uniquely identify each peak.
stopifnot(!anyDuplicated(
  paste(summit_data_sorted$sample_id, summit_data_sorted$peak_index)
))

# Restore original row order.
summit_data <- summit_data_sorted[
  order(match(
    paste(summit_data_sorted$sample_id,
          summit_data_sorted$peak_index),
    paste(summit_data$sample_id,
          summit_data$peak_index)
  )),
]

# Confirm that every peak received a consensus-region assignment.
stopifnot(!anyNA(summit_data$consensus_region_id))

assign_test_regions <- function(summits, max_span = 200L) {
  
  regions <- integer(length(summits))
  region_id <- 0L
  region_start <- NA_integer_
  
  for (i in seq_along(summits)) {
    
    if (is.na(region_start) ||
        summits[i] - region_start > max_span) {
      
      region_id <- region_id + 1L
      region_start <- summits[i]
    }
    
    regions[i] <- region_id
  }
  
  data.frame(
    summit = summits,
    consensus_region = regions
  )
}

# Confirm every peak was assigned.
stopifnot(!anyNA(summit_data$consensus_region_id))

# Summarize consensus regions.
consensus_summary <- do.call(
  rbind,
  lapply(split(summit_data, summit_data$consensus_region_id), function(x) {
    data.frame(
      consensus_region_id = x$consensus_region_id[1],
      component_id = x$component_id[1],
      chromosome = x$chr[1],
      n_peaks = nrow(x),
      n_samples = length(unique(x$sample_id)),
      n_prep_groups = length(unique(x$prep_group)),
      summit_span = max(x$summit) - min(x$summit),
      genomic_start = min(x$start),
      genomic_end = max(x$end)
    )
  })
)

# Verify maximum span and grouping constraints.
stopifnot(all(consensus_summary$summit_span <= max_summit_span))
stopifnot(!anyDuplicated(consensus_summary$consensus_region_id))
stopifnot(all(
  vapply(
    split(summit_data, summit_data$consensus_region_id),
    function(x) length(unique(x$component_id)) == 1L &&
      length(unique(x$chr)) == 1L,
    logical(1)
  )
))

# Confirm that the total number of peaks is unchanged.
stopifnot(nrow(summit_data) == nrow(summit_data_sorted))

# Confirm that every original peak occurs exactly once.
stopifnot(
  !anyDuplicated(
    paste(summit_data$sample_id, summit_data$peak_index)
  )
)



library(dplyr)


# 37. Define the six ATAC-seq samples ------------------------------------------

group0_samples <- c(
  "GSM6431135",
  "GSM6431136",
  "GSM6431137"
)

group1_samples <- c(
  "GSM6431150",
  "GSM6431151",
  "GSM6431152"
)

all_samples <- c(group0_samples, group1_samples)


# 38. Build one support record per consensus region ----------------------------

atac_support_final <- summit_data %>%
  distinct(consensus_region_id, sample_id, prep_group) %>%
  group_by(consensus_region_id) %>%
  summarise(
    # Group-specific support counts
    group0_samples = sum(sample_id %in% group0_samples),
    group1_samples = sum(sample_id %in% group1_samples),
    
    # Individual sample support indicators
    GSM6431135 = as.integer(any(sample_id == "GSM6431135")),
    GSM6431136 = as.integer(any(sample_id == "GSM6431136")),
    GSM6431137 = as.integer(any(sample_id == "GSM6431137")),
    GSM6431150 = as.integer(any(sample_id == "GSM6431150")),
    GSM6431151 = as.integer(any(sample_id == "GSM6431151")),
    GSM6431152 = as.integer(any(sample_id == "GSM6431152")),
    
    # Readable list of contributing samples
    supporting_samples = paste(
      sort(unique(sample_id)),
      collapse = ";"
    ),
    
    .groups = "drop"
  ) %>%
  mutate(
    n_samples = group0_samples + group1_samples,
    n_prep_groups = as.integer(
      (group0_samples > 0) + (group1_samples > 0)
    )
  )


# 39. Combine genomic intervals and support information ------------------------

atac_consensus_final <- consensus_summary %>%
  mutate(
    interval_width = genomic_end - genomic_start + 1L
  ) %>%
  select(
    consensus_region_id,
    component_id,
    chromosome,
    genomic_start,
    genomic_end,
    interval_width,
    n_peaks,
    summit_span
  ) %>%
  left_join(
    atac_support_final,
    by = "consensus_region_id"
  ) %>%
  select(
    consensus_region_id,
    component_id,
    chromosome,
    genomic_start,
    genomic_end,
    interval_width,
    n_peaks,
    n_samples,
    n_prep_groups,
    group0_samples,
    group1_samples,
    GSM6431135,
    GSM6431136,
    GSM6431137,
    GSM6431150,
    GSM6431151,
    GSM6431152,
    supporting_samples,
    summit_span
  ) %>%
  arrange(chromosome, genomic_start, genomic_end)


# 40. Validate the resulting table ---------------------------------------------

# Verify sample-support counts against the original consensus summary
support_validation <- atac_consensus_final %>%
  select(consensus_region_id, n_samples, n_prep_groups) %>%
  inner_join(
    consensus_summary %>%
      select(
        consensus_region_id,
        summary_n_samples = n_samples,
        summary_n_prep_groups = n_prep_groups
      ),
    by = "consensus_region_id"
  )

stopifnot(
  all(support_validation$n_samples ==
        support_validation$summary_n_samples),
  all(support_validation$n_prep_groups ==
        support_validation$summary_n_prep_groups)
)

# Inspect final structure
dim(atac_consensus_final)
str(atac_consensus_final)
head(atac_consensus_final)


# 41. Save the region-level and peak-level datasets ----------------------------

processed_dir <- file.path(project_root, "data", "processed")

dir.create(
  processed_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

write.table(
  atac_consensus_final,
  file = file.path(
    processed_dir,
    "atac_consensus_intervals.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  summit_data,
  file = file.path(
    processed_dir,
    "atac_consensus_peak_support.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Confirm output files
file.info(
  file.path(
    processed_dir,
    c(
      "atac_consensus_intervals.tsv",
      "atac_consensus_peak_support.tsv"
    )
  )
)[, c("size", "mtime")]
