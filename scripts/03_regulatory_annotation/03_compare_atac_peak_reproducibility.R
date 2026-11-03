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


# 11. Pairwise overlap calculation function -------------------

compare_peak_sets <- function(gr1, gr2) {
  
  # Identify overlapping peak pairs
  overlaps <- findOverlaps(
    query = gr1,
    subject = gr2,
    type = "any",
    ignore.strand = TRUE
  )
  
  # Count unique overlapping peaks
  overlapping_peaks_1 <- length(unique(queryHits(overlaps)))
  overlapping_peaks_2 <- length(unique(subjectHits(overlaps)))
  
  # Reduce intervals to calculate genomic coverage
  reduced_gr1 <- reduce(gr1)
  reduced_gr2 <- reduce(gr2)
  
  # Calculate shared and combined genomic coverage
  shared_gr <- intersect(reduced_gr1, reduced_gr2)
  union_gr <- reduce(c(reduced_gr1, reduced_gr2))
  
  shared_bp <- sum(width(shared_gr))
  union_bp <- sum(width(union_gr))
  
  # Return summary statistics
  data.frame(
    peaks_1 = length(gr1),
    peaks_2 = length(gr2),
    overlapping_pairs = length(overlaps),
    overlapping_peaks_1 = overlapping_peaks_1,
    overlapping_peaks_2 = overlapping_peaks_2,
    proportion_1 = overlapping_peaks_1 / length(gr1),
    proportion_2 = overlapping_peaks_2 / length(gr2),
    shared_bp = shared_bp,
    union_bp = union_bp,
    jaccard_index = shared_bp / union_bp
  )
}

# 12. Convert all peak sets to GenomicRanges -------------------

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


# 13. Generate all unique sample pairs ------------------------

sample_pairs <- combn(
  names(peak_ranges),
  2,
  simplify = FALSE
)

length(sample_pairs)


# 14. Calculate pairwise reproducibility ----------------------

pairwise_results <- do.call(
  rbind,
  lapply(sample_pairs, function(pair) {
    
    result <- compare_peak_sets(
      peak_ranges[[pair[1]]],
      peak_ranges[[pair[2]]]
    )
    
    result$sample_1 <- pair[1]
    result$sample_2 <- pair[2]
    
    result
    
  })
)

# Reorder columns for readability
pairwise_results <- pairwise_results[
  ,
  c("sample_1", "sample_2", setdiff(
    names(pairwise_results),
    c("sample_1", "sample_2")
  ))
]

print(pairwise_results)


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
