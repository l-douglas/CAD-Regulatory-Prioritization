# ============================================================
# Figure 1. Endothelial regulatory overlap and fine-mapping PPA distribution
#
# Purpose:
#   Generate a two-panel figure directly from the pipeline's regulatory
#   overlap summary, rather than manually entering summary counts.
#
# Input:
#   results/tables/variant_regulatory_overlap_summary.tsv
#
# Outputs:
#   results/figures/Figure1_regulatory_overlap_PPA.png
#   results/figures/Figure1_regulatory_overlap_PPA.pdf
#
# Run from the project root:
#   Rscript scripts/07_figures/01_generate_figure1.R
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

# -------------------------------------------------------------------------
# 1. Project paths and input
# -------------------------------------------------------------------------

project_root <- getwd()

input_file <- file.path(
  project_root,
  "results",
  "tables",
  "variant_regulatory_overlap_summary.tsv"
)

figure_dir <- file.path(
  project_root,
  "results",
  "figures"
)

if (!file.exists(input_file)) {
  stop(
    "Required input file not found: ", input_file,
    "\nRun this script from the project root or update project_root."
  )
}

regulatory_summary <- fread(input_file)

required_columns <- c(
  "rsID",
  "PPA",
  "regulatory_overlap_class"
)

missing_columns <- setdiff(required_columns, names(regulatory_summary))

if (length(missing_columns) > 0L) {
  stop(
    "The regulatory summary is missing required columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

# -------------------------------------------------------------------------
# 2. Classify regulatory-overlap categories from the source table
# -------------------------------------------------------------------------

# The summary should contain one row per CAD fine-mapped variant.
if (anyDuplicated(regulatory_summary$rsID)) {
  stop("Duplicate rsID values detected in the regulatory summary.")
}

if (anyNA(regulatory_summary$rsID)) {
  stop("Missing rsID values detected in the regulatory summary.")
}

# Match the established labels while allowing minor wording differences
# (for example, 'Both assays' versus 'Both ATAC-seq and H3K27ac').
overlap_class <- trimws(as.character(
  regulatory_summary$regulatory_overlap_class
))

regulatory_summary[, figure_overlap_category := fcase(
  grepl("ATAC-seq only", overlap_class, ignore.case = TRUE),
  "ATAC-seq only",
  
  grepl("H3K27ac only", overlap_class, ignore.case = TRUE),
  "H3K27ac only",
  
  grepl("both", overlap_class, ignore.case = TRUE),
  "Both assays",
  
  grepl("neither|no overlap|no assay", overlap_class, ignore.case = TRUE),
  "Neither assay",
  
  is.na(overlap_class) |
    grepl("not evaluated|not assess|unresolved", overlap_class, ignore.case = TRUE),
  "Not evaluated",
  
  default = NA_character_
)]

unclassified <- unique(
  overlap_class[is.na(regulatory_summary$figure_overlap_category)]
)

if (length(unclassified) > 0L) {
  stop(
    "Unrecognized regulatory_overlap_class value(s): ",
    paste(unclassified, collapse = "; "),
    "\nReview the source-table labels and update the category mapping."
  )
}

overlap_counts <- regulatory_summary[
  ,
  .(n = .N),
  by = figure_overlap_category
]

expected_overlap_categories <- c(
  "ATAC-seq only",
  "H3K27ac only",
  "Both assays",
  "Neither assay",
  "Not evaluated"
)

missing_overlap_categories <- setdiff(
  expected_overlap_categories,
  overlap_counts$figure_overlap_category
)

if (length(missing_overlap_categories) > 0L) {
  stop(
    "Expected overlap category/categories absent from the input: ",
    paste(missing_overlap_categories, collapse = ", ")
  )
}

overlap_counts <- overlap_counts[
  match(expected_overlap_categories, figure_overlap_category)
]

setnames(overlap_counts, "figure_overlap_category", "category")

n_total <- nrow(regulatory_summary)
n_not_evaluated <- overlap_counts[
  category == "Not evaluated", n
]
n_evaluable <- n_total - n_not_evaluated

overlap_plot_df <- overlap_counts[
  category != "Not evaluated"
]

overlap_plot_df[, category := factor(
  category,
  levels = c(
    "ATAC-seq only",
    "H3K27ac only",
    "Both assays",
    "Neither assay"
  )
)]

overlap_plot_df[, percent := 100 * n / n_evaluable]

# -------------------------------------------------------------------------
# 3. Calculate PPA distribution among regulatory candidates
# -------------------------------------------------------------------------

candidate_classes <- c(
  "ATAC-seq only",
  "H3K27ac only",
  "Both assays"
)

regulatory_candidates <- regulatory_summary[
  figure_overlap_category %chin% candidate_classes
]

if (anyNA(regulatory_candidates$PPA)) {
  stop(
    "At least one regulatory candidate has a missing PPA value; ",
    "review the source table before plotting."
  )
}

regulatory_candidates[, PPA := as.numeric(PPA)]

if (any(!is.finite(regulatory_candidates$PPA))) {
  stop("Non-finite PPA values detected among regulatory candidates.")
}

if (any(regulatory_candidates$PPA < 0 |
        regulatory_candidates$PPA > 1)) {
  stop("PPA values outside the expected [0, 1] range were detected.")
}

ppa_labels <- c("<0.10", "0.10–<0.50", "0.50–<0.80", "≥0.80")

regulatory_candidates[, PPA_category := cut(
  PPA,
  breaks = c(-Inf, 0.10, 0.50, 0.80, Inf),
  labels = ppa_labels,
  right = FALSE,
  ordered_result = TRUE
)]

ppa_counts <- regulatory_candidates[
  ,
  .(n = .N),
  by = PPA_category
]

setnames(ppa_counts, "PPA_category", "category")

# Retain all four categories, including any with zero observations.
ppa_counts <- merge(
  data.table(category = factor(
    ppa_labels,
    levels = ppa_labels,
    ordered = TRUE
  )),
  ppa_counts,
  by = "category",
  all.x = TRUE,
  sort = FALSE
)

ppa_counts[is.na(n), n := 0L]
setorder(ppa_counts, category)
n_regulatory <- nrow(regulatory_candidates)
ppa_counts[, percent := 100 * n / n_regulatory]

# -------------------------------------------------------------------------
# 4. Validation checks
# -------------------------------------------------------------------------

cat("\n--- Figure 1 input summary ---\n")
cat("Total fine-mapped variants:", n_total, "\n")
cat("Evaluable variants:", n_evaluable, "\n")
cat("Not evaluated:", n_not_evaluated, "\n")
cat("Regulatory candidates:", n_regulatory, "\n\n")

cat("Regulatory-overlap categories:\n")
print(overlap_plot_df)

cat("\nPPA categories among regulatory candidates:\n")
print(ppa_counts)

# These checks are intended to catch unexpected changes in the input.
stopifnot(
  sum(overlap_plot_df$n) == n_evaluable,
  sum(ppa_counts$n) == n_regulatory
)

expected_overlap_counts <- c(
  "ATAC-seq only" = 56L,
  "H3K27ac only" = 53L,
  "Both assays" = 63L,
  "Neither assay" = 1332L
)

observed_overlap_counts <- setNames(
  overlap_plot_df$n,
  as.character(overlap_plot_df$category)
)

expected_ppa_counts <- c(
  "<0.10" = 132L,
  "0.10–<0.50" = 29L,
  "0.50–<0.80" = 6L,
  "≥0.80" = 5L
)

observed_ppa_counts <- setNames(
  ppa_counts$n,
  as.character(ppa_counts$category)
)

if (!identical(
  as.integer(observed_overlap_counts[names(expected_overlap_counts)]),
  as.integer(expected_overlap_counts)
)) {
  warning(
    "Regulatory-overlap counts differ from the currently reported results. ",
    "The figure will use the newly calculated values; review the report text."
  )
}

if (!identical(
  as.integer(observed_ppa_counts[names(expected_ppa_counts)]),
  as.integer(expected_ppa_counts)
)) {
  warning(
    "PPA category counts differ from the currently reported results. ",
    "The figure will use the newly calculated values; review the report text."
  )
}

# -------------------------------------------------------------------------
# 5. Plot styling
# -------------------------------------------------------------------------

figure_theme <- theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 12, hjust = 0),
    plot.subtitle = element_text(
      size = 9,
      color = "grey30",
      margin = margin(b = 8)
    ),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "grey15"),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid.major.x = element_line(
      color = "grey88",
      linewidth = 0.35
    ),
    panel.grid.minor = element_blank(),
    plot.margin = margin(8, 12, 8, 8)
  )

overlap_palette <- c(
  "ATAC-seq only" = "#4477AA",
  "H3K27ac only" = "#CC6677",
  "Both assays" = "#228833",
  "Neither assay" = "#BBBBBB"
)

ppa_palette <- c(
  "<0.10" = "#BBBBBB",
  "0.10–<0.50" = "#88CCEE",
  "0.50–<0.80" = "#DDCC77",
  "≥0.80" = "#AA4499"
)

# -------------------------------------------------------------------------
# 6. Panel A: regulatory overlap
# -------------------------------------------------------------------------

panel_a <- ggplot(
  overlap_plot_df,
  aes(x = n, y = category, fill = category)
) +
  geom_col(width = 0.68, show.legend = FALSE) +
  geom_text(
    aes(label = comma(n)),
    hjust = -0.18,
    size = 3.4,
    color = "grey10"
  ) +
  scale_fill_manual(values = overlap_palette) +
  scale_x_continuous(
    name = "Number of variants",
    labels = comma,
    limits = c(0, 1500),
    breaks = seq(0, 1500, by = 500),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title = "A. Endothelial regulatory overlap",
    subtitle = paste0(
      "Among ", comma(n_evaluable), " evaluable variants; ",
      comma(n_regulatory), " overlapped at least one assay"
    ),
    y = NULL
  ) +
  coord_cartesian(clip = "off") +
  figure_theme +
  theme(
    axis.text.y = element_text(size = 9.5),
    plot.margin = margin(8, 16, 8, 8)
  )

# -------------------------------------------------------------------------
# 7. Panel B: PPA distribution
# -------------------------------------------------------------------------

panel_b <- ggplot(
  ppa_counts,
  aes(x = n, y = category, fill = category)
) +
  geom_col(width = 0.68, show.legend = FALSE) +
  geom_text(
    aes(label = paste0(n, " (", sprintf("%.1f", percent), "%)")),
    hjust = -0.12,
    size = 3.4,
    color = "grey10"
  ) +
  scale_fill_manual(values = ppa_palette) +
  scale_x_continuous(
    name = "Number of variants",
    breaks = seq(0, 140, by = 35),
    limits = c(0, 155),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title = "B. Fine-mapping posterior support",
    subtitle = paste0(
      "PPA distribution among ", comma(n_regulatory),
      " variants with regulatory overlap"
    ),
    y = "Posterior inclusion probability (PPA)"
  ) +
  coord_cartesian(clip = "off") +
  figure_theme +
  theme(
    axis.text.y = element_text(size = 9.5),
    plot.margin = margin(8, 28, 8, 8)
  )

# -------------------------------------------------------------------------
# 8. Combine and export
# -------------------------------------------------------------------------

figure_1 <- panel_a + panel_b +
  plot_layout(widths = c(1.15, 1)) +
  plot_annotation(
    caption = paste0(
      "ATAC-seq, assay for transposase-accessible chromatin sequencing; ",
      "H3K27ac, histone H3 lysine 27 acetylation; ",
      "PPA, fine-mapping posterior inclusion probability. ",
      n_not_evaluated, " of ", n_total,
      " total variants were not evaluated for regulatory overlap."
    ),
    theme = theme(
      plot.caption = element_text(
        size = 8,
        color = "grey30",
        hjust = 0
      )
    )
  )

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

ggsave(
  filename = file.path(
    figure_dir,
    "Figure1_regulatory_overlap_PPA.png"
  ),
  plot = figure_1,
  width = 11,
  height = 5.8,
  units = "in",
  dpi = 600,
  bg = "white"
)

ggsave(
  filename = file.path(
    figure_dir,
    "Figure1_regulatory_overlap_PPA.pdf"
  ),
  plot = figure_1,
  width = 11,
  height = 5.8,
  units = "in",
  bg = "white"
)

message(
  "\nFigure 1 saved to: ",
  normalizePath(figure_dir)
)
