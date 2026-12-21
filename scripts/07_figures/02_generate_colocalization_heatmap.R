# ============================================================
# 02_generate_colocalization_heatmap.R
#
# Generate a two-panel heatmap of PP.H3 and PP.H4 across the
# focused colocalization prior-sensitivity analyses.
#
# Input:
#   results/tables/focused_coloc_prior_sensitivity.tsv
#
# Outputs:
#   results/figures/Figure2_colocalization_heatmap.png
#   results/figures/Figure2_colocalization_heatmap.pdf
#
# Run from the project root.
# ============================================================


# 1. SETUP ----------------------------------------------------

required_packages <- c("data.table", "ggplot2", "viridis")

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  stop(
    "Install the following required packages before running this script: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

library(data.table)
library(ggplot2)


# 2. DEFINE PATHS AND READ INPUT ------------------------------

project_root <- getwd()

input_file <- file.path(
  project_root,
  "results", "tables", "focused_coloc_prior_sensitivity.tsv"
)

figure_dir <- file.path(
  project_root,
  "results", "figures"
)

if (!file.exists(input_file)) {
  stop(
    "Input file not found: ", input_file,
    "\nRun this script from the project root or update project_root.",
    call. = FALSE
  )
}

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

coloc_data <- fread(input_file)


# 3. VALIDATE INPUT -------------------------------------------

required_columns <- c(
  "candidate", "region_id", "p12", "PP.H3.abf", "PP.H4.abf"
)

missing_columns <- setdiff(required_columns, names(coloc_data))

if (length(missing_columns) > 0) {
  stop(
    "The input file is missing required columns: ",
    paste(missing_columns, collapse = ", "),
    call. = FALSE
  )
}

# Confirm that the expected focused analysis is present.
expected_candidates <- c(
  "FGD6",
  "FHL3",
  "LIPA",
  "AC012568.1",
  "AC016355.1",
  "AC020908.3",
  "HLA-C"
)

expected_p12 <- c(1e-6, 1e-5, 5e-5)

if (nrow(coloc_data) != 21L) {
  stop(
    "Expected 21 rows (7 candidates x 3 priors), but found ",
    nrow(coloc_data), ".",
    call. = FALSE
  )
}

if (!setequal(unique(coloc_data$candidate), expected_candidates)) {
  stop(
    "Candidate names in the input do not match the expected seven candidates.",
    call. = FALSE
  )
}

if (!setequal(unique(coloc_data$p12), expected_p12)) {
  stop(
    "The p12 values do not match the expected sensitivity settings.",
    call. = FALSE
  )
}

if (anyDuplicated(coloc_data[, .(candidate, p12)]) > 0L) {
  stop(
    "Duplicate candidate/p12 combinations detected.",
    call. = FALSE
  )
}

if (anyNA(coloc_data[, .(PP.H3.abf, PP.H4.abf)]) ||
    any(!is.finite(unlist(coloc_data[, .(PP.H3.abf, PP.H4.abf)])))) {
  stop(
    "Missing or non-finite PP.H3 / PP.H4 values detected.",
    call. = FALSE
  )
}

if (any(unlist(coloc_data[, .(PP.H3.abf, PP.H4.abf)]) < 0) ||
    any(unlist(coloc_data[, .(PP.H3.abf, PP.H4.abf)]) > 1)) {
  stop(
    "Posterior probabilities must fall between 0 and 1.",
    call. = FALSE
  )
}


# 4. PREPARE HEATMAP DATA -------------------------------------

candidate_order <- c(
  "FGD6",
  "FHL3",
  "LIPA",
  "AC012568.1",
  "AC016355.1",
  "AC020908.3",
  "HLA-C"
)

# Retain the exploratory designation, if supplied in the input.
candidate_labels <- data.table(
  candidate = candidate_order,
  candidate_label = candidate_order
)

if ("analysis_role" %in% names(coloc_data)) {
  exploratory_candidates <- unique(
    coloc_data[
      tolower(analysis_role) == "exploratory",
      candidate
    ]
  )
  
  candidate_labels[
    candidate %chin% exploratory_candidates,
    candidate_label := paste0(candidate, " (exploratory)")
  ]
}

p12_order <- c(1e-6, 1e-5, 5e-5)

p12_labels <- c(
  "1 × 10⁻⁶",
  "1 × 10⁻⁵",
  "5 × 10⁻⁵"
)

coloc_data[, candidate := factor(candidate, levels = rev(candidate_order))]

candidate_labels[, candidate := factor(
  candidate,
  levels = rev(candidate_order)
)]

coloc_data <- merge(
  coloc_data,
  candidate_labels,
  by = "candidate",
  all.x = TRUE,
  sort = FALSE
)

# Convert to long format for faceted plotting.
heatmap_data <- melt(
  coloc_data,
  id.vars = c("candidate", "candidate_label", "p12"),
  measure.vars = c("PP.H3.abf", "PP.H4.abf"),
  variable.name = "hypothesis",
  value.name = "posterior_probability"
)

heatmap_data[, hypothesis := factor(
  hypothesis,
  levels = c("PP.H3.abf", "PP.H4.abf"),
  labels = c(
    "H3: distinct causal variants",
    "H4: shared causal variant"
  )
)]

heatmap_data[, p12_label := factor(
  p12,
  levels = p12_order,
  labels = p12_labels
)]

# Use a consistent row order and keep the exploratory candidate marked.
heatmap_data[, candidate_label := factor(
  candidate_label,
  levels = rev(candidate_labels$candidate_label)
)]


# 5. CONSTRUCT HEATMAP ----------------------------------------

heatmap_plot <- ggplot(
  heatmap_data,
  aes(
    x = p12_label,
    y = candidate_label,
    fill = posterior_probability
  )
) +
  geom_tile(
    color = "white",
    linewidth = 0.8
  ) +
  geom_text(
    aes(label = sprintf("%.3f", posterior_probability)),
    size = 3.4,
    color = "black"
  ) +
  facet_wrap(
    ~ hypothesis,
    nrow = 1
  ) +
  scale_fill_viridis_c(
    option = "C",
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2),
    name = "Posterior\nprobability"
  ) +
  scale_x_discrete(
    name = expression("Shared-association prior (" * p[12] * ")")
  ) +
  scale_y_discrete(
    name = NULL,
    drop = FALSE
  ) +
  labs(
    title = "Focused GWAS/eQTL colocalization prior sensitivity",
    subtitle = paste(
      "Posterior support for distinct (H3) and shared (H4)",
      "causal-variant hypotheses across three p12 settings"
    )
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 15,
      hjust = 0
    ),
    plot.subtitle = element_text(
      size = 10,
      color = "grey30"
    ),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    axis.text.x = element_text(
      size = 9,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 9,
      color = "black"
    ),
    axis.title.x = element_text(
      size = 10,
      margin = margin(t = 8)
    ),
    panel.grid = element_blank(),
    panel.spacing = grid::unit(1.2, "lines"),
    legend.position = "right",
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    plot.margin = margin(12, 12, 12, 12)
  )


# 6. SAVE FIGURES ---------------------------------------------

png_file <- file.path(
  figure_dir,
  "Figure2_colocalization_heatmap.png"
)

pdf_file <- file.path(
  figure_dir,
  "Figure2_colocalization_heatmap.pdf"
)

ggsave(
  filename = png_file,
  plot = heatmap_plot,
  width = 11,
  height = 6.5,
  units = "in",
  dpi = 300,
  bg = "white"
)

ggsave(
  filename = pdf_file,
  plot = heatmap_plot,
  width = 11,
  height = 6.5,
  units = "in",
  bg = "white"
)


# 7. REPORT OUTPUT --------------------------------------------

cat("\nColocalization heatmap generated successfully.\n")
cat("Input rows:", nrow(coloc_data), "\n")
cat("Candidates:", uniqueN(coloc_data$candidate), "\n")
cat("Prior settings:", paste(format(p12_order, scientific = TRUE), collapse = ", "), "\n")
cat("PNG:", png_file, "\n")
cat("PDF:", pdf_file, "\n")

print(heatmap_plot)
