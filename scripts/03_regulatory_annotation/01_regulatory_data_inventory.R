# ============================================================
# Script: 01_regulatory_data_inventory.R
# Project: CAD Regulatory Variant Prioritization
#
# Purpose:
# Inventory locally available regulatory datasets and
# supporting reference resources.
#
# Inputs:
#   data/raw/regulatory/
#   data/external/
#   data/interim/regulatory/
#
# Output:
#   results/tables/regulatory_file_inventory.csv
#
# ============================================================


# 1. SETUP ----------------------------------------------------

input_directories <- c(
  file.path("data", "raw", "regulatory"),
  file.path("data", "external"),
  file.path("data", "interim", "regulatory")
)

output_directory <- file.path("results", "tables")

dir.create(
  output_directory,
  recursive = TRUE,
  showWarnings = FALSE
)


# 2. DISCOVER FILES -------------------------------------------

existing_directories <- input_directories[
  dir.exists(input_directories)
]

files <- unlist(
  lapply(
    existing_directories,
    function(directory) {
      list.files(
        directory,
        recursive = TRUE,
        full.names = TRUE,
        all.files = FALSE
      )
    }
  ),
  use.names = FALSE
)

files <- files[file.exists(files) & !dir.exists(files)]

message("Files discovered: ", length(files))


# 3. EXTRACT FILE METADATA ------------------------------------

if (length(files) > 0) {
  
  file_metadata <- file.info(files)
  
  inventory <- data.frame(
    File_path = files,
    File_name = basename(files),
    Size_bytes = file_metadata$size,
    Size_MB = round(
      file_metadata$size / (1024^2),
      3
    ),
    Last_modified = as.character(file_metadata$mtime),
    stringsAsFactors = FALSE
  )
  
} else {
  
  inventory <- data.frame(
    File_path = character(),
    File_name = character(),
    Size_bytes = numeric(),
    Size_MB = numeric(),
    Last_modified = character(),
    stringsAsFactors = FALSE
  )
  
}


# 4. ASSIGN DATASET CATEGORIES --------------------------------

inventory$Dataset_category <- rep(
  NA_character_,
  nrow(inventory)
)

if (nrow(inventory) > 0) {
  
  inventory$Dataset_category[
    grepl("telohaec_atac", inventory$File_path)
  ] <- "TeloHAEC ATAC-seq"
  
  inventory$Dataset_category[
    grepl("telohaec_h3k27ac", inventory$File_path)
  ] <- "TeloHAEC H3K27ac"
  
  inventory$Dataset_category[
    grepl("encode_screen", inventory$File_path)
  ] <- "ENCODE SCREEN"
  
  inventory$Dataset_category[
    grepl("telohaec_abc", inventory$File_path)
  ] <- "TeloHAEC ABC predictions"
  
  inventory$Dataset_category[
    grepl("coronary_eqtl", inventory$File_path)
  ] <- "Coronary artery eQTL"
  
  inventory$Dataset_category[
    grepl("reference_genomes", inventory$File_path)
  ] <- "Reference genome"
  
  inventory$Dataset_category[
    grepl("annotation_resources", inventory$File_path)
  ] <- "Annotation resource"
  
}


# 5. QUALITY CONTROL ------------------------------------------

message("Total files: ", nrow(inventory))

if (nrow(inventory) > 0) {
  
  print(
    table(
      inventory$Dataset_category,
      useNA = "ifany"
    )
  )
  
} else {
  
  message("No regulatory or reference files found.")
}


# 6. EXPORT INVENTORY -----------------------------------------

output_file <- file.path(
  output_directory,
  "regulatory_file_inventory.csv"
)

write.csv(
  inventory,
  output_file,
  row.names = FALSE,
  na = ""
)

message("Inventory saved to: ", output_file)