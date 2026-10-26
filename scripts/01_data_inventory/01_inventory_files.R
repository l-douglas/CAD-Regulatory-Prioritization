
# 01_inventory_files.R
#
# Purpose:
#   Inventory files in the project's data directories.
#
# Inputs:
#   data/raw/
#   data/external/
#   data/interim/
#   data/processed/
#
# Output:
#   results/tables/data_inventory.csv
#
# This script only reads file metadata. It does not modify input files.

# 1. Identify the project root -------------------------------------------

project_root <- normalizePath(
  ".",
  winslash = "/",
  mustWork = TRUE
)

# 2. Define the directories to inspect -----------------------------------

data_directories <- c(
  "data/raw",
  "data/external",
  "data/interim",
  "data/processed"
)

# 3. Find files recursively ----------------------------------------------

inventory_list <- lapply(data_directories, function(directory) {

  directory_path <- file.path(project_root, directory)

  # Stop with a clear error if a required directory is missing.
  if (!dir.exists(directory_path)) {
    stop("Required directory does not exist: ", directory)
  }

  # Include files in subdirectories, but not the directory names themselves.
  file_paths <- list.files(
    path = directory_path,
    recursive = TRUE,
    full.names = TRUE,
    all.files = FALSE,
    include.dirs = FALSE
  )

  # Keep files only, excluding directories.
  file_paths <- file_paths[!dir.exists(file_paths)]

  # Return a correctly structured empty table when no files are found.
  if (length(file_paths) == 0) {
    return(NULL)
  }

  # Collect file metadata.
  file_info <- file.info(file_paths)

  # Convert paths to project-relative paths.
  relative_paths <- substring(
    normalizePath(file_paths, winslash = "/", mustWork = TRUE),
    nchar(project_root) + 2
  )

  # Extract file extensions, if present.
  extensions <- tools::file_ext(basename(file_paths))
  extensions[extensions == ""] <- NA_character_

  data.frame(
    data_directory = directory,
    relative_path = relative_paths,
    file_name = basename(file_paths),
    extension = extensions,
    size_bytes = file_info$size,
    modified_time = as.character(file_info$mtime),
    stringsAsFactors = FALSE
  )
})

# 4. Combine the results -------------------------------------------------

inventory <- do.call(rbind, inventory_list)

# Ensure the output always has the expected columns, even when empty.
if (is.null(inventory)) {
  inventory <- data.frame(
    data_directory = character(),
    relative_path = character(),
    file_name = character(),
    extension = character(),
    size_bytes = numeric(),
    modified_time = character(),
    stringsAsFactors = FALSE
  )
}

# Sort the inventory for easier inspection.
if (nrow(inventory) > 0) {
  inventory <- inventory[
    order(inventory$data_directory, inventory$relative_path),
  ]
  rownames(inventory) <- NULL
}

# 5. Write the inventory -------------------------------------------------

output_directory <- file.path(
  project_root,
  "results",
  "tables"
)

dir.create(
  output_directory,
  recursive = TRUE,
  showWarnings = FALSE
)

output_file <- file.path(
  output_directory,
  "data_inventory.csv"
)

write.csv(
  inventory,
  file = output_file,
  row.names = FALSE,
  na = ""
)

# 6. Report a short summary ----------------------------------------------

cat("Data inventory complete.\n")
cat("Project root:", project_root, "\n")
cat("Files found:", nrow(inventory), "\n")
cat("Inventory saved to:", output_file, "\n")

