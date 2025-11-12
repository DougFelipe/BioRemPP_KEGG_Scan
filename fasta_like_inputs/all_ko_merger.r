#' =============================================================================
#' Title: Concatenate FASTA-like KO Lists into a Single File
#'
#' Purpose
#' -------
#' Merge multiple FASTA-like text files—each containing KEGG Orthology (KO) IDs
#' grouped by organism code—into a single consolidated file suitable for
#' downstream indexing, searching, or batch analyses.
#'
#' Inputs
#' ------
#' - A directory containing one or more files that match the pattern:
#'     ^all_ko_.*\\.fasta\\.txt$
#'   Each file is expected to follow the FASTA-like format:
#'     >org_code
#'     K00031
#'     K00032
#'     ...
#'
#' Outputs
#' -------
#' - A single merged file written to the same directory:
#'     all_organisms_ko_merged.fasta.txt
#'
#' Methods (Summary)
#' -----------------
#' 1) Enumerate input files by regex pattern within a target directory.
#' 2) Read each file as UTF-8 lines, normalize CRLF to LF, and collapse
#'    consecutive empty lines to a single blank line (format hygiene).
#' 3) Append each cleaned file’s content to the output, guaranteeing a trailing
#'    newline between file blocks.
#' 4) Report the number of merged files, total lines written, and output path.
#'
#' Assumptions & Validation
#' ------------------------
#' - Files are plain text (UTF-8) and follow the specified header/value format.
#' - The pattern is sufficiently selective to target only KO FASTA-like files.
#' - Script stops early if no input files are found.
#'
#' Reproducibility Notes
#' ---------------------
#' - The read/write encoding is enforced as UTF-8.
#' - Line ending normalization (CRLF → LF) aids reproducible hashes/diffs.
#' - Empty-line collapsing ensures stable concatenation across platforms.
#'
#' Usage
#' -----
#' - Place this script in the project root (or adjust `dir_path` below).
#' - Ensure the directory `./fasta_like_inputs` contains the input files.
#' - Run the script in R. The merged file will be created in that directory.
#'
#' =============================================================================

# --------------------------- Configuration -----------------------------------
# Use forward slashes for portability (Windows/macOS/Linux).
dir_path <- "./fasta_like_inputs"

# Regular expression for input file names. Adjust if you need a different subset.
in_files <- list.files(
  dir_path,
  pattern = "^all_ko_.*\\.fasta\\.txt$",
  full.names = TRUE
)

# Fail fast if no candidate files were found.
stopifnot(length(in_files) > 0)

# Output file path (written alongside inputs).
out_file <- file.path(dir_path, "all_organisms_ko_merged.fasta.txt")

# If an old merged file exists, remove it to prevent stale content.
if (file.exists(out_file)) file.remove(out_file)

# ----------------------------- Concatenation ---------------------------------
total_lines <- 0L

for (f in in_files) {
  message("Reading: ", basename(f))

  # Read as UTF-8 lines without warnings on EOF newline.
  x <- readLines(f, warn = FALSE, encoding = "UTF-8")

  # Normalize Windows CRLF to LF for reproducible outputs across OSes.
  x <- gsub("\r", "", x, fixed = TRUE)

  # Collapse consecutive empty lines: keep single blank for readability.
  if (length(x)) {
    is_empty <- !nzchar(trimws(x))
    # keep FALSE for first element; then drop if both current and previous are empty
    keep <- !(is_empty & c(FALSE, head(is_empty, -1)))
    x <- x[keep]
  }

  # Append with a guaranteed newline after each file block.
  cat(paste0(x, collapse = "\n"), "\n", file = out_file, append = TRUE)
  total_lines <- total_lines + length(x)
}

# ------------------------------- Reporting -----------------------------------
message("Merged files: ", length(in_files))
message("Total lines written: ", total_lines)
message("Final file: ", normalizePath(out_file))

# --------------------------- (Optional) Session Info --------------------------
# For manuscripts or pipelines capturing environment provenance:
# sessionInfo()
