#' =============================================================================
#' Title: Post-process KEGG Bacteria Batches (TSV) into FASTA-like Input
#'
#' Purpose
#' -------
#' Consolidate multiple per-batch KEGG “link/ko” retrievals for Bacteria into a
#' single FASTA-like file suitable for downstream workflows (e.g., KO presence
#' scanning per organism).
#'
#' Input
#' -----
#' - Directory `bacteria_batches/` containing batch TSV files named:
#'     `batch_0001.tsv`, `batch_0002.tsv`, ...
#'   Each TSV must contain the columns:
#'     * org_code (character) — KEGG organism code (e.g., "eco")
#'     * gene     (character) — full gene entry (e.g., "eco:b0002")
#'     * ko       (character) — KO identifier WITHOUT the "ko:" prefix (e.g., "K00844")
#'
#' Output
#' ------
#' - Directory `fasta_like_inputs/` (created if absent)
#' - File `fasta_like_inputs/all_ko_bacteria.fasta.txt` with FASTA-like blocks:
#'     >org_code
#'     K00031
#'     K00032
#'     ...
#'
#' Methods (Summary)
#' -----------------
#' 1) Enumerate `batch_*.tsv` files under `bacteria_batches/`.
#' 2) Read each TSV with strict column classes; validate required columns.
#' 3) Trim and filter empty KO values; keep only (org_code, ko).
#' 4) Row-bind all batches; drop duplicates by (org_code, ko).
#' 5) Group KOs by org_code; sort and write in FASTA-like format.
#'
#' Assumptions & Guarantees
#' ------------------------
#' - Input TSVs are UTF-8 and tab-delimited with headers.
#' - The script fails fast if no batch TSVs are found or if required columns
#'   are missing in any batch.
#' - Output is UTF-8; existing output file is replaced.
#'
#' Reproducibility Notes
#' ---------------------
#' - No randomness; deterministic after file system order is resolved by `list.files`.
#' - Sorting of KO entries per organism ensures stable output across runs.
#'
#' Usage
#' -----
#' - Place this script in the project root (or adjust paths below).
#' - Ensure `bacteria_batches/` contains valid batch TSVs.
#' - Run in R; inspect the resulting `fasta_like_inputs/all_ko_bacteria.fasta.txt`.
#' =============================================================================

options(stringsAsFactors = FALSE)

# ---------------------- Configuration ---------------------------------------
INPUT_DIR  <- "bacteria_batches"
OUTPUT_DIR <- "fasta_like_inputs"
OUTPUT_FN  <- file.path(OUTPUT_DIR, "all_ko_bacteria.fasta.txt")

# Create output directory if needed
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ---------------------- Collect batch TSV files ------------------------------
batch_files <- list.files(
  INPUT_DIR,
  pattern = "^batch_[0-9]{4}\\.tsv$",
  full.names = TRUE
)

if (length(batch_files) == 0) {
  stop("No TSV files found under '", INPUT_DIR,
       "'. Expected names like: batch_0001.tsv, batch_0002.tsv, ...")
}

message("Found ", length(batch_files), " batch TSV file(s).")

# ---------------------- Reader ------------------------------------------------
# Strict TSV reader with explicit classes and UTF-8 handling
read_batch_tsv <- function(path) {
  read.delim(
    file = path,
    header = TRUE,
    sep = "\t",
    quote = "",
    check.names = FALSE,
    fileEncoding = "UTF-8",
    colClasses = c(org_code = "character", gene = "character", ko = "character")
  )
}

# ---------------------- Load & combine ---------------------------------------
acc_list <- vector("list", length(batch_files))

for (i in seq_along(batch_files)) {
  f <- batch_files[i]
  message(sprintf("[%d/%d] Reading %s", i, length(batch_files), basename(f)))
  df <- read_batch_tsv(f)

  # Validate required columns
  required_cols <- c("org_code", "gene", "ko")
  miss <- setdiff(required_cols, names(df))
  if (length(miss) > 0) {
    stop("Missing column(s) in ", basename(f), ": ", paste(miss, collapse = ", "))
  }

  # Basic cleanup: trim KO, drop empties; keep only (org_code, ko)
  df$ko <- trimws(df$ko)
  df <- df[!is.na(df$ko) & nzchar(df$ko), required_cols]
  acc_list[[i]] <- df
}

combined <- do.call(rbind, acc_list)

# If nothing valid remains, produce an empty file and exit gracefully
if (is.null(combined) || nrow(combined) == 0) {
  warning("No valid rows found across batches. Creating an empty FASTA-like file.")
  file.create(OUTPUT_FN)
  quit(save = "no")
}

# Drop duplicates by (org_code, ko); keep only the two columns used downstream
combined <- combined[!duplicated(combined[c("org_code", "ko")]), c("org_code", "ko")]

# ---------------------- Group & write FASTA-like -----------------------------
# Split KOs by organism; sort unique KOs per organism for stable output
ko_by_org <- split(combined$ko, combined$org_code)
ko_by_org <- lapply(ko_by_org, function(v) sort(unique(v)))

# Reset output file if it exists (avoid residual content from previous runs)
if (file.exists(OUTPUT_FN)) file.remove(OUTPUT_FN)

# Write in FASTA-like format:
# >org_code
# KXXXXX
# KYYYYY
for (org in names(ko_by_org)) {
  cat(">", org, "\n", file = OUTPUT_FN, append = TRUE, sep = "")
  cat(paste0(ko_by_org[[org]], collapse = "\n"), "\n",
      file = OUTPUT_FN, append = TRUE, sep = "")
}

message("FASTA-like saved to: ", normalizePath(OUTPUT_FN))
message("Organisms written: ", length(ko_by_org))
