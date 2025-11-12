#' =============================================================================
#' Title: Convert KO Tables to FASTA-like Files Grouped by KEGG org_code
#'
#' Synopsis
#' --------
#' This script converts tidy KEGG Orthology (KO) tables (schema:
#' `org_code | gene | ko`) into **FASTA-like** text files grouped by
#' `org_code`, where each group is represented by a header line `>org_code`
#' followed by one KO identifier per line.
#'
#' Scientific Rationale
#' --------------------
#' Grouping KOs by organism enables downstream tasks such as:
#' (i) KO “presence/absence” matching, (ii) KO richness summaries,
#' and (iii) rapid scanning for pathway coverage per organism.
#' The FASTA-like layout is human-readable and interoperable with
#' many text-based pipelines.
#'
#' Inputs
#' ------
#' Tabular files with the **minimal schema**:
#' - `org_code` (character): KEGG organism code (e.g., "ath", "sce")
#' - `gene`     (character): full gene identifier (unused in export but validated)
#' - `ko`       (character): KO identifier (e.g., "K00844"), **without** the "ko:" prefix
#'
#' In this workflow we expect:
#' - `database_all_organisms_csv/all_ko_archaea.csv` (CSV)
#' - `database_all_organisms_csv/all_ko_plants.csv`  (CSV)
#' - `database_all_organisms_csv/all_ko_fungi.tsv`   (TSV)
#'
#' Outputs
#' -------
#' FASTA-like text files (UTF-8) mirroring input basenames:
#' - `database_all_organisms_csv/all_ko_archaea.fasta.txt`
#' - `database_all_organisms_csv/all_ko_plants.fasta.txt`
#' - `database_all_organisms_csv/all_ko_fungi.fasta.txt`
#'
#' FASTA-like Format
#' -----------------
#' >org_code
#' K00031
#' K00032
#' ...
#'
#' Methods (Summary)
#' -----------------
#' 1) Read each input (auto-detect CSV vs TSV by extension).
#' 2) Validate required columns (`org_code`, `gene`, `ko`).
#' 3) Trim and filter empty KOs.
#' 4) Group by `org_code`; **optionally sort** and **unique** KOs per organism.
#' 5) Write a FASTA-like file (one block per organism).
#'
#' Reproducibility & Design Notes
#' ------------------------------
#' - Character encoding is forced to UTF-8 on read/write.
#' - KOs are **unique** within each organism; when `sort_kos = TRUE`, KOs are
#'   exported in ascending order to guarantee deterministic diffs across runs.
#' - The function fails fast with explicit messages when required columns are missing.
#'
#' Session Info
#' ------------
#' Record your session details with `sessionInfo()` (not written here by default).
#'
#' =============================================================================

# ----------------------------- Main Function ---------------------------------

#' Convert a KO table to a FASTA-like file grouped by `org_code`.
#'
#' @param in_file  character. Path to an input table with columns
#'                 `org_code | gene | ko`. Format is **auto-detected** by file
#'                 extension: `.tsv`/`.tab`/`.txt` → tab-delimited; otherwise CSV.
#' @param out_file character. Path to the FASTA-like output file (UTF-8).
#' @param sort_kos logical. If `TRUE` (default), KOs are sorted ascending
#'                 within each `org_code` after `unique()`; if `FALSE`, the first
#'                 occurrence order is preserved.
#'
#' @return (invisibly) a named list of character vectors (`org_code` → KO vector).
#'         The side-effect is writing `out_file`.
#'
#' @examples
#' \dontrun{
#' process_ko_table_to_fasta("all_ko_plants.csv", "all_ko_plants.fasta.txt")
#' }
process_ko_table_to_fasta <- function(in_file, out_file, sort_kos = TRUE) {
  stopifnot(is.character(in_file), length(in_file) == 1L)
  stopifnot(is.character(out_file), length(out_file) == 1L)
  if (!file.exists(in_file)) stop("Input file not found: ", in_file)

  # ---- read: auto-detect CSV vs TSV by extension ---------------------------
  ext <- tolower(utils::tail(strsplit(in_file, "\\.")[[1]], 1))
  if (ext %in% c("tsv", "tab", "txt")) {
    df <- read.delim(in_file, header = TRUE, sep = "\t", quote = "",
                     stringsAsFactors = FALSE, check.names = FALSE,
                     fileEncoding = "UTF-8")
  } else {
    df <- read.csv(in_file, header = TRUE, stringsAsFactors = FALSE,
                   check.names = FALSE, fileEncoding = "UTF-8")
  }

  # ---- validate columns -----------------------------------------------------
  required_cols <- c("org_code", "gene", "ko")
  missing_cols  <- setdiff(required_cols, names(df))
  if (length(missing_cols) > 0) {
    stop(sprintf("Missing required column(s) in %s: %s",
                 in_file, paste(missing_cols, collapse = ", ")))
  }

  # ---- clean & group --------------------------------------------------------
  df$ko <- trimws(df$ko)
  df    <- df[!is.na(df$ko) & nzchar(df$ko), c("org_code", "ko")]

  # split returns a named list: org_code -> character vector of KO ids
  ko_by_org <- split(df$ko, df$org_code)
  if (sort_kos) {
    ko_by_org <- lapply(ko_by_org, function(v) sort(unique(v)))
  } else {
    ko_by_org <- lapply(ko_by_org, unique)  # preserve first-seen order
  }

  # ---- write FASTA-like (UTF-8) --------------------------------------------
  # Ensure parent dir exists (if any)
  out_dir <- dirname(out_file)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  con <- file(out_file, open = "w", encoding = "UTF-8")
  on.exit(try(close(con), silent = TRUE), add = TRUE)

  for (org in names(ko_by_org)) {
    writeLines(paste0(">", org), con = con)
    writeLines(ko_by_org[[org]], con = con)
  }

  message("Written: ", normalizePath(out_file))
  invisible(ko_by_org)
}

# ------------------------------ Workflow I/O ---------------------------------

# NOTE: Use forward slashes on Windows to avoid escaping headaches.
in_archaea  <- "database_all_organisms_csv/all_ko_archaea.csv"
out_archaea <- "database_all_organisms_csv/all_ko_archaea.fasta.txt"

in_plants   <- "database_all_organisms_csv/all_ko_plants.csv"
out_plants  <- "database_all_organisms_csv/all_ko_plants.fasta.txt"

in_fungi    <- "database_all_organisms_csv/all_ko_fungi.tsv"   # TSV
out_fungi   <- "database_all_organisms_csv/all_ko_fungi.fasta.txt"

# ------------------------------ Execution ------------------------------------
# Each call returns a named list (`org_code` → KO vector) invisibly.
archaea_map <- process_ko_table_to_fasta(in_archaea, out_archaea, sort_kos = TRUE)
plants_map  <- process_ko_table_to_fasta(in_plants,  out_plants,  sort_kos = TRUE)
fungi_map   <- process_ko_table_to_fasta(in_fungi,   out_fungi,   sort_kos = TRUE)

# ------------------------------ Verification (optional) ----------------------
# Quick integrity checks (uncomment for QA):
# stopifnot(length(archaea_map) > 0L || length(plants_map) > 0L || length(fungi_map) > 0L)
# utils::head(archaea_map[[1]])
# utils::head(plants_map[[1]])
# utils::head(fungi_map[[1]])

# ------------------------------ Reproducibility ------------------------------
# To capture environment details for manuscripts/reports:
# sessionInfo()
