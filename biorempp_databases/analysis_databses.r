#' =============================================================================
#' Title: Batch-merge KEGG Taxonomy Metadata with Framework Outputs → *_analysisDB.txt
#'
#' Objective
#' ---------
#' Join organism-level taxonomy/identity metadata from KEGG with multiple
#' framework result tables to produce analysis-ready, metadata-enriched TSVs.
#'
#' Data Model (Keys & Join)
#' ------------------------
#' - KEGG metadata table (one row per organism) provides:
#'     org_code, name, genus, superkingdom, major_group
#' - Framework outputs (many rows per sample) provide:
#'     sample and analysis columns (e.g., ko, genesymbol, genename, cpd, etc.)
#' - Join key: lowercase(trim(sample)) == lowercase(trim(org_code))
#'   The script constructs a normalized auxiliary key `.key` on both sides and
#'   performs an inner join (retain only intersecting samples).
#'
#' Inputs
#' ------
#' - KEGG taxonomy split (TSV):  "kegg_fungi_plants_bacteria_taxsplit.tsv"
#'     Expected columns: org_code, name, genus, superkingdom, major_group
#'     (If superkingdom/major_group are missing, tax_1/tax_2 are mapped.)
#' - Framework outputs (in "biorempp_databases/"):
#'     "BioRemPP_Results.txt"
#'     "HADEG_Results.txt"
#'     "KEGG_Results.txt"
#'     "ToxCSM.txt"
#'   Each result file may be semicolon- or tab-delimited. Column "sample" is required.
#'
#' Outputs
#' -------
#' - One enriched TSV per input results file, written to "biorempp_databases/":
#'     <BaseName>_analysisDB.txt
#'   Columns include KEGG metadata and all original analysis columns.
#'
#' Methods (Summary)
#' -----------------
#' 1) Load KEGG metadata; normalize/massage header names; map tax_1/tax_2 to
#'    superkingdom/major_group if necessary.
#' 2) For each framework result file:
#'    a. Detect delimiter (';' or '\t') and parse efficiently (fread if available).
#'    b. Normalize header names; assert presence of "sample".
#'    c. Build normalized join key `.key` on both KEGG(org_code) and result(sample).
#'    d. Inner-join and write the merged table as TSV (<BaseName>_analysisDB.txt).
#'
#' Quality & Robustness
#' --------------------
#' - BOM-stripping and case/whitespace normalization of headers.
#' - Delimiter auto-detection per file.
#' - Fails fast with informative messages when required columns are absent.
#'
#' Reproducibility Notes
#' ---------------------
#' - All outputs are UTF-8, tab-delimited; headers preserved.
#' - The join is case/whitespace-insensitive on the linking key, improving
#'   portability across environments that generate "sample" differently.
#'
#' Usage
#' -----
#' - Place the script alongside the KEGG TSV and the "biorempp_databases/" folder.
#' - Run in R. Enriched *_analysisDB.txt files will be produced in the same folder.
#'
#' =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
})

# ----------------------------- Configuration -----------------------------
# KEGG metadata file (taxonomy already split; preserves original 'taxonomy' upstream).
kegg_file <- "kegg_fungi_plants_bacteria_taxsplit.tsv"

# Results directory and the list of expected inputs.
out_dir   <- "biorempp_databases"
in_files  <- file.path(out_dir, c(
  "BioRemPP_Results.txt",
  "HADEG_Results.txt",
  "KEGG_Results.txt",
  "ToxCSM.txt"
))

# Ensure output directory exists.
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ------------------------------- Utilities -------------------------------
# Normalize header names: strip BOM, trim, tolower.
fix_names <- function(x) {
  x <- sub("^\ufeff", "", x)   # remove BOM if present
  trimws(tolower(x))
}

# Heuristically detect the field separator from the first non-empty line.
detect_sep <- function(path) {
  con <- file(path, open = "r", encoding = "UTF-8")
  on.exit(try(close(con), silent = TRUE), add = TRUE)
  line <- ""
  while (length(line) == 0 || !nzchar(trimws(line))) {
    line <- readLines(con, n = 1, warn = FALSE)
    if (length(line) == 0) break
  }
  if (length(line) == 0) return("\t")  # default fallback
  cnt_semicolon <- lengths(regmatches(line, gregexpr(";", line, fixed = TRUE)))
  cnt_tab       <- lengths(regmatches(line, gregexpr("\t", line, fixed = TRUE)))
  if (cnt_semicolon >= cnt_tab) ";" else "\t"
}

# Read table with detected separator; use data.table::fread if available.
read_table_any <- function(path) {
  sep <- detect_sep(path)
  if (requireNamespace("data.table", quietly = TRUE)) {
    dt <- data.table::fread(
      path, sep = sep, quote = "", na.strings = c("", "NA"),
      encoding = "UTF-8", showProgress = FALSE
    )
    as.data.frame(dt, stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    read.delim(
      path, header = TRUE, sep = sep, quote = "",
      stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = "UTF-8"
    )
  }
}

# ------------------------------ Load KEGG -------------------------------
# Read KEGG metadata once; normalize column names.
kegg_raw <- read.delim(
  kegg_file, header = TRUE, sep = "\t", quote = "",
  stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = "UTF-8"
)
names(kegg_raw) <- fix_names(names(kegg_raw))

# Map superkingdom/major_group from tax_1/tax_2 if they are missing.
if (!"superkingdom" %in% names(kegg_raw) && "tax_1" %in% names(kegg_raw)) {
  kegg_raw$superkingdom <- kegg_raw$tax_1
}
if (!"major_group" %in% names(kegg_raw) && "tax_2" %in% names(kegg_raw)) {
  kegg_raw$major_group <- kegg_raw$tax_2
}

# Validate required columns in KEGG metadata.
need_kegg <- c("org_code","name","genus","superkingdom","major_group")
miss_kegg <- setdiff(need_kegg, names(kegg_raw))
if (length(miss_kegg) > 0) {
  stop(
    "Missing KEGG columns: ", paste(miss_kegg, collapse = ", "),
    ". Ensure tax_1/tax_2 exist to map superkingdom/major_group if needed."
  )
}

# Keep only the required metadata columns and precompute the normalized join key.
kegg_df <- kegg_raw %>%
  transmute(
    org_code = trimws(org_code),
    name,
    genus,
    superkingdom,
    major_group
  ) %>%
  mutate(.key = tolower(trimws(org_code)))

message(sprintf("KEGG rows: %d | unique org_code: %d",
                nrow(kegg_df), length(unique(kegg_df$.key))))

# -------------------------- Process Results --------------------------
for (rf in in_files) {
  if (!file.exists(rf)) {
    message(">> Skipping (not found): ", rf)
    next
  }
  message("\n=== Processing: ", basename(rf), " ===")

  # Read result table with delimiter auto-detection.
  results_raw <- read_table_any(rf)
  names(results_raw) <- fix_names(names(results_raw))

  # Validate presence of the linking column 'sample'.
  if (!"sample" %in% names(results_raw)) {
    stop("Column 'sample' not found in ", basename(rf),
         ". Available: ", paste(names(results_raw), collapse = ", "))
  }

  # Build normalized join key from 'sample'.
  results_df <- results_raw %>%
    mutate(.key = tolower(trimws(sample)))

  message(sprintf("Results rows: %d | unique sample: %d",
                  nrow(results_df), length(unique(results_df$.key))))

  # Perform inner join on normalized key; suffixes prevent name collisions.
  merged_df <- kegg_df %>%
    inner_join(results_df, by = ".key", suffix = c(".kegg", ".analysis")) %>%
    select(-.key)

  message(sprintf("Merged rows (inner): %d", nrow(merged_df)))

  # Compose output filename: <Base>_analysisDB.txt
  base <- sub("\\.txt$", "", basename(rf), ignore.case = TRUE)
  out_file <- file.path(out_dir, paste0(base, "_analysisDB.txt"))

  # Write UTF-8, tab-delimited TSV with header.
  write.table(
    merged_df, file = out_file, sep = "\t",
    quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8"
  )
  message("Written: ", normalizePath(out_file))
}

message("\nDone.")
