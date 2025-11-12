#' =============================================================================
#' Title: KEGG Organisms — Taxonomy-Based Subsets (Preserve Original Columns)
#'
#' Objective
#' ---------
#' Create organism subsets from the official KEGG organisms table based on
#' taxonomy keywords (Fungi, Plants, Bacteria, Archaea, and optional Prokaryotes),
#' while **strictly preserving the original KEGG schema**:
#'   - `T_number`, `org_code`, `name`, `taxonomy`
#'
#' Inputs
#' ------
#' - In-memory data frame `kegg_df` containing **exactly** the original KEGG
#'   columns: `T_number`, `org_code`, `name`, `taxonomy`.
#'   (e.g., produced by reading `https://rest.kegg.jp/list/organism`)
#'
#' Outputs
#' -------
#' - `kegg_fungi.{csv,tsv}`
#' - `kegg_plants.{csv,tsv}`
#' - `kegg_bacteria.{csv,tsv}`
#' - `kegg_archaea.{csv,tsv}`
#' - (Optional) `kegg_prokaryotes.{csv,tsv}`  # union of Bacteria OR Archaea
#'
#' Methods (Summary)
#' -----------------
#' 1) Validate presence and schema of `kegg_df`.
#' 2) Define taxonomy patterns (case-sensitive) that match KEGG `taxonomy`.
#' 3) For each target group, subset rows whose `taxonomy` matches the pattern
#'    and **write only the original columns** to CSV/TSV.
#' 4) Log a compact summary of produced subset sizes.
#'
#' Reproducibility Notes
#' ---------------------
#' - The script does not introduce derived columns, ensuring downstream
#'   compatibility with KEGG-like schemas.
#' - Matching is case-sensitive and uses KEGG’s canonical capitalization.
#' - All files are written in UTF-8 encoding.
#'
#' Usage
#' -----
#' - Ensure `kegg_df` exists in the current R session with the expected columns.
#' - Source this script; the subset files will be created in the working directory.
#'
#' Minimal Example
#' ---------------
#' kegg_df <- read.delim(
#'   "https://rest.kegg.jp/list/organism", header = FALSE, sep = "\t", quote = "",
#'   stringsAsFactors = FALSE, fileEncoding = "UTF-8",
#'   col.names = c("T_number", "org_code", "name", "taxonomy")
#' )
#' source("this_script.R")
#'
#' =============================================================================

# ------------------------------ Preconditions --------------------------------
stopifnot(exists("kegg_df"))
original_cols <- c("T_number", "org_code", "name", "taxonomy")
stopifnot(all(original_cols %in% names(kegg_df)))

# ------------------------------ Patterns -------------------------------------
# Case-sensitive patterns as provided by KEGG taxonomy strings.
patterns <- list(
  Fungi       = "Fungi",
  Plants      = "Plants",
  Bacteria    = "Bacteria",
  Archaea     = "Archaea",
  Prokaryotes = "Bacteria|Archaea"  # union (optional)
)

# ------------------------------ Helper: Save Subset ---------------------------
#' @param df        Data frame with KEGG schema.
#' @param pattern   Regular expression to match within `taxonomy`.
#' @param tag       File tag (e.g., "Fungi", "Plants", "Bacteria", "Archaea").
#' @param save_tsv  Logical; write TSV if TRUE.
#' @param save_csv  Logical; write CSV if TRUE.
#' @return          Invisibly returns the subset data frame (original columns only).
save_subset <- function(df, pattern, tag, save_tsv = TRUE, save_csv = TRUE) {
  subdf <- df[grepl(pattern, df$taxonomy, perl = TRUE), original_cols, drop = FALSE]

  out_csv <- paste0("kegg_", tolower(tag), ".csv")
  out_tsv <- paste0("kegg_", tolower(tag), ".tsv")

  if (isTRUE(save_csv)) {
    write.csv(subdf, out_csv, row.names = FALSE, fileEncoding = "UTF-8", na = "")
  }
  if (isTRUE(save_tsv)) {
    write.table(subdf, out_tsv, sep = "\t", quote = FALSE,
                row.names = FALSE, fileEncoding = "UTF-8")
  }

  message(sprintf("Saved: %-22s | rows: %d", paste0("kegg_", tolower(tag)), nrow(subdf)))
  invisible(subdf)
}

# ------------------------------ Generate Subsets ------------------------------
subset_list <- list()
for (nm in c("Fungi", "Plants", "Bacteria", "Archaea")) {
  subset_list[[nm]] <- save_subset(kegg_df, patterns[[nm]], nm)
}

# Optional: union of Bacteria OR Archaea
subset_list[["Prokaryotes"]] <- save_subset(kegg_df, patterns[["Prokaryotes"]], "Prokaryotes")

# ------------------------------ Summary --------------------------------------
sizes <- vapply(subset_list, nrow, integer(1))
print(data.frame(subset = names(sizes), n_rows = sizes), row.names = FALSE)

# ------------------------------ Inline QC (optional) -------------------------
# str(subset_list$Fungi)
# head(subset_list$Plants, 5)
# lapply(subset_list, function(x) unique(x$taxonomy))  # inspect taxonomy strings
