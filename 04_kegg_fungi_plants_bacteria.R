#' =============================================================================
#' Title: KEGG Organisms — Taxonomy Split (tax_1/tax_2) with Preserved `taxonomy`
#'
#' Purpose
#' -------
#' Produce a curated KEGG organisms table for downstream analytics by:
#'  1) reading the canonical KEGG organisms dump,
#'  2) removing Animal/Protist entries,
#'  3) deriving `tax_1`/`tax_2` (renamed to `superkingdom`/`major_group`) from
#'     the original `taxonomy` string **without** altering the original
#'     `taxonomy` column,
#'  4) extracting `genus` and the **full** remainder as `species` from a
#'     parenthesis-stripped scientific name.
#'
#' Scientific Rationale
#' --------------------
#' For many microbiome/bioremediation workflows, downstream classification and
#' visualization operate at coarse levels (e.g., superkingdom and a secondary
#' “major group”). Splitting the taxonomy into two leading ranks while **keeping
#' the unmodified taxonomy** ensures traceability, and extracting genus/species
#' enables genus-level aggregations with species-level display where available
#' (e.g., *Citrus x clementina* — the entire remainder after the first token is
#' preserved as `species`, with any parentheses removed beforehand).
#'
#' Input
#' -----
#' - `kegg_organisms.tsv` (UTF-8, tab-delimited) with the standard KEGG columns:
#'     * `T_number`, `org_code`, `name`, `taxonomy`
#'
#' Output
#' ------
#' - `kegg_fungi_plants_bacteria_taxsplit.tsv` (UTF-8, tab-delimited) containing
#'   the original KEGG columns plus:
#'     * `superkingdom` (former `tax_1`), `major_group` (former `tax_2`),
#'     * `genus`, `species` (derived from `name` → `scientific_name`).
#'
#' Methods (Summary)
#' -----------------
#' 1) Load KEGG organisms (UTF-8).
#' 2) Remove rows whose `taxonomy` contains “Animals” or “Protists” (case-insensitive).
#' 3) Normalize separators in a temporary copy (`taxonomy_norm`) and `separate()`
#'    into the first two ranks: `tax_1`, `tax_2`; trim whitespace; drop deeper ranks.
#' 4) Remove residual “Protists” entries if they appear in `tax_2`.
#' 5) Build `scientific_name` from `name` by removing any “ ( … )” suffix, then:
#'      - `genus`   := first token,
#'      - `species` := **entire remainder** (tokens 2..n, merged as-is),
#'    preserving hybrid forms like “x clementina”; empty results become `NA`.
#' 6) Rename `tax_1` → `superkingdom`, `tax_2` → `major_group`, and save.
#'
#' Reproducibility Notes
#' ---------------------
#' - Encoding is enforced as UTF-8 on read/write.
#' - The original `taxonomy` string is **preserved** in the output.
#' - Filtering and splitting are whitespace- and case-robust.
#' - Removal counts are reported for provenance.
#'
#' =============================================================================

# ------------------------------- Libraries -----------------------------------
# install.packages(c("dplyr","tidyr"))  # uncomment if needed
library(dplyr)
library(tidyr)

# ------------------------------- I/O Paths -----------------------------------
in_file  <- "kegg_organisms.tsv"                    # adjust if necessary
out_file <- "kegg_fungi_plants_bacteria_taxsplit.tsv"

# ------------------------------- Read Input ----------------------------------
df <- read.delim(
  file = in_file,
  header = TRUE,
  sep = "\t",
  quote = "",
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8",
  check.names = FALSE
)

# Basic schema check (fail fast with a helpful message)
stopifnot(all(c("name","taxonomy") %in% names(df)))

# ------------------------- Filter Animals / Protists --------------------------
# Trim whitespace around taxonomy and flag exclusions (case-insensitive).
df <- df %>% mutate(taxonomy = trimws(taxonomy))

has_animals_taxonomy  <- grepl("\\bAnimals\\b",  df$taxonomy, ignore.case = TRUE)
has_protists_taxonomy <- grepl("\\bProtists\\b", df$taxonomy, ignore.case = TRUE)

removed_animals_taxonomy  <- sum(has_animals_taxonomy,  na.rm = TRUE)
removed_protists_taxonomy <- sum(has_protists_taxonomy, na.rm = TRUE)

# Keep only non-Animals and non-Protists
df_clean <- df[!(has_animals_taxonomy | has_protists_taxonomy), , drop = FALSE]

# ------------------------- Build tax_1 / tax_2 (preserve taxonomy) ------------
# We normalize a copy (`taxonomy_norm`) only to split cleanly by ';'
# while keeping the original `taxonomy` intact in the output.
df_clean <- df_clean %>%
  mutate(taxonomy_norm = gsub("\\s*;\\s*", ";", taxonomy)) %>%  # normalize spaces around ';'
  separate(
    col    = taxonomy_norm,
    into   = c("tax_1", "tax_2"),
    sep    = ";",
    fill   = "right",   # if only one level is present, tax_2 = NA
    extra  = "drop",    # discard any levels beyond the 2nd
    remove = TRUE       # remove only `taxonomy_norm` (keep original `taxonomy`)
  ) %>%
  mutate(
    tax_1 = trimws(tax_1),
    tax_2 = trimws(tax_2)
  )

# ------------------------- Remove leftover Protists in tax_2 ------------------
removed_protists_tax2 <- sum(grepl("\\bProtists\\b", df_clean$tax_2, ignore.case = TRUE), na.rm = TRUE)
df_clean <- df_clean[!grepl("\\bProtists\\b", df_clean$tax_2, ignore.case = TRUE), , drop = FALSE]

# -------------------- scientific_name → genus / species -----------------------
# scientific_name := `name` with anything from the first '(' to the end removed.
# Then split by the first whitespace: genus := token 1; species := the full remainder.
# This preserves hybrid forms and multi-token epithets (e.g., "x clementina ...").
df_clean <- df_clean %>%
  mutate(
    scientific_name = sub(" \\(.*$", "", name),  # drop parenthetical annotations
    scientific_name = trimws(scientific_name),
    .after = name
  ) %>%
  separate(
    col    = scientific_name,
    into   = c("genus", "species"),
    sep    = "\\s+",
    fill   = "right",
    extra  = "merge",   # merge all tokens after the first into `species`
    remove = TRUE
  ) %>%
  mutate(
    genus   = ifelse(genus   == "", NA_character_, genus),
    species = ifelse(species == "", NA_character_, species)
  )

# Final standardized taxonomy columns
df_clean <- dplyr::rename(df_clean, superkingdom = tax_1, major_group = tax_2)

# --------------------------------- Save ---------------------------------------
write.table(
  df_clean,
  file = out_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# ------------------------------- Report ---------------------------------------
message(sprintf("Removed via taxonomy (Animals):   %d", removed_animals_taxonomy))
message(sprintf("Removed via taxonomy (Protists):  %d", removed_protists_taxonomy))
message(sprintf("Removed via tax_2   (Protists):   %d", removed_protists_tax2))
message(sprintf("Final rows:                      %d", nrow(df_clean)))
message(sprintf("Saved to: %s", normalizePath(out_file)))

# -------------------------- (Optional) Session Info ---------------------------
# For full reproducibility in manuscripts, consider capturing:
# sessionInfo()
