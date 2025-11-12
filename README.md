# BioRemPP Database Construction Pipeline

## Overview

This repository contains the complete data acquisition and processing pipeline for constructing the **BioRemPP (Bioremediation Potential Profile)** analysis databases of plants, fungi, bacteria, and archaea (Release 116.0+/11-11, Nov 25). 

This workflow automatically retrieves KEGG organism and orthology data, applies bioremediation-specific analytical framework (BioRemPP), and outputs integrated, metadata-enriched databases suitable for downstream analysis and publication.

---

## Context

BioRemPP is a command-line bioinformatics toolkit for end-to-end assessment of bioremediation potential from genomic data. It supports systematic multi-omics workflows that profile and quantify biotechnological capabilities relevant to environmental remediation. 

## Pipeline Architecture

The data processing pipeline follows a **seven-phase sequential workflow**, each phase building upon the outputs of the previous one:

```
Phase 1: KEGG Core Data Acquisition
    ↓
Phase 2: Taxonomy-Based Organism Filtering  
    ↓
Phase 3: Taxonomy Enrichment & Metadata Extraction
    ↓
Phase 4: KO Link Retrieval (Per-Taxonomy Parallel)
    ↓
Phase 5: Data Format Transformation
    ↓
Phase 6: FASTA-like Consolidation
    ↓
Phase 7: Analytical Database Integration
```

---

## Detailed Pipeline Workflow

### **Phase 1: KEGG Core Data Acquisition**

**Objective:** Retrieve canonical KEGG organism catalog and orthology (KO) definitions from official REST API endpoints.

#### Scripts:
1. **`01_kegg_list_organism.r`**
   - **Endpoint:** `https://rest.kegg.jp/list/organism`
   - **Output:** `kegg_organisms.tsv`
   - **Schema:** `T_number | org_code | name | taxonomy`
   - **Description:** Downloads the complete KEGG organism list (all domains of life) with official taxonomy annotations. No derived columns are added to preserve canonical KEGG schema.
   - **Technical Notes:**
     - UTF-8 encoding enforced
     - Tab-delimited TSV format
     - No row names or quotes
     - Optional CSV export (`kegg_organisms.csv`)

2. **`02_kegg_list_ko.r`**
   - **Endpoint:** `https://rest.kegg.jp/list/ko`
   - **Output:** `kegg_ko_list.tsv`
   - **Schema:** `entry | definition`
   - **Description:** Retrieves the complete KEGG Orthology catalog with functional annotations. Each KO entry (e.g., "ko:K00001") is preserved with its textual definition.
   - **Technical Notes:**
     - 2-column format maintained
     - UTF-8, tab-delimited
     - Optional CSV export (`kegg_ko_list.csv`)

**Validation:**
- Column presence checks with fail-fast error handling
- Row/column count reporting for provenance
- No transformation of KEGG canonical data

---

### **Phase 2: Taxonomy-Based Organism Filtering**

**Objective:** Create taxonomically stratified organism subsets relevant to bioremediation research (Fungi, Plants, Bacteria, Archaea).

#### Script:
**`03_kegg_list_organism_ko.r`**

**Input:** `kegg_organisms.tsv` (from Phase 1)

**Outputs:**
- `kegg_fungi.tsv` / `kegg_fungi.csv`
- `kegg_plants.tsv` / `kegg_plants.csv`
- `kegg_bacteria.tsv` / `kegg_bacteria.csv`
- `kegg_archaea.tsv` / `kegg_archaea.csv`
- `kegg_prokaryotes.tsv` / `kegg_prokaryotes.csv` *(optional; union of Bacteria + Archaea)*

**Filtering Criteria:**
- **Fungi:** `grepl("Fungi", taxonomy)`
- **Plants:** `grepl("Plants", taxonomy)`
- **Bacteria:** `grepl("Bacteria", taxonomy)`
- **Archaea:** `grepl("Archaea", taxonomy)`

**Schema Preservation:**
- All outputs maintain the original 4-column KEGG schema: `T_number | org_code | name | taxonomy`
- No derived columns added at this stage
- Case-sensitive pattern matching using KEGG canonical capitalization

**Technical Notes:**
- UTF-8 encoding
- Both TSV and CSV exports for downstream compatibility
- Row counts logged per subset

---

### **Phase 3: Taxonomy Enrichment & Metadata Extraction**

**Objective:** Enhance organism metadata with hierarchical taxonomy fields and extracted genus/species information for analytical workflows.

#### Script:
**`04_kegg_fungi_plants_bacteria.R`**

**Input:** `kegg_organisms.tsv`

**Output:** `kegg_fungi_plants_bacteria_taxsplit.tsv`

**Exclusions:**
- Animals (pattern: `\bAnimals\b`, case-insensitive)
- Protists (pattern: `\bProtists\b`, removed from both `taxonomy` and secondary taxonomy levels)

**Derived Fields:**

1. **Taxonomy Splitting:**
   - `superkingdom` *(formerly `tax_1`)*: First level of semicolon-delimited taxonomy (e.g., "Eukaryotes", "Bacteria")
   - `major_group` *(formerly `tax_2`)*: Second taxonomy level (e.g., "Fungi", "Proteobacteria")
   - Original `taxonomy` field **preserved** for traceability

2. **Scientific Name Parsing:**
   - `scientific_name`: Derived from `name` by removing parenthetical annotations `( ... )`
   - `genus`: First whitespace-delimited token (e.g., "Citrus")
   - `species`: **Full remainder** after genus, preserving hybrid notation (e.g., "x clementina")

**Final Schema:**
```
T_number | org_code | name | taxonomy | superkingdom | major_group | genus | species
```

**Technical Notes:**
- Requires `dplyr` and `tidyr` packages
- Whitespace normalization via `trimws()`
- UTF-8 tab-delimited output
- Removal counts logged for provenance

---

### **Phase 4: KO Link Retrieval (Per-Taxonomy Parallel)**

**Objective:** For each organism, retrieve gene-to-KO mappings from KEGG REST API to build comprehensive orthology profiles.

#### Directory: `kegg_link_organisms/`

**Common Technical Features:**
- **Endpoint Pattern:** `https://rest.kegg.jp/link/ko/{org_code}`
- **Response Format:** Two-column TSV (`<org:gene>\tko:<KXXXXX>`)
- **Retry Policy:** 3 attempts per organism with 1-second backoff
- **Rate Limiting:** 0.4-0.5 second delay between requests (KEGG server courtesy)
- **Network Timeout:** 180-300 seconds
- **UTF-8 Encoding:** All I/O operations

**Output Schema (uniform across all taxonomic groups):**
```
org_code | gene | ko
```
Where:
- `org_code`: KEGG organism code (e.g., "eco", "sce", "ath")
- `gene`: Full gene identifier with organism prefix (e.g., "eco:b0001")
- `ko`: KO identifier **WITHOUT** `ko:` prefix (e.g., "K00001")

---

#### 4.1 **Archaea** — `kegg_link_archea.r`

**Input:** `kegg_archaea.tsv`

**Outputs:**
- `all_ko_archaea.tsv` (primary)
- `all_ko_archaea.csv` (secondary)

**Processing:**
- Single-pass retrieval for all Archaea organisms
- Failures logged but non-blocking (empty dataframe for failed organisms)
- Final row count reported

---

#### 4.2 **Plants** — `kegg_link_plants.r`

**Input:** `kegg_plants.tsv`

**Outputs:**
- `all_ko_plants.tsv` (primary)
- `all_ko_plants.csv` (secondary)

**Processing:**
- Single-pass retrieval
- 0.5-second inter-request delay
- Fallback support for in-memory `kegg_df` if TSV/CSV absent

---

#### 4.3 **Fungi** — `kegg_link_fungi.r`

**Input:** `kegg_fungi.tsv`

**Output Directory:** `fungi_ko_export/`

**Outputs:**
- `fungi_ko_export/all_ko_fungi.tsv`
- `fungi_ko_export/all_ko_fungi_failures.log` (append-only timestamped log)

**Processing:**
- Single-pass with robust failure logging
- Timestamped failure records: `[YYYY-MM-DD HH:MM:SS] FAIL <org_code> — <reason>`
- Output folder recreated on each run (ensures only target files present)

---

#### 4.4 **Bacteria** — `kegg_link_bacterias.r` *(Batched Processing)*

**Input:** `kegg_bacteria.tsv`

**Output Directory:** `bacteria_batches/`

**Configuration:**
- **Batch Size:** 200 organisms per batch
- **Timeout:** 300 seconds
- **Inter-request Delay:** 0.4 seconds

**Outputs:**
- Per-batch data: `batch_0001.tsv`, `batch_0001.csv`, `batch_0002.*`, ...
- Per-batch failures: `batch_0001_failures.tsv`, ...
- Master failure log: `failures_master.log` (append-only)

**Failure Schema:**
```
timestamp | batch | org_code | reason
```

**Checkpointing:**
- If a batch TSV file already exists, that batch is **skipped** (enables resumption after interruptions)

**Processing:**
- Organisms sorted and divided into contiguous batches
- Each batch saved independently (TSV + CSV)
- Failures logged both per-batch (TSV) and in master log (append-only)

**Post-Processing:** `bacteria_batches/post_processing.r`
- **Input:** All `batch_*.tsv` files
- **Output:** `fasta_like_inputs/all_ko_bacteria.fasta.txt`
- **Process:**
  1. Read all batch TSVs with strict column validation
  2. Concatenate and deduplicate by `(org_code, ko)`
  3. Group KOs by organism
  4. Sort KOs alphabetically per organism
  5. Write FASTA-like format (see Phase 5)

---

### **Phase 5: Data Format Transformation**

**Objective:** Convert tabular KO data into FASTA-like text files optimized for presence/absence matching and pathway coverage analysis.

#### Script: `05_file_formatter.r`

**Inputs:**
- `fasta_like_inputs/bacteria_batches.txt`
- `database_all_organisms_tsv/all_ko_archaea.csv`
- `database_all_organisms_tsv/all_ko_plants.csv`
- `database_all_organisms_tsv/all_ko_fungi.tsv`

**Outputs:**
- `database_all_organisms_tsv/all_ko_bacteria.fasta.txt`
- `database_all_organisms_tsv/all_ko_archaea.fasta.txt`
- `database_all_organisms_tsv/all_ko_plants.fasta.txt`
- `database_all_organisms_tsv/all_ko_fungi.fasta.txt`

**FASTA-like Format:**
```
>org_code
K00031
K00032
K00044
...
>next_org_code
K00001
K00002
...
```

**Processing:**
1. Auto-detect delimiter (`;` or `\t`) from file extension
2. Validate schema: `org_code | gene | ko`
3. Clean KO field (trim whitespace, filter empties)
4. Group KOs by `org_code`
5. **Unique + Sort** KOs per organism (deterministic output)
6. Write blocks: header line (`>org_code`) followed by one KO per line

**Technical Notes:**
- UTF-8 encoding
- Sorting ensures reproducible diffs across runs
- Empty KO values removed
- Function: `process_ko_table_to_fasta(in_file, out_file, sort_kos = TRUE)`

---

### **Phase 6: FASTA-like Consolidation**

**Objective:** Merge all taxonomic-group FASTA-like files into a single unified resource for comprehensive organism queries.



#### Directory: `fasta_like_inputs/`

#### Script: `all_ko_merger.r`

**Input Pattern:** `all_ko_*.fasta.txt` (regex: `^all_ko_.*\.fasta\.txt$`)

**Output:** `all_organisms_ko_merged.fasta.txt`

**Processing:**
1. Enumerate matching files in `fasta_like_inputs/`
2. Read each file as UTF-8 lines
3. **Normalize Line Endings:** Convert CRLF to LF
4. **Collapse Consecutive Empties:** Reduce multiple blank lines to single blank
5. Append content blocks with guaranteed newline separators
6. Report: number of files merged, total lines written, output path

**Quality Assurance:**
- Old merged file removed before processing (prevents stale content)
- UTF-8 encoding enforced
- Stable concatenation across operating systems

---

### **Phase 7: Analytical Database Integration**

**Objective:** Merge KEGG organism metadata with BioRemPP analytical results to produce analysis-ready, metadata-enriched databases.

>To complete this step, you need BioRemPP results generated from data processed with the BioRemPP CLI to run `all_ko_merger.r`.

#### Directory: `biorempp_databases/`

#### Script: `analysis_databses.r`

**Metadata Input:** `kegg_fungi_plants_bacteria_taxsplit.tsv`

**Framework Result Files:**
1. **`BioRemPP_Results.txt`** — BioRemPP core analysis results
2. **`KEGG_Results.txt`** — KEGG pathway/KO mapping results  
   - Schema: `sample | ko | pathname | genesymbol`
3. **`HADEG_Results.txt`** — Hydrocarbon/Aromatics Degradation Gene results
   - Schema: `sample | ko | Gene | Pathway | compound_pathway`
4. **`ToxCSM.txt`** — Toxicity prediction results

**Result File Characteristics:**
- Delimiter: Semicolon (`;`) or Tab (`\t`) — **auto-detected**
- Required Column: `sample` (links to `org_code`)
- Size: Multi-GB files (e.g., KEGG_Results: 449,015 rows; HADEG_Results: 1,142,676 rows)

**Processing Workflow:**

1. **Metadata Preparation:**
   - Load `kegg_fungi_plants_bacteria_taxsplit.tsv`
   - Normalize column names (strip BOM, trim, lowercase)
   - Map `tax_1` → `superkingdom`, `tax_2` → `major_group` if needed
   - Select metadata columns: `org_code | name | genus | superkingdom | major_group`
   - Create normalized join key: `.key = tolower(trimws(org_code))`

2. **Per-Framework Processing:**
   - Auto-detect delimiter using heuristic (count `;` vs `\t`)
   - Parse with `data.table::fread` (if available) or `read.delim`
   - Normalize column names
   - Validate presence of `sample` column (fail-fast)
   - Create normalized join key: `.key = tolower(trimws(sample))`
   
3. **Inner Join:**
   - Join on `.key` field (case/whitespace-insensitive)
   - Suffix handling: `.kegg` / `.analysis` (prevents name collisions)
   - Drop join key from final output

4. **Output:**
   - One enriched file per input: `<BaseName>_analysisDB.txt`
   - Examples:
     - `BioRemPP_Results_analysisDB.txt`
     - `KEGG_Results_analysisDB.txt`
     - `HADEG_Results_analysisDB.txt`
     - `ToxCSM_analysisDB.txt`

**Final Schema (example for KEGG_Results_analysisDB.txt):**
```
org_code | name | genus | superkingdom | major_group | sample | ko | pathname | genesymbol
```

**Technical Features:**
- UTF-8 tab-delimited output
- No row names
- BOM-stripping on header reads
- Requires `dplyr` package
- Large file support via `data.table::fread`

**Quality Assurance:**
- Row count validation (KEGG metadata vs Results vs Merged)
- Missing column detection with informative error messages
- Normalization ensures fuzzy matching on organism identifiers

---

## File Organization

```
KEGG LIST ALL/
├── README.md                                   # This file
│
├── Phase 1: Core Acquisition
│   ├── 01_kegg_list_organism.r                 # Organism catalog
│   ├── 02_kegg_list_ko.r                      # KO catalog
│   ├── kegg_organisms.tsv                     # Output
│   └── kegg_ko_list.tsv                       # Output
│
├── Phase 2: Taxonomy Filtering
│   ├── 03_kegg_list_organism_ko.r            # Taxonomy-based subsetting
│   ├── kegg_fungi.{tsv,csv}                  # Outputs
│   ├── kegg_plants.{tsv,csv}
│   ├── kegg_bacteria.{tsv,csv}
│   ├── kegg_archaea.{tsv,csv}
│   └── kegg_prokaryotes.{tsv,csv}
│
├── Phase 3: Taxonomy Enrichment
│   ├── 04_kegg_fungi_plants_bacteria.R       # Metadata extraction
│   └── kegg_fungi_plants_bacteria_taxsplit.tsv  # Output
│
├── Phase 4: KO Link Retrieval
│   └── kegg_link_organisms/
│       ├── kegg_link_archea.r                # Archaea processor
│       ├── kegg_link_plants.r                # Plants processor
│       ├── kegg_link_fungi.r                 # Fungi processor
│       └── kegg_link_bacterias.r             # Bacteria batched processor
│
├── Phase 4 Outputs
│   ├── all_ko_archaea.{tsv,csv}
│   ├── all_ko_plants.{tsv,csv}
│   ├── fungi_ko_export/
│   │   ├── all_ko_fungi.tsv
│   │   └── all_ko_fungi_failures.log
│   └── bacteria_batches/
│       ├── batch_0001.{tsv,csv}
│       ├── batch_0001_failures.tsv
│       ├── batch_0002.*
│       ├── ...
│       ├── failures_master.log
│       └── post_processing.r                 # Batch consolidation
│
├── Phase 5: Format Transformation
│   ├── 05_file_formatter.r                   # TSV → FASTA-like
│   └── database_all_organisms_csv/
│       ├── all_ko_archaea.csv
│       ├── all_ko_plants.csv
│       ├── all_ko_fungi.tsv
│       ├── all_ko_archaea.fasta.txt          # Outputs
│       ├── all_ko_plants.fasta.txt
│       └── all_ko_fungi.fasta.txt
│
├── Phase 6: FASTA Consolidation
│   └── fasta_like_inputs/
│       ├── all_ko_merger.r                   # Merger script
│       └── all_organisms_ko_merged.fasta.txt # Final merged file
│
└── Phase 7: Analytical Integration
    └── biorempp_databases/
        ├── analysis_databses.r               # Metadata integration
        ├── BioRemPP_Results.txt              # Framework inputs
        ├── KEGG_Results.txt
        ├── HADEG_Results.txt
        ├── ToxCSM.txt
        ├── BioRemPP_Results_analysisDB.txt   # Final outputs
        ├── KEGG_Results_analysisDB.txt
        ├── HADEG_Results_analysisDB.txt
        └── ToxCSM_analysisDB.txt
```

---

## Dependencies

### R Packages
- **Base R:** Version ≥ 4.0 recommended
- **Required:**
  - `dplyr` — Data manipulation (Phases 3, 7)
  - `tidyr` — Tidy data transformations (Phase 3)
- **Optional:**
  - `data.table` — High-performance I/O for large files (Phase 7)

### Installation
```r
install.packages(c("dplyr", "tidyr", "data.table"))
```

### System Requirements
- **Network:** Stable internet connection for KEGG REST API access
- **Disk Space:** ~5 GB recommended (raw + intermediate + final databases)
- **RAM:** ≥8 GB (16 GB+ recommended for Phase 7 large file joins)
- **OS:** Platform-independent (tested on Windows, macOS, Linux)

---

## Execution Instructions

### Sequential Execution (Recommended)

Run scripts in order, ensuring outputs from each phase are validated before proceeding:

```r
# Phase 1
source("01_kegg_list_organism.r")
source("02_kegg_list_ko.r")

# Phase 2
source("03_kegg_list_organism_ko.r")

# Phase 3
source("04_kegg_fungi_plants_bacteria.R")

# Phase 4 (parallel execution possible)
setwd("kegg_link_organisms")
source("kegg_link_archea.r")
source("kegg_link_plants.r")
source("kegg_link_fungi.r")
source("kegg_link_bacterias.r")  # Batched; resumable
setwd("..")

# Phase 4 Post-Processing
setwd("bacteria_batches")
source("post_processing.r")
setwd("..")

# Phase 5
source("05_file_formatter.r")

# Phase 6
setwd("fasta_like_inputs")
source("all_ko_merger.r")
setwd("..")

# Phase 7 (requires framework result files in biorempp_databases/)
setwd("biorempp_databases")
source("analysis_databses.r")
setwd("..")
```

### Phase 4 Alternative: Parallel Execution

For faster processing, run taxonomic groups in parallel sessions:

```bash
# Terminal 1
Rscript kegg_link_organisms/kegg_link_archea.r

# Terminal 2
Rscript kegg_link_organisms/kegg_link_plants.r

# Terminal 3
Rscript kegg_link_organisms/kegg_link_fungi.r

# Terminal 4
Rscript kegg_link_organisms/kegg_link_bacterias.r
```

---

## Data Provenance & Quality Assurance

### Reproducibility Features
1. **Version Control:** All scripts include inline documentation with methodology
2. **UTF-8 Enforcement:** Consistent encoding across all I/O operations
3. **Deterministic Sorting:** KOs sorted alphabetically within organisms
4. **Checkpointing:** Batched processing supports resumption (Phase 4 Bacteria)
5. **Timestamped Logs:** Failure logs include ISO 8601 timestamps

### Validation Checkpoints
- **Schema Validation:** Fail-fast column presence checks at each phase
- **Row Counting:** Input/output row counts logged for data integrity
- **Duplicate Removal:** Explicit deduplication by `(org_code, ko)` in Phase 5/6
- **Join Validation:** Inner join row counts reported (Phase 7)

### Known Limitations
1. **KEGG API Dependency:** Results reflect KEGG database state at execution time
2. **Network Resilience:** 3-attempt retry policy; persistent failures logged but non-blocking
3. **Large File Handling:** Phase 7 requires sufficient RAM for multi-GB joins

---

## Database Outputs: Final Products

### Primary Analytical Databases (`biorempp_databases/*_analysisDB.txt`)

1. **`BioRemPP_Results_analysisDB.txt`**
   - Organism metadata + BioRemPP core predictions
   - Use Case: Comprehensive bioremediation potential profiling

2. **`KEGG_Results_analysisDB.txt`**
   - Organism metadata + KEGG pathway/KO mappings
   - Schema: `org_code | name | genus | superkingdom | major_group | sample | ko | pathname | genesymbol`
   - Use Case: Pathway-level biotechnological capability assessment

3. **`HADEG_Results_analysisDB.txt`**
   - Organism metadata + Hydrocarbon/Aromatics degradation genes
   - Schema: `org_code | name | genus | superkingdom | major_group | sample | ko | Gene | Pathway | compound_pathway`
   - Use Case: Pollutant-specific remediation potential (alkanes, alkenes, aromatics, polymers)

4. **`ToxCSM_analysisDB.txt`**
   - Organism metadata + Toxicity predictions
   - Use Case: Biosafety assessment for environmental applications

### Supplementary Resources

- **`all_organisms_ko_merged.fasta.txt`**  
  FASTA-like consolidated KO profiles for rapid organism scanning

- **Taxonomy Tables:**
  - `kegg_fungi_plants_bacteria_taxsplit.tsv` — Enriched organism metadata
  - `kegg_{fungi|plants|bacteria|archaea}.tsv` — Taxonomy-stratified subsets

---

## Citation & Attribution

### Data Sources
- **KEGG (Kyoto Encyclopedia of Genes and Genomes)**  
  Kanehisa, M., Goto, S. (2000). KEGG: Kyoto Encyclopedia of Genes and Genomes. *Nucleic Acids Res.* 28(1):27-30.  
  https://www.kegg.jp/

### Pipeline Development
- **BioRemPP Team**  
  *biorempp@gmail.com*

### Recommended Citation
```
[Silva et al.] (2025). BioRemPP -- Bioremediation Potential Profile 
[Repository/DOI - PLACEHOLDER].
```

---

## License

*[Specify license: e.g., MIT, GPL-3.0, CC BY 4.0]*

---

## Contact & Support

**Project Maintainer:** *Douglas Felipe de Lima Silva*  
**Email:** *biorempp@gmail.com*  
**Issues:** *[PLACEHOLDER]*

---

## Changelog

### Version 1.0.0 (11/11/2025)
- Initial pipeline deployment
- Seven-phase workflow implementation
- Support for 4 major taxonomic groups (Archaea, Bacteria, Fungi, Plants)
- Integration with 4 analytical frameworks (BioRemPP, KEGG, HADEG, ToxCSM)
- Batched processing for large organism sets (Bacteria)
- Comprehensive failure logging and checkpointing

---

## Acknowledgments

- KEGG Development Team for providing REST API access
- R Core Team and package developers
- *BioRemPP Comunity*

---

**Document Version:** 1.0.0  
**Last Updated:** November 11, 2025