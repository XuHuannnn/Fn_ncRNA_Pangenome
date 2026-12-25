---
title: "R Notebook: Metadata Processing Workflow (PRJNA398089)"
output: github_document
---

# Step 1: Obtain Initial Metadata from Each Project

Read the archived SRA table and the sample or clinical sources used in this study.

[Run Selector export](sources/SraRunTable.csv) · [Study paper](sources/parper.pdf) · [Source manifest](sources/source_manifest.csv)


``` r
# Paper: Lloyd-Price et al. (2019). IBDMDB longitudinal stool MGX and MTX.
# The original archive also contains 703 virome runs and 176 biopsy 16S runs.
# Five MTX runs have no MTX row in the IBDMDB CSV; other assays can provide visit context.

library(dplyr)
library(ggplot2)
library(cowplot)
knitr::opts_chunk$set(error = FALSE)

# (1) Set the project and locate the files. Knit runs in the project folder.
project_id <- "PRJNA398089"
paper_title <- "Multi-omics of the gut microbial ecosystem in inflammatory bowel diseases"
paper_doi <- "10.1038/s41586-019-1237-9"
specimen_site <- "stool"
default_country <- "United States"
time_series <- "yes"

read_meta <- function(path) {
  read.csv(path, colClasses = "character", check.names = FALSE,
           fileEncoding = "UTF-8-BOM", na.strings = c("", "NA"))
}

field <- function(data, ...) {
  value <- rep(NA_character_, nrow(data))
  missing <- c("", "na", "n/a", "nan", "null", "missing", "unknown", "not applicable",
               "not collected", "not provided", "<not provided>", "unspecified", "restricted access")
  for (key in intersect(c(...), names(data))) {
    candidate <- trimws(data[[key]])
    candidate[tolower(candidate) %in% missing] <- NA_character_
    value <- coalesce(value, candidate)
  }
  value
}

sex_code <- function(value) {
  case_when(tolower(value) %in% c("m", "male", "man") ~ "M",
            tolower(value) %in% c("f", "female", "woman") ~ "F")
}

number <- function(value) suppressWarnings(as.numeric(value))

# (2) Load the Run Selector export and validate the run identifiers.
initial_meta <- read_meta("sources/SraRunTable.csv")
stopifnot(all(c("Run", "BioProject", "BioSample", "Assay Type", "LibrarySource") %in% names(initial_meta)),
          all(initial_meta$BioProject == project_id),
          !anyNA(initial_meta$Run), !anyDuplicated(initial_meta$Run))

# (3) Load the IBDMDB tables, vetted crosswalk and within-project pairs.
hmp_meta <- read_meta("sources/hmp2_metadata_2018-08-20.csv")
hmp_links <- read_meta("sources/BioProject_to_HMP2.csv")
hmp_pairs <- read_meta("sources/iHMP_MGX_MTX_pairs.csv")
dysbiosis <- read.delim("sources/dysbiosis_scores.tsv", header = FALSE,
                        col.names = c("external_id", "score", "flag"), colClasses = "character")
stopifnot(!anyNA(dysbiosis$external_id), !anyDuplicated(dysbiosis$external_id))
cohort_label <- "HMP2"

# Use a supplemental value only when records from the same group agree.
consensus <- function(value, group) {
  tapply(value, group, function(group_values) {
    known <- unique(na.omit(group_values))
    if (length(known) == 1L) known else NA_character_
  })
}
```

# Step 2: Data Overview

Review the paper and check assay, organism and instrument labels in the archived table.


``` r
paper_title
```

```
## [1] "Multi-omics of the gut microbial ecosystem in inflammatory bowel diseases"
```

``` r
table(initial_meta[["Assay Type"]], initial_meta$LibrarySource)
```

```
##           
##            METAGENOMIC METATRANSCRIPTOMIC
##   AMPLICON         176                  0
##   RNA-Seq            0                762
##   WGS             2041                  0
```

``` r
table(initial_meta$Organism)
```

```
## 
## human gut metagenome     viral metagenome 
##                 2276                  703
```

``` r
table(initial_meta$Instrument)
```

```
## 
## Illumina HiSeq 2000    Illumina MiniSeq 
##                2803                 176
```

# Step 3: Removing Control, Non-human and Out-of-scope Samples

Select MGX and MTX by assay and library source. The source BioProjects are human studies and have no additional control or non-human exclusions here.


``` r
# (1) Determine the eligible assay for each run.
strategy <- toupper(field(initial_meta, "Assay Type"))
source <- toupper(field(initial_meta, "LibrarySource"))
organism <- tolower(field(initial_meta, "Organism"))
is_mgx <- strategy %in% "WGS" & source %in% "METAGENOMIC" &
  !is.na(organism) & !grepl("viral|virome", organism)
is_mtx <- source %in% "METATRANSCRIPTOMIC"

# (2) Keep MGX and MTX. Clinical comparison subjects remain eligible.
assay <- case_when(is_mgx ~ "MGX", is_mtx ~ "MTX")
keep <- !is.na(assay)
initial_meta <- initial_meta[keep, , drop = FALSE]
assay <- assay[keep]

cat("Original runs:", length(keep), "\n")
```

```
## Original runs: 2979
```

``` r
cat("Excluded runs outside MGX/MTX:", sum(!keep), "\n")
```

```
## Excluded runs outside MGX/MTX: 879
```

``` r
print(table(factor(assay, levels = c("MGX", "MTX"))))
```

```
## 
##  MGX  MTX 
## 1338  762
```

``` r
if (!any(keep)) stop("No MGX or MTX runs were found in the Run Selector export.")
```

# Step 4: Creating a Uniform Metadata Template

Build the core table from the filtered Run Selector export. Each row is one sequencing run.


``` r
sra <- function(...) field(initial_meta, ...)

country <- coalesce(sra("geo_loc_name_country", "geo_loc_name"), default_country)
country <- sub(":.*$", "", country)
country[country %in% c("USA", "US", "United States of America")] <- "United States"

metadata <- data.frame(
  bioproject = initial_meta$BioProject,
  sample_id = initial_meta$Run,
  subject_id = NA_character_,
  age = number(sra("Host_age", "AGE")),
  age_info = NA_character_,
  bmi = NA_real_,
  sex = sex_code(sra("host_sex", "sex")),
  platform = sra("Instrument"),
  country = country,
  site = specimen_site,
  site_group = "pending",
  disease_study = "yes",
  status = sra("Host_disease", "disease"),
  title = paper_title,
  public_time = as.Date(substr(sra("ReleaseDate"), 1, 10), format = "%Y-%m-%d"),
  matched_samples = "pending",
  is_time_series = time_series,
  assay_type = assay,
  assay_subtype = ifelse(assay == "MGX", "shotgun metagenome", "microbial metatranscriptome"),
  sample_name = sra("Sample Name"),
  biological_sample_id = initial_meta$BioSample,
  mgx_mtx_paired = "no",
  library_name = sra("Library Name"),
  library_strategy = sra("Assay Type"),
  library_source = sra("LibrarySource"),
  library_selection = sra("LibrarySelection"),
  library_layout = sra("LibraryLayout"),
  stringsAsFactors = FALSE
)
```

# Step 5: Manually Solving Pending Issues

Apply the study-specific clinical mapping, fill the site group and record the sample matching rules.


``` r
# (1) Match to the reviewed IBDMDB crosswalk, keeping assay-specific row numbers.
links <- hmp_links[hmp_links$BioProject == project_id, , drop = FALSE]
stopifnot(!anyDuplicated(links$BioSample))
links <- links[match(initial_meta$BioSample, links$BioSample), , drop = FALSE]
stopifnot(identical(links$BioSample, initial_meta$BioSample))

source_row <- as.integer(field(links, "HMP2 CSV row"))
linked <- hmp_meta[source_row - 1L, , drop = FALSE]
collection <- coalesce(field(links, "Archive collection ID", "HMP2 site_sub_coll"),
                       metadata$biological_sample_id)
# IBDMDB stool collection IDs encode the participant before the visit suffix.
archive_subject <- sub("^([A-Z][0-9]+)C[0-9]+.*$", "\\1", collection)
archive_subject[!grepl("^[A-Z][0-9]+$", archive_subject)] <- NA_character_
subject <- coalesce(field(linked, "Participant ID"), archive_subject)
# Score IDs also cover pilot records linked by a unique collection and assay.
score_id <- if_else(assay == "MGX", field(links, "HMP2 External ID"), NA_character_)
score_row <- match(score_id, dysbiosis$external_id)
same_site <- field(hmp_meta, "site_sub_coll")
same_patient <- field(hmp_meta, "Participant ID")
by_visit <- function(key) {
  coalesce(field(linked, key), unname(consensus(field(hmp_meta, key), same_site)[collection]))
}
by_subject <- function(key) unname(consensus(field(hmp_meta, key), same_patient)[subject])

eligible_pairs <- hmp_pairs$collection_id[hmp_pairs$project == project_id]
metadata <- metadata %>% mutate(
  subject_id = subject,
  age = coalesce(age, number(by_visit("consent_age")), number(by_subject("consent_age"))),
  sex = coalesce(sex, sex_code(by_visit("sex")), sex_code(by_subject("sex"))),
  status = coalesce(by_visit("diagnosis"), status, by_subject("diagnosis")),
  status = case_when(
    tolower(status) %in% c("nonibd", "non-ibd", "non_ibd", "non ibd") ~ "Non-IBD",
    tolower(status) %in% c("cd", "crohn's disease", "crohn disease") ~ "CD",
    tolower(status) %in% c("uc", "ulcerative colitis") ~ "UC",
    TRUE ~ status
  ),
  raw_subject_id = sra("host_subject_id"),
  biological_sample_id = collection,
  cohort = cohort_label,
  mgx_mtx_paired = if_else(collection %in% eligible_pairs, "yes", "no"),
  mgx_mtx_pair_id = if_else(mgx_mtx_paired == "yes", paste(project_id, collection, sep = "/"), NA_character_),
  collection_date = sra("Collection_Date", "collection_date"),
  collection_time = number(by_visit("week_num")),
  collection_time_unit = if_else(is.na(collection_time), NA_character_, "week"),
  visit_number = by_visit("visit_num"),
  antibiotics = by_visit("Antibiotics"),
  ibdmdb_dysbiosis_score = number(dysbiosis$score[score_row]),
  ibdmdb_dysbiosis_flag = dysbiosis$flag[score_row],
  hmp2_external_id = field(links, "HMP2 External ID"),
  hmp2_project_label = field(links, "HMP2 Project"),
  hmp2_assay_type = field(links, "HMP2 data_type"),
  hmp2_csv_row = source_row,
  match_rules = field(links, "Match basis")
)
supplement_source <- "IBDMDB hmp2_metadata_2018-08-20.csv and dysbiosis_scores.tsv"

oral_site <- character()
gut_site <- specimen_site

# (2) Resolve site group, subject matching, and provenance.
specimens <- table(unique(metadata[c("subject_id", "biological_sample_id")])$subject_id)
metadata <- metadata %>% mutate(
  site_group = case_when(site %in% oral_site ~ "oral", site %in% gut_site ~ "gut", TRUE ~ "other"),
  matched_samples = if_else(is.na(subject_id), NA_character_,
                            if_else(as.integer(specimens[subject_id]) > 1L, "yes", "no")),
  matadata_source = paste("NCBI SRA Run Selector (SraRunTable.csv)",
                         paste0("Paper DOI ", paper_doi), supplement_source, sep = "; "),
  article_doi = paper_doi
)

# (3) Confirm that identifiers, assay types, and pending values are resolved.
stopifnot(!anyDuplicated(metadata$sample_id),
          all(metadata$assay_type %in% c("MGX", "MTX")),
          !any(vapply(metadata, function(x) any(as.character(x) == "pending", na.rm = TRUE), logical(1))))
```

# Step 6: Visualize the Metadata

The x-axis shows the field values or numerical intervals. The y-axis shows Count in sequencing runs.


``` r
# Use the same axes as the 16S v2 notebook: field values on x, Count on y.
plot_data <- metadata %>%
  select(age, bmi, sex, site, site_group, platform, country, status,
         matched_samples, assay_type, mgx_mtx_paired, library_layout)

create_simple_plots <- function(data) {
  plots <- list()
  continuous_vars <- c("age", "bmi")

  for (col in names(data)) {
    values <- data[[col]]
    if (col %in% continuous_vars && any(!is.na(values))) {
      p <- ggplot(data, aes(x = .data[[col]])) +
        geom_histogram(fill = "blue", alpha = 0.6, bins = 20, na.rm = TRUE) +
        labs(title = col, x = col, y = "Count") +
        theme_minimal(base_size = 10)
    } else {
      count_data <- as.data.frame(table(values, useNA = "ifany"))
      names(count_data) <- c("value", "count")
      count_data$value <- as.character(count_data$value)
      count_data$value[is.na(count_data$value)] <- "NA"
      p <- ggplot(count_data, aes(x = reorder(value, -count), y = count)) +
        geom_col(fill = "red", alpha = 0.6) +
        labs(title = col, x = NULL, y = "Count") +
        scale_x_discrete(labels = scales::label_wrap(18)) +
        theme_minimal(base_size = 10) +
        theme(axis.text.x = element_text(angle = 15, hjust = 1))
    }
    plots[[col]] <- p
  }
  plots
}

plots <- create_simple_plots(plot_data)
panel <- plot_grid(plotlist = plots, ncol = 3, align = "hv", axis = "lb")
ggsave("Metadata_Summary.png", plot = panel, width = 11, height = 9, dpi = 150)
```


``` r
knitr::include_graphics("Metadata_Summary.png")
```

![plot of chunk include-summary](Metadata_Summary.png)

# Step 7: Sort and Export the Metadata

Sort fields and write the final project CSV directly from this notebook.


``` r
# Put the required fields first and retain this project's documented optional fields.
fixed_cols <- c("bioproject", "sample_id", "subject_id", "age", "age_info",
                "bmi", "sex", "platform", "country", "site",
                "site_group", "disease_study", "status", "title", "public_time",
                "matched_samples", "is_time_series", "assay_type")
optional_cols <- c("raw_subject_id", "assay_subtype", "sample_name", "biological_sample_id", "cohort",
                "mgx_mtx_paired", "mgx_mtx_pair_id", "collection_date", "collection_time", "collection_time_unit",
                "visit_number", "antibiotics", "ibdmdb_dysbiosis_score", "ibdmdb_dysbiosis_flag", "library_name",
                "library_strategy", "library_source", "library_selection", "library_layout", "hmp2_external_id",
                "hmp2_project_label", "hmp2_assay_type", "hmp2_csv_row", "matadata_source", "match_rules",
                "article_doi")
optional_cols <- optional_cols[vapply(metadata[optional_cols], function(x) {
  any(!is.na(x) & nzchar(trimws(as.character(x))))
}, logical(1))]
metadata <- metadata %>%
  select(all_of(c(fixed_cols, optional_cols)))

write.csv(metadata, file = "metadata.csv", quote = TRUE, row.names = FALSE,
          na = "NA", fileEncoding = "UTF-8")
cat("Exported", nrow(metadata), "runs to metadata.csv\n")
```

```
## Exported 2100 runs to metadata.csv
```

## Output columns

Required fields are retained when values are unavailable. NA denotes missing data.

| Field | Meaning |
| --- | --- |
| `bioproject` | NCBI BioProject accession. |
| `sample_id` | SRA run accession (SRR); one row represents one sequencing run. |
| `subject_id` | IBDMDB participant ID linked at the collection or specimen level. |
| `age` | Recorded age in years. IBDMDB may provide consent age. |
| `age_info` | Published age range or enrollment threshold, when applicable. |
| `bmi` | Body mass index in kg/m². |
| `sex` | Recorded sex standardized to M or F. |
| `platform` | Sequencer model recorded in the Run Selector export. |
| `country` | Sampling country. |
| `site` | Anatomical source or specimen material. |
| `site_group` | Broad site category, oral or gut in these projects. |
| `disease_study` | Whether the study includes a disease cohort. |
| `status` | Subject diagnosis or study group. Local periodontal status is separate. |
| `title` | Title of the study publication. |
| `public_time` | Date the SRA run became public (YYYY-MM-DD). |
| `matched_samples` | Whether the participant has at least two distinct specimens in this project. |
| `is_time_series` | Whether the study has a longitudinal time series. |
| `assay_type` | Curated assay class, MGX or MTX. |
| `raw_subject_id` | Original archive subject field or submitter label containing the subject identity. |
| `assay_subtype` | Specific sequencing design within MGX or MTX. |
| `sample_name` | Submitter sample name in the SRA Run Selector. |
| `biological_sample_id` | Project-local specimen or collection key. Repeated runs from the same specimen share it. |
| `cohort` | IBDMDB pilot or main longitudinal cohort. |
| `mgx_mtx_paired` | Whether both MGX and MTX exist for this collection in this project. |
| `mgx_mtx_pair_id` | Project and collection key used to join same-collection MGX and MTX. |
| `collection_date` | Reported collection date or year, at the source's available precision. |
| `collection_time` | Study-relative time point; use collection_time_unit to interpret it. |
| `collection_time_unit` | Time unit for collection_time, month or week. |
| `visit_number` | IBDMDB visit number. |
| `antibiotics` | Antibiotic exposure field in the IBDMDB visit metadata. |
| `ibdmdb_dysbiosis_score` | Published IBDMDB dysbiosis score for the linked record. |
| `ibdmdb_dysbiosis_flag` | Published IBDMDB dysbiosis indicator for the linked record. |
| `library_name` | Submitter library name from the SRA Run Selector. |
| `library_strategy` | Original Assay Type value from the Run Selector. |
| `library_source` | Original LibrarySource value from the Run Selector. |
| `library_selection` | Original SRA library-selection field. |
| `library_layout` | Original SRA sequencing layout, such as SINGLE or PAIRED. |
| `hmp2_external_id` | External ID in the linked IBDMDB record. |
| `hmp2_project_label` | Project label in the linked IBDMDB record. |
| `hmp2_assay_type` | Data type of the linked IBDMDB row. |
| `hmp2_csv_row` | Row number in the original IBDMDB CSV, with the header counted as row 1. |
| `matadata_source` | Original NCBI Run Selector SraRunTable.csv plus the study paper and relevant supplementary or clinical source. |
| `match_rules` | Basis for matching clinical metadata to this sample and any unresolved status. |
| `article_doi` | DOI of the study paper. |

[Curated metadata](metadata.csv)
