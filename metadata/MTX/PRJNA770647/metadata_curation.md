---
title: "R Notebook: Metadata Processing Workflow (PRJNA770647)"
output: github_document
---

# Step 1: Obtain Initial Metadata from Each Project

Read the archived SRA table and the sample or clinical sources used in this study.

[Run Selector export](sources/SraRunTable.csv) · [Study paper](sources/parper.pdf) · [Original Table S1 workbook](sources/40168_2025_2108_MOESM5_ESM.xlsx) · [Source manifest](sources/source_manifest.csv)


``` r
# Paper: Duran-Pinedo et al. (2025). Longitudinal subgingival plaque dual RNA-seq.
# Patient, site and month come from the archive. Clinical measurements come from Table S1.
# Table S1 measurements were matched only when JF ID, tooth site and month agree.
# The archive says HiSeq 3000; the article reports NovaSeq 6000.

library(dplyr)
library(ggplot2)
library(cowplot)
knitr::opts_chunk$set(error = FALSE)

# (1) Set the project and locate the files. Knit runs in the project folder.
project_id <- "PRJNA770647"
paper_title <- "Longitudinal host-microbiome dynamics of metatranscription identify hallmarks of progression in periodontitis"
paper_doi <- "10.1186/s40168-025-02108-8"
specimen_site <- "subgingival plaque"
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
## [1] "Longitudinal host-microbiome dynamics of metatranscription identify hallmarks of progression in periodontitis"
```

``` r
table(initial_meta[["Assay Type"]], initial_meta$LibrarySource)
```

```
##          
##           METATRANSCRIPTOMIC
##   RNA-Seq                342
```

``` r
table(initial_meta$Organism)
```

```
## 
## human oral metagenome 
##                   342
```

``` r
table(initial_meta$Instrument)
```

```
## 
## Illumina HiSeq 3000 
##                 342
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
## Original runs: 342
```

``` r
cat("Excluded runs outside MGX/MTX:", sum(!keep), "\n")
```

```
## Excluded runs outside MGX/MTX: 0
```

``` r
print(table(factor(assay, levels = c("MGX", "MTX"))))
```

```
## 
## MGX MTX 
##   0 342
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
# (1) Link each JF record to the participant, periodontal site and visit month.
subject <- sra("patient")
tooth <- sra("tooth")
archive_time <- sra("time")
month <- number(sub("month$", "", archive_time))

# Table S1 splits one clinical table across worksheets.
workbook <- "sources/40168_2025_2108_MOESM5_ESM.xlsx"
keys <- c("Sample number", "Condition", "Time")
clinical_columns <- c("AGE", "SEX", "Site collecting samples", "TOQTS", "CAL", "PDEP", "BOPFL")
worksheets <- setdiff(readxl::excel_sheets(workbook), "Clinical measurements")
clinical_tables <- lapply(worksheets, function(sheet) {
  data <- readxl::read_excel(workbook, sheet = sheet, col_types = "text", na = c("", "NA"))
  stopifnot(all(keys %in% names(data)))
  select(data, all_of(keys), any_of(clinical_columns))
})
clinical <- Reduce(function(x, y) full_join(x, y, by = keys, relationship = "one-to-one"),
                   clinical_tables)
stopifnot(all(clinical_columns %in% names(clinical)))
paper_id <- sub("^JF\\.", "JF-", field(clinical, "Sample number"))
stopifnot(!anyDuplicated(na.omit(paper_id)))
paper_row <- match(sra("Sample Name"), paper_id)
clinical <- clinical[paper_row, , drop = FALSE]
# Match a tooth-site code within a pooled sample only when the JF label and month agree.
paper_tooth_code <- field(clinical, "TOQTS")
paper_tooth <- strsplit(coalesce(paper_tooth_code, ""), "/", fixed = TRUE)
archive_tooth <- strsplit(coalesce(tooth, ""), "/", fixed = TRUE)
same_tooth <- mapply(function(archive, paper) any(trimws(archive) %in% trimws(paper)),
                     archive_tooth, paper_tooth)
verified <- !is.na(paper_row) & same_tooth &
  coalesce(month == number(field(clinical, "Time")), FALSE)
clinical[!verified, ] <- NA_character_
clinical_age <- field(clinical, "AGE")
clinical_sex <- sex_code(field(clinical, "SEX"))
metadata <- metadata %>% mutate(
  subject_id = subject,
  age = coalesce(number(clinical_age), number(unname(consensus(clinical_age, subject)[subject])), age),
  age_info = if_else(is.na(age), ">=25 at enrollment (eligibility)", NA_character_),
  sex = coalesce(clinical_sex, unname(consensus(clinical_sex, subject)[subject]), sex),
  status = "Periodontitis",
  assay_subtype = "host-microbiome dual RNA-seq",
  biological_sample_id = if_else(
    is.na(subject) | is.na(tooth) | is.na(archive_time), initial_meta$BioSample,
    paste(subject, tooth, archive_time, sep = "/")
  ),
  site_status = tolower(sra("Stage")),
  paper_site_status = field(clinical, "Condition"),
  periodontal_site_id = tooth,
  collection_time = month,
  collection_time_unit = "month",
  treatment_phase = case_when(month < 12 ~ "untreated monitoring",
                              month == 12 ~ "12-month visit before SRP",
                              month == 18 ~ "6 months after SRP"),
  collection_center = field(clinical, "Site collecting samples"),
  clinical_attachment_loss_mm = number(field(clinical, "CAL")),
  probing_depth_mm = number(field(clinical, "PDEP")),
  bleeding_at_site = field(clinical, "BOPFL"),
  paper_instrument = "Illumina NovaSeq 6000",
  match_rules = case_when(
    verified & grepl("/", tooth, fixed = TRUE) ~
      paste0("matched ID and time; Table S1 site ", paper_tooth_code, " within pooled SRA sites"),
    verified ~ "matched ID and tooth/time",
    !is.na(paper_row) ~ "ID match; tooth/time conflict; review clinical table",
    TRUE ~ "no identical JF label in clinical supplement"
  )
)
supplement_source <- "Duran-Pinedo et al. Table S1"

oral_site <- c("subgingival plaque")
gut_site <- character()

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
optional_cols <- c("assay_subtype", "sample_name", "biological_sample_id", "mgx_mtx_paired", "site_status",
                "paper_site_status", "periodontal_site_id", "collection_time", "collection_time_unit", "treatment_phase",
                "collection_center", "clinical_attachment_loss_mm", "probing_depth_mm", "bleeding_at_site", "library_name",
                "library_strategy", "library_source", "library_selection", "library_layout", "paper_instrument",
                "matadata_source", "match_rules", "article_doi")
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
## Exported 342 runs to metadata.csv
```

## Output columns

Required fields are retained when values are unavailable. NA denotes missing data.

| Field | Meaning |
| --- | --- |
| `bioproject` | NCBI BioProject accession. |
| `sample_id` | SRA run accession (SRR); one row represents one sequencing run. |
| `subject_id` | Participant ID from the Run Selector patient field. |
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
| `assay_subtype` | Specific sequencing design within MGX or MTX. |
| `sample_name` | Submitter sample name in the SRA Run Selector. |
| `biological_sample_id` | Project-local specimen or collection key. Repeated runs from the same specimen share it. |
| `mgx_mtx_paired` | Whether both MGX and MTX exist for this collection in this project. |
| `site_status` | Archive or submitter classification of the periodontal sampling site. |
| `paper_site_status` | Site condition in the matched clinical supplement. |
| `periodontal_site_id` | Submitted periodontal site code, including tooth and site index. |
| `collection_time` | Study-relative time point; use collection_time_unit to interpret it. |
| `collection_time_unit` | Time unit for collection_time, month or week. |
| `treatment_phase` | Treatment timing or clinical context at sampling. |
| `collection_center` | Clinic or collection center reported by the study. |
| `clinical_attachment_loss_mm` | Clinical attachment loss at the sampling site in millimeters. |
| `probing_depth_mm` | Periodontal probing depth in millimeters. |
| `bleeding_at_site` | Bleeding on probing at the observed periodontal site in the clinical supplement. |
| `library_name` | Submitter library name from the SRA Run Selector. |
| `library_strategy` | Original Assay Type value from the Run Selector. |
| `library_source` | Original LibrarySource value from the Run Selector. |
| `library_selection` | Original SRA library-selection field. |
| `library_layout` | Original SRA sequencing layout, such as SINGLE or PAIRED. |
| `paper_instrument` | Sequencer stated in the publication where it differs from or expands the archive description. |
| `matadata_source` | Original NCBI Run Selector SraRunTable.csv plus the study paper and relevant supplementary or clinical source. |
| `match_rules` | Basis for matching clinical metadata to this sample and any unresolved status. |
| `article_doi` | DOI of the study paper. |

[Curated metadata](metadata.csv)
