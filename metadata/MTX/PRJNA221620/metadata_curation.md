---
title: "R Notebook: Metadata Processing Workflow (PRJNA221620)"
output: github_document
---

# Step 1: Obtain Initial Metadata from Each Project

Read the archived SRA table and the sample or clinical sources used in this study.

[Run Selector export](sources/SraRunTable.csv) · [Study paper](sources/parper.pdf) · [Table 1, transcribed from the paper](sources/paper_table_1_clinical.csv) · [Source manifest](sources/source_manifest.csv)


``` r
# Paper: Jorth et al. (2014). Three patients have paired healthy-site and diseased-site plaque.
# The lab deposited 8 runs from 6 specimens; H1 and H2 each have two runs.
# Age, smoking, and full-mouth bleeding are patient-level data from Table 1.

library(dplyr)
library(ggplot2)
library(cowplot)
knitr::opts_chunk$set(error = FALSE)

# (1) Set the project and locate the files. Knit runs in the project folder.
project_id <- "PRJNA221620"
paper_title <- "Metatranscriptomics of the human oral microbiome during health and disease"
paper_doi <- "10.1128/mBio.01012-14"
specimen_site <- "subgingival plaque"
default_country <- "Turkey"
time_series <- "no"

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
```

# Step 2: Data Overview

Review the paper and check assay, organism and instrument labels in the archived table.


``` r
paper_title
```

```
## [1] "Metatranscriptomics of the human oral microbiome during health and disease"
```

``` r
table(initial_meta[["Assay Type"]], initial_meta$LibrarySource)
```

```
##          
##           METATRANSCRIPTOMIC
##   RNA-Seq                  8
```

``` r
table(initial_meta$Organism)
```

```
## 
## human oral metagenome 
##                     8
```

``` r
table(initial_meta$Instrument)
```

```
## 
## Illumina HiSeq 2000 
##                   8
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
## Original runs: 8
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
##   0   8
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
# (1) Match the patient number in the SRA sample name to Table 1.
clinical <- read_meta("sources/paper_table_1_clinical.csv")
stopifnot(!anyNA(clinical$patient), !anyDuplicated(clinical$patient))
sample_name <- sra("Sample Name")
subject <- sub("^(?:Healthy|Disease) periodontal plaque ([0-9]+)$", "\\1", sample_name, perl = TRUE)
stopifnot(all(grepl("^[0-9]+$", subject)))
clinical <- clinical[match(subject, clinical$patient), , drop = FALSE]
healthy_site <- startsWith(sample_name, "Healthy")
metadata <- metadata %>% mutate(
  subject_id = subject,
  age = coalesce(age, number(field(clinical, "age_years"))),
  sex = coalesce(sex, sex_code(field(clinical, "sex"))),
  status = "Aggressive periodontitis",
  raw_subject_id = sra("Label"),
  biological_sample_id = paste0(if_else(healthy_site, "H", "D"), subject),
  site_status = if_else(healthy_site, "healthy site", "diseased site"),
  probing_depth_mm = number(if_else(
    healthy_site, field(clinical, "healthy_site_mean_probing_depth_mm"),
    field(clinical, "diseased_site_mean_probing_depth_mm")
  )),
  full_mouth_bleeding_percent = number(field(clinical, "bleeding_percent")),
  smoking = field(clinical, "smoking"),
  match_rules = if_else(is.na(clinical$patient), "patient number absent from Table 1",
                         "SRA sample name to Table 1 patient number and site")
)
supplement_source <- "Jorth et al. Table 1"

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
optional_cols <- c("raw_subject_id", "assay_subtype", "sample_name", "biological_sample_id", "mgx_mtx_paired",
                "site_status", "probing_depth_mm", "full_mouth_bleeding_percent", "smoking", "library_name",
                "library_strategy", "library_source", "library_layout", "matadata_source", "match_rules",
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
## Exported 8 runs to metadata.csv
```

## Output columns

Required fields are retained when values are unavailable. NA denotes missing data.

| Field | Meaning |
| --- | --- |
| `bioproject` | NCBI BioProject accession. |
| `sample_id` | SRA run accession (SRR); one row represents one sequencing run. |
| `subject_id` | Participant number matched to the paper and BioSample label. |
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
| `mgx_mtx_paired` | Whether both MGX and MTX exist for this collection in this project. |
| `site_status` | Archive or submitter classification of the periodontal sampling site. |
| `probing_depth_mm` | Periodontal probing depth in millimeters. |
| `full_mouth_bleeding_percent` | Participant-level percentage of examined sites bleeding on probing. |
| `smoking` | Participant smoking status from the paper. |
| `library_name` | Submitter library name from the SRA Run Selector. |
| `library_strategy` | Original Assay Type value from the Run Selector. |
| `library_source` | Original LibrarySource value from the Run Selector. |
| `library_layout` | Original SRA sequencing layout, such as SINGLE or PAIRED. |
| `matadata_source` | Original NCBI Run Selector SraRunTable.csv plus the study paper and relevant supplementary or clinical source. |
| `match_rules` | Basis for matching clinical metadata to this sample and any unresolved status. |
| `article_doi` | DOI of the study paper. |

[Curated metadata](metadata.csv)
