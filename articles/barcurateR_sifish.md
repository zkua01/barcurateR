# Curating an eDNA Reference Database for Slovenian Freshwater Fishes

## Introduction

`barcurateR` provides a reproducible and automated workflow to curate a
DNA reference database. `barcurateR` is developed from a
`regionbarcoder` fork, and includes all the database auditing, querying,
and exporting functions from `regionbarcoder` for eDNA metabarcoding,
which also bundles basic taxonomic assignment functions, i.e., BLASTn
and exact matching.

This vignette walks through a realistic freshwater fish case study:
curating a local reference database using NCBI, BOLD, and local
sequences to be used for the taxonomic assignment for an eDNA dataset.

### Dataset

For this example, we used the Slovenian fish species list presented by
the Slovenian Native Fish Society based on the “Freshwater fish and
lampreys in Slovenia” (Povž et al., 2015; Društvo za preučevanje rib
Slovenije, 2018), supplemented by “The Updated List of Non-Native
Freshwater Fishes in Slovenia with Note of their Potential Impacts in
Inland Waters” (Povž et al., 2018), for a total of 101 species. The
sequences from NCBI (queried and retrieved on 2026-12-09) and BOLD
(retrieved on 2026-12-11) were parsed and subsetted separately based on
the compiled species list. The local sequences consisted of 29 12S
sequences from 29 species curated by Mlinarec et al. (2025) from
selected reference sequences from NCBI.

The reference database validation was conducted on fish eDNA dataset
from the middle reach of the Sava River as reported from the study:
“Temporal and Spatial Dynamics of the Lotic Fish Communities: A
Comparison of Coffee Filter-Based Passive eDNA Collection Versus Active
eDNA Filtering” (Mlinarec et al., 2025). The validation eDNA ASV was
reconstructed following the DADA2 workflow (Callahan et al., 2016) using
parameters described by Mlinarec et al. (2025), where applicable.

*Note: File names and paths may need to be replaced when processing your
own data; curation and taxonomic assignment steps may require external
software i.e., BLAST, MAFFT, and FastTree.*

## 1. Setup and Configuration

### Loading libraries

`dplyr`, `reader`, and `tidyr` are used for data manipulation and
`Biostrings` for FASTA handling.

``` r

library(barcurateR)
library(dplyr)
library(readr)
library(tidyr)
library(Biostrings)
```

### Loading the Dataset

For this case study, reference sequences retrieved from NCBI
(`ncbi_raw`), BOLD (`bold_raw`), and local (`local_raw`) along with a
taxonomic table (`taxonomy_table`) for the target species list.

``` r

ncbi_csv <- "data-raw/slovenian_fish/raw/ncbi_sequence_raw.csv"
bold_csv <- "data-raw/slovenian_fish/raw/bold_sequence_raw.csv"
local_csv <- "data-raw/slovenian_fish/raw/ribe_sava_mlinarec_20261103.csv"

taxonomy_csv <- "data-raw/slovenian_fish/processed/slovenian_fish_taxonomy.csv"

ncbi_raw <- read_csv(ncbi_csv, show_col_types = FALSE) |>
  filter(!is.na(sequence))

bold_raw <- read_csv(bold_csv, show_col_types = FALSE) |>
  filter(!is.na(sequence))

local_raw <- read_csv(local_csv, show_col_types = FALSE) |>
  filter(!is.na(sequence))

taxonomy_table <- read_csv(taxonomy_csv, show_col_types = FALSE)
```

## 2. Standardization & ambiguity resolution

### Data standardization

We use
[`rb_parse_source_table()`](https://zkua01.github.io/barcurateR/reference/rb_parse_sources.md)
to standardize the heterogeneous inputs. This function extracts sequence
marker information from the sequence headers (common in NCBI/BOLD
downloads).
[`rb_parse_source_table()`](https://zkua01.github.io/barcurateR/reference/rb_parse_sources.md)
allows users to provide the column mapping and extracts additional
marker information from the `description_col` as typically included in
the header from NCBI and BOLD data. Here, we also add the appropriate
metadata for the local reference sequences for standardization and
subsequent compilation. Detailed descriptions for required variables are
described in the manual for
[`rb_parse_source_table()`](https://zkua01.github.io/barcurateR/reference/rb_parse_sources.md).

``` r

# NCBI
ncbi_raw$sequence_id <- sub("\\s.*", "", ncbi_raw$header)

ncbi_parsed <- rb_parse_source_table(
  raw = ncbi_raw,
  source_name = "ncbi",
  column_map = c(
    sequence_id = "sequence_id",
    species = "species",
    sequence = "sequence"
  ),
  description_col = "header"
)

# BOLD
bold_raw$description <- bold_raw$seq_type

bold_parsed <- rb_parse_source_table(
  raw = bold_raw,
  source_name = "bold",
  column_map = c(
    sequence_id = "sequence_id",
    species = "species_name",
    sequence = "sequence"
  ),
  description_col = "description"
)

# Local
local_raw$seq_type <- "12S"
local_raw$sequence_id <- paste0("loc", sprintf("%02d", 1:29))
local_raw$sequence <- gsub("-", "", toupper(local_raw$sequence))

local_parsed <- rb_parse_source_table(
  raw = local_raw,
  source_name = "local",
  column_map = c(
    sequence_id = "sequence_id",
    species = "species_name",
    sequence = "sequence"
  )
)
```

### Data merge

`rb_combine_source()` automatically merges standardized sequence data
and deduplicates (removes) identical species-sequence entries.

``` r

combined <- rb_combine_sources(list(ncbi_parsed, bold_parsed, local_parsed))
```

### Ambiguity resolution

Often, sequences downloaded from large public repositories, e.g., NCBI,
also contain identical sequences attributed to different taxa (due to
typos, taxonomic changes or misidentifications).
[`rb_detect_ambiguity()`](https://zkua01.github.io/barcurateR/reference/rb_ambiguity_utils.md)
helps users identify these sequences by flagging many-to-one
species-sequence data for subsequent action and exports the ambiguities
as a CSV as documentation. Users can provide an ambiguity resolution
table for
[`rb_resolve_ambiguous()`](https://zkua01.github.io/barcurateR/reference/rb_combine_resolve.md),
confirm that the sequence dataset no longer has any ambiguities
(`"stop"` or `"warn"`), or as we show here, to automatically drop all
ambiguous sequences.

``` r

combined <- rb_detect_ambiguity(combined)
n_ambig <- sum(combined$is_ambiguous)

if (n_ambig > 0) {
  rb_write_ambiguity_csv(
    combined[combined$is_ambiguous, ],
    "data-raw/slovenian_fish/processed/ambiguous_sequences.csv"
  )
}

resolved <- rb_resolve_ambiguous(
  combined,
  on_unresolved = "drop"
)
```

## 3. Curation Pipeline

The curation workflow for `barcurateR` is based on the QC pipeline
described from “YZFishDB: A curated DNA reference database for the
fishes of the Yangtze River Basin” . The core function
[`rb_curate_reference()`](https://zkua01.github.io/barcurateR/reference/rb_curate_reference.md)
completes the entire curation workflow as described by Kua et al. (2026)
(with minor improvements), and exports as a SQLite database, while
allowing users to opt for major steps in the workflow. Specific
requirements and dependencies for
[`rb_curate_reference()`](https://zkua01.github.io/barcurateR/reference/rb_curate_reference.md)
are detailed in the manual (`?rb_curate_reference()`).

For this case study, we passed our combined sequence dataset through the
full curation workflow by providing the contaminant `BLASTn` database
and the numts `FASTA`.

*Note: External software BLAST+ (`blastn` and `makeblastdb`), MAFFT, and
FastTree are required to complete the full curation pipeline*

``` r

contam_path <- "tests/testthat/fixtures/contaminants/contaminant_db"
numts_path  <- "tests/testthat/fixtures/contaminants/fish_numts.fasta"
db_path <- "data-raw/slovenian_fish/processed/slovenian_fish_refdb.sqlite"

curated <- rb_curate_reference(
  data = resolved,
  blast_db = contam_path,
  numt_fasta = numts_path,
  run_classifier = TRUE,
  run_divergence = TRUE,  # requires MAFFT and FastTree
  run_barcode_gap = TRUE,
  taxonomy_table = taxonomy_table,
  db_path = db_path,
  on_ambiguous = "stop",
  require_taxonomy = TRUE,
  archive_ambiguity = TRUE,
  ambiguity_path = "data-raw/slovenian_fish/processed/ambiguous_sequences.csv"
)
```

## 4. Database auditing

The curated reference database can be queried and audited through
several built-in functions to inspect and summarize information e.g.,
taxonomic and marker coverage. These functions allow users to better
understand the composition, quality, and coverage of the reference
database. Curated `barcurateR` reference database can be connected
through
[`rb_connect()`](https://zkua01.github.io/barcurateR/reference/rb_connect.md).

``` r

con <- rb_connect(db_path)
```

### Reference database sequence quality and coverage

#### Audit QC flags

``` r

qc_sum <- rb_qc_summary(con)
print(qc_sum)
```

``` r

print(outputs[[1]])
#>                                 qc_flag n_sequences
#> 1                                  pass       16910
#> 2                  manual_review_needed        8743
#> 3        divergent|manual_review_needed         287
#> 4                             divergent         286
#> 5                         internal_stop         119
#> 6            internal_stop|frameshifted          42
#> 7                           contaminant          21
#> 8                        sequence_short          15
#> 9               internal_stop|divergent           9
#> 10 internal_stop|frameshifted|divergent           1
```

#### Audit marker coverage

``` r

marker_cov <- rb_marker_coverage(con, rank = "order")
head(marker_cov)
```

``` r

head(outputs[[2]])
#>              order seq_type n_sequences n_sources
#> 1 Acipenseriformes      12S           9         1
#> 2 Acipenseriformes      16S           9         1
#> 3 Acipenseriformes      18S           1         1
#> 4 Acipenseriformes      COI         101         2
#> 5 Acipenseriformes     CYTB          59         2
#> 6 Acipenseriformes   genome          17         1
```

#### Audit taxonomic coverage

``` r

taxa_cov <- rb_list_taxa(con, rank = "species")
head(taxa_cov)
```

``` r

head(outputs[[3]])
#>                   species n_sequences
#> 1           Abramis brama         106
#> 2        Acipenser baerii          75
#> 3      Acipenser ruthenus          83
#> 4 Alburnoides bipunctatus         190
#> 5       Alburnus alburnus         179
#> 6      Alburnus arborella          79
```

### Barcode gap analysis

To help users evaluate the efficacy of taxonomic assignments,
`barcurateR` includes a simple barcode gap analysis.

``` r

gap_metrics <- rb_barcode_gap(con)

if (nrow(gap_metrics) > 0) {
  poor_resolution <- gap_metrics |>
    filter(taxonomic_resolution != "species" | assignment_risk == "high")
}

head(poor_resolution)
```

``` r

head(outputs[[4]])
#>                   species marker n_sequences  max_intra    min_inter gap_exists
#> 1           Abramis brama    COI          63 0.37454182 0.0083305565          0
#> 2        Acipenser baerii    COI          51 0.43185605 0.0023325558          0
#> 3      Acipenser ruthenus    COI          39 0.44385205 0.0023325558          0
#> 4 Alburnoides bipunctatus    COI          72 0.15094968 0.0006664445          0
#> 5       Alburnus alburnus    COI         120 0.42685771 0.0133288904          0
#> 6      Alburnus arborella    COI           9 0.03132289 0.0056647784          0
#>     gap_width p_overlap q_overlap median_intra median_inter   intra_95
#> 1 -0.36621126    0.6841    0.9943  0.012329224   0.05198267 0.11862712
#> 2 -0.42952349    0.7192    0.9987  0.015994668   0.06064645 0.15161613
#> 3 -0.44151949    0.9406    0.9964  0.021326225   0.06431190 0.28957014
#> 4 -0.15028324    0.9679    0.9140  0.008997001   0.05364878 0.12737421
#> 5 -0.41352882    0.3578    0.9986  0.009663446   0.05531490 0.29690103
#> 6 -0.02565811    0.5833    0.1022  0.011329557   0.05131623 0.02332556
#>      inter_5 percentile_gap robust_gap n_congeners_in_db min_congeneric
#> 1 0.02565811  -0.0929690103          0                 0             NA
#> 2 0.04498500  -0.1066311230          0                 1    0.002332556
#> 3 0.04698434  -0.2425858047          0                 1    0.002332556
#> 4 0.02599134  -0.1013828724          0                 0             NA
#> 5 0.02799067  -0.2689103632          0                 1    0.005664778
#> 6 0.02432522   0.0009996668          1                 1    0.005664778
#>   congeneric_gap congeneric_p_overlap congeneric_q_overlap n_diagnostic_sites
#> 1             NA                   NA                   NA                  0
#> 2    -0.42952349               0.7192               0.9980                  0
#> 3    -0.44151949               0.9406               1.0000                  0
#> 4             NA                   NA                   NA                  0
#> 5    -0.42119294               0.6605               1.0000                  0
#> 6    -0.02565811               0.5833               0.8444                  0
#>   sampling_adequacy taxonomic_resolution gap_may_be_undersampling_artifact
#> 1               low      genus_or_higher                                 0
#> 2          moderate      genus_or_higher                                 0
#> 3          moderate      genus_or_higher                                 0
#> 4               low      genus_or_higher                                 0
#> 5          moderate      genus_or_higher                                 0
#> 6               low      genus_or_higher                                 0
#>   error_msg assignment_risk recommended_threshold
#> 1      <NA>            high                  0.97
#> 2      <NA>            high                  0.97
#> 3      <NA>            high                  0.97
#> 4      <NA>            high                  0.97
#> 5      <NA>            high                  0.97
#> 6      <NA>            high                  0.97
```

``` r

rb_disconnect(con)
```

## 5. Downstream Applications

### Exporting database

For users conducting most of the bioinformatics and downstream taxonomic
assignment work in other popular platforms, `barcurateR` provides a
simple wrapper function to export the selected reference database for i)
DADA2, ii) QIIME2, iii) BLASTn, iv) USEARCH/VSEARCH. Here we first
subset the curated database based on the `marker` and `qc_flag` (default
= `"pass"`)according to our needs using
[`rb_get_sequences()`](https://zkua01.github.io/barcurateR/reference/rb_query.md)
before exporting them.

``` r

con <- rb_connect(db_path)

refs_12S <- rb_get_sequences(con, marker = "12S", qc_flag = "pass")
refs_COI <- rb_get_sequences(con, marker = "COI", qc_flag = "pass")

# DADA2
rb_export_dada2(
  refs_12S,
  "exports/slovenian_fish_12S_dada2.fasta"
)

# QIIME2
rb_export_qiime2(
  refs_COI,
  "exports/slovenian_fish_COI_qiime2.fasta",
  "exports/slovenian_fish_COI_taxonomy.tsv"
)

# BLASTn: 12S only
rb_export_blastn(
  rb_get_sequences(con, marker = "12S", qc_flag = "pass"),
  "exports/slovenian_fish_12s_blastn.fasta"
)

# BLASTn: all markers
rb_export_blastn(
  rb_get_sequences(con, qc_flag = "pass"),
  "exports/slovenian_fish_all_markers_blastn.fasta"
)

rb_disconnect(con)
```

### Taxonomic assignment

`barcurateR` includes two taxonomic assignment methods, i.e., BLASTn and
exact matching. BLASTn taxonomic assignment relies on the external
software from the BLAST+ suite (`blastn`) while exact matching is a
dependency-free method that was included for testing and quick
assignment jobs.

The package requires ASV sequences in a FASTA file (`sava_asvs_fasta`)
and a corresponding count table (`sava_counts`).

``` r

sava_asvs_fasta <- "data-raw/sava_river/processed/sava_asvs.fasta"
sava_counts <- read_csv(
  "data-raw/sava_river/processed/sava_abundance_table.csv",
  show_col_types = FALSE
)
```

For this example, we conducted a two-pass taxonomic assignment using
BLASTn:

Pass 1: Assign against the 12S subset of the curated reference database
(`marker="12S"` and `qc_flag="pass"`). Pass 2: Assign unassigned ASVs
against the full reference database (`marker=NULL` and
`qc_flag=c("pass","manual_review_needed")`) to rescue borderline
matches.

``` r

con <- rb_connect(db_path)

# Pass 1: 12S subset
res_pass1 <- rb_assign_edna(
  asv_fasta = sava_asvs_fasta,
  con = con,
  marker = "12S",
  method = "blastn",
  min_identity = 99,
  out_dir = "exports/blastn_pass1"
)

all_asv_ids <- names(Biostrings::readDNAStringSet(sava_asvs_fasta))
assigned_ids <- res_pass1$asv_id[res_pass1$assignment_status != "no_match"]
unassigned_ids <- setdiff(all_asv_ids, assigned_ids)

# Pass 2: full reference for unassigned ASVs
if (length(unassigned_ids) > 0) {
  all_seqs <- Biostrings::readDNAStringSet(sava_asvs_fasta)
  pass2_fasta <- tempfile(fileext = ".fasta")

  Biostrings::writeXStringSet(
    all_seqs[names(all_seqs) %in% unassigned_ids],
    pass2_fasta
  )

  res_pass2 <- rb_assign_edna(
    asv_fasta = pass2_fasta,
    con = con,
    marker = NULL,
    method = "blastn",
    qc_flag = c("pass", "manual_review_needed"),
    min_identity = 99,
    min_coverage = 0.9,
    max_target_seqs = 500,
    out_dir = "exports/blastn_pass2"
  )

  res_pass2$db_source <- "full_reference"
} else {
  res_pass2 <- res_pass1[0, ]
}

rb_disconnect(con)

# combine both assignment tabls
final_assignments <- bind_rows(
  res_pass1 |>
    filter(assignment_status != "no_match") |>
    mutate(db_source = "12S_subset"),
  res_pass2
)

missing_ids <- setdiff(all_asv_ids, final_assignments$asv_id)

if (length(missing_ids) > 0) {
  pad <- final_assignments[rep(NA_integer_, length(missing_ids)), , drop = FALSE]
  pad$asv_id <- missing_ids
  pad$assignment_status <- "no_match"
  pad$db_source <- "no_hit"
  final_assignments <- bind_rows(final_assignments, pad)
}

head(final_assignments)

# export taxonomic assignment table
write_csv(
  final_assignments,
  "exports/sava_river_12s_assignments_two_pass.csv"
)
```

``` r

head(final_assignments)
#> # A tibble: 6 × 16
#>   asv_id species         genus family pident  qcov scovs ccovs   evalue bitscore
#>   <chr>  <chr>           <chr> <chr>   <dbl> <dbl> <dbl> <dbl>    <dbl>    <dbl>
#> 1 ASV_2  Chondrostoma n… Chon… Leuci…    100     1 0.241 0.491 5.40e-84      302
#> 2 ASV_3  Squalius cepha… Squa… Leuci…    100     1 0.241 0.491 5.40e-84      302
#> 3 ASV_5  Alburnus albur… Albu… Leuci…    100     1 0.931 0.965 5.40e-84      302
#> 4 ASV_6  Rutilus virgo   Ruti… Leuci…    100     1 0.931 0.965 5.40e-84      302
#> 5 ASV_7  Barbus barbus   Barb… Cypri…    100     1 0.135 0.367 1.93e-83      300
#> 6 ASV_9  Vimba vimba     Vimba Leuci…    100     1 0.931 0.965 5.40e-84      302
#> # ℹ 6 more variables: bitscore_pb <dbl>, n_best_species <dbl>,
#> #   assignment_status <chr>, confidence <chr>, tie_taxa <chr>, db_source <chr>
```

After the taxonomic assignment is completed, we can use
[`rb_build_species_matrix()`](https://zkua01.github.io/barcurateR/reference/rb_assignment.md)
to create the species-site data table using the taxonomic assignment
(`final_assignments`) and the count table (`sava_counts`).

``` r

community_matrix <- rb_build_species_matrix(
  assignment = final_assignments,
  asv_table = sava_counts,
  include_ambiguous = FALSE,
  unassigned = FALSE
)

community_matrix[1:5, 1:5]

# export species-site matrix
write_csv(
  community_matrix,
  "exports/sava_river_community_matrix.csv"
)
```

``` r

community_matrix[1:5, 1:5]
#> # A tibble: 5 × 5
#>   species                 SRR31349521 SRR31349522 SRR31349523 SRR31349524
#>   <chr>                         <dbl>       <dbl>       <dbl>       <dbl>
#> 1 Abramis brama                   251         187          38          42
#> 2 Alburnoides bipunctatus         552         485          20          22
#> 3 Alburnus alburnus               511         272          59          55
#> 4 Alburnus sarmaticus               0           0           0           0
#> 5 Ballerus sapa                     0           0           0           0
```

## Conclusion

This case study demonstrates how `barcurateR` streamlines the complex
process of reference database curation. By packaging robust QC,
ambiguity resolution, and auditing tools, `barcurateR` ensures that
downstream eDNA assignments are based on high-quality, transparent, and
reproducible reference data.

## References

\[1\] B. J. Callahan et al. “DADA2: High-resolution sample inference
from Illumina amplicon data”. En. In: *Nature Methods* 13.7 (Jul. 2016),
pp. 581–583. ISSN: 1548-7091, 1548-7105. DOI:
[10.1038/nmeth.3869](https://doi.org/10.1038/nmeth.3869). URL:
<https://www.nature.com/articles/nmeth.3869> (visited on 08/07/2025).

\[2\] Društvo za preučevanje rib Slovenije. *Naše ribe*. Si. Ljubljana,
2018. URL: <https://www.dprs.si/sl/ribe-v-sloveniji> (visited on
09/16/2026).

\[3\] Z. X. Kua et al. “YZFishDB: A curated DNA reference database for
the fishes of the Yangtze River Basin”. En. In: *Aquatic Diversity and
Ecology* 1.1 (Jun. 2026), p. 100009. ISSN: 31178634. DOI:
[10.1016/j.ade.2026.100009](https://doi.org/10.1016/j.ade.2026.100009).
URL: <https://linkinghub.elsevier.com/retrieve/pii/S3117863426000092>
(visited on 06/13/2026).

\[4\] J. Mlinarec et al. “Temporal and Spatial Dynamics of the Lotic
Fish Communities: A Comparison of Coffee Filter‐Based Passive eDNA
Collection Versus Active eDNA Filtering”. En. In: *Environmental DNA*
7.2 (Mar. 2025), p. e70065. ISSN: 2637-4943, 2637-4943. DOI:
[10.1002/edn3.70065](https://doi.org/10.1002/edn3.70065). URL:
<https://onlinelibrary.wiley.com/doi/10.1002/edn3.70065> (visited on
09/15/2026).

\[5\] M. Povž et al. *Freshwater fish and lampreys in Slovenia \[in
Slovene\]*. Si. Ljubljana: Zavod Umbra, 2015.

\[6\] M. Povž et al. “The Updated List of the Non-Native Freshwater
Fishes in Slovenia with Note of their Potential Impact in Inland
Waters”. En. In: *Pakistan Journal of Zoology Supplementary Series* 13
(2018), pp. 1–7.
