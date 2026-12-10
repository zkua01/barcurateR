library(tidyverse)
library(seqinr)
library(stringr)

out_root <- "data-raw/slovenian_fish"
raw_dir <- file.path(out_root, "raw")
processed_dir <- file.path(out_root, "processed")

## Load taxonomy table
taxonomy_table <- read.csv(file.path(processed_dir, "slovenian_fish_taxonomy.csv"))

## Local supplemental sequences

local_raw <- read.fasta("data-raw/slovenian_fish/raw/ribe_sava_mlinarec_20261103.fasta", as.string = TRUE)

local_csv <- data.frame(species_name = sapply(local_raw, attr, "Annot"), sequence = sapply(local_raw, paste, collapse = ""), stringsAsFactors = FALSE) |>
  mutate(species_name = str_trim(str_replace_all(species_name, ">", "")))

write.csv(local_csv, "data-raw/slovenian_fish/raw/ribe_sava_mlinarec_20261103.csv", row.names = FALSE)

## BOLD sequences

bold_full_raw <- read_tsv("data-raw/slovenian_fish/raw/bold_fish_202612091437.tsv", show_col_types = FALSE) |>
  filter(!is.na(species)) |>
  distinct()
bold_subset <- bold_full_raw |>
  filter(str_to_lower(species) %in% str_to_lower(taxonomy_table$species)) |>
  select(seq_type = marker_code,
         sequence_id = processid,
         species_name = species,
         sequence = nuc,
         length = nuc_basecount,
         f_primer = primers_forward,
         r_primer = primers_reverse)

write.csv(bold_subset, file.path(raw_dir, "bold_sequence_raw.csv"))
