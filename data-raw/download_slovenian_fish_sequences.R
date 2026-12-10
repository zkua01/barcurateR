# ============================================================
# data-raw/download_slovenian_fish_sequences.R
#
# Comprehensive, resumable, reproducible NCBI download for the
# Slovenian fish species list. Designed for the barcurateR
# curation workflow.
#
# Key design changes from previous versions:
#  - Query is SHORT and uses NCBI's native mitochondrial
#    filters (mitochondrion[Filter] and gene_in_mitochondrion[PROP])
#    instead of enumerating every possible title phrase.
#    This avoids E-utilities query truncation.
#  - Marker classification is performed POST-FETCH using
#    barcurateR's own marker patterns, not a fragile header regex.
#  - All mitochondrial records are retained; classification only
#    labels them for downstream use.
# ============================================================

required_pkgs <- c("rentrez", "readr", "dplyr", "tibble", "purrr", "tidyr", "stringr")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
suppressPackageStartupMessages({library(dplyr); library(readr); library(stringr)})

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

# ------------------------------------------------------------
# 1. Configuration
# ------------------------------------------------------------
species_csv <- "data-raw/slovenian_fish_species.csv"
out_root <- "data-raw/slovenian_fish"
cache_dir <- file.path(out_root, "cache")
manifest_dir <- file.path(out_root, "manifest")
raw_dir <- file.path(out_root, "raw")
processed_dir  <- file.path(out_root, "processed")
for (d in c(cache_dir, manifest_dir, raw_dir, processed_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

overwrite <- TRUE # Set TRUE for a fresh comprehensive run
use_rrna_query <- FALSE # second query to catch amplicons without organelle annotation
strict_gate <- FALSE # Set TRUE to stop if any species yields 0 sequences
batch_size <- 200
has_key <- nzchar(Sys.getenv(("ENTREZ_KEY")))
if (has_key) rentrez::set_entrez_key(Sys.getenv("ENTREZ_KEY"))
request_delay <- if (has_key) 0.12 else 0.4
message("API Key: ", if (has_key) "present (10 req/s)" else "absent (3 req/s)")
list_key <- substr(unname(tools::md5sum(species_csv)), 1, 8)
message("Species-list key: ", list_key)

# ------------------------------------------------------------
# 2. Read species table
# ------------------------------------------------------------
if (!file.exists(species_csv)) stop("Species table not found: ", species_csv)

species_table <- readr::read_csv(species_csv, show_col_types = FALSE)
if (!"species" %in% names(species_table)) stop("Need a 'species' column.")

alien_spp <- c("Salvelinus fontinalis", "Salvelinus umbla", "Oncorhynchus mykiss", "Coregonus lavaretus", "Micropterus salmoides", "Lepomis gibbosus", "Ameiurus nebulosus", "Gambusia holbrooki", "Hypophthalmichthys molitrix", "Hypophthalmichthys nobilis", "Ctenopharyngodon idella", "Pseudorasbora parva", "Carassius gibelio", "Carassius auratus", "Clarias gariepinus", "Ameiurus melas", "Oreochromis niloticus", "Mylopharyngodon piceus", "Polyodon spathula", "Acipenser baerii", "Ponticola kessleri", "Oncorhynchus kisutch", "Babka gymnotrachelus", "Neogobius fluviatilis", "Neogobius melanostomus")

species_table <- species_table |> 
  mutate(species = str_squish(species)) |>
  filter(nzchar(species), !grepl(" sp\\.$", species)) |>
  distinct(species, .keep_all = TRUE) |>
  mutate(genus = sub(" .*", "", species),
  kingdom = if("kingdom" %in% names(species_table)) kingdom else "Animalia",
  phylum = if("phylum" %in% names(species_table)) phylum else "Chordata",
  occurrence = ifelse(species %in% alien_spp, "alien", "native"))

species_table |> 
  select(dplyr::any_of(c("species", "genus", "family", "order", "class", "phylum", "kingdom", "occurrence"))) |>
  readr::write_csv(file.path(processed_dir, "slovenian_fish_taxonomy.csv"))

all_spp <- unique(species_table$species)
message("Loaded ", length(all_spp), " valid species.")

# ------------------------------------------------------------
# 3. Helpers
# ------------------------------------------------------------

with_retry <- function(expr, max_retries = 5, delay = 3) {
  msg <- NULL
  for (i in seq_len(max_retries)) {
    res <- tryCatch(expr(), error = function(e) e)
    if (!inherits(res, "error")) return(res)
    msg <- conditionMessage(res)
    if (grepl("^NON-TRANSIENT:", msg)) stop(msg, call. = FALSE)
    message("    Attempt ", i, " failed: ", msg)
    Sys.sleep(delay)
  }
  stop("Max retries reached: ", msg, call. = FALSE)
}

is_transient <- function(msg) {
  grepl("timeout|timed out|HTTP status 5|50[0-9]|temporarily unavailable|rate limit|too many requests|connection reset|could not resolve",
        msg, ignore.case = TRUE)
}

esearch <- function(db, term, retmax = 200) {
  res <- tryCatch(rentrez::entrez_search(db = db, term = term, retmax = retmax),
                  error = function(e) e)
  if (!inherits(res, "error")) return(res)
  if (is_transient(conditionMessage(res))) stop(conditionMessage(res), call. = FALSE)
  stop("NON-TRANSIENT: ", conditionMessage(res), call. = FALSE)
}

normalize_sums <- function(sums, uids = NULL) {
  if (is.null(sums) || !is.list(sums) || length(sums) == 0) return(NULL)
  if (!is.list(sums[[1]])) sums <- list(sums)
  sums <- sums[vapply(sums, is.list, logical(1))]
  if (!length(sums)) return(NULL)
  if (is.null(names(sums)) || any(!nzchar(names(sums)))) {
    if (!is.null(uids) && length(uids) == length(sums)) names(sums) <- as.character(uids)
  }
  sums
}

acc_base <- function(x) sub("\\..*$", "", x)

# ------------------------------------------------------------
# 4. TAXID Validation Gate
# ------------------------------------------------------------

tx_cache_file <- file.path(cache_dir, paste0("species_taxid_", list_key, ".rds"))
tx_map <- if (file.exists(tx_cache_file)) readRDS(tx_cache_file) else list()

fish_divisions <- c("ray-finned fishes", "lampreys")

resolve_taxid <- function(sp, family = NA_character_){
  if (!is.null(tx_map[[sp]]) && !is.na(tx_map[[sp]]$taxid)) return(tx_map[[sp]])
  r <- with_retry(\() esearch("taxonomy", sprintf('"%s"[Scientific Name]', sp)))
  if (r$count == 0)
    r <- with_retry(\() esearch("taxonomy", sprintf('"%s"[All Names]', sp)))
  if (r$count == 0) {
    out <- list(taxid = NA_integer_, status = "unresolved_name", scientific = NA_character_, rank = NA_character_, division = NA_character_)
    tx_map[[sp]] <<- out
    return(out)
  }
  sums <- normalize_sums(with_retry(\() rentrez::entrez_summary(db = "taxonomy", id = r$ids)), r$ids)
  Sys.sleep(request_delay)
  cand <- purrr::keep(sums, function(s)
    identical(tolower(s$rank %||% ""), "species") && any(vapply(fish_divisions, function(d) grepl(d, s$division %||% "", ignore.case = TRUE), logical(1))))
  
  if (!length(cand)){
    s <- sums[[1]]
    out <- list(taxid = NA_integer_, 
                status = "rank_or_division_mismatch",
                scientific = s$scientificname %||% NA_character_,
                rank = s$rank %||% NA_character_,
                division = s$division %||% NA_character_)
    tx_map[[sp]] <<- out
    return(out)
  }
  s <- cand[[1]]
  out <- list(taxid = as.integer(s$taxid),
              status = if(length(cand) > 1) "resolved_among_homonyms" else "resolved",
              scientific = s$scientificname %||% NA_character_,
              rank = s$rank %||% NA_character_,
              division = s$division %||% NA_character_)
  tx_map[[sp]] <<- out
  out
}

message("\n>>> Validating species names against NCBI Taxonomy...")
tx <- purrr::map2(all_spp, species_table$family %||% rep(NA_character_, length(all_spp)),
                  resolve_taxid)
saveRDS(tx_map, tx_cache_file)

taxid_table <- tibble(
  species = all_spp,
  taxid = vapply(tx, function(z) z$taxid, integer(1)),
  status = vapply(tx, function(z) z$status, character(1)),
  scientific = vapply(tx, function(z) z$scientific %||% NA_character_, character(1)),
  rank = vapply(tx, function(z) z$rank %||% NA_character_, character(1)),
  division = vapply(tx, function(z) z$division %||% NA_character_, character(1))
)

readr::write_csv(taxid_table, file.path(processed_dir, "species_taxid_validation.csv"))

bad <- taxid_table |> filter(is.na(taxid))
if(nrow(bad)) {
  message("\n!! UNRESOLVED / MISMATCHED NAMES — fix the species list before retrieval:")
  print(bad, n = Inf)
  stop("Aborting: ", nrow(bad), " species could not be validated.")
}
mismatch <- taxid_table |> filter(tolower(scientific) != tolower(species))
if(nrow(mismatch)){
  message("\nNote: NCBI accepted name differs from checklist (synonym resolved):")
  print(mismatch, n = Inf)
}
species_table$taxid <- taxid_table$taxid

# ------------------------------------------------------------
# SIMPLIFIED QUERY: short, robust, avoids truncation
# ------------------------------------------------------------

q_mito <- function(tx) sprintf("txid%d[Organism:exp] AND mitochondrion[Filter]", tx)
q_rrna <- function(tx) sprintf(paste0("txid%d[Organism:exp] AND (12S[Title] OR 16S[Title] ", "AND 100:2000[SLEN] AND NOT (18S[Title] OR 28S[Title])"), tx)

parse_fasta_text <- function(fasta_text) {
  fasta_text <- gsub("\r", "", fasta_text %||% "")
  if (!nzchar(fasta_text)) return(tibble())
  records <- strsplit(fasta_text, "\n>", fixed = TRUE)[[1]]
  records[1] <- sub("^>", "", records[1])
  purrr::map(records, function(rec) {
    lines <- strsplit(rec, "\n", fixed = TRUE)[[1]]
    header <- lines[1]
    seq <- gsub("[[:space:]]", "", paste(lines[-1], collapse = ""))
    tibble(accession = sub("\\s.*$", "", header), header = header, sequence = seq)
  }) |> purrr::list_rbind() |> filter(nzchar(sequence))
}

# ------------------------------------------------------------
# POST-FETCH MARKER CLASSIFICATION using barcurateR patterns
# ------------------------------------------------------------
classify_marker <- function(header) {
  is_nuc <- grepl("\\b18s\\b|\\b28s\\b|nuclear|internal transcribed|\\bITS[12]\\b", header, ignore.case = TRUE)
  n_12s <- as.integer(!is_nuc & (grepl("12s|mt-rnr1|12s ribosomal rna|rrns|small subunit ribosomal", header, ignore.case = TRUE)))
  n_16s <- as.integer(!is_nuc & (grepl("16s|mt-rnr2|16s ribosomal rna|rrnl|large subunit ribosomal", header, ignore.case = TRUE)))
  n_coi <- as.integer(grepl("\\bcoi\\b|\\bco1\\b|\\bcox1\\b|\\bcoxi\\b|cytochrome c oxidase subunit (1|i)|mt-co1", header, ignore.case = TRUE))
  n_cytb <- as.integer(grepl("\\bcytb\\b|cytochrome b|mt-cyb", header, ignore.case = TRUE))
  n_nd <- as.integer(grepl("\\bnd[1-6]\\b|nadh dehydrogenase", header, ignore.case = TRUE))
  n_atp  <- as.integer(grepl("\\batp[68]\\b|atp synthase", header, ignore.case = TRUE))
  is_genome <- grepl("complete genome|complete mitochondrial|complete mtdna|mitogenome", header, ignore.case = TRUE)
  total <- n_12s + n_16s + n_coi + n_cytb + n_nd + n_atp
  
  dplyr::case_when(
    is_nuc & total == 0 ~ "nuclear_rRNA",
    is_genome ~ "complete_genome",
    total >= 2 ~ "multi_marker",
    n_12s == 1 ~ "12S",
    n_16s == 1 ~ "16S",
    n_coi == 1 ~ "COI",
    n_cytb == 1 ~ "CYTB",
    n_nd == 1 ~ "ND",
    n_atp == 1 ~ "ATP",
    TRUE ~ "other_mito"
  )
}

attach_meta <- function(pf, sums) {
  if (!is.null(sums) && length(sums)) {
    meta <- data.frame(
      acc_base = acc_base(vapply(sums, function(s) s$caption %||% NA_character_, character(1))),
      uid = names(sums),
      ncbi_taxid = vapply(sums, function(s) as.integer(s$taxid %||% NA_integer_), integer(1)),
      stringsAsFactors = FALSE)
    pf$acc_base <- acc_base(pf$accession)
    pf <- dplyr::left_join(pf, meta, by = "acc_base")
    pf$acc_base <- NULL
  } else {
    pf$uid <- NA_character_
    pf$ncbi_taxid <- NA_integer_ 
  }
  pf$marker <- classify_marker(pf$header)
  pf
}

# ------------------------------------------------------------
# Species resolution
# ------------------------------------------------------------
map_file <- file.path(cache_dir, paste0("taxid_species_map_", list_key, ".rds"))
resolve_species <- function(taxids){
  map <- if (file.exists(map_file)) readRDS(map_file) else list()
  new_ids <- setdiff(unique(as.character(taxids[!is.na(taxids)])), names(map))
  if (length(new_ids) > 0) {
    for (ch in split(new_ids, ceiling(seq_along(new_ids) / 100))) {
      sums <- normalize_sums(with_retry(\() rentrez::entrez_summary(db = "taxonomy", id = ch)), ch)
      Sys.sleep(request_delay)
      for (s in sums) {
        sci <- s$scientificname %||% NA_character_
        cand <- if (!is.na(sci) && sci %in% all_spp) sci else NA_character_
        if (is.na(cand) && !is.na(sci)){
          g <- sub(" .*", "", sci)
          hit <- all_spp[startsWith(all_spp, paste0(g, " "))]
          if (length(hit) == 1L) cand <- hit
        }
        if (!is.na(cand) && grepl("\\bx\\b|hybrid", sci, ignore.case = TRUE)) cand <- NA_character_
        map[[as.character(s$taxid)]] <- cand
      }
    }
    saveRDS(map, map_file)
  }
  vapply(as.character(taxids), function(t) if (!is.null(map[[t]])) map[[t]] else NA_character_, character(1), USE.NAMES = FALSE)
}

# ------------------------------------------------------------
# 5. UID snapshot and resumable fetch
# ------------------------------------------------------------
capture_uids <- function(sp, tx) {
  mf_path <- file.path(manifest_dir, paste0(gsub(" ", "_", sp), "_manifest.rds"))
  mf_old <- if (!overwrite && file.exists(mf_path)) readRDS(mf_path) else NULL
  term <- if (use_rrna_query) c(mito = q_mito(tx), rrna = q_rrna(tx)) else c(mito = q_mito(tx))
  if (!is.null(mf_old) && identical(mf_old$query, term)) return(mf_old)
  
  message("  Searching: ", sp, " (taxid ", tx, ")")
  per_query <- list()
  uid_sets <- list()
  truncated <- character(0)
  short <- character(0)
  
  for (nm in names(term)){
    Sys.sleep(request_delay)
    cnt <- as.integer(with_retry(\() esearch("nuccore", term[[nm]], 0))$count %||% 0L)
    ids <- character(0)
    if (cnt > 0){
      Sys.sleep(request_delay)
      ids <- as.character(with_retry(\() esearch("nuccore", term[[nm]], min(cnt, 100000L)))$ids)
      if (cnt > 100000L) {
        message("    WARNING ", sp, "/", nm, ": count exceeds retmax cap")
      truncated <- c(truncated, nm)
      } else if (length(ids) != cnt){
        message("    WARNING ", sp, "/", nm, ": got ", length(ids), " of ", cnt, " UIDs")
        short <- c(short, nm)
      }
    }
    per_query[[nm]] <- cnt
    uid_sets[[nm]] <- ids
  }
  uids <- sort(unique(unlist(uid_sets, use.names = FALSE)))
  mf <- list(
    species = sp, 
    taxid = tx,
    query = term,
    date = format(Sys.time(), "%F %T"),
    n_per_query = per_query,
    n_rrna_only = length(setdiff(uid_sets$rrna %||% character(0), uid_sets$mito %||% character(0))),
    n_expected = length(uids), 
    uids = uids,
    truncated = truncated,
    short_fetch = short,
    failed_uids = character(0)
  )
  saveRDS(mf, mf_path)
  mf
}

placeholder_row <- function(sp) {
  tibble(
    species_query = sp, 
    uid = NA_character_, 
    accession = NA_character_,
    ncbi_taxid = NA_integer_, 
    sequence = NA_character_,
    header = NA_character_, 
    marker = NA_character_,
    species_resolved = NA_character_, 
    species_check = NA_character_
  )
}

dedup_rows <- function(d) {
  if (is.null(d) || nrow(d) == 0) return(d)
  d$.key <- ifelse(
    !is.na(d$accession), acc_base(d$accession),
    ifelse(!is.na(d$uid), paste0("uid:", d$uid), paste0("seq:", d$sequence))
  )
  d <- d |> arrange(desc(!is.na(uid))) |> distinct(.key, .keep_all = TRUE)
  d$.key <- NULL
  d
}

fetch_species <- function(sp, tx) {
  cache_file <- file.path(cache_dir, paste0("ncbi_", gsub(" ", "_", sp), "_", list_key, ".rds"))
  cached <- if (!overwrite && file.exists(cache_file)) readRDS(cache_file) else NULL
  
  mf <- capture_uids(sp, tx)
  if (length(mf$uids) == 0) {
    mf$n_parsedd <- 0L
    mf$n_kept <- 0L
    mf$date_retrieved <- format(Sys.time(), "%F %T")
    saveRDS(mf, file.path(manifest_dir, paste0(gsub(" ", "_", sp), "_manifest.rds")))
    return(placeholder_row(sp))
  } 
  
  todo <- setdiff(as.character(mf$uids), if (!is.null(cached)) as.character(cached$uid) else character(0))
  parsed <- list()
  failed <- character(0)
  
  if (length(todo) > 0) {
    for (ch in split(todo, ceiling(seq_along(todo) / batch_size))) {
      fasta <- tryCatch(
        with_retry(\() rentrez::entrez_fetch(db = "nuccore", id = ch, rettype = "fasta")), error = function(e){
          message("    fetch failed (", length(ch), " uids): ", conditionMessage(e))
          NULL
        })
      Sys.sleep(request_delay)
      if (is.null(fasta)){ failed <- c(failed, ch)
      next}
      sums <- tryCatch({
        s <- normalize_sums(with_retry(\() rentrez::entrez_summary(db = "nuccore", id = ch)), ch)
        Sys.sleep(request_delay)
        s
      }, error = function(e){
        message("    summary failed (metadata NA): ", conditionMessage(e))
        NULL
      })
      
      rows <- tryCatch(attach_meta(parse_fasta_text(fasta), sums), error = function(e) NULL)
      if (is.null(rows) || nrow(rows) == 0)
        rows <- tryCatch(attach_meta(parse_fasta_text(fasta), NULL), error = function(e) NULL)
      if (is.null(rows) || nrow(rows) == 0) { failed <- c(failed, ch)
      next}
      parsed[[length(parsed)+1]] <- rows
    }
  }
  
  if (length(parsed) > 0) {
    new_rows <- purrr::list_rbind(parsed) |> mutate(species_query = sp)
    out <- dplyr::bind_rows(cached, new_rows)
  } else {
    out <- cached
  }
  
  if (is.null(out) || nrow(out) == 0) return(placeholder_row(sp))
  
  out <- dedup_rows(out)
  
  # Resolve species
  out$species_resolved <- resolve_species(out$ncbi_taxid)
  out$species_check <- dplyr::case_when(
    is.na(out$sequence) ~ "placeholder",
    !nzchar(out$sequence) ~ "empty",
    is.na(out$ncbi_taxid) ~ "metadata_missing",
    is.na(out$species_resolved) ~ "off_list_or_hybrid",
    out$species_resolved == out$species_query ~ "consistent",
    TRUE  ~ "subspecies_or_synonym"
  )
  
  saveRDS(out, cache_file)
  
  mf$failed_uids <- failed
  mf$n_parsed <- nrow(out)
  mf$n_kept <- nrow(out)
  mf$date_retrieved <- format(Sys.time(), "%F %T")
  saveRDS(mf, file.path(manifest_dir, paste0(gsub(" ", "_", sp), "_manifest.rds")))
  
  if (length(failed) > 0) {
    message("    WARNING: ", length(failed), " uids failed for ", sp,
            " (recorded in manifest; rerun to top up).")
  }
  out
}

# ------------------------------------------------------------
# 6. Run
# ------------------------------------------------------------
failed_species <- character(0)

species_results <- purrr::map2(species_table$species, species_table$taxid, function(sp, tx) {
  tryCatch(fetch_species(sp, tx), error = function(e) {
      message("  SPECIES FAILED: ", sp, " — ", conditionMessage(e))
      failed_species <<- c(failed_species, sp)
      placeholder_row(sp)
    }
  )
})

all_ncbi <- purrr::list_rbind(species_results) |>
  dplyr::rename(species = species_query) |>
  dedup_rows() |> 
  mutate(source = "ncbi",
         seq_type = marker,
         length = nchar(sequence))
kept <- all_ncbi |> filter(!is.na(sequence), nzchar(sequence))

# ------------------------------------------------------------
# 7. Retrieval audit and completeness record
# ------------------------------------------------------------

yield <- purrr::map_dfr(
  list.files(manifest_dir, pattern = "_manifest\\.rds$", full.names = TRUE),
  function(f) {
    m <- readRDS(f)
    tibble(
      species = m$species,
      taxid = m$taxid %||% NA_integer_,
      n_mito_query = m$n_per_query$mito %||% NA_integer_,
      n_rrna_query = m$n_per_query$rrna %||% NA_integer_,
      n_rrna_only = m$n_rrna_only %||% NA_integer_,
      n_expected = m$n_expected %||% NA_integer_,
      n_kept = m$n_kept %||% NA_integer_,
      n_failed = length(m$failed_uids),
      truncated = paste(m$truncated %||% character(0), collapse = ";"),
      short_fetch = paste(m$short_fetch %||% character(0), collapse = ";"),
      date_retrieved = m$date_retrieved %||% NA_character_
    )
  }) |>
  mutate(n_downloaded = vapply(species, function(s) sum(all_ncbi$species == s), integer(1)))

readr::write_csv(yield, file.path(processed_dir, "retrieval_yield.csv"))

message("\n=== Retrieval audit: species needing attention ===")
print(yield |> filter(is.na(n_expected) | n_expected == 0 | n_downloaded == 0 | n_failed > 0), n = Inf)

zero_yield <- setdiff(all_spp, unique(kept$species))
if (length(zero_yield) > 0) {
  readr::write_lines(zero_yield, file.path(processed_dir, "zero_yield_species.txt"))
  message("\nZERO-YIELD SPECIES (", length(zero_yield), "): ",
          paste(zero_yield, collapse = ", "))
  if (strict_gate) stop("Completeness gate failed: species with no sequences.")
}
if (length(failed_species) > 0) readr::write_lines(failed_species, file.path(processed_dir, "failed_species.txt"))

mism <- kept |> filter(species_check == "subspecies_or_synonym") |>
  count(species, species_resolved, name = "n")
if (nrow(mism) > 0) {
  message("\nQuery label vs resolved taxon (synonym / concept mismatch):")
  print(mism, n = Inf)
}
readr::write_csv(mism, file.path(processed_dir, "label_mismatches.csv"))

# ------------------------------------------------------------
# 7. Summary and outputs — shaped for barcurateR
# ------------------------------------------------------------

kept |> filter(species_check == "off_list_or_hybrid") |> readr::write_csv(file.path(processed_dir, "off_list_records.csv"))
kept <- kept |> filter(species_check != "off_list_or_hybrid")

message("\n=== Download summary ===")
message("Total records fetched: ", nrow(all_ncbi))
message("Records with sequences: ", nrow(kept))
message("Species represented: ", length(unique(kept$species)))

print(kept |> count(marker, sort = TRUE))
print(kept |> count(species_check, sort = TRUE))



today <- format(Sys.Date(), "%Y%m%d")
stamped <- file.path(raw_dir, paste0("ncbi_sequence_raw_", today, ".csv"))
working <- file.path(raw_dir, "ncbi_sequence_raw.csv")

readr::write_csv(kept, stamped)
file.copy(stamped, working, overwrite = TRUE)

message("\nSaved snapshot: ", stamped)
message("Saved working copy: ", working)
message("Finished script successfully!")
