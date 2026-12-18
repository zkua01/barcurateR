#' Parse and standardize source sequence tables
#'
#' @description
#' Functions to extract marker information from sequence descriptions and
#' parse raw source tables into the standardized barcurateR schema.
#'
#' * `rb_default_marker_patterns()`: Returns the default regular expressions
#'   used to detect common mitochondrial and ribosomal markers.
#' * `rb_extract_markers()`: Extracts marker type and completeness from a
#'   free-text sequence description.
#' * `rb_parse_source_table()`: Parses a raw source table into the
#'   standardized schema used by downstream QC and curation functions.
#'
#' @details
#' The standardized schema used by barcurateR expects at least:
#'
#' * `species`
#' * `sequence`
#' * `seq_type`
#' * `source`
#'
#' Additional columns such as `sequence_id`, `description`, `length`,
#' and source-specific metadata may also be retained.
#'
#' `rb_parse_source_table()` uses a user-supplied `column_map` to rename
#' raw columns into the standardized schema. If a description column is
#' provided, marker type is inferred using `rb_extract_markers()` and then
#' simplified into standardized `seq_type` labels (e.g., "`COI`", "`other_unknown`").
#'
#' @param description Free-text sequence description, for example a GenBank
#'   definition line.
#' @param marker_patterns Named list mapping marker names to detection
#'   regular expressions.
#' @param genome_pattern Regular expression identifying complete genome
#'   records.
#' @param multi_gene_pattern Regular expression identifying multi-gene
#'   records.
#' @param other_gene_pattern Regular expression identifying non-marker gene
#'   mentions such as tRNA, ND, or ATP genes.
#' @param mito_context Regular expression identifying mitochondrial 
#'   flags from generic subunit phrases.
#' @param nuclear_context Regular expression identifying nuclear flags from
#'   generic subunit phrases.
#' @param raw Raw data frame as read from a source file.
#' @param source_name Short label for the source, for example `"ncbi"` or
#'   `"bold"`.
#' @param column_map A named character vector where the names are the desired 
#'   standardized column names and the values are the corresponding column names
#'   in `raw` (e.g., `c(species = "scientific_name")`).
#' @param marker_fn Function used to derive marker type from a description
#'   column. Default is `rb_extract_markers()`.
#' @param description_col Optional name of a free-text description column
#'   in `raw`.
#' @param min_length Minimum sequence length to retain. Default `1`.
#'
#' @return
#' * `rb_default_marker_patterns()` returns a named list of regular
#'   expressions.
#' * `rb_extract_markers()` returns a character string describing the
#'   detected marker and completeness, for example `"COI_partial"`,
#'   `"12S_unknown"`, `"genome_complete"`, `"multi_marker"`, or
#'   `"other_unknown"`.
#' * `rb_parse_source_table()` returns a standardized data frame.
#'
#' @examples
#' \dontrun{
#' raw_ncbi <- read.csv("ncbi_sequences.csv", stringsAsFactors = FALSE)
#'
#' parsed_ncbi <- rb_parse_source_table(
#'   raw_ncbi,
#'   source_name = "ncbi",
#'   column_map = c(
#'     sequence_id = "sequence_id",
#'     species = "species_query",
#'     sequence = "sequence"
#'   ),
#'   description_col = "description"
#' )
#' }
#'
#' @name rb_parse_sources
#' @family parsing
NULL

#' @rdname rb_parse_sources
#' @export
rb_default_marker_patterns <- function() {
  list(
    "12S" = "\\b12s\\b|mt-rnr1|\\brrns\\b",
    "16S" = "\\b16s\\b|mt-rnr2|\\brrnl\\b",
    "18S" = "\\b18s\\b",
    "28S" = "\\b28s\\b|\\b26s\\b",
    "COI" = paste0("\\bcoi\\b|\\bco1\\b|\\bcox1\\b|\\bcox i\\b|mt-co1|",
                    "cytochrome c oxidase subunit (1|i)\\b|cytochrome oxidase subunit (1|i)\\b"),
    "CYTB" = "\\bcytb\\b|cytochrome b\\b|mt-cyb\\b",
    "ND" = "\\bnd[1-6]\\b|nadh dehydrogenase",
    "ATP" = "\\batp[68]\\b|atp synthase"
  )
}

#' Simplify marker labels for downstream QC
#'
#' Internal helper that converts detailed marker labels returned by
#' `rb_extract_markers()` into clean `seq_type` values used by QC checks.
#'
#' @keywords internal
#' @noRd
rb_simplify_seq_type <- function(marker_label) {
  vapply(marker_label, function(label) {
    if (is.na(label) || !nzchar(label)) {
      return("other_unknown")
    }
    if (grepl(";", label)) {
      return("multi_marker")
    }
    # Genome records: simplify to "genome"
    # Completeness is captured separately in seq_status
    if (grepl("genome", label, ignore.case = TRUE)) {
      return("genome")
    }
    marker_base <- sub("_(partial|complete|unknown)$", "", label)
    if (grepl("^other", marker_base, ignore.case = TRUE)) {
      return("other_unknown")
    }
    marker_upper <- toupper(marker_base)
    known_markers <- c("COI", "12S", "16S", "18S", "28S", "CYTB")
    if (marker_upper %in% known_markers) {
      return(marker_upper)
    }
    "other_unknown"
  }, character(1), USE.NAMES = FALSE)
}

#' Extract completeness status from a detailed marker label
#'
#' Internal helper that splits the completeness suffix from labels
#' produced by [rb_extract_markers()]. Used by [rb_parse_source_table()]
#' to populate the `seq_status` column.
#'
#' @keywords internal
#' @noRd
rb_extract_completeness <- function(marker_label) {
  vapply(marker_label, function(label) {
    if (is.na(label) || !nzchar(label)) {
      return("unknown")
    }
    if (grepl(";", label)) {
      return("unknown")
    }
    if (grepl("_complete$", label)) {
      return("complete")
    }
    if (grepl("_partial$", label)) {
      return("partial")
    }
    "unknown"
  }, character(1), USE.NAMES = FALSE)
}

#' @rdname rb_parse_sources
#' @export
rb_extract_markers <- function(description,
                               marker_patterns = rb_default_marker_patterns(),
                               genome_pattern = "complete genome|mitogenome|complete mitochondrial|complete mtdna",
                               multi_gene_pattern = "genes for|gene for|rrna.*trna|trna.*rrna",
                               other_gene_pattern = "trna|transfer rna",
                               mito_context = "mitochondri|mtdna|mt-dna|\\bmt-",
                               nuclear_context = paste0("\\b18s\\b|\\b28s\\b|\\b26s\\b|nuclear|","internal transcribed|\\bits[12]\\b")) {
  if(length(description) != 1 || is.na(description) || !nzchar(description)){
    return("other_unknown")
  }
  
  desc_lower <- tolower(description)
  
  has_mito <- stringr::str_detect(desc_lower, mito_context)
  has_nuc <- stringr::str_detect(desc_lower, nuclear_context)
  
  hit <- vapply(marker_patterns, function(p) stringr::str_detect(desc_lower, p), logical(1))
  
  if (stringr::str_detect(desc_lower, "small subunit ribosomal|\\bssu rrna\\b")){
    tgt <- if (has_nuc) "18S" else if (has_mito) "12S" else NULL
    if (!is.null(tgt) && tgt %in% names(hit)) hit[tgt] <- TRUE
  }
  if (stringr::str_detect(desc_lower, "large subunit ribosomal|\\blsu rrna\\b")){
    tgt <- if (has_nuc) "28S" else if (has_mito) "16S" else NULL
    if (!is.null(tgt) && tgt %in% names(hit)) hit[tgt] <- TRUE
  }
  if (has_nuc && !has_mito) {
   drop <- intersect(c("16S"), names(hit))
   if (length(drop)) hit[drop] <- FALSE
  }
  
  present <- names(marker_patterns)[hit]
  
  if (has_nuc && length(present) == 0) return("nuclear_rRNA")
  if (stringr::str_detect(desc_lower, genome_pattern)) return("genome_complete")
  if (stringr::str_detect(desc_lower, "genome")) return("genome_unknown")

  detect_completeness <- function(marker_pattern) {
    p <- paste0("(?:", marker_pattern, ")")
    if (stringr::str_detect(desc_lower, paste0(p, ".*partial|partial.*", p))) "partial"
    else if (stringr::str_detect(desc_lower, paste0(p, ".*complete|complete.*", p))) "complete"
    else if (stringr::str_detect(desc_lower, "partial")) "partial"
    else if (stringr::str_detect(desc_lower, "complete")) "complete"
    else "unknown"
  }
  
  has_other <- stringr::str_detect(desc_lower, other_gene_pattern)
  is_multi <- length(present) >= 2 || stringr::str_detect(desc_lower, multi_gene_pattern) || (length(present) >= 1 && has_other)
  
  if (is_multi) {
    markers <- paste0(present, "_", vapply(present, function(m) detect_completeness(marker_patterns[[m]]), character(1)))
    if (has_other){
      comp <- if (stringr::str_detect(desc_lower, "partial")) "partial"
              else if (stringr::str_detect(desc_lower, "complete")) "complete" else "unknown"
      markers <- c(markers, paste0("other_", comp))
    }
    return(if (length(markers)) paste(unique(markers), collapse = ";") else "other_unknown")
  }
  
  if (length(present) == 1)
    return(paste0(present, "_", detect_completeness(marker_patterns[[present]])))
  
  "other_unknown"
}

#' @rdname rb_parse_sources
#' @export
rb_parse_source_table <- function(raw, source_name, column_map,
                                  marker_fn = rb_extract_markers,
                                  description_col = NULL,
                                  min_length = 1) {
  parsed <- rb_standardize_columns(raw, column_map)
  parsed$source <- source_name
  parsed$sequence <- rb_clean_sequence(parsed$sequence)
  parsed$length <- nchar(parsed$sequence)
  
  if (!is.null(description_col) && description_col %in% names(raw)) {
    detailed_labels <- vapply(raw[[description_col]], marker_fn, character(1))
    parsed$seq_type <- rb_simplify_seq_type(detailed_labels)
    parsed$seq_status <- rb_extract_completeness(detailed_labels)
  } else if (!"seq_type" %in% names(parsed)) {
    parsed$seq_type <- "other_unknown"
    parsed$seq_status <- "unknown"
  } else if (!"seq_status" %in% names(parsed)) {
    parsed$seq_status <- "unknown"
  }
  
  parsed <- parsed[
    !is.na(parsed$length) & parsed$length >= min_length,
    ,
    drop = FALSE
  ]
  row.names(parsed) <- NULL
  parsed
}

#' Prepare and trim raw DNA sequences
#'
#' @description
#' Utility functions for preparing raw DNA sequences during source
#' standardization.
#'
#' * `rb_reverse_complement()`: Returns the reverse complement of a DNA
#'   sequence.
#' * `rb_remove_primers()`: Removes matching forward and reverse primer
#'   sequences from the ends of a sequence, if present.
#'
#' @param dna_seq Character vector of DNA sequences.
#' @param sequence Character vector of DNA sequences to trim.
#' @param f_primer_seqs Character vector of forward primer sequences.
#'   Use `NA` if no forward primers should be removed.
#' @param r_primer_seqs Character vector of reverse primer sequences.
#'   Use `NA` if no reverse primers should be removed.
#'
#' @return
#' A character vector of transformed sequences.
#'
#' @details
#' `rb_remove_primers()` performs simple exact matching at sequence ends.
#' Forward primers are removed from the start of the sequence. Reverse
#' primers are reverse-complemented and removed from the end of the
#' sequence.
#'
#' @examples
#' \dontrun{
#' rb_reverse_complement("ATGC")
#'
#' rb_remove_primers(
#'   "ACGTACGTACGT",
#'   f_primer_seqs = "ACGT",
#'   r_primer_seqs = NA
#' )
#' }
#'
#' @name rb_sequence_prep
#' @family parsing
NULL

#' @rdname rb_sequence_prep
#' @export
rb_reverse_complement <- function(dna_seq) {
  complement <- chartr("ATCG", "TAGC", dna_seq)
  stringi::stri_reverse(complement)
}
           
#' @rdname rb_sequence_prep
#' @export
rb_remove_primers <- function(sequence, f_primer_seqs = NA_character_,
                               r_primer_seqs = NA_character_) {
  if (all(is.na(f_primer_seqs)) && all(is.na(r_primer_seqs))) return(sequence)

  for (f_primer in f_primer_seqs) {
    if (!is.na(f_primer) && startsWith(sequence, f_primer)) {
      sequence <- substr(sequence, nchar(f_primer) + 1, nchar(sequence))
      break
    }
  }
  for (r_primer in r_primer_seqs) {
    if (!is.na(r_primer)) {
      rc_primer <- rb_reverse_complement(r_primer)
      if (endsWith(sequence, rc_primer)) {
        sequence <- substr(sequence, 1, nchar(sequence) - nchar(rc_primer))
        break
      }
    }
  }
  sequence
}

#' Combine parsed sources and resolve ambiguous sequences
#'
#' @description
#' Functions to combine multiple standardized source tables and resolve
#' sequences that are assigned to multiple species.
#'
#' * `rb_combine_sources()`: Combines parsed source tables and removes
#'   duplicated species-sequence combinations.
#' * `rb_resolve_ambiguous()`: Detects and resolves sequences assigned to
#'   multiple species.
#'
#' @param source_list List of standardized source data frames.
#' @param species_col Name of the species column. Default `"species"`.
#' @param sequence_col Name of the sequence column. Default `"sequence"`.
#' @param data Standardized data frame to check for ambiguous sequences.
#' @param resolution_table Optional data frame resolving ambiguous
#'   sequences. Must contain an `action` column with values `"keep"`,
#'   `"combine"`, or `"drop"`.
#' @param on_unresolved Action to take when ambiguous sequences are found
#'   and no `resolution_table` is supplied. One of `"stop"`, `"warn"`,
#'   or `"drop"`. Default `"stop"`.
#' @param flag_output_path Optional path to write ambiguous rows for manual
#'   review before resolving.
#'
#' @return
#' * `rb_combine_sources()` returns a combined data frame with duplicated
#'   species-sequence combinations removed.
#' * `rb_resolve_ambiguous()` returns the input data frame with ambiguous rows 
#'   removed or replaced according to the `resolution_table` (or `on_unresolved` rules
#'   if no table is provided).
#'
#' @details
#' Ambiguous sequences are sequences that appear under more than one
#' species. These must be resolved before QC because downstream QC and
#' curation assume that each sequence is assigned to a single species.
#'
#' If a `resolution_table` is supplied, it should contain one row per
#' ambiguous sequence and an `action` column:
#'
#' * `"keep"`: keep the specified resolution.
#' * `"combine"`: combine records across species, pipe-joining values that
#'   differ across the ambiguous group.
#' * `"drop"`: remove the ambiguous sequence.
#'
#' If no `resolution_table` is supplied, `on_unresolved` controls the
#' behavior:
#'
#' * `"stop"`: stop with an error.
#' * `"warn"`: warn and return the data unchanged.
#' * `"drop"`: warn and remove ambiguous rows.
#'
#' @examples
#' \dontrun{
#' combined <- rb_combine_sources(
#'   list(ncbi_parsed, bold_parsed),
#'   species_col = "species",
#'   sequence_col = "sequence"
#' )
#'
#' resolved <- rb_resolve_ambiguous(
#'   combined,
#'   on_unresolved = "drop"
#' )
#' }
#'
#' @name rb_combine_resolve
#' @family parsing
NULL

#' @rdname rb_combine_resolve
#' @export
rb_combine_sources <- function(source_list, species_col = "species", sequence_col = "sequence") {
  combined <- dplyr::bind_rows(source_list)
  combined[[sequence_col]] <- rb_clean_sequence(combined[[sequence_col]])
  combined <- combined[!duplicated(combined[c(species_col, sequence_col)]), , drop = FALSE]
  row.names(combined) <- NULL
  combined
}

#' @rdname rb_combine_resolve
#' @export
rb_resolve_ambiguous <- function(data, species_col = "species", sequence_col = "sequence",
                                  resolution_table = NULL,
                                  on_unresolved = "stop",
                                  flag_output_path = NULL) {
  on_unresolved <- rb_match_arg(on_unresolved, c("stop","warn","drop"))

  dup_check <- data %>%
    dplyr::group_by(.data[[sequence_col]]) %>%
    dplyr::filter(dplyr::n_distinct(.data[[species_col]]) > 1) %>%
    dplyr::ungroup()

  if (nrow(dup_check) == 0) {
    return(data)
  }

  if (is.null(resolution_table)) {
    if (!is.null(flag_output_path)) {
      utils::write.csv(dup_check, flag_output_path, row.names = FALSE)
    }
    msg <- sprintf(
      "%d ambiguous sequences found (assigned to multiple species) with no resolution_table supplied.",
      nrow(dup_check)
    )
    if (on_unresolved == "stop") stop(msg, call. = FALSE)
    if (on_unresolved == "warn") { warning(msg, call. = FALSE); return(data) }
    if (on_unresolved == "drop") {
      warning(paste(msg, "Dropping them."), call. = FALSE)
      return(dplyr::anti_join(data, dup_check, by = sequence_col))
    }
  }

  # resolution_table expected to carry an `action` column: "keep" or "combine"
  if(!"action" %in% names(resolution_table)){
    stop("resolution_table must contain an 'action' column.", call.=FALSE)
  }
  action_normalized <- tolower(trimws(as.character(resolution_table$action)))
  
  action_normalized[is.na(action_normalized) | action_normalized == ""] <- "drop"
  action_normalized[!action_normalized %in% c("keep","combine","drop")] <- "drop"
  resolution_table$action <- action_normalized
  
  action_counts <- table(
    factor(resolution_table$action, levels = c("keep", "combine", "drop"))
  )
  
  if (action_counts[["drop"]] > 0) {
    warning(
      sprintf(
        "Dropped %d resolution row(s) because action was missing, blank, or 'drop'. Action counts: keep = %d, combine = %d, drop/blank = %d.",
        action_counts[["drop"]],
        action_counts[["keep"]],
        action_counts[["combine"]],
        action_counts[["drop"]]
      ),
      call. = FALSE
    )
  } else {
    message(
      sprintf(
        "Resolution table action counts: keep = %d, combine = %d.",
        action_counts[["keep"]],
        action_counts[["combine"]]
      )
    )
  }
  
  keep_rows <- resolution_table[resolution_table$action == "keep", , drop = FALSE]
  keep_rows$action <- NULL

  combine_rows <- resolution_table[resolution_table$action == "combine", , drop = FALSE]
  if (nrow(combine_rows) > 0) {
    combine_rows <- combine_rows %>%
      dplyr::group_by(.data[[sequence_col]]) %>%
      dplyr::summarise(
        dplyr::across(-dplyr::all_of("action"), ~ paste(unique(.x), collapse = "|")),
        .groups = "drop"
      )
  }

  data %>%
    dplyr::anti_join(resolution_table, by = sequence_col) %>%
    dplyr::bind_rows(keep_rows) %>%
    dplyr::bind_rows(combine_rows) %>%
    dplyr::distinct(.data[[species_col]], .data[[sequence_col]], .keep_all = TRUE)
}

#' Characterise nucleotide composition of DNA sequences
#'
#' Reports the character-class composition of sequences without modifying them.
#' Separates unambiguous bases, IUPAC ambiguity codes, gap characters and any
#' other characters, so that quality control can distinguish formatting
#' artefacts from genuine base-calling uncertainty.
#'
#' @param sequence Character vector of nucleotide sequences. Case is ignored.
#'   `NA` values are treated as empty strings.
#'
#' @return A [data.frame] with one row per input sequence:
#' \describe{
#'   \item{n_char}{Total characters in the stored string.}
#'   \item{n_acgt}{Count of unambiguous bases (A, C, G, T).}
#'   \item{n_dash}{Count of hyphen (`-`) characters.}
#'   \item{n_dot}{Count of period (`.`) characters.}
#'   \item{n_ambig}{Count of IUPAC ambiguity codes (R, Y, K, M, S, W, B, D, H, V, N).}
#'   \item{n_other}{Count of characters belonging to none of the above classes.}
#'   \item{n_gap_runs}{Number of contiguous runs of gap characters.}
#'   \item{max_gap_run}{Length of the longest contiguous gap run; 0 if none.}
#'   \item{n_base}{Biological length, `n_acgt + n_ambig`. Excludes gap characters.}
#'   \item{frac_ambig}{`n_ambig / n_base`; `NA` when `n_base` is 0.}
#' }
#'
#' @details
#' Gap characters are **not** stripped or altered. Their meaning is
#' context-dependent: they may be alignment padding, a genuine deletion
#' relative to other sequences in an alignment, or undetermined bases in the
#' source record. These cases cannot be distinguished from the character
#' alone, so they are reported separately and any normalisation is left to an
#' explicit, user-initiated step.
#'
#' IUPAC codes are retained as information. Use `n_base` as the denominator for
#' ambiguity fractions and as the length measure for marker-level checks;
#' `n_char` reflects the stored string and may be inflated by padding.
#'
#'
#' @examples
#' x <- rb_sequence_composition(c("ACGTACGT", "ACGT-ACGT", "ACGTNACGT", "ACGT..ACGT"))
#' x$n_char   # 8  9  9 10  (stored string)
#' x$n_base   # 8  8  9  8  (biological length)
#'
#' @name rb_sequence_composition
#' @family parsing
NULL

#' @rdname rb_sequence_composition
#' @export
rb_sequence_composition <- function(sequence) {
  s <- toupper(as.character(sequence))
  s[is.na(s)] <- ""
  runs <- stringr::str_extract_all(s, "[-.]+")
  n_a <- stringr::str_count(s, "A")
  n_c <- stringr::str_count(s, "C")
  n_g <- stringr::str_count(s, "G")
  n_t <- stringr::str_count(s, "T")
  n_acgt <- stringr::str_count(s, "[ACGT]")
  n_ambig <- stringr::str_count(s, "[RYKMSWBDHVN]")
  n_base <- n_acgt + n_ambig
  data.frame(
    n_char = nchar(s),
    n_a = n_a,
    n_c = n_c,
    n_g = n_g,
    n_t = n_t,
    n_acgt = n_acgt,
    n_dash = stringr::str_count(s, stringr::fixed("-")),
    n_dot = stringr::str_count(s, stringr::fixed(".")),
    n_ambig = n_ambig,
    n_other = stringr::str_count(s, "[^ACGTRYSWKMBDHVN.\\-]"),
    n_gap_runs = vapply(runs, length, integer(1)),
    max_gap_run = vapply(runs, function(x) if (length(x)) max(nchar(x)) else 0L, integer(1)),
    n_base = n_base,
    frac_ambig = ifelse(n_base > 0, n_ambig / n_base, NA_real_)
  )
}
