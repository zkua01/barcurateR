# tests/testthat/helper-mock-db.R
#
# Creates an in-memory SQLite database with generic table names
# and realistic columns for testing query and diagnostic functions.

create_mock_db <- function() {
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  
  ref_data <- data.frame(
    sequence_id = paste0("ID_", 1:6),
    unique_code = paste0("seq_", 1:6),
    species = c("Species A", "Species A", "Species B", "Species B", "Species C", "Species C"),
    genus = c("GenusA", "GenusA", "GenusB", "GenusB", "GenusC", "GenusC"),
    family = c("Fam1", "Fam1", "Fam1", "Fam1", "Fam2", "Fam2"),
    order = "Ord1",
    class = "Class1",
    phylum = "Phylum1",
    kingdom = "Kingdom1",
    seq_type = c("COI", "12S", "COI", "COI", "12S", "16S"),
    sequence = c("ACGT", "ACGT", "TTTT", "GGGG", "CCCC", "AAAA"),
    source = c("ncbi", "bold", "ncbi", "ncbi", "bold", "bold"),
    qc_flag = c("pass", "pass", "pass", "contaminant", "pass", "pass"),
    occurrence = c("native", "native", "introduced", NA, "native", "native"),
    habitat = c("freshwater", "freshwater", "marine", NA, "freshwater", "freshwater"),
    stringsAsFactors = FALSE
  )
  
  qc_data <- data.frame(
    unique_code = paste0("seq_", 1:6),
    species = c("Species A", "Species A", "Species B", "Species B", "Species C", "Species C"),
    qc_flag = c("pass", "pass", "pass", "contaminant", "pass", "pass"),
    stringsAsFactors = FALSE
  )
  
  gap_data <- data.frame(
    species = c("Species A", "Species B"),
    marker = c("COI", "COI"),
    gap_exists = c(TRUE, FALSE),
    stringsAsFactors = FALSE
  )
  
  amb_data <- data.frame(
    sequence = c("ACGT", "ACGT"),
    species = c("Species A", "Species X"),
    note = c("test ambiguity", "test ambiguity"),
    stringsAsFactors = FALSE
  )
  
  DBI::dbWriteTable(con, "reference_final", ref_data)
  DBI::dbWriteTable(con, "qc_reference", qc_data)
  DBI::dbWriteTable(con, "barcode_gap_metrics", gap_data)
  DBI::dbWriteTable(con, "ambiguous_sequences", amb_data)
  
  con
}

qc_fixture <- function(n = 1L, ...) {
  d <- data.frame(
    is_contaminant = rep(FALSE, n), is_numt = rep(FALSE, n),
    has_stop = rep(FALSE, n), frameshifted = rep(FALSE, n),
    has_short = rep(FALSE, n), div_result = rep(NA_character_, n),
    seq_type = rep("COI", n), n_gap_chars = rep(0L, n),
    n_ambiguous = rep(0L, n), frac_ambig = rep(0, n),
    frame_complete = rep(NA, n), codon_check_run = rep(NA, n),
    stringsAsFactors = FALSE)
  mods <- list(...)
  for (nm in names(mods)) d[[nm]] <- mods[[nm]]
  d
}

synthetic_orf <- function(n_codons = 200L, genetic_code = "2") {
  b <- c("A", "C", "G", "T")
  all_codons <- apply(expand.grid(b, b, b), 1, paste0, collapse = "")
  gc    <- Biostrings::getGeneticCode(genetic_code)
  stops <- names(gc)[gc == "*"]
  paste0(sample(setdiff(all_codons, stops), n_codons, replace = TRUE), collapse = "")
}

synthetic_orfs <- function(n_codons = 200L, seed = NULL) {
  if  (!is.null(seed)) set.seed(seed)
  out <- character(n)
  seen <- character(0)
  for (i in seq_len(n)) {
    repeat {s <- synthetic_orf(n_codons)
    if (!s  %in% seen) break}
    out[i] <- s
    seen <- c(seen, s)
  }
  out
}

skip_if_no_ml <- function() {
  for (p in c("parsnip", "recipes", "workflows", "rsample", "yardstick", "ranger")) {
    skip_if_not_installed(p)
  }
  skip_on_cran()
}

make_ml_training_data <- function(n_per_class = 50, seed = 42, separable = TRUE) {
  set.seed(seed)
  len <- if (separable) {
    c(rnorm(n_per_class, 200, 20), rnorm(n_per_class, 600, 50))
  } else {
    rnorm(2 * n_per_class, 400, 20)   # classes indistinguishable -> genuine uncertainty
  }
  data.frame(
    seq_type   = rep(c("12S", "COI"), each = n_per_class),
    length     = len,
    gc_content = runif(2 * n_per_class, 0.3, 0.6),
    at_content = runif(2 * n_per_class, 0.4, 0.7),
    gc_skew    = runif(2 * n_per_class, -0.2, 0.2),
    at_skew    = runif(2 * n_per_class, -0.2, 0.2),
    stringsAsFactors = FALSE
  )
}

train_test_model <- function(separable = TRUE, trees = 50) {
  rb_train_classifier(
    make_ml_training_data(separable = separable),
    label_col = "seq_type", trees = trees,
    mtry = 3, min_n = 2, prop = 0.7, seed = 42
  )
}