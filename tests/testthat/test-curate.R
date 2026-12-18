# ============================================================
# tests/testthat/test-curate.R
#
# Tests for the high-level rb_curate_reference() wrapper.
#
# Updated to include:
#   - taxonomy table (required)
#   - ambiguity checking before QC
#   - optional barcode gap analysis
#   - ambiguity archiving from CSV
#   - generic table names
# ============================================================


# ------------------------------------------------------------
# Helper: test data
# ------------------------------------------------------------

make_wrapper_test_data <- function() {
  
  set.seed(42)
  
  # Track all generated sequences so that no two species share the same sequence.
  seen <- character(0)
  
  make_unique_sequences <- function(n, length, generator = NULL) {
    out <- character(n)
    
    for (i in seq_len(n)) {
      repeat {
        candidate <- if(is.null(generator))
          paste(sample(c("A", "C", "G", "T"), length, replace = TRUE),collapse = "")
        else generator(length)
        if (!candidate %in% seen) break
      }
      out[i] <- candidate
      seen <<- c(seen, candidate)
    }
    out
  }
  
  # COI-like sequences: length 300
  coi_seqs <- make_unique_sequences(10, 300, generator = function(L) synthetic_orf(L/3))
  
  # 12S-like sequences: length 150
  s12_seqs <- make_unique_sequences(10, 150)
  
  # Unknown sequences that resemble COI in length but are still unique
  other_seqs <- make_unique_sequences(5, 300)
  
  data.frame(
    species = paste0("Species_", 1:25),
    sequence = c(coi_seqs, s12_seqs, other_seqs),
    seq_type = c(
      rep("COI", 10),
      rep("12S", 10),
      rep("other", 5)
    ),
    source = "test",
    stringsAsFactors = FALSE
  )
}

make_wrapper_taxonomy <- function(species) {
  data.frame(
    species = species,
    genus = paste0("Genus_", seq_along(species)),
    family = "Testidae",
    order = "Testorder",
    class = "Testclass",
    phylum = "Testphylum",
    kingdom = "Testkingdom",
    stringsAsFactors = FALSE
  )
}

skip_if_no_ml <- function() {
  for (p in c("parsnip", "recipes", "workflows", "rsample", "yardstick", "ranger")) {
    skip_if_not_installed(p)
  }
  skip_on_cran()
}

# ------------------------------------------------------------
# Basic wrapper: no ML, no barcode gap
# ------------------------------------------------------------

test_that("rb_curate_reference runs QC and exports SQLite without ML", {
  
  skip_if_not_installed("RSQLite")
  
  input_data <- make_wrapper_test_data()
  tax_table <- make_wrapper_taxonomy(unique(input_data$species))
  db_path <- tempfile(fileext = ".db")
  
  result <- rb_curate_reference(
    data = input_data,
    taxonomy_table = tax_table,
    run_classifier = FALSE,
    run_divergence = FALSE,
    run_barcode_gap = FALSE,
    db_path = db_path
  )
  
  expect_type(result, "list")
  expect_true(all(c("qc1", "qc2", "final_data", "db_path") %in% names(result)))
  
  # QC flags should be compiled
  expect_true("qc_flag" %in% names(result$qc1))
  
  # Row identifier is renamed to a provenance key, not dropped
  for (nm in c("qc1", "qc2", "final_data")) {
    expect_false(".curate_row_id" %in% names(result[[nm]]))
    expect_true("input_row_id" %in% names(result[[nm]]))
  }
  
  # No ML requested -> nothing ML-related returned or written
  expect_null(result$predictions)
  expect_null(result$ml_metrics)
  expect_null(result$ml_confusion)
  
  # Taxonomy columns should be present
  expect_true("kingdom" %in% names(result$final_data))
  expect_true("genus" %in% names(result$final_data))
  
  # SQLite database should exist and contain the generic table names
  expect_true(file.exists(db_path))
  
  con <- DBI::dbConnect(RSQLite::SQLite(), db_path)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  tables <- DBI::dbListTables(con)
  
  expect_true(all(c("reference_final", "qc_pass1") %in% tables))
  expect_false(any(c("ml_predictions", "ml_metrics", "ml_confusion") %in% tables))
  
  n_qc <- DBI::dbGetQuery(con, "SELECT COUNT(*) AS n FROM qc_pass1")$n
  n_ref <- DBI::dbGetQuery(con, "SELECT COUNT(*) AS n FROM reference_final")$n
  expect_equal(n_qc, nrow(input_data))
  expect_equal(n_ref, nrow(result$qc2))
})


# ------------------------------------------------------------
# Ambiguity checking
# ------------------------------------------------------------

test_that("rb_curate_reference stops on unresolved ambiguity by default", {
  
  ambiguous_input <- data.frame(
    species = c("Species A", "Species B"),
    sequence = c("ACGTACGTACGT", "ACGTACGTACGT"),
    seq_type = "COI",
    source = "test",
    stringsAsFactors = FALSE
  )
  
  tax_table <- make_wrapper_taxonomy(unique(ambiguous_input$species))
  
  expect_error(
    rb_curate_reference(
      ambiguous_input,
      taxonomy_table = tax_table,
      check_ambiguity = TRUE,
      on_ambiguous = "stop"
    ),
    "ambiguous"
  )
})


test_that("rb_curate_reference warns on unresolved ambiguity when on_ambiguous = 'warn'", {
  
  ambiguous_input <- data.frame(
    species = c("Species A", "Species B"),
    sequence = c("ACGTACGTACGT", "ACGTACGTACGT"),
    seq_type = "COI",
    source = "test",
    stringsAsFactors = FALSE
  )
  
  tax_table <- make_wrapper_taxonomy(unique(ambiguous_input$species))
  
  expect_warning(
    rb_curate_reference(
      ambiguous_input,
      taxonomy_table = tax_table,
      check_ambiguity = TRUE,
      on_ambiguous = "warn",
      db_path = NULL
    ),
    "ambiguous"
  )
})


test_that("rb_curate_reference ignores ambiguity when on_ambiguous = 'ignore'", {
  
  ambiguous_input <- data.frame(
    species = c("Species A", "Species B"),
    sequence = c("ACGTACGTACGT", "ACGTACGTACGT"),
    seq_type = "COI",
    source = "test",
    stringsAsFactors = FALSE
  )
  
  tax_table <- make_wrapper_taxonomy(unique(ambiguous_input$species))
  
  expect_no_error(
    rb_curate_reference(
      ambiguous_input,
      taxonomy_table = tax_table,
      check_ambiguity = TRUE,
      on_ambiguous = "ignore",
      db_path = NULL
    )
  )
})


test_that("rb_curate_reference skips ambiguity check when check_ambiguity = FALSE", {
  
  ambiguous_input <- data.frame(
    species = c("Species A", "Species B"),
    sequence = c("ACGTACGTACGT", "ACGTACGTACGT"),
    seq_type = "COI",
    source = "test",
    stringsAsFactors = FALSE
  )
  
  tax_table <- make_wrapper_taxonomy(unique(ambiguous_input$species))
  
  expect_no_error(
    rb_curate_reference(
      ambiguous_input,
      taxonomy_table = tax_table,
      check_ambiguity = FALSE,
      db_path = NULL
    )
  )
})


# ------------------------------------------------------------
# Taxonomy validation
# ------------------------------------------------------------

test_that("rb_curate_reference errors when taxonomy is incomplete and require_taxonomy = TRUE", {
  
  input_data <- make_wrapper_test_data()
  
  # Taxonomy table missing genus
  incomplete_tax <- data.frame(
    species = unique(input_data$species),
    family = "Testidae",
    order = "Testorder",
    class = "Testclass",
    phylum = "Testphylum",
    kingdom = "Testkingdom",
    stringsAsFactors = FALSE
  )
  
  expect_error(
    rb_curate_reference(
      data = input_data,
      taxonomy_table = incomplete_tax,
      require_taxonomy = TRUE,
      db_path = NULL
    ),
    "taxonomy"
  )
})


test_that("rb_curate_reference allows incomplete taxonomy when require_taxonomy = FALSE", {
  
  input_data <- make_wrapper_test_data()
  
  incomplete_tax <- data.frame(
    species = unique(input_data$species),
    family = "Testidae",
    stringsAsFactors = FALSE
  )
  
  expect_no_error(
    rb_curate_reference(
      data = input_data,
      taxonomy_table = incomplete_tax,
      require_taxonomy = FALSE,
      db_path = NULL
    )
  )
})


# ------------------------------------------------------------
# ML classification branch
# ------------------------------------------------------------

test_that("rb_curate_reference runs ML classification and updates seq_type", {
  
  skip_if_not_installed("parsnip")
  skip_if_not_installed("recipes")
  skip_if_not_installed("workflows")
  skip_if_not_installed("rsample")
  skip_if_not_installed("yardstick")
  skip_if_not_installed("ranger")
  skip_on_cran()
  
  input_data <- make_wrapper_test_data()
  tax_table <- make_wrapper_taxonomy(unique(input_data$species))
  
  result <- rb_curate_reference(
    data = input_data,
    taxonomy_table = tax_table,
    run_classifier = TRUE,
    run_divergence = FALSE,
    run_barcode_gap = FALSE,
    classifier_trees = 100,
    db_path = NULL
  )
  
  expect_type(result, "list")
  
  # Classifier should have trained
  expect_false(is.null(result$classifier))
  
  expect_false(is.null(result$predictions))
  expect_true("applied" %in% names(result$predictions))
  expect_true(all(result$predictions$prediction_source %in%
                    c("ML_high_confidence", "ML_low_confidence", "ML_too_short")))
  # applied implies high confidence
  expect_true(all(!result$predictions$applied |
                    result$predictions$prediction_source == "ML_high_confidence"))
  # exact link between predictions$applied and the qc1 -> qc2 change
  unk <- c("other", "other_unknown")
  expect_equal(sum(result$qc1$seq_type %in% unk) - sum(result$qc2$seq_type %in% unk),
               sum(result$predictions$applied))
  # pass-2 cbind must not duplicate columns
  expect_equal(anyDuplicated(names(result$qc2)), 0L)
  expect_equal(anyDuplicated(names(result$final_data)), 0L)
  
  # Temporary row ID should be removed
  expect_false(".curate_row_id" %in% names(result$final_data))
})


# ------------------------------------------------------------
# ML Classifier archiving
# ------------------------------------------------------------

test_that("ML run archives predictions, metrics and confusion matrix", {
  skip_if_no_ml(); skip_if_not_installed("RSQLite")
  d <- make_wrapper_test_data(); tax <- make_wrapper_taxonomy(unique(d$species))
  db <- tempfile(fileext = ".db")
  r <- rb_curate_reference(d, taxonomy_table = tax, run_classifier = TRUE,
                           classifier_trees = 100, db_path = db)
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  expect_true(all(c("ml_predictions", "ml_metrics", "ml_confusion") %in% DBI::dbListTables(con)))
  p <- DBI::dbReadTable(con, "ml_predictions")
  expect_equal(nrow(p), nrow(r$predictions))
  expect_true("seq_type_input" %in% names(p))
  expect_false("sequence" %in% names(p))          # slim projection
  expect_true(all(p$input_row_id %in% r$qc1$input_row_id))
  cm <- DBI::dbReadTable(con, "ml_confusion")
  expect_setequal(names(cm), c("truth", "predicted", "n"))
  expect_equal(sum(cm$n), nrow(r$classifier$test_results))
})

test_that("min_length rejects unknowns as ML_too_short and applies nothing", {
  skip_if_no_ml(); skip_if_not_installed("RSQLite")
  d <- make_wrapper_test_data(); tax <- make_wrapper_taxonomy(unique(d$species))
  db <- tempfile(fileext = ".db")
  r <- rb_curate_reference(d, taxonomy_table = tax, run_classifier = TRUE,
                           classifier_trees = 100, min_length = 1000, db_path = db)
  expect_true(all(r$predictions$prediction_source == "ML_too_short"))
  expect_true(all(r$predictions$final_type == "too_short"))
  expect_false(any(r$predictions$applied))
  expect_equal(sum(r$qc2$seq_type == "other"), 5)   # nothing reclassified
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  expect_true(all(DBI::dbReadTable(con, "ml_predictions")$prediction_source == "ML_too_short"))
})

test_that("no ml_predictions table when the classifier guard skips ML", {
  skip_if_not_installed("RSQLite")
  d <- make_wrapper_test_data()
  d$seq_type[d$seq_type == "other"] <- "COI"      # zero unknowns -> guard skips
  tax <- make_wrapper_taxonomy(unique(d$species))
  db <- tempfile(fileext = ".db")
  expect_message(
    r <- rb_curate_reference(d, taxonomy_table = tax, run_classifier = TRUE, db_path = db),
    "Skipping ML classification"
  )
  expect_null(r$classifier); expect_null(r$predictions)
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  tables <- DBI::dbListTables(con)
  expect_true("reference_final" %in% tables)
  expect_false("ml_predictions" %in% tables)
})

test_that("classifier failure does not abort the pipeline or the export", {
  skip_if_no_ml(); skip_if_not_installed("RSQLite")
  d <- make_wrapper_test_data(); tax <- make_wrapper_taxonomy(unique(d$species))
  db <- tempfile(fileext = ".db")
  testthat::local_mocked_bindings(
    rb_train_classifier = function(...) stop("simulated training failure")
  )
  expect_warning(
    r <- rb_curate_reference(d, taxonomy_table = tax, run_classifier = TRUE, db_path = db),
    "ML classification failed"
  )
  expect_null(r$classifier); expect_null(r$predictions)
  expect_true(file.exists(db))
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  expect_false("ml_predictions" %in% DBI::dbListTables(con))
})

test_that("NUMT-flagged rows are removed pre-ML (regression: is_numts typo)", {
  skip_if_not_installed("RSQLite")
  d <- make_wrapper_test_data(); tax <- make_wrapper_taxonomy(unique(d$species))
  numt_fa <- tempfile(fileext = ".fasta"); writeLines(">numt1\nACGTACGT", numt_fa)
  db <- tempfile(fileext = ".db")
  testthat::local_mocked_bindings(
    rb_screen_numts = function(sequence, ...) c(TRUE, rep(FALSE, length(sequence) - 1L))
  )
  r <- rb_curate_reference(d, taxonomy_table = tax, numt_fasta = numt_fa,
                           run_classifier = FALSE, db_path = db)
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  qc_ids  <- DBI::dbReadTable(con, "qc_pass1")$input_row_id
  ref_ids <- DBI::dbReadTable(con, "reference_final")$input_row_id
  expect_equal(length(qc_ids), nrow(d))
  expect_true(1L %in% qc_ids)        # retained in the audit table
  expect_false(1L %in% ref_ids)      # removed from the curated table
})

test_that("qc_pass1 is a superset of reference_final and joins to ml_predictions", {
  skip_if_no_ml(); skip_if_not_installed("RSQLite")
  d <- make_wrapper_test_data(); tax <- make_wrapper_taxonomy(unique(d$species))
  db <- tempfile(fileext = ".db")
  rb_curate_reference(d, taxonomy_table = tax, run_classifier = TRUE,
                      classifier_trees = 100, db_path = db)
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  orphan <- DBI::dbGetQuery(con, "
    SELECT COUNT(*) AS n FROM reference_final r
    LEFT JOIN qc_pass1 q ON r.input_row_id = q.input_row_id
    WHERE q.input_row_id IS NULL")$n
  expect_equal(orphan, 0)
  j <- DBI::dbGetQuery(con, "
    SELECT COUNT(*) AS n FROM ml_predictions p
    JOIN qc_pass1 q ON p.input_row_id = q.input_row_id")$n
  expect_equal(j, DBI::dbGetQuery(con, "SELECT COUNT(*) AS n FROM ml_predictions")$n)
})

test_that("rb_curate_reference respects custom ML table names", {
  skip_if_no_ml(); skip_if_not_installed("RSQLite")
  d <- make_wrapper_test_data(); tax <- make_wrapper_taxonomy(unique(d$species))
  db <- tempfile(fileext = ".db")
  rb_curate_reference(d, taxonomy_table = tax, run_classifier = TRUE,
                      classifier_trees = 100, db_path = db,
                      predictions_table = "my_preds", metrics_table = "my_metrics",
                      confusion_table = "my_conf")
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  tables <- DBI::dbListTables(con)
  expect_true(all(c("my_preds", "my_metrics", "my_conf") %in% tables))
  expect_false("ml_predictions" %in% tables)
})

# ------------------------------------------------------------
# Barcode gap analysis branch
# ------------------------------------------------------------

test_that("rb_curate_reference can run optional barcode gap analysis", {
  
  skip_if_not_installed("Biostrings")
  skip_if_not_installed("DECIPHER")
  skip_on_cran()
  
  input_data <- make_wrapper_test_data()
  tax_table <- make_wrapper_taxonomy(unique(input_data$species))
  
  result <- rb_curate_reference(
    data = input_data,
    taxonomy_table = tax_table,
    run_classifier = FALSE,
    run_divergence = FALSE,
    run_barcode_gap = TRUE,
    barcode_gap_min_seqs = 2,
    barcode_gap_parallel = FALSE,
    db_path = NULL
  )
  
  expect_true("barcode_gap" %in% names(result))
})


test_that("rb_curate_reference skips barcode gap when run_barcode_gap = FALSE", {
  
  input_data <- make_wrapper_test_data()
  tax_table <- make_wrapper_taxonomy(unique(input_data$species))
  
  result <- rb_curate_reference(
    data = input_data,
    taxonomy_table = tax_table,
    run_classifier = FALSE,
    run_divergence = FALSE,
    run_barcode_gap = FALSE,
    db_path = NULL
  )
  
  expect_true("barcode_gap" %in% names(result))
  expect_null(result$barcode_gap)
})


# ------------------------------------------------------------
# Ambiguity archiving
# ------------------------------------------------------------

test_that("rb_curate_reference archives ambiguity table if present", {
  
  skip_if_not_installed("RSQLite")
  
  input_data <- make_wrapper_test_data()
  tax_table <- make_wrapper_taxonomy(unique(input_data$species))
  
  tmp_dir <- tempfile("barcurateR_ambiguity_")
  dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
  
  ambiguity_path <- file.path(tmp_dir, "ambiguous_sequences.csv")
  
  ambiguity_table <- data.frame(
    species = "Species_1",
    sequence = "ACGTACGTACGT",
    note = "test ambiguity",
    stringsAsFactors = FALSE
  )
  
  utils::write.csv(ambiguity_table, ambiguity_path, row.names = FALSE)
  
  db_path <- file.path(tmp_dir, "test.db")
  
  result <- rb_curate_reference(
    data = input_data,
    taxonomy_table = tax_table,
    db_path = db_path,
    ambiguity_path = ambiguity_path,
    archive_ambiguity = TRUE,
    run_classifier = FALSE,
    run_divergence = FALSE,
    run_barcode_gap = FALSE
  )
  
  con <- DBI::dbConnect(RSQLite::SQLite(), db_path)
  tables <- DBI::dbListTables(con)
  DBI::dbDisconnect(con)
  
  expect_true("ambiguous_sequences" %in% tables)
})


test_that("rb_curate_reference skips ambiguity archiving when archive_ambiguity = FALSE", {
  
  skip_if_not_installed("RSQLite")
  
  input_data <- make_wrapper_test_data()
  tax_table <- make_wrapper_taxonomy(unique(input_data$species))
  
  tmp_dir <- tempfile("barcurateR_no_ambiguity_")
  dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
  
  ambiguity_path <- file.path(tmp_dir, "ambiguous_sequences.csv")
  
  ambiguity_table <- data.frame(
    species = "Species_1",
    sequence = "ACGTACGTACGT",
    stringsAsFactors = FALSE
  )
  
  utils::write.csv(ambiguity_table, ambiguity_path, row.names = FALSE)
  
  db_path <- file.path(tmp_dir, "test.db")
  
  result <- rb_curate_reference(
    data = input_data,
    taxonomy_table = tax_table,
    db_path = db_path,
    ambiguity_path = ambiguity_path,
    archive_ambiguity = FALSE,
    run_classifier = FALSE,
    run_divergence = FALSE,
    run_barcode_gap = FALSE
  )
  
  con <- DBI::dbConnect(RSQLite::SQLite(), db_path)
  tables <- DBI::dbListTables(con)
  DBI::dbDisconnect(con)
  
  expect_false("ambiguous_sequences" %in% tables)
})


# ------------------------------------------------------------
# Custom table names
# ------------------------------------------------------------

test_that("rb_curate_reference respects custom table names", {
  
  skip_if_not_installed("RSQLite")
  
  input_data <- make_wrapper_test_data()
  tax_table <- make_wrapper_taxonomy(unique(input_data$species))
  db_path <- tempfile(fileext = ".db")
  
  result <- rb_curate_reference(
    data = input_data,
    taxonomy_table = tax_table,
    db_path = db_path,
    reference_table = "my_reference",
    qc_table = "my_qc",
    run_classifier = FALSE,
    run_divergence = FALSE,
    run_barcode_gap = FALSE
  )
  
  con <- DBI::dbConnect(RSQLite::SQLite(), db_path)
  tables <- DBI::dbListTables(con)
  DBI::dbDisconnect(con)
  
  expect_true("my_reference" %in% tables)
  expect_true("my_qc" %in% tables)
  expect_false("reference_final" %in% tables)
  expect_false("qc_pass1" %in% tables)
})


# ------------------------------------------------------------
# Missing required columns
# ------------------------------------------------------------

test_that("rb_curate_reference handles missing required columns gracefully", {
  
  bad_data <- data.frame(
    species = "Species A",
    sequence = "ACGT",
    stringsAsFactors = FALSE
  )
  
  expect_error(
    rb_curate_reference(bad_data),
    "Missing required columns"
  )
})

test_that("new QC metadata survives the SQLite round-trip", {
  skip_if_not_installed("RSQLite")
  d <- make_wrapper_test_data()
  tax <- make_wrapper_taxonomy(unique(d$species))
  db <- tempfile(fileext = ".db")
  r <- rb_curate_reference(d, taxonomy_table = tax, run_classifier = FALSE,
                           run_divergence = FALSE, run_barcode_gap = FALSE,
                           db_path = db)
  new_cols <- c("qc_note","n_gap_chars","n_ambiguous","n_base","frac_ambig",
                "frame_complete","codon_check_run","n_internal_stops","coding_strand")
  expect_true(all(new_cols %in% names(r$qc1)))
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  db_cols <- DBI::dbListFields(con, "reference_final")
  qc_cols <- DBI::dbListFields(con, "qc_pass1")
  DBI::dbDisconnect(con)
  expect_true(all(new_cols %in% db_cols))   # catches db-write dropping unknown columns
  expect_true(all(new_cols %in% qc_cols))
})

test_that("ambiguous-but-clean 12S reaches pass end-to-end", {
  s <- strrep("ACGT", 60)                                    # 240 bp
  d <- data.frame(species = c("Sp_a","Sp_b"),
                  sequence = c(s, paste0(substr(s,1,120), "S", substr(s,121,240))),
                  seq_type = "12S", source = "test", stringsAsFactors = FALSE)
  r <- rb_curate_reference(d, taxonomy_table = make_wrapper_taxonomy(d$species),
                           run_classifier = FALSE, run_divergence = FALSE,
                           run_barcode_gap = FALSE, db_path = NULL)
  expect_equal(r$qc1$qc_flag[2], "pass")
  expect_match(r$qc1$qc_note[2], "ambiguous_bases")
})

test_that("partial stop-free COI is not frameshifted end-to-end", {
  d <- data.frame(species = "Sp_coi",
                  sequence = paste0(synthetic_orf(219), "A"),   # 658 bp
                  seq_type = "COI", source = "test", stringsAsFactors = FALSE)
  r <- rb_curate_reference(d, taxonomy_table = make_wrapper_taxonomy(d$species),
                           run_classifier = FALSE, run_divergence = FALSE,
                           run_barcode_gap = FALSE, db_path = NULL)
  expect_true(r$qc1$codon_check_run)
  expect_false(r$qc1$frameshifted)
  expect_false(r$qc1$frame_complete)
  expect_equal(r$qc1$qc_flag, "pass")
})