# ============================================================
# tests/testthat/test-db-write.R
#
# Tests for SQLite writing functions.
#
# Updated to use generic table names:
#   reference_final
#   qc_pass1
#   barcode_gap_metrics
#   ambiguous_sequences
#
# Taxonomy (kingdom-to-species) is required.
# occurrence and habitat are optional.
# ============================================================


# ------------------------------------------------------------
# Helper: test data with full taxonomy
# ------------------------------------------------------------

make_reference_data <- function() {
  data.frame(
    species = c("Danio rerio", "Danio rerio", "Cyprinus carpio"),
    sequence = c("ACGTACGTACGT", "ACGTACGTACGT", "TTTTGGGGCCCC"),
    seq_type = c("COI", "COI", "12S"),
    source = c("ncbi", "ncbi", "bold"),
    qc_flag = c("pass", "pass", "pass"),
    unique_code = c("seq_00001", "seq_00001", "seq_00002"),
    kingdom = "Animalia",
    phylum = "Chordata",
    class = "Actinopterygii",
    order = "Cypriniformes",
    family = "Cyprinidae",
    genus = c("Danio", "Danio", "Cyprinus"),
    stringsAsFactors = FALSE
  )
}

make_qc_data <- function() {
  data.frame(
    unique_code = c("seq_00001", "seq_00002"),
    species = c("Danio rerio", "Cyprinus carpio"),
    qc_flag = c("pass", "contaminant"),
    stringsAsFactors = FALSE
  )
}

make_barcode_gap_data <- function() {
  data.frame(
    species = c("Danio rerio", "Cyprinus carpio"),
    marker = c("COI", "12S"),
    gap_exists = c(TRUE, FALSE),
    gap_width = c(0.05, NA_real_),
    stringsAsFactors = FALSE
  )
}

make_ambiguity_data <- function() {
  data.frame(
    species = c("Danio rerio", "Carassius auratus"),
    sequence = c("ACGTACGTACGT", "ACGTACGTACGT"),
    note = c("same sequence, two species", "same sequence, two species"),
    stringsAsFactors = FALSE
  )
}

make_raw_predictions <- function(){
  data.frame(
    .curate_row_id = 1:2,
    unique_code = c("seq_00001", "seq_00002"),
    species = c("Sp_a", "Sp_b"),
    seq_type = c("other", "other_unknown"),
    sequence = c("ACGT", "TTTT"),
    is_contaminant = c(FALSE, FALSE),
    qc_flag = c("pass", "pass"),
    predicted_class = c("COI", "12S"),
    confidence_score = c(0.9, 0.5),
    final_type = c("COI", "low_conf"),
    prediction_source = c("ML_high_confidence", "ML_low_confidence"),
    applied = c(TRUE, FALSE),
    stringsAsFactors = FALSE, 
    check.names = FALSE
  )
}

make_metrics_data <- function() {
  data.frame(.metric = c("accuracy", "kap"), .estimator = "multiclass",
             .estimate = c(0.9, 0.8), stringsAsFactors = FALSE)
}

make_confusion_data <- function() {
  data.frame(truth = c("COI", "COI", "12S", "12S"),
             predicted = c("COI", "12S", "COI", "12S"),
             n = c(8L, 1L, 2L, 9L), stringsAsFactors = FALSE)
}

# ------------------------------------------------------------
# rb_prepare_for_sqlite()
# ------------------------------------------------------------

test_that("rb_prepare_for_sqlite converts factors to character", {
  
  df <- data.frame(
    species = factor("Danio rerio"),
    source = factor("ncbi"),
    length = 100,
    stringsAsFactors = FALSE
  )
  
  out <- rb_prepare_for_sqlite(df)
  
  expect_type(out$species, "character")
  expect_type(out$source, "character")
})


test_that("rb_prepare_for_sqlite rejects list-columns", {
  
  df <- data.frame(
    species = "Danio rerio",
    sequence = "ACGT",
    stringsAsFactors = FALSE
  )
  
  df$bad_column <- list(1:3)
  
  expect_error(
    rb_prepare_for_sqlite(df),
    "list column"
  )
})


# ------------------------------------------------------------
# rb_prepare_reference_table()
# ------------------------------------------------------------

test_that("rb_prepare_reference_table ensures required columns", {
  
  df <- data.frame(
    species = "Danio rerio",
    sequence = "ACGTACGTACGT",
    kingdom = "Animalia",
    phylum = "Chordata",
    class = "Actinopterygii",
    order = "Cypriniformes",
    family = "Cyprinidae",
    genus = "Danio",
    stringsAsFactors = FALSE
  )
  
  out <- rb_prepare_reference_table(df, require_taxonomy = TRUE)
  
  expect_true("qc_flag" %in% names(out))
  expect_true("source" %in% names(out))
  expect_true("seq_type" %in% names(out))
  expect_true("unique_code" %in% names(out))
})


test_that("rb_prepare_reference_table requires full taxonomy when require_taxonomy = TRUE", {
  
  df <- data.frame(
    species = "Danio rerio",
    sequence = "ACGTACGTACGT",
    kingdom = "Animalia",
    phylum = "Chordata",
    class = "Actinopterygii",
    order = "Cypriniformes",
    family = "Cyprinidae",
    # genus is missing
    stringsAsFactors = FALSE
  )
  
  expect_error(
    rb_prepare_reference_table(df, require_taxonomy = TRUE),
    "taxonomy"
  )
})


test_that("rb_prepare_reference_table skips taxonomy check when require_taxonomy = FALSE", {
  
  df <- data.frame(
    species = "Danio rerio",
    sequence = "ACGTACGTACGT",
    stringsAsFactors = FALSE
  )
  
  expect_no_error(
    rb_prepare_reference_table(df, require_taxonomy = FALSE)
  )
})


test_that("occurrence and habitat are optional", {
  
  df_no_ecology <- make_reference_data()
  
  expect_no_error(
    rb_prepare_reference_table(df_no_ecology, require_taxonomy = TRUE)
  )
  
  df_with_ecology <- make_reference_data()
  df_with_ecology$occurrence <- "native"
  df_with_ecology$habitat <- "freshwater"
  
  expect_no_error(
    rb_prepare_reference_table(df_with_ecology, require_taxonomy = TRUE)
  )
})


# ------------------------------------------------------------
# rb_write_reference_table()
# ------------------------------------------------------------

test_that("rb_write_reference_table writes to reference_final by default", {
  
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  
  data <- make_reference_data()
  
  rb_write_reference_table(con, data)
  
  expect_true("reference_final" %in% DBI::dbListTables(con))
  
  out <- DBI::dbReadTable(con, "reference_final")
  expect_equal(nrow(out), 3)
})


test_that("rb_write_reference_table can write to a custom table name", {
  
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  
  data <- make_reference_data()
  
  rb_write_reference_table(con, data, table_name = "custom_reference")
  
  expect_true("custom_reference" %in% DBI::dbListTables(con))
  expect_false("reference_final" %in% DBI::dbListTables(con))
})


test_that("rb_write_reference_table errors without full taxonomy", {
  
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  
  bad_data <- make_reference_data()
  bad_data$genus <- NULL
  
  expect_error(
    rb_write_reference_table(con, bad_data, require_taxonomy = TRUE),
    "taxonomy"
  )
})


# ------------------------------------------------------------
# rb_write_qc_table()
# ------------------------------------------------------------

test_that("rb_write_qc_table writes to qc_pass1 by default", {
  
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  
  qc_data <- make_qc_data()
  
  rb_write_qc_table(con, qc_data)
  
  expect_true("qc_pass1" %in% DBI::dbListTables(con))
  
  out <- DBI::dbReadTable(con, "qc_pass1")
  expect_equal(nrow(out), 2)
})


test_that("rb_write_qc_table adds qc_flag if missing", {
  
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  
  qc_no_flag <- data.frame(
    unique_code = "seq_00001",
    species = "Danio rerio",
    stringsAsFactors = FALSE
  )
  
  rb_write_qc_table(con, qc_no_flag)
  
  out <- DBI::dbReadTable(con, "qc_pass1")
  expect_true("qc_flag" %in% names(out))
  expect_equal(out$qc_flag, "pass")
})


# ------------------------------------------------------------
# rb_write_barcode_gap_table()
# ------------------------------------------------------------

test_that("rb_write_barcode_gap_table writes to barcode_gap_metrics by default", {
  
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  
  gap_data <- make_barcode_gap_data()
  
  rb_write_barcode_gap_table(con, gap_data)
  
  expect_true("barcode_gap_metrics" %in% DBI::dbListTables(con))
  
  out <- DBI::dbReadTable(con, "barcode_gap_metrics")
  expect_equal(nrow(out), 2)
})


test_that("rb_write_barcode_gap_table requires species and marker columns", {
  
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  
  bad_gap <- data.frame(x = 1)
  
  expect_error(
    rb_write_barcode_gap_table(con, bad_gap),
    "Missing required columns"
  )
})


# ------------------------------------------------------------
# rb_write_ambiguity_table()
# ------------------------------------------------------------

test_that("rb_write_ambiguity_table writes to ambiguous_sequences by default", {
  
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  
  amb_data <- make_ambiguity_data()
  
  rb_write_ambiguity_table(con, amb_data)
  
  expect_true("ambiguous_sequences" %in% DBI::dbListTables(con))
  
  out <- DBI::dbReadTable(con, "ambiguous_sequences")
  expect_equal(nrow(out), 2)
})

# ------------------------------------------------------------
# rb_prepare_predictions_table()
# ------------------------------------------------------------

test_that("rb_prepare_predictions_table returns NULL for NULL / non-data-frame", {
  expect_null(rb_prepare_predictions_table(NULL))
  expect_null(rb_prepare_predictions_table(list(a = 1)))
})

test_that("rb_prepare_predictions_table keeps only the audit whitelist", {
  raw <- make_raw_predictions()
  out <- rb_prepare_predictions_table(raw)
  expect_setequal(names(out), c(
    "input_row_id", "unique_code", "species", "seq_type_input",
    "predicted_class", "confidence_score", "final_type",
    "prediction_source", "applied"
  ))
  expect_false(any(c("sequence", "qc_flag", "is_contaminant") %in% names(out)))
  expect_equal(nrow(out), nrow(raw))
})

test_that("rb_prepare_predictions_table renames seq_type and is idempotent", {
  out <- rb_prepare_predictions_table(make_raw_predictions())
  expect_true("seq_type_input" %in% names(out))
  expect_false("seq_type" %in% names(out))
  expect_false(".curate_row_id" %in% names(out))
  expect_equal(rb_prepare_predictions_table(out), out)   # already-renamed input
})

test_that("rb_prepare_predictions_table tolerates a missing applied column", {
  raw <- make_raw_predictions(); raw$applied <- NULL
  expect_false("applied" %in% names(rb_prepare_predictions_table(raw)))
})

# ------------------------------------------------------------
# rb_write_predictions_table()
# ------------------------------------------------------------

test_that("rb_write_predictions_table skips when data is NULL", {
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  expect_message(res <- rb_write_predictions_table(con, NULL), "skipping")
  expect_false(res)
  expect_false("ml_predictions" %in% DBI::dbListTables(con))
})

test_that("rb_write_predictions_table writes ml_predictions by default", {
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  rb_write_predictions_table(con, rb_prepare_predictions_table(make_raw_predictions()))
  out <- DBI::dbReadTable(con, "ml_predictions")
  expect_equal(nrow(out), 2)
  expect_true(all(c("input_row_id", "seq_type_input", "applied") %in% names(out)))
})

test_that("rb_write_predictions_table drops list columns with a warning", {
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  d <- rb_prepare_predictions_table(make_raw_predictions()); d$bad <- list(1:2)
  expect_warning(rb_write_predictions_table(con, d), "list column")
  expect_false("bad" %in% names(DBI::dbReadTable(con, "ml_predictions")))
})

test_that("rb_write_predictions_table errors on non-data-frame input", {
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  expect_error(rb_write_predictions_table(con, 42), "data frame")
})

# ------------------------------------------------------------
# rb_build_reference_db()
# ------------------------------------------------------------

test_that("rb_build_reference_db creates a SQLite file with all tables", {
  
  db_path <- tempfile(fileext = ".db")
  
  rb_build_reference_db(
    path = db_path,
    reference_data = make_reference_data(),
    qc_data = make_qc_data(),
    barcode_gap_data = make_barcode_gap_data(),
    ambiguity_data = make_ambiguity_data()
  )
  
  expect_true(file.exists(db_path))
  
  con <- DBI::dbConnect(RSQLite::SQLite(), db_path)
  tables <- DBI::dbListTables(con)
  DBI::dbDisconnect(con)
  
  expect_true("reference_final" %in% tables)
  expect_true("qc_pass1" %in% tables)
  expect_true("barcode_gap_metrics" %in% tables)
  expect_true("ambiguous_sequences" %in% tables)
})


test_that("rb_build_reference_db works with only reference data", {
  
  db_path <- tempfile(fileext = ".db")
  
  rb_build_reference_db(
    path = db_path,
    reference_data = make_reference_data()
  )
  
  con <- DBI::dbConnect(RSQLite::SQLite(), db_path)
  tables <- DBI::dbListTables(con)
  DBI::dbDisconnect(con)
  
  expect_true("reference_final" %in% tables)
  expect_false("qc_pass1" %in% tables)
  expect_false("barcode_gap_metrics" %in% tables)
  expect_false("ambiguous_sequences" %in% tables)
  expect_false("ml_predictions" %in% tables)
  expect_false("ml_metrics" %in% tables)
  expect_false("ml_confusion" %in% tables)
})

test_that("rb_write_qc_table does not filter non-pass rows", {
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  rb_write_qc_table(con, make_qc_data())
  out <- DBI::dbReadTable(con, "qc_pass1")
  expect_equal(nrow(out), 2)
  expect_true("contaminant" %in% out$qc_flag)
})

test_that("rb_build_reference_db respects custom table names", {
  
  db_path <- tempfile(fileext = ".db")
  
  rb_build_reference_db(
    path = db_path,
    reference_data = make_reference_data(),
    qc_data = make_qc_data(),
    reference_table = "my_reference",
    qc_table = "my_qc"
  )
  
  con <- DBI::dbConnect(RSQLite::SQLite(), db_path)
  tables <- DBI::dbListTables(con)
  DBI::dbDisconnect(con)
  
  expect_true("my_reference" %in% tables)
  expect_true("my_qc" %in% tables)
  expect_false("reference_final" %in% tables)
  expect_false("qc_pass1" %in% tables)
})


test_that("rb_build_reference_db errors without taxonomy when require_taxonomy = TRUE", {
  
  db_path <- tempfile(fileext = ".db")
  
  bad_data <- make_reference_data()
  bad_data$genus <- NULL
  
  expect_error(
    rb_build_reference_db(
      path = db_path,
      reference_data = bad_data,
      require_taxonomy = TRUE
    ),
    "taxonomy"
  )
})


test_that("rb_build_reference_db allows missing taxonomy when require_taxonomy = FALSE", {
  
  db_path <- tempfile(fileext = ".db")
  
  minimal_data <- data.frame(
    species = "Danio rerio",
    sequence = "ACGTACGTACGT",
    stringsAsFactors = FALSE
  )
  
  expect_no_error(
    rb_build_reference_db(
      path = db_path,
      reference_data = minimal_data,
      require_taxonomy = FALSE
    )
  )
})

test_that("rb_build_reference_db writes ML tables when supplied", {
  db_path <- tempfile(fileext = ".db")
  rb_build_reference_db(
    path = db_path, reference_data = make_reference_data(),
    qc_data = make_qc_data(),
    predictions_data = rb_prepare_predictions_table(make_raw_predictions()),
    metrics_data = make_metrics_data(), confusion_data = make_confusion_data()
  )
  con <- DBI::dbConnect(RSQLite::SQLite(), db_path)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  expect_true(all(c("ml_predictions", "ml_metrics", "ml_confusion") %in% DBI::dbListTables(con)))
  expect_equal(sum(DBI::dbReadTable(con, "ml_confusion")$n), 20)
})

test_that("rb_build_reference_db respects custom ML table names", {
  db_path <- tempfile(fileext = ".db")
  rb_build_reference_db(
    path = db_path, reference_data = make_reference_data(),
    predictions_data = rb_prepare_predictions_table(make_raw_predictions()),
    metrics_data = make_metrics_data(), confusion_data = make_confusion_data(),
    predictions_table = "my_preds", metrics_table = "my_metrics",
    confusion_table = "my_conf"
  )
  con <- DBI::dbConnect(RSQLite::SQLite(), db_path)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  tables <- DBI::dbListTables(con)
  expect_true(all(c("my_preds", "my_metrics", "my_conf") %in% tables))
  expect_false("ml_predictions" %in% tables)
})

test_that("rb_build_reference_db returns the normalized path invisibly", {
  db_path <- tempfile(fileext = ".db")
  out <- withVisible(rb_build_reference_db(path = db_path,
                                           reference_data = make_reference_data()))
  expect_false(out$visible)
  expect_equal(normalizePath(out$value, winslash = "/"),
               normalizePath(db_path, winslash = "/"))
})
