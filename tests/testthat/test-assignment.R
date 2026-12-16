test_that("rb_assign_edna assigns exact ASV matches to database reference", {
  con <- rb_connect()
  on.exit(rb_disconnect(con), add = TRUE)
  refs <- head(rb_get_sequences(con, marker = "12S", species = "Alligator sinensis"), 1)
  asv_file <- tempfile(fileext = ".fasta")
  writeLines(c(">ASV_001", refs$sequence[[1]]), asv_file, useBytes = TRUE)

  assigned <- rb_assign_edna(asv_file, con = con, marker = "12S", method = "exact")

  expect_equal(assigned$asv_id, "ASV_001")
  expect_equal(assigned$species, "Alligator sinensis")
  expect_equal(assigned$confidence, "high")
  expect_equal(assigned$assignment_status, "unique")
})

test_that("rb_score_assignments assigns high confidence to exact unique match", {
  hits <- data.frame(
    asv_id = "ASV_exact",
    species = "Homo sapiens",
    genus = "Homo",
    family = "Hominidae",
    pident = 100,
    qcov = 1,
    scovs = 1,
    ccovs = 1,
    evalue = 1e-100,
    bitscore = 500,
    bitscore_pb = 1.5,
    stringsAsFactors = FALSE
  )
  
  scored <- rb_score_assignments(hits)
  
  expect_equal(scored$assignment_status, "unique")
  expect_equal(scored$confidence, "high")
  expect_equal(scored$species, "Homo sapiens")
})

test_that("rb_score_assignments assigns low confidence when identity below threshold", {
  hits <- data.frame(
    asv_id = "ASV_low",
    species = "Homo sapiens",
    genus = "Homo",
    family = "Hominidae",
    pident = 95,
    qcov = 0.95,
    scovs = 0.5,
    ccovs = 0.69,
    evalue = 1e-40,
    bitscore = 150,
    bitscore_pb = 0.75,
    stringsAsFactors = FALSE
  )
  
  scored <- rb_score_assignments(hits)
  
  expect_equal(scored$assignment_status, "unique")
  expect_equal(scored$confidence, "low")
})

test_that("rb_score_assignments downgrades to medium when competitor is close", {
  hits <- data.frame(
    asv_id = c("ASV_med", "ASV_med"),
    species = c("Species a", "Species b"),
    genus = c("Genus X", "Genus Y"),
    family = c("Family", "Family"),
    pident = c(100, 99),
    qcov = c(1, 1),
    scovs = c(1, 1),
    ccovs = c(1, 1),
    evalue = c(1e-50, 1e-48),
    bitscore = c(500, 496),
    bitscore_pb = c(1.5, 1.49),
    stringsAsFactors = FALSE
  )
  
  scored <- rb_score_assignments(hits)
  
  expect_equal(scored$assignment_status, "unique")
  expect_equal(scored$confidence, "medium")
  expect_equal(scored$species, "Species a")
})

test_that("rb_score_assignments applies relative tie_bitscore_frac tolerance", {
  hits <- data.frame(
    asv_id = c("ASV_med", "ASV_med"),
    species = c("Species a", "Species b"),
    genus = c("Genus X", "Genus Y"),
    family = c("Family", "Family"),
    pident = c(100, 100),
    qcov = c(1, 1),
    scovs = c(1, 1),
    ccovs = c(1, 1),
    evalue = c(1e-50, 1e-48),
    bitscore = c(500, 497),
    bitscore_pb = c(1.5, 1.49),
    stringsAsFactors = FALSE
  )
  
  scored <- rb_score_assignments(hits)
  
  expect_equal(scored$n_best_species, 2)
  expect_true(grepl("Species a", scored$species))
  expect_true(grepl("Species b", scored$species))
})

test_that("rb_score_assignments reports ambiguous_in_genus for same-genus ties", {
  hits <- data.frame(
    asv_id = c("ASV_amb", "ASV_amb"),
    species = c("Species a", "Species b"),
    genus = c("Genus X", "Genus X"),
    family = c("Family", "Family"),
    pident = c(100, 100),
    qcov = c(1, 1),
    scovs = c(1, 1),
    ccovs = c(1, 1),
    evalue = c(1e-50, 1e-50),
    bitscore = c(200, 200),
    bitscore_pb = c(1, 1),
    stringsAsFactors = FALSE
  )

  scored <- rb_score_assignments(hits)

  expect_equal(scored$assignment_status, "ambiguous_in_genus")
  expect_equal(scored$confidence, "medium")
  expect_equal(scored$species, "Species a|Species b")
})

test_that("rb_score_assignments reports check_full_tie for identical metrics across genera", {
  hits <- data.frame(
    asv_id = c("ASV_tie", "ASV_tie"),
    species = c("Species a", "Species b"),
    genus = c("Genus X", "Genus Y"),
    family = c("Family", "Family"),
    pident = c(100, 100),
    qcov = c(1, 1),
    scovs = c(1, 1),
    ccovs = c(1, 1),
    evalue = c(1e-50, 1e-50),
    bitscore = c(200, 200),
    bitscore_pb = c(1, 1),
    stringsAsFactors = FALSE
  )
  
  scored <- rb_score_assignments(hits)
  
  expect_equal(scored$assignment_status, "check_full_tie")
  expect_equal(scored$confidence, "ambiguous")
  expect_equal(scored$species, "Species a|Species b")
})

test_that("rb_score_assignments reports ambiguous when metrics differ across genera", {
  hits <- data.frame(
    asv_id = c("ASV_diff", "ASV_diff"),
    species = c("Species a", "Species b"),
    genus = c("Genus X", "Genus Y"),
    family = c("Family", "Family"),
    pident = c(100, 100),
    qcov = c(1, 1),
    scovs = c(1, 1),
    ccovs = c(1, 1),
    evalue = c(1e-50, 1e-48),
    bitscore = c(200, 198),
    bitscore_pb = c(1, 0.99),
    stringsAsFactors = FALSE
  )
  
  scored <- rb_score_assignments(hits)
  
  expect_equal(scored$assignment_status, "ambiguous")
  expect_equal(scored$confidence, "ambiguous")
  expect_equal(scored$species, "Species a|Species b")
})

test_that("rb_build_species_matrix aggregates ASV counts by assigned species", {
  assignment <- data.frame(
    asv_id = c("ASV_001", "ASV_002", "ASV_003"),
    species = c("Species a", "Species b", NA),
    assignment_status = c("unique", "unique", "no_match"),
    stringsAsFactors = FALSE
  )
  counts <- data.frame(
    asv_id = c("ASV_001", "ASV_002", "ASV_003"),
    site_1 = c(10, 0, 5),
    site_2 = c(1, 3, 7),
    check.names = FALSE
  )

  community <- rb_build_species_matrix(assignment, counts)

  expect_equal(community$species, c("Species a", "Species b"))
  expect_equal(community$site_1, c(10, 0))
  expect_equal(community$site_2, c(1, 3))
})
