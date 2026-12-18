test_that("composition separates padding, ambiguity and bases", {
  x <- rb_sequence_composition(c("ACGTACGT", "ACGT-ACGT", "ACGTNACGT", "ACGT..ACGT"))
  expect_equal(x$n_base, c(8L, 8L, 9L, 8L))          # gaps excluded from n_base
  expect_equal(x$n_dash, c(0L, 1L, 0L, 0L))
  expect_equal(x$n_dot,  c(0L, 0L, 0L, 2L))
  expect_equal(x$n_ambig, c(0L, 0L, 1L, 0L))
  expect_equal(x$n_char, c(8L, 9L, 9L, 10L))
  expect_true(is.na(rb_sequence_composition("")$frac_ambig))
})

test_that("per-base counts reconcile with n_acgt and n_base", {
  x <- rb_sequence_composition(c("AAACCCGGGTTT", "ACGTNRY", "acgt"))
  expect_equal(x$n_a, c(3L, 1L, 1L))
  expect_equal(x$n_c, c(3L, 1L, 1L))
  expect_equal(x$n_g, c(3L, 1L, 1L))
  expect_equal(x$n_t, c(3L, 1L, 1L))
  expect_equal(x$n_acgt, c(12L, 4L, 4L))
  expect_equal(x$n_base, c(12L, 7L, 4L))
  expect_equal(x$n_a + x$n_c + x$n_g + x$n_t, x$n_acgt)
  expect_equal(x$n_acgt + x$n_ambig, x$n_base)
})

test_that("composition is NA-safe", {
  x <- rb_sequence_composition(c("ACGT", NA_character_, ""))
  expect_equal(nrow(x), 3L)
  expect_equal(x$n_char, c(4L, 0L, 0L))
  expect_equal(x$n_base, c(4L, 0L, 0L))
  expect_false(anyNA(x$n_base))
  expect_true(all(is.na(x$frac_ambig[2:3])))
})

test_that("composition handles zero-length input", {
  x <- rb_sequence_composition(character(0))
  expect_s3_class(x, "data.frame")
  expect_equal(nrow(x), 0L)
})

test_that("composition uppercases input", {
  expect_equal(rb_sequence_composition("acgt-n"),
               rb_sequence_composition("ACGT-N"))
})

test_that("composition measures gap runs", {
  x <- rb_sequence_composition(c("AC---GT..A----C", "ACGT"))
  expect_equal(x$n_gap_runs, c(3L, 0L))
  expect_equal(x$max_gap_run, c(4L, 0L))
})

test_that("composition counts non-IUPAC characters as n_other", {
  x <- rb_sequence_composition("ACGT?1X")
  expect_equal(x$n_other, 3L)      # ?, 1, X  (note: U also counts as 'other')
  expect_equal(x$n_base, 4L)
})

test_that("composition reports ambiguity fraction over biological length", {
  x <- rb_sequence_composition("ACGT--..NN")
  expect_equal(x$n_acgt, 4L)
  expect_equal(x$n_base, 6L)       # gaps excluded
  expect_equal(x$frac_ambig, 2 / 6)
})

test_that("composition retains its original columns alongside the new ones", {
  original <- c("n_char", "n_acgt", "n_dash", "n_dot", "n_ambig", "n_other",
                "n_gap_runs", "max_gap_run", "n_base", "frac_ambig")
  x <- rb_sequence_composition("ACGT")
  expect_true(all(original %in% names(x)))
  expect_true(all(c("n_a", "n_c", "n_g", "n_t") %in% names(x)))
})
