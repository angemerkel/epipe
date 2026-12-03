# ageprediction() with methylclock's clocks replaced by stubs that record their
# input (the real clocks download reference data).

age_mset <- function(probes, samples = c("s1", "s2", "s3")) {
  m <- matrix(seq_len(length(probes) * length(samples)) + 100, ncol = length(samples),
              dimnames = list(probes, samples))
  minfi::MethylSet(Meth = m, Unmeth = m)
}

test_that("ageprediction() predicts from beta_source and matches samples by name", {
  seen <- NULL
  local_mocked_bindings(DNAmAge = function(x, clocks, ...) {
    seen <<- x
    # rows in a different order than the samples of the object
    tibble::tibble(id = rev(colnames(x)), Horvath = c(30, 20, 10))
  }, .package = "methylclock")

  clean <- age_mset(c("cg1_TC11", "cg2_BC21"))
  full <- age_mset(c("cg1_TC11", "cg2_BC21", "cg3_TC21"), samples = c("s3", "s1", "s2"))
  out <- ageprediction(clean, clock_name = "Horvath", beta_source = full)

  expect_identical(rownames(seen), c("cg1", "cg2", "cg3")) # all CpGs, suffixes removed
  expect_identical(colnames(seen), c("s1", "s2", "s3"))     # samples of `object`
  expect_equal(out$predictedAge, c(10, 20, 30))
  expect_identical(rownames(out), rownames(clean))
})

test_that("ageprediction() passes the chosen clock and uses its column", {
  local_mocked_bindings(DNAmAge = function(x, clocks, ...) {
    expect_identical(clocks, "Hannum")
    tibble::tibble(id = colnames(x), Hannum = c(1, 2, 3))
  }, .package = "methylclock")
  out <- ageprediction(age_mset("cg1"), clock_name = "Hannum")
  expect_equal(out$predictedAge, c(1, 2, 3))
})

test_that("ageprediction() skips with predict_age = FALSE", {
  local_mocked_bindings(DNAmAge = function(...) stop("must not be called"), .package = "methylclock")
  expect_null(ageprediction(age_mset("cg1"), predict_age = FALSE)$predictedAge)
})

test_that("ageprediction() warns when the clock gives no values", {
  local_mocked_bindings(DNAmAge = function(x, ...) {
    tibble::tibble(id = colnames(x), TL = NA_real_)
  }, .package = "methylclock")
  expect_warning(out <- ageprediction(age_mset("cg1"), clock_name = "TL"), "could not be estimated")
  expect_true(all(is.na(out$predictedAge)))
})

test_that("ageprediction() stops if beta_source lacks samples", {
  expect_error(ageprediction(age_mset("cg1"), beta_source = age_mset("cg1", samples = "s1")),
               "lacks samples")
})
