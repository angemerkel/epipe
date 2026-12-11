# ageprediction() with methylclock::methylclock() replaced by a stub that
# records its input (the real clocks download reference data). The clock
# registry (clock_list(), clock_info()) is methylclock's own.

age_mset <- function(probes, samples = c("s1", "s2", "s3")) {
  m <- matrix(seq_len(length(probes) * length(samples)) + 100, ncol = length(samples),
              dimnames = list(probes, samples))
  minfi::MethylSet(Meth = m, Unmeth = m)
}

stub_clock <- function(values, env = NULL) {
  function(x, clocks, ...) {
    if (!is.null(env)) { env$x <- x; env$clocks <- clocks }
    # rows in reverse sample order, to check matching by name
    out <- data.frame(id = rev(colnames(x)))
    out[[clocks]] <- values
    out
  }
}

test_that("ageprediction() predicts from beta_source and matches samples by name", {
  seen <- new.env()
  local_mocked_bindings(methylclock = stub_clock(c(30, 20, 10), seen), .package = "methylclock")

  clean <- age_mset(c("cg1_TC11", "cg2_BC21"))
  full <- age_mset(c("cg1_TC11", "cg2_BC21", "cg3_TC21"), samples = c("s3", "s1", "s2"))
  out <- ageprediction(clean, clock_name = "Horvath", beta_source = full)

  expect_identical(seen$clocks, "Horvath")
  expect_identical(rownames(seen$x), c("cg1", "cg2", "cg3")) # all CpGs, suffixes removed
  expect_identical(colnames(seen$x), c("s1", "s2", "s3"))    # samples of `object`
  expect_equal(out$predictedAge, c(10, 20, 30))
  expect_identical(rownames(out), rownames(clean))
  info <- S4Vectors::metadata(out)$age_prediction
  expect_identical(info$clock, "Horvath")
  expect_identical(info$unit, "years")
  expect_null(info$note)                                     # multi-tissue clock
})

test_that("ageprediction() uses Garma by default and warns that it is a blood clock", {
  local_mocked_bindings(methylclock = stub_clock(c(1, 2, 3)), .package = "methylclock")
  expect_warning(out <- ageprediction(age_mset("cg1")), "whole blood.*Horvath or AltumAge")
  info <- S4Vectors::metadata(out)$age_prediction
  expect_identical(info$clock, "Garma")
  expect_identical(info$tissue, "whole blood")
  expect_match(info$platform, "EPICv2")
})

test_that("replicate probes of one CpG are averaged", {
  b <- matrix(c(0.2, 0.4, 0.5, NA,
                0.6, 0.8, 0.1, 0.3), ncol = 2,
              dimnames = list(c("cg1_TC11", "cg1_TC12", "cg2_BC21", "cg1_BC21"), c("a", "b")))
  out <- collapse_probe_replicates(b)
  expect_setequal(rownames(out), c("cg1", "cg2"))
  expect_equal(unname(out["cg1", ]), c(mean(c(0.2, 0.4)), mean(c(0.6, 0.8, 0.3))))
  expect_equal(unname(out["cg2", ]), c(0.5, 0.1))
})

test_that("ageprediction() accepts age clocks only and gives their unit", {
  expect_error(age_clock_info("Garma2"), "one methylclock clock that estimates an age")
  expect_error(age_clock_info("McCartney.BMI"), "estimates an age")  # trait score
  expect_error(age_clock_info(c("Garma", "Horvath")), "estimates an age")
  expect_identical(age_clock_info("Knight")$unit, "weeks")
  expect_identical(age_clock_info("NEOaPMAEPIC")$unit, "weeks")
  expect_identical(age_clock_info("Levine")$unit, "years")
})

test_that("ageprediction() skips with clock_name = NULL or predict_age = FALSE", {
  local_mocked_bindings(methylclock = function(...) stop("must not be called"), .package = "methylclock")
  expect_null(ageprediction(age_mset("cg1"), clock_name = NULL)$predictedAge)
  expect_null(ageprediction(age_mset("cg1"), predict_age = FALSE)$predictedAge)
})

test_that("ageprediction() warns when the clock gives no values", {
  local_mocked_bindings(methylclock = stub_clock(NA_real_), .package = "methylclock")
  expect_warning(out <- ageprediction(age_mset("cg1"), clock_name = "Horvath"), "could not be estimated")
  expect_true(all(is.na(out$predictedAge)))
})

test_that("ageprediction() stops if beta_source lacks samples", {
  expect_error(ageprediction(age_mset("cg1"), clock_name = "Horvath",
                             beta_source = age_mset("cg1", samples = "s1")),
               "lacks samples")
})
