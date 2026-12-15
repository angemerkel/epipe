# A-B has adjusted hits, A-C only raw ones
two_contrasts <- function() {
  data.table::data.table(
    ProbeID = paste0("cg", 1:6),
    Contrast = rep(c("A-B", "A-C"), each = 3),
    P.Value = c(0.001, 0.002, 0.5, 0.01, 0.04, 0.6),
    adj.P.Val = c(0.01, 0.04, 0.9, 0.2, 0.3, 0.9),
    diff_meanMeth = c(0.2, -0.001, 0.3, 0.2, -0.2, 0.2),
    Type = c("Hyper", "Hypo", "Hyper", "Hyper", "Hypo", "Hyper"),
    UCSC_RefGene_Name = "G1"
  )
}

test_that("filter_dmps() filters every contrast by the adjusted p-value", {
  expect_message(f <- filter_dmps(two_contrasts(), adj.p.value = 0.05, p.value = 0.05, mDiff = 0.01),
                 "No DMPs with adjusted p-value <= 0.05 .* for: A-C")
  expect_equal(f$ProbeID, "cg1")
})

# Regression test for #22: without adjusted hits, filter_dmps() switched to the
# raw p-value, looked for it in a column that doesn't exist and returned no rows
test_that("filter_dmps() never switches to the raw p-value by itself", {
  no_hits <- two_contrasts()[Contrast == "A-C"]
  f <- suppressMessages(filter_dmps(no_hits, adj.p.value = 0.05, p.value = 0.05, mDiff = 0.01))
  expect_equal(nrow(f), 0)
  expect_named(f, names(no_hits))
})

test_that("filter_dmps() uses the raw p-value when asked to", {
  f <- filter_dmps(two_contrasts(), p.value = 0.05, mDiff = 0.01, p.type = "raw")
  expect_equal(f$ProbeID, c("cg1", "cg4", "cg5"))
  expect_error(filter_dmps(two_contrasts(), p.type = "Raw"), "adjusted")
})

test_that("filter_dmps() applies adj.p.value also above 0.05", {
  f <- filter_dmps(two_contrasts(), adj.p.value = 0.25, mDiff = 0.01)
  expect_equal(f$ProbeID, c("cg1", "cg4"))
})

test_that("filter_dmps() returns the summary with s = TRUE", {
  s <- suppressMessages(filter_dmps(two_contrasts(), mDiff = 0.01, s = TRUE))
  expect_equal(s$Contrast, "A-B")
  expect_equal(s$Total_DMPS, 1)
})
