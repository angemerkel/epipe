# filter() on minfiData's 450K example (6 samples). Regression test: with
# S4Vectors 0.52 / data.table 1.18.6 (Bioconductor 3.24), as.data.table() on
# colData() no longer accepted keep.rownames and filter() stopped (#28).
test_that("filter() runs on an RGChannelSet and records removed samples and probes", {
  skip_if_not_installed("minfiData")
  rg <- minfiData::RGsetEx
  qc_folder <- paste0(withr::local_tempdir(), "/")
  out <- suppressWarnings(suppressMessages(
    filter(rg, sampGroups = "Sample_Group", qc_folder = qc_folder, save_barplot = FALSE)
  ))
  expect_s4_class(out, "RGChannelSet")
  expect_identical(colnames(out), colnames(rg))
  md <- S4Vectors::metadata(out)
  expect_identical(md$bad_samples, character(0))
  expect_gt(length(md$bad_probes), 0)
})
