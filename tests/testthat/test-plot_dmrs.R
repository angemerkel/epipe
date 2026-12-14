# DMRcate::DMR.plot() downloads genes from Ensembl, so it is replaced by a stub
# that draws an empty plot and records its arguments.

fake_grset <- function(groups) {
  n <- length(groups)
  minfi::GenomicRatioSet(
    gr = GenomicRanges::GRanges(c("chr1:100-100", "chr1:200-200", "chr2:100-100")),
    Beta = matrix(0.5, 3, n, dimnames = list(paste0("cg", 1:3), paste0("s", seq_len(n)))),
    colData = S4Vectors::DataFrame(Group = groups, row.names = paste0("s", seq_len(n)))
  )
}

fake_top_dmrs <- function() {
  data.table::data.table(
    seqnames = factor(c("chr1", "chr1", "chr2", "chr2")),
    start = c(100, 150, 90, 100), end = c(120, 210, 110, 130), no.cpgs = 3L,
    min_smoothed_fdr = c(0.001, 0, 0, 0),
    meandiff = c(0.5, 0.1, -0.3, 0.2),
    overlapping.genes = c("G1", "G2", NA, "G4"),
    Contrast = c("A-B", "A-B", "A-B", "A-C")
  )
}

stub_dmr_plot <- function(env = parent.frame(), fail = function(dmr) FALSE,
                          message = "no connection") {
  calls <- new.env()
  calls$args <- list()
  local_mocked_bindings(
    DMR.plot = function(ranges, dmr, CpGs, ...) {
      calls$args <- c(calls$args, list(list(ranges = ranges, dmr = dmr, CpGs = CpGs, ...)))
      graphics::plot.new()
      if (fail(dmr)) stop(message)
    },
    .package = "DMRcate", .env = env
  )
  calls
}

test_that("colours follow the groups, for named and unnamed palettes", {
  groups <- c("Tumour", "Normal", "Tumour")
  expect_equal(dmr_group_colours(groups, c("red", "blue", "green")),
               c(Tumour = "blue", Normal = "red", Tumour = "blue"))
  expect_equal(dmr_group_colours(groups, c(Tumour = "red", Normal = "blue")),
               c(Tumour = "red", Normal = "blue", Tumour = "red"))
  expect_equal(dmr_group_colours(factor(groups, levels = c("Tumour", "Normal")), c("red", "blue")),
               c(Tumour = "red", Normal = "blue", Tumour = "red"))
})

test_that("a palette that does not cover the groups is an error", {
  expect_error(dmr_group_colours(c("A", "B"), "red"), "1 colours, but there are 2 groups: A, B")
  expect_error(dmr_group_colours(c("A", "B"), c(A = "red")), "no colour for group: B")
})

test_that("plot_dmrs() plots the top DMRs of each contrast in rank order", {
  dir <- withr::local_tempdir()
  calls <- stub_dmr_plot()
  top <- plot_dmrs(fake_top_dmrs(), fake_grset(c("A", "B", "C")), "Group", "450K",
                   pal = c("red", "blue", "green"), n = 2, path = dir, name = "ds")

  # A-B: ties in min_smoothed_fdr are ranked by |meandiff|
  expect_equal(top$Contrast, c("A-B", "A-B", "A-C"))
  expect_equal(top$rank, c(1, 2, 1))
  expect_equal(top$meandiff, c(-0.3, 0.1, 0.2))
  expect_equal(basename(top$file), c("ds_dmr_A-B_1.png", "ds_dmr_A-B_2.png", "ds_dmr_A-C_1.png"))
  expect_setequal(list.files(dir, full.names = TRUE), top$file)
  expect_false(anyNA(top$md5))

  first <- calls$args[[1]]
  expect_equal(as.character(GenomicRanges::seqnames(first$ranges))[first$dmr], "chr2")
  expect_length(first$ranges, 3)
  expect_equal(rownames(first$CpGs), "cg3")
  expect_equal(first$phen.col, c(A = "red", B = "blue", C = "green"))
  expect_equal(first$arraytype, "450K")
  expect_equal(first$genome, "hg19")
})

test_that("plot_dmrs() replaces the dataset's earlier plots only", {
  dir <- withr::local_tempdir()
  file.create(file.path(dir, c("ds_dmr_A-B_9.png", "ds2_dmr_A-B_9.png")))
  calls <- stub_dmr_plot()
  top <- plot_dmrs(fake_top_dmrs()[0], fake_grset(c("A", "B")), "Group", "EPICv2",
                   pal = c("red", "blue"), path = dir, name = "ds")

  expect_equal(nrow(top), 0)
  expect_true(all(c("Contrast", "rank", "file", "md5") %in% names(top)))
  expect_length(calls$args, 0)
  expect_equal(list.files(dir), "ds2_dmr_A-B_9.png")
})

test_that("a failed plot is skipped with a warning", {
  dir <- withr::local_tempdir()
  stub_dmr_plot(fail = function(dmr) dmr == 2)
  expect_warning(
    top <- plot_dmrs(fake_top_dmrs(), fake_grset(c("A", "B", "C")), "Group", "EPICv2",
                     pal = c("red", "blue", "green"), n = 2, path = dir, name = "ds"),
    "Could not plot DMR 2 of A-B: no connection"
  )
  expect_equal(is.na(top$file), c(FALSE, TRUE, FALSE))
  expect_equal(is.na(top$md5), c(FALSE, TRUE, FALSE))
  expect_setequal(list.files(dir), c("ds_dmr_A-B_1.png", "ds_dmr_A-C_1.png"))
})

test_that("plot_dmrs() stops if every plot fails", {
  dir <- withr::local_tempdir()
  stub_dmr_plot(fail = function(dmr) TRUE)
  expect_error(
    suppressWarnings(
      plot_dmrs(fake_top_dmrs(), fake_grset(c("A", "B", "C")), "Group", "EPICv2",
                pal = c("red", "blue", "green"), path = dir, name = "ds")),
    "None of the DMR plots could be drawn"
  )
  expect_length(list.files(dir), 0)
})

test_that("only temporary server errors are retried", {
  calls <- 0
  fails_twice <- function() {
    calls <<- calls + 1
    if (calls < 3) stop("HTTP 504 Gateway Timeout.")
    "drawn"
  }
  expect_equal(retry_server_errors(fails_twice, waits = c(0, 0)), "drawn")
  expect_equal(calls, 3)

  calls <- 0
  fails_always <- function(message) {
    calls <<- calls + 1
    stop(message)
  }
  expect_error(retry_server_errors(function() fails_always("HTTP 429"), waits = c(0, 0)), "429")
  expect_equal(calls, 3)

  calls <- 0
  expect_error(retry_server_errors(function() fails_always("no such column"), waits = c(0, 0)),
               "no such column")
  expect_equal(calls, 1)
})

test_that("after one plot used up its retries, the others are tried once", {
  dir <- withr::local_tempdir()
  local_mocked_bindings(server_waits = c(0, 0))
  calls <- stub_dmr_plot(fail = function(dmr) TRUE,
                         message = "The Ensembl web service you requested is temporarily unavailable")
  expect_error(suppressWarnings(
    plot_dmrs(fake_top_dmrs(), fake_grset(c("A", "B", "C")), "Group", "EPICv2",
              pal = c("red", "blue", "green"), path = dir, name = "ds")
  ), "None of the DMR plots")
  # 4 DMRs: three tries for the first, one for each of the others
  expect_length(calls$args, 6)
})

test_that("an error without a message still gives a useful warning", {
  dir <- withr::local_tempdir()
  stub_dmr_plot(fail = function(dmr) dmr == 2, message = "")
  expect_warning(
    plot_dmrs(fake_top_dmrs(), fake_grset(c("A", "B", "C")), "Group", "EPICv2",
              pal = c("red", "blue", "green"), n = 2, path = dir, name = "ds"),
    "no error message; possibly no connection to UCSC"
  )
})

test_that("the heatmap is left out above 40 samples", {
  dir <- withr::local_tempdir()
  calls <- stub_dmr_plot()
  for (n in c(40, 41)) {
    plot_dmrs(fake_top_dmrs()[4], fake_grset(rep_len(c("A", "B"), n)), "Group", "EPICv2",
              pal = c("red", "blue"), path = dir, name = "ds")
  }
  expect_equal(lapply(calls$args, `[[`, "heatmap"), list(TRUE, FALSE))
})

test_that("a wrong palette or group column does not delete earlier plots", {
  dir <- withr::local_tempdir()
  file.create(file.path(dir, "ds_dmr_A-B_1.png"))
  object <- fake_grset(c("A", "B", "C"))
  expect_error(plot_dmrs(fake_top_dmrs(), object, "Group", "EPICv2", pal = "red",
                         path = dir, name = "ds"), "palette")
  expect_error(plot_dmrs(fake_top_dmrs(), object, "Grup", "EPICv2", pal = "red",
                         path = dir, name = "ds"), "'Grup' not found")
  expect_equal(list.files(dir), "ds_dmr_A-B_1.png")
})
