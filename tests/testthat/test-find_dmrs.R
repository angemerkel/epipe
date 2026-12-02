# find_dmrs() needs DMRcate's annotation data for a real run, so cpg.annotate()
# is replaced by a stub that reports no significant CpGs.

fake_dmr_model <- function(groups) {
  design <- model.matrix(~ 0 + factor(groups))
  colnames(design) <- levels(factor(groups))
  lv <- colnames(design)
  contrasts <- limma::makeContrasts(contrasts = paste0(lv[1], "-", lv[2]), levels = design)
  list(design = design, contrasts = contrasts)
}

no_sig_annotation <- function(...) {
  ranges <- GenomicRanges::GRanges(c("chr1:1-1", "chr1:2-2", "chr1:3-3"))
  ranges$is.sig <- FALSE
  methods::new("CpGannotated", ranges = ranges, betas = matrix(0.5, 3, 4))
}

test_that("find_dmrs() works with any group names (#16)", {
  local_mocked_bindings(cpg.annotate = no_sig_annotation)
  betas <- matrix(runif(12, 0.1, 0.9), nrow = 3,
                  dimnames = list(paste0("cg", 1:3), paste0("s", 1:4)))
  model <- fake_dmr_model(c("Tumour", "Tumour", "Normal", "Normal"))

  expect_message(
    dmrs <- find_dmrs(betas, model, arraytype = "EPICv2"),
    "contrast: Normal-Tumour"
  )
  expect_s3_class(dmrs, "data.table")
  expect_equal(nrow(dmrs), 0)
})

test_that("find_dmrs() still accepts the unused pal argument (#16)", {
  local_mocked_bindings(cpg.annotate = no_sig_annotation)
  betas <- matrix(runif(12, 0.1, 0.9), nrow = 3,
                  dimnames = list(paste0("cg", 1:3), paste0("s", 1:4)))
  model <- fake_dmr_model(c("A", "A", "B", "B"))

  expect_no_error(suppressMessages(
    find_dmrs(betas, model, arraytype = "EPICv2", pal = c("red", "blue"))
  ))
})
