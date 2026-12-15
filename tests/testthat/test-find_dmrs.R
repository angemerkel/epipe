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

# EPIC v1 betas of 300 neighbouring CpGs for three groups; B and C differ from A
three_group_data <- function() {
  set.seed(1)
  loc <- minfi::getAnnotation("IlluminaHumanMethylationEPICanno.ilm10b4.hg19",
                              what = "Locations")
  loc <- loc[loc$chr == "chr1" & grepl("^cg", rownames(loc)), ]
  probes <- rownames(loc)[order(loc$pos)][1:300]
  groups <- rep(c("A", "B", "C"), each = 3)
  m <- matrix(rnorm(300 * 9, sd = 0.3), 300, dimnames = list(probes, paste0("s", 1:9)))
  m[101:140, groups == "B"] <- m[101:140, groups == "B"] + 3
  m[201:230, groups == "C"] <- m[201:230, groups == "C"] - 2
  design <- model.matrix(~ 0 + factor(groups))
  colnames(design) <- c("A", "B", "C")
  list(betas = minfi::ilogit2(m), design = design,
       contrasts = limma::makeContrasts("A-B", "A-C", "B-C", levels = design))
}

# find_dmrs() calculates the statistics of all contrasts but the first itself.
# They must be those of cpg.annotate(), also in future versions of DMRcate (#19).
test_that("find_dmrs() prepares the probes once and gives DMRcate's statistics", {
  d <- three_group_data()
  annotate_calls <- 0
  used <- list() # what find_dmrs() passes to dmrcate(), per contrast
  local_mocked_bindings(
    cpg.annotate = function(...) {
      annotate_calls <<- annotate_calls + 1
      DMRcate::cpg.annotate(...)
    },
    dmrcate = function(object, ...) {
      used <<- c(used, list(object))
      DMRcate::dmrcate(object, ...)
    },
    # extractRanges() needs gene annotation from ExperimentHub
    extractRanges = function(dmrcoutput, genome) {
      GenomicRanges::GRanges(dmrcoutput@coord, meandiff = dmrcoutput@meandiff)
    }
  )
  dmrs <- suppressMessages(
    find_dmrs(d$betas, list(design = d$design, contrasts = d$contrasts),
              min.cpg = 3, arraytype = "EPICv1"))

  expect_equal(annotate_calls, 1)
  expect_length(used, 3)
  for (i in 1:3) {
    expected <- suppressMessages(DMRcate::cpg.annotate(
      "array", minfi::logit2(d$betas), what = "M", arraytype = "EPICv1",
      analysis.type = "differential", design = d$design, contrasts = TRUE,
      cont.matrix = d$contrasts, fdr = 0.01, coef = colnames(d$contrasts)[i]))
    expect_equal(used[[i]], expected)
  }

  expect_setequal(dmrs$Contrast, c("A-B", "A-C", "B-C"))
  expect_true(all(dmrs$meandiff[dmrs$Contrast == "A-B"] < 0))
  expect_true(all(dmrs$meandiff[dmrs$Contrast == "A-C"] > 0))
})
