# One table of array types (#18): names, annotation, genome and the names
# DMRcate and sesame use.

test_that("array_info() returns annotation and genome for each array type", {
  expect_identical(array_info("450K")[c("array", "annotation", "genome", "dmrcate", "sesame")],
                   list(array = "IlluminaHumanMethylation450k", annotation = "ilmn12.hg19",
                        genome = "hg19", dmrcate = "450K", sesame = "HM450"))
  expect_identical(array_info("EPICv1")[c("array", "annotation", "genome", "dmrcate", "sesame")],
                   list(array = "IlluminaHumanMethylationEPIC", annotation = "ilm10b4.hg19",
                        genome = "hg19", dmrcate = "EPICv1", sesame = "EPIC"))
  expect_identical(array_info("EPICv2")[c("array", "annotation", "genome", "dmrcate", "sesame")],
                   list(array = "IlluminaHumanMethylationEPICv2", annotation = "20a1.hg38",
                        genome = "hg38", dmrcate = "EPICv2", sesame = "EPIC"))
})

test_that("array_info() accepts minfi's array names", {
  expect_identical(array_info("IlluminaHumanMethylationEPIC")$name, "EPICv1")
  expect_identical(array_info("IlluminaHumanMethylation450k")$name, "450K")
})

test_that('"EPIC" still means EPIC v1, with a deprecation warning', {
  expect_warning(info <- array_info("EPIC"), "deprecated")
  expect_identical(info$name, "EPICv1")
})

test_that("unsupported array types give an error that lists the supported ones", {
  expect_error(array_info("27K"), "450K, EPICv1, EPICv2")
  expect_error(array_info("IlluminaHumanMethylation27k"), "Unsupported")
  expect_error(array_info(NULL), "must be one of")
})

test_that("set_array_annotation() sets EPIC v1 to the ilm10b4.hg19 annotation", {
  m <- matrix(1, 2, 2, dimnames = list(c("cg1", "cg2"), c("s1", "s2")))
  mset <- set_array_annotation(minfi::MethylSet(Meth = m, Unmeth = m), "EPICv1")
  expect_identical(minfi::annotation(mset),
                   c(array = "IlluminaHumanMethylationEPIC", annotation = "ilm10b4.hg19"))
})

# Two 450K samples from minfiData
minfidata_targets <- function() {
  base <- system.file("extdata", package = "minfiData")
  utils::capture.output( # read.metharray.sheet() prints the sheet's path
    targets <- suppressMessages(minfi::read.metharray.sheet(base))
  )
  targets[1:2, ]
}

test_that("read_meth() detects the array type from the IDAT files", {
  skip_if_not_installed("minfiData")
  rg <- read_meth(minfidata_targets(), arraytype = NULL)
  expect_identical(guess_arraytype(rg), "450K")
  expect_identical(minfi::annotation(rg),
                   c(array = "IlluminaHumanMethylation450k", annotation = "ilmn12.hg19"))
})

test_that("read_meth() stops when arraytype does not match the IDAT files", {
  skip_if_not_installed("minfiData")
  expect_error(read_meth(minfidata_targets(), arraytype = "EPICv2"),
               "IDAT files are from a 450K array")
})

# find_dmrs() with DMRcate replaced by stubs that record the array type and genome
sig_annotation <- function(...) {
  ranges <- GenomicRanges::GRanges(c("chr1:1-1", "chr1:2-2", "chr1:3-3"))
  ranges$is.sig <- TRUE
  methods::new("CpGannotated", ranges = ranges, betas = matrix(0.5, 3, 4))
}

dmr_call <- function(arraytype) {
  seen <- new.env()
  local_mocked_bindings(
    cpg.annotate = function(..., arraytype) { seen$arraytype <- arraytype; sig_annotation() },
    dmrcate = function(...) methods::new("DMResults", coord = "chr1:1-3"),
    extractRanges = function(dmrcoutput, genome) {
      seen$genome <- genome
      GenomicRanges::GRanges("chr1:1-3")
    }
  )
  betas <- matrix(runif(12, 0.1, 0.9), nrow = 3,
                  dimnames = list(paste0("cg", 1:3), paste0("s", 1:4)))
  design <- model.matrix(~ 0 + factor(c("A", "A", "B", "B")))
  colnames(design) <- c("A", "B")
  model <- list(design = design,
                contrasts = limma::makeContrasts(contrasts = "A-B", levels = design))
  suppressMessages(find_dmrs(betas, model, arraytype = arraytype))
  c(arraytype = seen$arraytype, genome = seen$genome)
}

test_that("find_dmrs() passes DMRcate's array name and the matching genome", {
  expect_identical(dmr_call("450K"), c(arraytype = "450K", genome = "hg19"))
  expect_identical(dmr_call("EPICv1"), c(arraytype = "EPICv1", genome = "hg19"))
  expect_identical(dmr_call("EPICv2"), c(arraytype = "EPICv2", genome = "hg38"))
})

test_that('find_dmrs() runs EPIC v1 data given as "EPIC" (DMRcate rejects "EPIC")', {
  expect_warning(res <- dmr_call("EPIC"), "deprecated")
  expect_identical(res, c(arraytype = "EPICv1", genome = "hg19"))
})

test_that("celldeconvolution() passes sesame's platform name (450K stopped, #20)", {
  seen <- new.env()
  local_mocked_bindings(
    estimateCellCounts2 = function(...) list(prop = matrix(0.5, 2, 1, dimnames = list(c("s1", "s2"), "CD4T"))),
    estimateLeukocyte = function(betas, platform) { seen$platform <- platform; c(s1 = 0.1, s2 = 0.2) }
  )
  local_mocked_bindings(sesameDataCache = function(...) invisible(NULL), .package = "sesameData")
  m <- matrix(1000, 2, 2, dimnames = list(c("cg1", "cg2"), c("s1", "s2")))
  mset <- minfi::MethylSet(Meth = m, Unmeth = m)
  out <- celldeconvolution(NULL, mset, arraytype = "450K")
  expect_identical(seen$platform, "HM450")
  expect_identical(out$leuk.prop, c(0.1, 0.2))
  suppressWarnings(celldeconvolution(NULL, mset, arraytype = "EPIC"))
  expect_identical(seen$platform, "EPIC")
})
