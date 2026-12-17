# celldeconvolution() with the estimation functions replaced by stubs that record
# their arguments: the real ones need reference data from ExperimentHub.
deconvolution_calls <- function(env = parent.frame()) {
  seen <- new.env()
  prop <- matrix(0.1, 2, 6, dimnames = list(c("s1", "s2"), c("CD8T", "CD4T", "NK", "Bcell", "Mono", "Neu")))
  local_mocked_bindings(
    estimateCellCounts2 = function(rgSet, ...) { seen$cell_args <- list(...); list(prop = prop) },
    preprocessNoob = function(rgSet) rgSet,
    projectCellType_CP = function(Y, coefCellType, ...) {
      seen$cpgs <- rownames(Y)
      seen$reference <- coefCellType
      prop
    },
    estimateLeukocyte = function(betas, platform) { seen$platform <- platform; c(s1 = 0.1, s2 = 0.2) },
    .env = env
  )
  local_mocked_bindings(sesameDataCache = function(...) invisible(NULL), .package = "sesameData", .env = env)
  seen
}

deconvolution_mset <- function(probes = c("cg1", "cg2")) {
  m <- matrix(1000, length(probes), 2, dimnames = list(probes, c("s1", "s2")))
  minfi::MethylSet(Meth = m, Unmeth = m)
}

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

test_that("celldeconvolution() names the blood reference instead of using defaults (#20)", {
  seen <- deconvolution_calls()
  for (arraytype in c("450K", "EPICv1")) {
    celldeconvolution(NULL, deconvolution_mset(), arraytype = arraytype)
    expect_equal(seen$cell_args, list(
      compositeCellType = "Blood",
      referencePlatform = "IlluminaHumanMethylationEPIC",
      processMethod = "preprocessNoob",
      probeSelect = "IDOL",
      cellTypes = c("CD8T", "CD4T", "NK", "Bcell", "Mono", "Neu")))
  }
})

test_that("celldeconvolution() records the parameters of both estimates (#20)", {
  deconvolution_calls()
  sesame_platform <- c("450K" = "HM450", EPICv1 = "EPIC", EPICv2 = "EPIC")
  idol <- FlowSorted.Blood.EPIC::IDOLOptimizedCpGs[1:3]
  mset <- deconvolution_mset(paste0(idol, "_BC21"))
  S4Vectors::metadata(mset)$age_prediction <- "kept"

  for (arraytype in names(sesame_platform)) {
    record <- S4Vectors::metadata(celldeconvolution(mset, mset, arraytype = arraytype))
    expect_true(record$cell_types$estimated)
    expect_match(record$cell_types$reference, "adult blood")
    expect_equal(record$cell_types$version, as.character(packageVersion("FlowSorted.Blood.EPIC")))
    expect_true(record$leukocyte_fraction$estimated)
    expect_equal(record$leukocyte_fraction$platform, sesame_platform[[arraytype]])
    expect_equal(record$age_prediction, "kept")
  }
})

test_that("celldeconvolution() uses and counts the IDOL CpGs on EPICv2 (#20)", {
  seen <- deconvolution_calls()
  idol <- FlowSorted.Blood.EPIC::IDOLOptimizedCpGs[1:3]
  mset <- deconvolution_mset(c(paste0(idol, "_BC21"), "cg00_TC11"))
  out <- celldeconvolution(mset, mset, arraytype = "EPICv2")

  expect_equal(seen$cpgs, idol)
  expect_equal(rownames(seen$reference), idol)
  record <- S4Vectors::metadata(out)$cell_types
  expect_equal(c(record$cpgs_used, record$cpgs_total), c(3, 450))
})

test_that("ttest_boxplot() plots the cell types, or the variables asked for (#20)", {
  dir <- paste0(withr::local_tempdir(), "/")
  set.seed(1)
  ss <- data.frame(Group = rep(c("A", "B", "C"), each = 4), matrix(runif(12 * 7), 12))
  names(ss)[-1] <- c("CD8T", "CD4T", "NK", "Bcell", "Mono", "Neu", "leuk.prop")
  plotted <- list()
  local_mocked_bindings(ggboxplot = function(data, ...) {
    plotted <<- c(plotted, list(unique(as.character(data$cell_type))))
    ggpubr::ggboxplot(data, ...)
  })

  cells <- ttest_boxplot(ss, "Group", path = dir)
  leukocytes <- ttest_boxplot(ss, "Group", path = dir, filename = "Leukocyte_fraction.png",
                              variables = "leuk.prop", title = "Leukocyte fraction")

  expect_equal(plotted, list(c("CD8T", "CD4T", "NK", "Bcell", "Mono", "Neu"), "leuk.prop"))
  expect_equal(basename(c(cells, leukocytes)), c("Cell_type_prop.png", "Leukocyte_fraction.png"))
  expect_true(all(file.exists(c(cells, leukocytes))))
})

test_that("ttest_boxplot() shows p-values with three decimals (#20)", {
  dir <- paste0(withr::local_tempdir(), "/")
  # CD4T differs clearly between the groups, NK doesn't
  ss <- data.frame(Group = rep(c("A", "B"), each = 4),
                   CD4T = c(0.10, 0.11, 0.12, 0.11, 0.50, 0.51, 0.52, 0.51),
                   NK = c(0.10, 0.12, 0.14, 0.16, 0.11, 0.12, 0.15, 0.17))
  labels <- NULL
  local_mocked_bindings(stat_pvalue_manual = function(data, ...) {
    labels <<- setNames(data$p_label, data$cell_type)
    ggpubr::stat_pvalue_manual(data, ...)
  })
  ttest_boxplot(ss, "Group", path = dir, variables = c("CD4T", "NK"))

  expect_equal(labels[["CD4T"]], "<0.001")
  expect_equal(labels[["NK"]], sprintf("%.3f", t.test(NK ~ Group, data = ss)$p.value))
})
