# Small limma fit on artificial beta values: 3 groups of 2 samples, probes with
# different group differences, so that topTable() reorders them. The fit is on
# the beta values themselves, so deltaM equals deltaBeta here.
fake_dmp_input <- function(shift_b = seq(-0.3, 0.3, length.out = 40)) {
  set.seed(1)
  n_probes <- length(shift_b)
  group <- factor(rep(c("A", "B", "C"), each = 2))
  shift_c <- rev(shift_b) / 2
  base <- stats::runif(n_probes, 0.35, 0.65)
  betas <- cbind(base, base, base + shift_b, base + shift_b, base + shift_c, base + shift_c) +
    matrix(stats::rnorm(n_probes * 6, sd = 0.01), n_probes)
  probes <- paste0("cg", sprintf("%02d", seq_len(n_probes)))
  dimnames(betas) <- list(probes, paste0("s", 1:6))

  design <- stats::model.matrix(~ 0 + group)
  colnames(design) <- levels(group)
  contrasts <- limma::makeContrasts(contrasts = c("A-B", "A-C"), levels = design)
  fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(betas, design), contrasts))

  ann <- data.frame(Name = probes, chr = "chr1", row.names = probes)
  list(betas = betas, fit = fit, ann = ann, group = group)
}

group_mean_diff <- function(input, contrast) {
  groups <- strsplit(contrast, "-")[[1]]
  m <- input$betas
  rowMeans(m[, input$group == groups[1]]) - rowMeans(m[, input$group == groups[2]])
}

# Regression test for #13: diff_meanMeth (now deltaBeta) was taken from the wrong rows because
# the beta row index was overwritten after topTable() sorted the probes.
test_that("deltaBeta is the group-mean difference of each row's own probe", {
  input <- fake_dmp_input()

  res <- DMPextr(fit = input$fit, ContrastsDM = colnames(input$fit$contrasts),
                 p.value = 1, beta_normalized = input$betas, mDiff = 0,
                 ann = input$ann, writeOut = FALSE)
  res <- data.table::as.data.table(res)

  expect_setequal(unique(res$Contrast), c("A-B", "A-C"))
  for (ct in c("A-B", "A-C")) {
    r <- res[Contrast == ct]
    expect_equal(nrow(r), 40)
    expected <- group_mean_diff(input, ct)[r$Name]
    expect_equal(r$deltaBeta, unname(expected), tolerance = 1e-12)
    expect_equal(r$deltaBeta, r$deltaM, tolerance = 1e-12)
  }
})

test_that("deltaBeta is correct with a file-backed beta matrix", {
  input <- fake_dmp_input()
  fbm <- bigstatsr::FBM(nrow(input$betas), ncol(input$betas), init = input$betas)
  idx <- list(rn = rownames(input$betas), cn = colnames(input$betas))

  res <- DMPextr(fit = input$fit, ContrastsDM = "A-B", p.value = 1,
                 beta_normalized = fbm, betas_idx = idx, mDiff = 0,
                 ann = input$ann, writeOut = FALSE)

  expected <- group_mean_diff(input, "A-B")[res$Name]
  expect_equal(res$deltaBeta, unname(expected), tolerance = 1e-12)
})

test_that("the mDiff filter uses each probe's own difference", {
  input <- fake_dmp_input()

  res <- DMPextr(fit = input$fit, ContrastsDM = "A-B", p.value = 1,
                 beta_normalized = input$betas, mDiff = 0.15,
                 ann = input$ann, writeOut = FALSE)

  diffs <- group_mean_diff(input, "A-B")
  expect_setequal(res$Name, names(diffs)[abs(diffs) >= 0.15])
})

test_that("the result keeps its layout: data.frame, column order, unique probe row names", {
  input <- fake_dmp_input()

  res <- DMPextr(fit = input$fit, p.value = 1, beta_normalized = input$betas,
                 mDiff = 0, ann = input$ann, writeOut = FALSE)

  expect_s3_class(res, "data.frame")
  expect_false(inherits(res, "data.table"))
  expect_equal(names(res), c("ProbeID", "Name", "chr", "rn", "deltaM", "AveExpr", "t",
                             "P.Value", "adj.P.Val", "B", "Type", "Contrast", "deltaBeta"))
  expect_equal(unique(res$Contrast), c("A-B", "A-C"))
  first <- res$Name[res$Contrast == "A-B"]
  second <- res$Name[res$Contrast == "A-C"]
  expect_equal(rownames(res), make.unique(c(first, second), sep = ""))
  expect_equal(res$ProbeID[res$rn], res$Name[res$rn])
  expect_true(all(input$ann$Name[res$rn] == res$Name))
})

test_that("p.value filters by the adjusted p-value (#7)", {
  input <- fake_dmp_input()
  all <- DMPextr(fit = input$fit, ContrastsDM = "A-B", p.value = 1,
                 beta_normalized = input$betas, mDiff = 0, ann = input$ann, writeOut = FALSE)
  cutoff <- sort(all$adj.P.Val)[10]

  res <- DMPextr(fit = input$fit, ContrastsDM = "A-B", p.value = cutoff,
                 beta_normalized = input$betas, mDiff = 0, ann = input$ann, writeOut = FALSE)

  expect_setequal(res$Name, all$Name[all$adj.P.Val <= cutoff])
})

test_that("a contrast with a single DMP is returned, one without DMPs warns (#7)", {
  # only the first probe differs between A and B
  input <- fake_dmp_input(shift_b = c(0.4, rep(0, 39)))
  args <- list(fit = input$fit, ContrastsDM = "A-B", beta_normalized = input$betas,
               mDiff = 0, ann = input$ann, writeOut = FALSE)

  one <- do.call(DMPextr, c(args, p.value = 0.05))
  expect_equal(one$Name, "cg01")

  expect_warning(none <- do.call(DMPextr, c(args, p.value = 1e-300)),
                 "No DMP found for contrast: A-B")
  expect_equal(nrow(none), 0)
  expect_equal(names(none), names(one))
})

test_that("a beta value of exactly 0 counts in its group's mean (#7)", {
  input <- fake_dmp_input()
  input$betas[1, 1] <- 0

  res <- DMPextr(fit = input$fit, ContrastsDM = "A-B", p.value = 1,
                 beta_normalized = input$betas, mDiff = 0, ann = input$ann, writeOut = FALSE)

  expected <- group_mean_diff(input, "A-B")[res$Name]
  expect_equal(res$deltaBeta, unname(expected), tolerance = 1e-12)
})

test_that("missing ann and misaligned probes give clear errors (#7)", {
  input <- fake_dmp_input()

  expect_error(DMPextr(fit = input$fit, p.value = 1, beta_normalized = input$betas,
                       mDiff = 0, writeOut = FALSE),
               "`ann` is required")

  shuffled <- input$betas[rev(rownames(input$betas)), ]
  expect_error(DMPextr(fit = input$fit, p.value = 1, beta_normalized = shuffled,
                       mDiff = 0, ann = input$ann, writeOut = FALSE),
               "do not match")

  expect_error(DMPextr(fit = input$fit, p.value = 1, beta_normalized = input$betas[, 1:5],
                       mDiff = 0, ann = input$ann, writeOut = FALSE),
               "5 samples")
})

test_that("ncores is ignored with a warning (#7)", {
  input <- fake_dmp_input()
  args <- list(fit = input$fit, p.value = 1, beta_normalized = input$betas,
               mDiff = 0, ann = input$ann, writeOut = FALSE)

  expect_warning(with_cores <- do.call(DMPextr, c(args, ncores = 2)), "`ncores` is ignored")

  expect_identical(with_cores, do.call(DMPextr, args))
})

test_that("in-memory betas leave no temporary file, writeOut writes to writedir (#7)", {
  input <- fake_dmp_input()
  before <- list.files(tempdir(), recursive = TRUE)
  out <- withr::local_tempdir()

  expect_message(
    DMPextr(fit = input$fit, ContrastsDM = "A-B", p.value = 1, beta_normalized = input$betas,
            mDiff = 0, ann = input$ann, writeOut = TRUE, writedir = file.path(out, "DMP_")),
    "DMP_A-B.csv")

  expect_true(file.exists(file.path(out, "DMP_A-B.csv")))
  expect_setequal(setdiff(list.files(tempdir(), recursive = TRUE), before),
                  list.files(out, recursive = TRUE) |> (\(f) file.path(basename(out), f))())
})

test_that("a subset of contrasts gets the statistics of the named contrast (#7)", {
  input <- fake_dmp_input()

  res <- DMPextr(fit = input$fit, ContrastsDM = "A-C", p.value = 1,
                 beta_normalized = input$betas, mDiff = 0, ann = input$ann, writeOut = FALSE)

  expected <- limma::topTable(input$fit, coef = "A-C", number = Inf)
  expect_equal(res$deltaM, expected$logFC)
  expect_equal(res$deltaBeta, res$deltaM, tolerance = 1e-12)
})

# Regression test (#28): minfi::getAnnotation() returns an S4Vectors DataFrame;
# with Bioconductor 3.24, as.data.table() no longer accepted keep.rownames for it.
test_that("DMPextr() accepts the annotation as an S4Vectors DataFrame", {
  input <- fake_dmp_input()
  ann_df <- S4Vectors::DataFrame(input$ann)
  expect_no_warning(
    res <- DMPextr(fit = input$fit, p.value = 1, beta_normalized = input$betas, mDiff = 0,
                   ann = ann_df, writeOut = FALSE)
  )
  ref <- DMPextr(fit = input$fit, p.value = 1, beta_normalized = input$betas, mDiff = 0,
                 ann = input$ann, writeOut = FALSE)
  expect_equal(res, ref)
})

# #24: the fit is on M-values, so its coefficient (deltaM) and the difference in
# beta can have different signs; Type follows deltaBeta, the reported effect size
test_that("Type is the sign of deltaBeta, not of the fit's coefficient (#24)", {
  input <- fake_dmp_input()
  # a fit whose coefficients have the opposite sign of the beta differences
  flipped <- limma::eBayes(limma::contrasts.fit(
    limma::lmFit(-input$betas, input$fit$design), input$fit$contrasts))

  res <- DMPextr(fit = flipped, ContrastsDM = "A-B", p.value = 1,
                 beta_normalized = input$betas, mDiff = 0, ann = input$ann, writeOut = FALSE)

  expect_true(all(sign(res$deltaM) == -sign(res$deltaBeta)))
  expect_equal(res$Type, ifelse(res$deltaBeta < 0, "Hypo", "Hyper"))
})
