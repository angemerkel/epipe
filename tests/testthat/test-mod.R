# Artificial beta values for 3 groups of 2 samples
fake_mod_input <- function() {
  set.seed(2)
  n_probes <- 30
  group <- rep(c("A", "B", "C"), each = 2)
  betas <- matrix(stats::runif(n_probes * 6, 0.05, 0.95), n_probes)
  dimnames(betas) <- list(paste0("cg", seq_len(n_probes)), paste0("s", 1:6))
  list(betas = betas, metadata = data.frame(Sample_Group = group))
}

test_that("mod() fits the model on M-values (#24)", {
  input <- fake_mod_input()

  fit <- mod(input$betas, group_var = "Sample_Group", contrasts = "A-B;A-C",
             metadata = input$metadata)

  # the same model fitted directly with limma on the M-values
  design <- stats::model.matrix(~ 0 + Sample_Group, data = input$metadata)
  colnames(design) <- c("A", "B", "C")
  contrasts <- limma::makeContrasts(contrasts = c("A-B", "A-C"), levels = design)
  expected <- limma::eBayes(limma::contrasts.fit(
    limma::lmFit(minfi::logit2(input$betas), design), contrasts))

  expect_equal(fit$coefficients, expected$coefficients)
  expect_equal(fit$t, expected$t)
  expect_equal(fit$p.value, expected$p.value)
})

test_that("mod() gives the same fit with a file-backed beta matrix (#24)", {
  input <- fake_mod_input()
  fbm <- bigstatsr::FBM(nrow(input$betas), ncol(input$betas), init = input$betas)
  idx <- list(rn = rownames(input$betas), cn = colnames(input$betas))

  from_fbm <- mod(fbm, betas_idx = idx, group_var = "Sample_Group",
                  contrasts = "A-B", metadata = input$metadata)
  from_matrix <- mod(input$betas, group_var = "Sample_Group",
                     contrasts = "A-B", metadata = input$metadata)

  expect_equal(from_fbm$p.value, from_matrix$p.value)
})

test_that("beta_to_m() gives minfi's M-values from the signals (#24)", {
  meth <- matrix(c(1000, 5000, 200, 8000), 2, dimnames = list(c("cg1", "cg2"), c("s1", "s2")))
  unmeth <- matrix(c(4000, 500, 9000, 100), 2, dimnames = dimnames(meth))
  mset <- minfi::MethylSet(Meth = meth, Unmeth = unmeth)

  expect_equal(beta_to_m(minfi::getBeta(mset)), minfi::getM(mset), tolerance = 1e-12)
})

test_that("beta values of 0 or 1 are clamped with a warning, not made infinite (#24)", {
  betas <- matrix(c(0, 0.5, 1, 0.2), 2)

  expect_warning(m <- beta_to_m(betas), "2 beta values closer than 1e-06 to 0 or 1")

  expect_true(all(is.finite(m)))
  expect_equal(m[c(1, 3)], minfi::logit2(c(1e-6, 1 - 1e-6)))
  expect_equal(m[c(2, 4)], minfi::logit2(c(0.5, 0.2)))
  expect_no_warning(beta_to_m(matrix(c(0.1, 0.9), 1)))
})

test_that("mod() warns about beta values of 0 or 1 and still fits (#24)", {
  input <- fake_mod_input()
  input$betas[1, 1] <- 0

  expect_warning(fit <- mod(input$betas, group_var = "Sample_Group", contrasts = "A-B",
                            metadata = input$metadata),
                 "1 beta values closer")

  expect_true(all(is.finite(fit$coefficients)))
})
