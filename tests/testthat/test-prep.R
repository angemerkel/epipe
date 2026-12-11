# prep() on small MethylSets built from real probe IDs: cross-reactive probes
# and some other probes of each array type (#17).

xreactive_list <- function(array) {
  if (array == "IlluminaHumanMethylationEPICv2") {
    readRDS(system.file("extdata", "EPICv2_xreactive.rds", package = "epipe"))
  } else {
    maxprobes::xreactive_probes(if (array == "IlluminaHumanMethylationEPIC") "EPIC" else "450K")
  }
}

small_mset <- function(array, annotation, n_xreactive = 20, n_other = 100) {
  pkg <- paste0(array, "anno.", annotation)
  loc <- getExportedValue(pkg, "Locations")
  xr <- xreactive_list(array)
  set.seed(1)
  probes <- c(utils::head(intersect(xr, rownames(loc)), n_xreactive),
              sample(setdiff(rownames(loc), xr), n_other))
  m <- matrix(stats::runif(length(probes) * 2, 100, 5000), ncol = 2,
              dimnames = list(probes, c("s1", "s2")))
  minfi::MethylSet(Meth = m, Unmeth = m,
                   annotation = c(array = array, annotation = annotation))
}

arrays <- list(
  EPICv2 = c("IlluminaHumanMethylationEPICv2", "20a1.hg38"),
  EPICv1 = c("IlluminaHumanMethylationEPIC", "ilm10b4.hg19"),
  `450K` = c("IlluminaHumanMethylation450k", "ilmn12.hg19")
)

for (name in names(arrays)) {
  test_that(paste("prep() removes cross-reactive probes:", name), {
    array <- arrays[[name]]
    skip_if_not_installed(paste0(array[1], "anno.", array[2]))
    mset <- small_mset(array[1], array[2])
    xr <- xreactive_list(array[1])
    out <- suppressMessages(prep(mset, remove_sex = FALSE, predict_sex = FALSE))
    md <- S4Vectors::metadata(out)

    expect_false(any(rownames(out) %in% xr))
    expect_setequal(md$removed_xreactive,
                    intersect(setdiff(rownames(mset), md$removed_Snps), xr))
    expect_gt(length(md$removed_xreactive), 0) # some may already go as SNP probes
    # every probe that is neither cross-reactive nor a SNP probe is kept
    expect_setequal(rownames(out), setdiff(rownames(mset), c(xr, md$removed_Snps)))
    expect_setequal(md$preprocess, c(md$removed_Snps, md$removed_xreactive))
  })
}

test_that("prep() keeps the cross-reactive record when sex chromosomes are removed", {
  mset <- small_mset("IlluminaHumanMethylationEPICv2", "20a1.hg38")
  # the real helper needs the full annotation (~30 s); drop the first 5 probes instead
  local_mocked_bindings(remove_sex_chromosomes = function(mSetSqn, sexchr) {
    removed <- rownames(mSetSqn)[1:5]
    mSetSqn <- mSetSqn[-(1:5), ]
    S4Vectors::metadata(mSetSqn)$removed_sex <- removed
    mSetSqn
  })
  out <- suppressMessages(prep(mset, remove_sex = TRUE, predict_sex = FALSE))
  md <- S4Vectors::metadata(out)

  expect_length(md$removed_xreactive, 20)
  expect_length(md$removed_sex, 5)
  expect_length(intersect(md$removed_sex, md$removed_xreactive), 0)
  expect_setequal(md$preprocess,
                  c(md$removed_Snps, md$removed_xreactive, md$removed_sex))
})
