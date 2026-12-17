# prep() on small MethylSets built from real probe IDs. The reference lists, which the
# pipeline downloads, are replaced by small ones with known SNPs and cross-reactive
# probes (#17, #21).

arrays <- list(
  EPICv2 = c("IlluminaHumanMethylationEPICv2", "20a1.hg38"),
  EPICv1 = c("IlluminaHumanMethylationEPIC", "ilm10b4.hg19"),
  `450K` = c("IlluminaHumanMethylation450k", "ilmn12.hg19")
)

# 12 autosomal probes: p[1:8] have a SNP, p[8:10] are cross-reactive, p[11:12] neither
autosomal_probes <- function(array) {
  loc <- getExportedValue(paste0(array[1], "anno.", array[2]), "Locations")
  utils::head(rownames(loc)[loc$chr == "chr1" & grepl("^cg", rownames(loc))], 12)
}

small_mset <- function(array, probes) {
  set.seed(1)
  m <- matrix(stats::runif(length(probes) * 2, 100, 5000), ncol = 2,
              dimnames = list(probes, c("s1", "s2")))
  minfi::MethylSet(Meth = m, Unmeth = m,
                   annotation = c(array = array[1], annotation = array[2]))
}

local_filter_data <- function(p, min_dist, env = parent.frame()) {
  local_mocked_bindings(probe_filter_data = function(array) list(
    snps = data.frame(
      probe     = p[c(1,    2,    3,    4,    5,    6,    7,    7,    8)],
      distances =   c(0,    2,    3,    0,    0,    -1,   0,    20,   0),
      mafs      =   c(0.2,  0.2,  0.2,  0.01, 0.03, 0.2,  0.001, 0.2, 0.2)),
    min_dist = min_dist, snp_source = "stub SNPs",
    xreactive = p[8:10], xreactive_source = "stub cross-reactive"
  ), .env = env)
}

for (name in names(arrays)) {
  test_that(paste("prep() removes SNP, cross-reactive and non-CpG probes:", name), {
    array <- arrays[[name]]
    skip_if_not_installed(paste0(array[1], "anno.", array[2]))
    p <- autosomal_probes(array)
    # EPICv2 has no distance of -1
    local_filter_data(p, min_dist = if (name == "EPICv2") 0 else -1)
    mset <- small_mset(array, c(p, "cg_no_position"))
    out <- suppressMessages(prep(mset, remove_sex = FALSE, predict_sex = FALSE))
    md <- S4Vectors::metadata(out)

    # not removed: too far away (3), frequency not above 1% (4), rare at the CpG and
    # common only far away (7)
    expect_setequal(md$removed_Snps, p[c(1, 2, 5, if (name != "EPICv2") 6, 8)])
    # p[8] is already counted as a SNP probe
    expect_setequal(md$removed_xreactive, p[9:10])
    expect_equal(md$removed_unmapped, "cg_no_position")
    expect_length(md$removed_other, 0)
    expect_setequal(rownames(out), p[c(3, 4, if (name == "EPICv2") 6, 7, 11, 12)])
    # each probe is counted once
    expect_equal(nrow(mset) - nrow(out), length(md$preprocess))
    expect_length(md$preprocess, length(c(md$removed_unmapped, md$removed_other,
                                         md$removed_Snps, md$removed_xreactive)))
    expect_equal(md$probe_filters[c("snp_maf", "snp_dist", "snp_source", "remove_sex")],
                 list(snp_maf = 0.01, snp_dist = 2, snp_source = "stub SNPs", remove_sex = FALSE))
  })
}

test_that("prep() removes rs and nv probes", {
  array <- arrays$EPICv2
  loc <- getExportedValue(paste0(array[1], "anno.", array[2]), "Locations")
  other <- utils::head(grep("^rs|^nv", rownames(loc), value = TRUE), 3)
  p <- autosomal_probes(array)
  local_filter_data(p, min_dist = 0)
  out <- suppressMessages(prep(small_mset(array, c(p, other)), remove_sex = FALSE, predict_sex = FALSE))
  expect_length(other, 3)
  expect_setequal(S4Vectors::metadata(out)$removed_other, other)
  expect_false(any(other %in% rownames(out)))
})

test_that("prep() uses snp_maf and snp_dist, and checks them", {
  array <- arrays$EPICv2
  p <- autosomal_probes(array)
  local_filter_data(p, min_dist = 0)
  mset <- small_mset(array, p)
  snps <- function(...) {
    out <- suppressMessages(prep(mset, remove_sex = FALSE, predict_sex = FALSE, ...))
    S4Vectors::metadata(out)$removed_Snps
  }
  expect_setequal(snps(snp_maf = 0.05), p[c(1, 2, 8)])
  expect_setequal(snps(snp_dist = 3), p[c(1, 2, 3, 5, 8)])
  expect_setequal(snps(snp_maf = 0), p[c(1, 2, 4, 5, 7, 8)])

  # dbSNP is only used when asked for
  real_annotation <- minfi::getAnnotation
  local_mocked_bindings(getAnnotation = function(object, what = "everything", ...) {
    if (!any(startsWith(what, "SNPs."))) return(real_annotation(object, what = what, ...))
    expect_equal(what, "SNPs.151CommonSingle")
    S4Vectors::DataFrame(CpG_maf = c(0.02, NA, 0.005), SBE_maf = c(NA, 0.3, NA),
                         row.names = p[c(11, 12, 3)])
  }, .package = "minfi")
  expect_setequal(snps(), p[c(1, 2, 5, 8)])
  expect_setequal(snps(use_dbsnp = TRUE), p[c(1, 2, 5, 8, 11, 12)])

  expect_error(prep(mset, snp_maf = 0.1), "snp_maf")
  expect_error(prep(mset, snp_maf = "1%"), "snp_maf")
  expect_error(prep(mset, snp_dist = -1), "snp_dist")
})

test_that("prep() keeps the record of the other filters when sex chromosomes are removed", {
  array <- arrays$EPICv2
  p <- autosomal_probes(array)
  local_filter_data(p, min_dist = 0)
  # the real helper needs the full annotation (~30 s); drop the first 2 probes instead
  local_mocked_bindings(remove_sex_chromosomes = function(mSetSqn, sexchr) {
    removed <- rownames(mSetSqn)[1:2]
    mSetSqn <- mSetSqn[-(1:2), ]
    S4Vectors::metadata(mSetSqn)$removed_sex <- removed
    mSetSqn
  })
  out <- suppressMessages(prep(small_mset(array, p), remove_sex = TRUE, predict_sex = FALSE))
  md <- S4Vectors::metadata(out)

  expect_length(md$removed_xreactive, 2)
  expect_length(md$removed_sex, 2)
  expect_setequal(md$preprocess, c(md$removed_Snps, md$removed_xreactive, md$removed_sex))
})
