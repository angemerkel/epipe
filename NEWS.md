# epipe (development version)

## Breaking changes

* `library(epipe)` no longer writes files into the working directory. To set up a new analysis folder, run `epipe::init_project()` once: it copies `_targets.R` and `config.R` there and keeps either of them that already exist, unless `overwrite = TRUE` (#4).

* epipe now requires Bioconductor 3.24 and methylclock 2.0 or later. In the bundled EPICv2 example, the newer versions of minfi, limma, DMRcate and the other Bioconductor packages give identical beta values, DMPs and DMRs; only the predicted age changes, because of the new default clock (see "New features"). To install with pak on R 4.6, first run `Sys.setenv(R_BIOC_VERSION = "3.24")`: otherwise pak installs Bioconductor 3.23 packages, which do not include methylclock 2.0 (#28).

* EPIC v1 arrays are now called `"EPICv1"` (`arraytype` in `config.R` and in a sample sheet's `arraytype` column), consistent with `"EPICv2"` and with DMRcate. `"EPIC"` still works for now, with a warning. epipe supports 450K, EPIC v1 and EPICv2; other array types (27K, mammalian) now stop with an error, as they never got through the pipeline. `arraytype` must match the IDAT files: if it doesn't, the pipeline stops and names the array the files are from (#18).

* **Changes DMP results; renames two columns of the DMP tables.** The DMP model is now fitted on M-values instead of beta values, so DMPs are tested on the same scale as DMRs, which DMRcate already tests on M-values. The variance of beta values depends on the mean methylation (it is small near 0 and 1), which goes against limma's assumptions; M-values largely remove this dependence (Du et al. 2010). Effect sizes are still reported and filtered as differences in beta (#24).
  - New column names: `logFC` is now `deltaM`, the change estimated by the model as a difference in M-value (log2 scale), adjusted for covariates; `diff_meanMeth` is now `deltaBeta`, the difference in mean methylation between the groups as a difference in beta value (methylation level between 0 and 1), not adjusted for covariates. The DMP section of the reports explains both. With covariates in the model, `deltaBeta`, and with it `Type` and the `mDiffDMP` filter, is not adjusted for them, as before; the report says so. Scripts that read the DMP tables need the new names. `AveExpr` is now the mean M-value.
  - `mDiffDMP` filters on `deltaBeta`, as before, and `Type` (Hyper/Hypo) is now the sign of `deltaBeta`; it was the sign of `logFC`. Without covariates the two agree, so the labels in the bundled examples don't change.
  - The volcano plot's x axis is `deltaBeta`, labelled "Difference in mean beta" instead of "log Fold Change".
  - Beta values closer than 1e-6 to 0 or 1 would give infinite M-values: they are set to 1e-6 or 1 - 1e-6, with a warning that gives their number, as minfi's `betaThreshold` option and ChAMP do. This also applies to the DMR step. Noob and funnorm normalization add an offset to the signals, so they don't produce such values; the bundled examples have none.
  - Effect on the results: p-values change for every probe. In the bundled EPICv2 example, the Control-Treated contrast has 178,562 DMPs instead of 207,748 (168,261 in both) and Control-Untreat 138,741 instead of 162,754 (130,406 in both). In the 450K test data, 41,635 instead of 33,531 DMPs (29,202 in both); in the EPIC v1 example, Control-Treated has 49 DMPs instead of 2, Control-Untreat 20 instead of 3, Untreat-Treated 3, as before. DMRs don't change.
  - To use the new model in an existing run folder, copy the new `_targets.R` into it and invalidate the model and the reports (`targets::tar_invalidate(c(starts_with("model"), starts_with("report")))`): the DMPs, everything after them and the reports are then redone. The reports must be named because they don't depend on the DMP steps in the pipeline.

## Bug fixes

* **Changes DMR results for 450K, and the annotation of EPIC v1.** Each step chose the array's annotation and genome build on its own. Now one table sets them for every step (#18):
  - EPIC v1: the DMR step stopped, because DMRcate no longer accepts `"EPIC"`, so EPIC v1 data got no DMRs, DMR pathways or DMR summaries. The bundled EPIC v1 example now runs end to end.
  - 450K: DMR coordinates are hg19, but their gene names (`overlapping.genes`) were looked up in hg38, so the gene names and the DMR pathway results were wrong. They now come from hg19. In a test with minfiData's 450K samples, 750 of 908 DMRs get different gene names.
  - EPIC v1 probes are now annotated with `ilm10b4.hg19`, the annotation minfi and DMRcate use, instead of `ilm10b2.hg19`. Both give the same positions, genes and island context, but `ilm10b4` no longer lists 977 probes. These are now left out of the analysis: 379 probes in the bundled EPIC v1 example. The QC report counts them as probes without a genome position (#21).
  - 450K: the cell-type step stopped with "'arg' should be one of "EPIC", "HM450", "HM27"" while estimating the leukocyte fraction (#20).
  - When `arraytype` isn't set, the array type is now taken from minfi, which recognises it when reading the IDAT files. epipe's own guess failed for EPIC v1 arrays of the older scan type.
* With Bioconductor 3.24, the pipeline stopped at the `filtered` step with "unused argument (keep.rownames = 'rn')": newer S4Vectors and data.table versions no longer convert a Bioconductor `DataFrame` this way. Fixed there and in `DMPextr()`, which also no longer warns "arguments in '...' ignored" (#28).
* **Changes DMP results.** `diff_meanMeth`, the difference in mean methylation between the groups of a contrast, was computed for other probes than the rows it was reported in. As a result, the `mDiffDMP` filter dropped about half of the significant DMPs at random, and the split of DMP genes into `hyper_pathway.csv` and `hypo_pathway.csv` was random. Each probe now gets its own difference. In the bundled EPICv2 example, the Control-Treated contrast now has 211,144 DMPs instead of 113,193. The `rn` column of the DMP tables now holds each probe's row in the beta matrix instead of its rank. DMRs are not affected (#13).
* **Changes DMP and DMR results.** Cross-reactive probes (probes that also bind elsewhere in the genome) are now removed before the analysis, as intended. `prep()` computed the list but discarded the result, so these probes stayed in the beta values, DMPs, DMRs and pathway results of every array type. For 450K and EPIC v1 these are the published cross-reactive lists of the `maxprobes` package. For EPICv2, epipe's bundled exclusion list was used; both sources have since been replaced (#21, below). In the bundled EPICv2 example, 76,607 probes are now removed by this step; the Control-Treated contrast has 196,625 DMPs instead of 211,144 and 3,565 DMRs instead of 3,878 (Control-Untreat: 153,671 instead of 164,804 DMPs, 3,978 instead of 4,313 DMRs). The QC report's "Cross-reactive probes" count now gives only the probes removed by this filter; before, it gave all probes removed during probe filtering, including the SNP and sex-chromosome probes, which the "Total" therefore counted twice (#17).
* **Changes DMP and DMR results for every array.** SNP and cross-reactive probes are now removed with one documented method for 450K, EPIC v1 and EPICv2: the rules and reference data of `DMRcate::rmSNPandCH()` (#21).
  - SNPs: probes with a SNP at most 2 bp from the CpG and a minor allele frequency above 1%. Before, minfi removed probes with any listed SNP at the CpG or the next base, whatever its frequency. New settings in `config.R`: `snp_maf` (0 to 0.05) and `snp_dist` (0 to 10). DMRcate's SNP data miss many SNPs between 1% and 5%, mostly on EPIC v1; `snp_dbsnp <- TRUE` also uses the common SNPs of dbSNP (off by default).
  - Cross-reactive probes: at least 47 bp match another place in the genome. For 450K and EPIC v1, DMRcate's list (Chen et al. 2013, Pidsley et al. 2016) replaces the `maxprobes` package. For EPICv2, the list of Peters et al. (2024) replaces epipe's bundled list, which had no documented source and consisted mostly of SNP and mapping masks: it missed 13,903 of the 30,519 cross-reactive probes in the bundled example.
  - `rs` and `nv` probes, which measure genotypes and variants, are removed.
  - Probes left for the analysis in the test data: 450K 411,570 (before 405,080), EPIC v1 781,107 (775,630), EPICv2 857,282 (815,259).
  - The QC report shows the filter settings, their sources, and the probes removed by each filter. Its total no longer includes the number of removed samples.
  - Effect on the results: in the bundled EPICv2 example, the Control-Treated contrast has 207,748 DMPs instead of 196,625 and 3,872 DMRs instead of 3,565 (Control-Untreat: 162,754 instead of 153,671 DMPs, 4,320 instead of 3,978 DMRs). In the 450K test data, 33,531 instead of 32,541 DMPs and 921 instead of 908 DMRs. The counts of the bundled EPIC v1 example don't change.
  - The leukocyte fraction changes slightly (by less than 0.004 in the test data), because it is estimated from the filtered probes. Cell types, predicted age and predicted sex are unchanged.
  - The reference data are downloaded on first use, so the first run needs an internet connection. The GitHub-only package `maxprobes` is no longer needed.
  - To use the new filters in an existing run folder, copy the new `_targets.R` into it and delete `analysis/<dataset>/temp/betas.bk`; the filter step and everything after it are then redone.
* Predicted age (`predictedAge`) is now computed from the normalized data before probe filtering. Methylation clocks need all their CpGs, and the probe filters remove some of them: with cross-reactive probes now removed, 27 of the Horvath clock's 353 CpGs would be missing, which raised the predicted ages of the bundled example by about 10 years. `ageprediction()` has a new argument `beta_source` for the data to predict from (#17).
* **Can change DMP results if `adjp.valueDMP` is above 0.05.** `filter_dmps()` now always filters by the adjusted p-value (`adjp.valueDMP`), and a contrast without hits has no DMPs. Before, if no probe in any contrast had an adjusted p-value below a fixed 0.05, it was meant to switch to the raw p-value (`p.valueDMP`), but because of a misspelled column name it returned no DMPs at all. To filter by the raw p-value, set the new `dmp_pvalue = "raw"` in `config.R`; the report then says so and warns about false positives. The report now names the threshold that was really used. The bundled examples are unchanged (#22).
* The DMR step (`find_dmrs()`) no longer fails for datasets whose groups are not named Control, Treated and Untreat, like those of the bundled example. It stopped with "missing value where TRUE/FALSE needed" while choosing plot colours that were never used. Its `pal` argument is now ignored (#16).
* The `dmps` step needs much less memory and no longer starts parallel worker processes, which could exhaust the memory of a 30 GB machine even for the bundled example. Results are unchanged. `DMPextr()`'s `ncores` argument is ignored, with a warning (#7).
* `DMPextr()` (#7):
  - with a subset of the model's contrasts in `ContrastsDM`, it took the statistics of the wrong contrasts (by position instead of by name);
  - `p.value` now filters by the adjusted p-value, as documented; it was ignored;
  - a contrast with exactly one DMP is no longer reported as having none;
  - `ann` is now required: the built-in default annotation could not work;
  - it stops with an error if the probes of the fit, the beta matrix and the annotation are not in the same order, instead of mixing them up;
  - in-memory beta values are no longer copied to a temporary file that was never deleted.

  None of these affect the pipeline's results, which call `DMPextr()` with all contrasts, `p.value = 1` and an annotation.
* The HTML reports now show their images. The plots are embedded in the HTML file, so a report can be opened or shared on its own, and the link to minfi's QC report (`Report.pdf`) is relative to the report (#5).
* The `report_files/` folder is no longer copied into the analysis folder: the reports embed everything they need. Copies left over from earlier versions are unused and can be deleted (#5).
* The PCA correlation plots are now saved as `<dataset>_pca_corrplot<N>.png` instead of `<dataset>_pca_corrplot<N>.png.png`. Plot files are never given a doubled `.png` extension, also with a `_targets.R` copied from an earlier version (#6).
* All plots are now saved at the same size: ggplot2 plots (DMP plots, PCA biplots, `enrichplot_static_*` pathway plots) are saved at 100 dpi like the other plots, so they are 480 × 620 px instead of 1440 × 1860 px. The plots look the same at a lower resolution, and the HTML reports are smaller (#11).
* QC report, cell types: the text compared "the control and lymphatic conditions" in every report, left over from another project, and never said that the cell types are estimated with an adult blood reference. It now names the group variable, the reference and the parameters, and says that the cell types are only meaningful for blood samples. The leukocyte fraction has its own section, "Immune cell infiltration", and its own boxplot (`Leukocyte_fraction.png`), because it comes from another method made for solid tissue; `Cell_type_prop.png` now shows the six cell types only. The p-values in both plots are rounded to three decimals. To get both in an existing run folder, copy the new `_targets.R` there (#20).
* `celldeconvolution()` names its reference (adult blood, IDOL CpGs) instead of relying on the defaults of FlowSorted.Blood.EPIC, so that a new package version can't change it unnoticed. It records the parameters of the cell types and the leukocyte fraction in the result's metadata. The estimates are unchanged (#20).
* When a plot folder cannot be created or is not writable, the pipeline now stops with an error that names the folder, instead of a graphics device error. A failed base graphics plot no longer leaves its PNG file open (#11).

## New features

* The pipeline now plots the top DMRs of each contrast, with `DMRcate::DMR.plot()`: genes, CpGs, beta values per sample and the mean of each group across the region. The plots are saved as `<dataset>_dmr_<contrast>_<rank>.png` in `results/<dataset>/plots/dmrs/` and shown in a new report section, "Top DMRs". `n_dmr_plots` in `config.R` sets the number of DMRs per contrast (default 10; 0 turns the plots off). Groups are coloured with `pal_discrete`, which can be named by group for these plots. The plots need an internet connection (Ensembl and UCSC); without one, the rest of the pipeline still runs and the next run draws them. `config.R` files without the setting plot 10 DMRs. To add the plots to an existing run folder, copy the new `_targets.R` there (`system.file("_targets.R", package = "epipe")`) and run the pipeline: only the plots and the reports are made. The new function is `plot_dmrs()` (#25).
* Age prediction uses methylclock 2.0. The clock is chosen with `age_clock` in `config.R`: any methylclock clock that estimates an age, in years (e.g. Horvath, AltumAge, skinHorvath, PedBE, Levine) or gestational weeks (e.g. Knight, Bohlin); `NULL` turns age prediction off. The default is now Garma, the only age clock built for 450K, EPIC v1 and EPICv2. Garma was trained on whole blood, and its coefficients are licensed for non-commercial use (CC-BY-NC-ND). For a clock trained on one tissue, `ageprediction()` warns and names clocks for other tissues. `config.R` files without the setting use Garma (#28).
* EPICv2 replicate probes of the same CpG are averaged before age prediction; methylclock 1.x used only the first of them (#28).
* The QC report has a new "Age" section: the clock used, its tissue and source, predicted age by group and per sample, and, if the sample sheet has an `Age` column, the difference from the recorded age, with differences above 10 years flagged. Predicted age is a quality-control variable; it enters the DMP model only if listed in `covs` (#28).
* The DMR step (`find_dmrs()`) is faster when there are several contrasts: the probes are prepared once instead of once per contrast. In the bundled EPICv2 example (three contrasts) it takes 4.7 instead of 10.3 minutes. The DMRs are the same; p-values differ only by rounding. With a single contrast, the time is unchanged (#19).

## Development

* The unit tests now run automatically on GitHub for every pull request and every push to `master`, using R 4.6 and Bioconductor 3.24 (the official Bioconductor Docker image).
* `.Rbuildignore` is now part of the repository, so builds from a GitHub checkout leave out development files.

# epipe 0.1.0

First release of this fork of [ijcBIT/epipe](https://github.com/ijcBIT/epipe). It brings the pipeline back to a working state on current R and Bioconductor (tested with R 4.6.1, Bioconductor 3.23 and Ubuntu 24.04). The bundled EPICv2 example runs end to end. Some output files also have new, consistent names (see "Output file names").

## Installation and dependencies

* epipe now installs with one command, `pak::pak("angemerkel/epipe")`, which also installs all dependencies from CRAN, Bioconductor and GitHub. To make this work, `DESCRIPTION` now has:
  * `biocViews:`, so installers find the Bioconductor packages
  * `Remotes: markgene/maxprobes`, for the dependency that is only on GitHub
  * jsonlite, knitr, rmarkdown and tibble, which were used but not declared
* epipe now requires R >= 4.6.
* The archived `qs` package, which no longer builds on R 4.6, has been replaced. Targets stored with `format = "qs"` now use `qs2` (targets >= 1.11), and the EPICv2 cross-reactive probe mask is read with `readRDS()`.
* `library(epipe)` no longer attaches ggpp and ggpmisc.

## Bug fixes

* `summary.csv` and `results/full_summary.csv` now list every contrast in the model. A contrast without DMPs or DMRs used to be dropped; it now appears with zero counts. A contrast with DMPs but no DMRs gets 0 DMRs instead of `NA`.
* `results/full_summary.csv` is written to the right place, and its `experiment` column holds the dataset name instead of the internal target name. The same fix applies to the combined sample sheet.
* Leukocyte deconvolution downloads the sesame `leukocyte.betas` reference data when it is not cached, instead of failing.
* Output folders no longer contain double slashes.

## Output file names

The original pipeline ran, but some file names came out malformed because of small bugs: the `.png` extension added twice, a misspelling, and a dataset name joined without a separator. The report templates had been written to match these names, so the reports still worked. The names are now consistent. Scripts that read these files by their old names need updating.

* DMP plots are saved as `DMP_count.png`, `DMP_count_facet.png`, `DMP_annCGI.png` and `DMP_annGenomic.png` (previously `DMP_count.png_1.png.png` to `DMP_count.png_4.png.png`).
* Volcano plots are saved as `volcanoplot_<contrast>.png` (previously misspelled `volacanoplot_<contrast>.png`).
* DMR results are saved as `<dataset>_dmrs.xlsx` and `<dataset>_dmrs_summary_full.csv` (previously `_<dataset>.xlsx` and `full_dmrs_summary<dataset>.csv`).

## Removed

* The `future` and `clustermq` settings in `_targets.R`. They only applied to `tar_make_future()` and `tar_make_clustermq()`, both deprecated in targets. Run the pipeline with `epipe::run()` or `targets::tar_make()`.
* `crew_cluster_config.R`, an unused helper hard-coded to another institute's cluster.
* As a result, epipe currently no longer supports running the pipeline on an HPC cluster. The cluster setup above was unfinished and relied on outdated targets features, so this release removes it to focus on a clean, working pipeline on a single machine. HPC support will be added back later, using the current targets approach (`crew` controllers).
* The `dmps_f` example dataset. It was unused, and most of its columns loaded as empty vectors.

## Development

* epipe now has an automated test suite; the original package had no tests. The tests use testthat (`tests/testthat/`) and run with `devtools::test()`. They use small made-up tables, so they need no IDAT files and finish in seconds.
* The first tests cover the result summaries, including a regression test for the dropped zero-hit contrasts, the results folder paths and the DMP plot file names. Every future bug fix comes with a test.
* Documentation is generated with roxygen2 8.1.1.
