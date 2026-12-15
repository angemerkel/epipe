#' Plot the top DMRs of each contrast
#'
#' Draws the methylation values across the top DMRs of each contrast with
#' [DMRcate::DMR.plot()]: genes, CpGs, DMRs, a heatmap of the beta values per
#' sample and the group means. DMRs are ranked by `min_smoothed_fdr`, then by
#' the absolute `meandiff`. Other DMRs of the same contrast that are close by
#' are drawn too; each DMR is labelled with its rank. With more than 40 samples
#' the heatmap is left out, because it would squeeze the group means.
#'
#' `DMR.plot()` downloads the genes from Ensembl and the chromosome bands from
#' UCSC, so this step needs an internet connection. If a server is busy, the plot
#' is tried again after a pause; once that has failed for one plot, the remaining
#' plots are tried only once. A plot that fails is skipped with a warning; if all
#' plots fail, the function stops with an error.
#'
#' @param dmrs Table of DMRs, from [find_dmrs()] or [filter_dmrs()].
#' @param object The minfi object with the methylation values the DMRs were
#'   found in (`GenomicMethylSet` or `GenomicRatioSet`).
#' @param group_var Column of the sample sheet with the group of each sample.
#' @param arraytype Type of array: "450K", "EPICv1" or "EPICv2".
#' @param pal Colours of the groups: a vector named by group, or an unnamed
#'   vector, used in the order of the groups (alphabetical, or the order of the
#'   levels if `group_var` is a factor).
#' @param n Number of DMRs to plot per contrast. 0: no plots.
#' @param path Folder to save the plots in, created if needed. Plots of an
#'   earlier call with the same `name` are deleted.
#' @param name Dataset name: files are named `<name>_dmr_<contrast>_<rank>.png`.
#'
#' @return A data.table with one row per selected DMR: contrast, rank, position,
#'   statistics, `file` (path of the plot, `NA` if it failed) and `md5` (its
#'   checksum).
#'
#' @export
plot_dmrs <- function(dmrs, object, group_var, arraytype, pal, n = 10, path = "./", name) {
  array <- array_info(arraytype)
  cols <- c("Contrast", "rank", "seqnames", "start", "end", "no.cpgs",
            "min_smoothed_fdr", "meandiff", "overlapping.genes", "file", "md5")
  dmrs <- as.data.frame(dmrs)
  no_plots <- nrow(dmrs) == 0 || n < 1
  if (!no_plots) {
    groups <- SummarizedExperiment::colData(object)[[group_var]]
    if (is.null(groups)) {
      stop("Column '", group_var, "' not found in the sample sheet.", call. = FALSE)
    }
    group_cols <- dmr_group_colours(groups, pal)
  }

  # Delete earlier plots only after the checks above
  file_prefix <- paste0(name, "_dmr_")
  old <- list.files(path, pattern = "\\.png$")
  unlink(file.path(path, old[startsWith(old, file_prefix)]))
  if (no_plots) {
    return(data.table::data.table(
      Contrast = character(), rank = integer(), seqnames = character(),
      start = numeric(), end = numeric(), no.cpgs = integer(),
      min_smoothed_fdr = numeric(), meandiff = numeric(),
      overlapping.genes = character(), file = character(), md5 = character()))
  }

  heatmap <- length(group_cols) <= 40
  height <- if (heatmap) 800 + 25 * length(group_cols) else 800
  waits <- server_waits

  # DMR.plot()'s default labels are cut off for longer sample names
  Gviz::addScheme(utils::modifyList(Gviz::getScheme("default"), list(
    GdObject = list(cex.title = 0.7, cex.axis = 0.6, fontcolor.title = "black"),
    DataTrack = list(cex.sampleNames = 0.6)
  )), "epipe")
  old_options <- options(Gviz.scheme = "epipe")
  on.exit(options(old_options), add = TRUE)

  probe_chr <- as.character(GenomicRanges::seqnames(object))
  top <- lapply(unique(dmrs$Contrast), function(contrast) {
    dt <- dmrs[dmrs$Contrast == contrast, ]
    dt <- dt[order(dt$min_smoothed_fdr, -abs(dt$meandiff)), ]
    dt$rank <- seq_len(nrow(dt))
    ranges <- GenomicRanges::makeGRangesFromDataFrame(dt)
    names(ranges) <- dt$rank

    dt <- utils::head(dt, n)
    dt$file <- paste0(file_prefix, gsub("[/\\\\:*?\"<>|[:space:]]+", "_", contrast),
                      "_", dt$rank, ".png")
    for (i in dt$rank) {
      # DMR.plot() only needs the probes of the DMR's chromosome
      betas <- object[probe_chr == as.character(dt$seqnames[i]), ]
      if (!methods::is(betas, "GenomicRatioSet")) {
        betas <- minfi::ratioConvert(betas, what = "beta", keepCN = FALSE)
      }
      draw <- function() {
        DMRcate::DMR.plot(ranges = ranges, dmr = i, CpGs = betas, what = "Beta",
                          arraytype = array$dmrcate, phen.col = group_cols,
                          genome = array$genome, heatmap = heatmap)
      }
      tryCatch(
        retry_server_errors(function() {
          save_plot(draw, filename = dt$file[i], path = path, width = 1000,
                    height = height)
        }, waits = waits),
        error = function(e) {
          cause <- conditionMessage(e)
          if (!nzchar(trimws(cause))) {
            cause <- "no error message; possibly no connection to UCSC"
          }
          warning("Could not plot DMR ", i, " of ", contrast, ": ", cause, call. = FALSE)
          # The server is still down after the retries: don't wait for each plot
          if (is_server_error(e)) waits <<- numeric()
          unlink(file.path(path, dt$file[i])) # incomplete plot
          dt$file[i] <<- NA_character_
        }
      )
    }
    dt
  })
  top <- data.table::rbindlist(top)
  if (all(is.na(top$file))) {
    stop("None of the DMR plots could be drawn. See the warnings for the ",
         "cause, often a missing internet connection (Ensembl and UCSC).", call. = FALSE)
  }
  top$seqnames <- as.character(top$seqnames)
  top$file <- ifelse(is.na(top$file), NA_character_,
                     paste0(sub("/*$", "/", path), top$file))
  top$md5 <- unname(tools::md5sum(top$file))
  top[, cols, with = FALSE]
}

# Pauses (seconds) before a plot is tried again
server_waits <- c(10, 30, 60)

# Is a server temporarily unavailable (HTTP 429 or 5xx, timeout)?
is_server_error <- function(e) {
  grepl("HTTP (429|5[0-9]{2})|time(d )?-?out|temporarily unavailable",
        conditionMessage(e), ignore.case = TRUE)
}

# Call f(); after a server error, try again after each of the `waits` (seconds).
# Other errors are not retried.
retry_server_errors <- function(f, waits = server_waits) {
  for (wait in waits) {
    result <- tryCatch(list(value = f()), error = function(e) e)
    if (!inherits(result, "error")) return(result$value)
    if (!is_server_error(result)) stop(result)
    Sys.sleep(wait)
  }
  f()
}

# One colour per sample, named by the sample's group (DMR.plot()'s phen.col)
dmr_group_colours <- function(groups, pal) {
  groups <- droplevels(as.factor(groups))
  lv <- levels(groups)
  if (is.null(names(pal))) {
    if (length(pal) < length(lv)) {
      stop("The colour palette has ", length(pal), " colours, but there are ",
           length(lv), " groups: ", paste(lv, collapse = ", "), ".", call. = FALSE)
    }
    pal <- stats::setNames(pal[seq_along(lv)], lv)
  } else if (!all(lv %in% names(pal))) {
    stop("The colour palette has no colour for group: ",
         paste(setdiff(lv, names(pal)), collapse = ", "), ".", call. = FALSE)
  }
  groups <- as.character(groups)
  stats::setNames(unname(pal[groups]), groups)
}
