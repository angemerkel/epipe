#' Apply Filtered DMPs and Generate Plots
#'
#' @param dmps Data table containing DMPs.
#' @param dev Device to use for plotting (e.g., "png").
#' @param p.value Vector of p-values to explore.
#' @param mDiff Vector of mean methylation differences to explore.
#' @param path Path to save the plots and intermediate files.
#' @import ggplot2
#' @return None (Plots are saved to the specified path).
apply_filter_dmps <- function(dmps, dev = "png", p.value = seq(0.00, 0.1, .01),
                              mDiff = seq(0.15, 0.5, .05), path = "analysis/intermediate/dmps/") {
  if (length(dmps) < 1 | is.null(dmps)) {
    warning("No DMPs available...")
  } else {


    # Create the directory if it doesn't exist
    dir.create(path)

    # Generate combinations of p-values and mean methylation differences
    params <- expand.grid(p.value, mDiff, T)

    # Define a function to filter DMPs and add parameters
    res1 <- with(params, Map(function(a, b, c) {
      dt <- filter_dmps(dmps, a, b, c)
      dt$p.val <- a
      dt$mDiff <- b
      dt
    }, Var1, Var2, Var3))

    # Combine the results into a data.table
    pdata <- rbindlist(res1)
    pdata[, All := Hypo + Hyper]

    # Reshape the data for plotting
    pd <- melt(pdata, measure.vars = c("Hyper", "Hypo", "All"))

    pd$variable <- factor(pd$variable)

    # Generate plots for each variable
    if (NROW(pd) > 0 & length(levels(pd$variable)) > 1) {
      plt_list <- list()
      plt_list[["dmp_params"]] <- ggplot2::ggplot(data = pd, aes(x = mDiff, y = value, group = p.val, color = p.val)) +
        geom_line(aes(linetype = factor(p.val))) +
        facet_grid(variable ~ Contrast)

      # Save plots to the specified path using custom save_plot function
      lapply(1:length(plt_list), function(x)
        save_plot(object = plt_list[[x]],
                  filename = paste0(names(plt_list[x]), ".", dev),
                  path = path))
    }
  }
}

#' Filter Differentially Methylated Positions (DMPs)
#'
#' Keeps the DMPs that pass a p-value threshold and a minimum difference in mean
#' methylation. By default the adjusted p-value is used, for every contrast: a
#' contrast without a probe below the threshold has no DMPs. The raw p-value is
#' used only if asked for with `p.type = "raw"`. It isn't corrected for the number
#' of probes tested, so most of the probes it returns can be false positives.
#'
#' @param dmps Data table containing DMPs.
#' @param adj.p.value Threshold for the adjusted p-value (default: 0.05).
#' @param p.value Threshold for the raw p-value (default: 0.01). Used only with
#'   `p.type = "raw"`.
#' @param mDiff Threshold for the absolute difference in mean beta between the
#'   groups, column `deltaBeta` (default: 0.3).
#' @param s Logical indicating whether to return summary statistics instead of
#'   the DMPs.
#' @param p.type Which p-value to filter by: "adjusted" (default) or "raw".
#'
#' @import data.table
#' @return A data table of filtered DMPs
#' @export
filter_dmps <- function(dmps, adj.p.value=0.05,p.value = 0.01, mDiff = 0.3, s = F,
                        p.type = c("adjusted", "raw")) {

  p.type <- match.arg(p.type)
  dmps <- data.table::as.data.table(dmps)

  if (p.type == "adjusted") {
    passes <- dmps$adj.P.Val <= adj.p.value
    threshold <- paste("adjusted p-value <=", adj.p.value)
  } else {
    passes <- dmps$P.Value <= p.value
    threshold <- paste("raw p-value <=", p.value)
  }
  dmps_f <- dmps[passes & abs(dmps$deltaBeta) >= mDiff, ]

  no_dmps <- setdiff(unique(dmps$Contrast), dmps_f$Contrast)
  if (length(no_dmps) > 0) {
    message("No DMPs with ", threshold, " and mDiff >= ", mDiff, " for: ",
            paste(no_dmps, collapse = ", "))
  }

  if (s == T) return(summary_dmps(dmps_f))
  return(dmps_f)
}

#' Summarize Differentially Methylated Positions (DMPs)
#'
#' @title Summarize DMPs
#'
#' @description Generates a summary of DMPs, including total, hypermethylated, and hypomethylated DMPs and their associated genes, grouped by contrast. Optionally writes the raw DMPs and summary to files.
#'
#' @param DMPextr_object An object containing DMPs, typically a data table.
#' @param dir A character string specifying the directory to save the results (default: "./results/dmps/").
#' @param name A character string specifying the name for the summary, used in file naming (default: "raw").
#' @param write Logical indicating whether to write the raw DMPs and summary to files (default: FALSE).
#'
#' @return A data table containing the summarized DMPs grouped by contrast.
#'
#' @import data.table
#' @import dplyr
#'
#' @export

summary_dmps <- function(DMPextr_object, dir = "./results/dmps/", name = "raw", write = FALSE) {


  # Convert DMPextr_object to a data.table
  dt <- data.table::as.data.table(DMPextr_object)


  # Calculate summary statistics for Hyper and Hypo DMPs by Contrast
  dt_summary <- dt[, .(Total_DMPs = .N, Hyper_DMPs=sum(Type == "Hyper")), by = c("Contrast")]


  dmrs.l <- dt[, .(Total_DMPS=.N,Hyper_DMPS = sum(Type == "Hyper"), Hypo_DMPS = sum(Type == "Hypo")), by = c("Contrast")]
  genes.l <- dt[, .(Total_Genes_DMPS=length(unique(unlist(strsplit(UCSC_RefGene_Name,';')))),Hyper_Genes_DMPS = length(unique(unlist(strsplit(UCSC_RefGene_Name[Type == "Hyper"], ";")))),
                      Hypo_Genes_DMPS = length(unique(unlist(strsplit(UCSC_RefGene_Name[Type == "Hypo"], ";"))))), by = c("Contrast")]
  summary <- merge(dmrs.l, genes.l)

  #Order the data frame:
  library(dplyr)

  dt_summary <- summary %>%
    select(Contrast, matches("^Total"),matches("Hyper"),matches("Hypo"))


  # Write raw DMPs and summary statistics to file if requested
  if (write) {
    data.table::fwrite(dt, paste0(dir, name, "_dmp_raw.csv.gz"))
    data.table::fwrite(dt_summary, paste0(dir, name, "_dmp_summary.txt"))
  }

  return(dt_summary)
}

