############   EPIPE CONFIGURATION FILE   ####################
##############################################################

## Project configuration:
project_name<-'PIK3CA-METH3'
author <- "Marina Vilardell"
description <- 'Dna methylation analysis in PIK3CA mutations'


################################################################################

## Sample sheet path:
data_paths<-c(example_EPICv2=system.file("extdata/EPICv2/samplesheet_EPICv2.rds", package = "epipe")) # Substitute system.file for the path to your samplesheet

# Array type: "450K", "EPICv1" or "EPICv2" (must match the IDAT files)
arraytype <- "EPICv2"

## IDATS folder path:
idats_folder <- system.file("extdata/EPICv2/idats/", package = "epipe")
# NULL if the Basename column of the sample sheet correctly contains the path to idats green and red files

################################################################################

## Folder paths:
results_folder <- "results/"
analysis_folder <- "analysis/"

################################################################################

## Metadata:
idcol= "Sample_Name" #column with unique sample ids.
sampGroups='Sample_Group' # Column name indicating Sample group or the variable of interest


## Normalization:
# Choose a method for normalization:
# noob, ssnoob, swan, funn, noob_pq, noob_swan, quantile
norm_function <-'noob'


## Filters:
remove_sex <- TRUE
sex_prediction<-TRUE
# Probes with a SNP at or next to the CpG are removed, because they measure the
# genotype as well as methylation. A SNP counts if its minor allele frequency is above
# snp_maf (0 to 0.05; a higher value keeps more probes) and it lies at most snp_dist bp
# from the CpG (0 to 10). Cross-reactive probes are always removed. See ?epipe::prep.
snp_maf <- 0.01
snp_dist <- 2
# TRUE: also use the common SNPs of dbSNP. The default SNP data are nearly complete above
# 5%, but miss many SNPs between 1% and 5%, mostly on EPIC v1.
snp_dbsnp <- FALSE


## Age prediction (a quality-control variable, shown in the QC report):
# Clock from the methylclock package, predicted from the normalized data before
# probe filtering. The result is the sample variable predictedAge.
# "Garma" (default) is the only age clock built for 450K, EPIC v1 and EPICv2,
# but it was trained on whole blood. For other tissues choose e.g. "Horvath" or
# "AltumAge" (multi-tissue), "skinHorvath" (skin and blood) or "PedBE" (buccal
# cells, children). Gestational age (weeks): e.g. "Knight", "Bohlin", "Mayne".
# All clocks: methylclock::clock_list(). NULL: no age prediction.
# Note: the Garma coefficients are licensed CC-BY-NC-ND (non-commercial use).
age_clock <- "Garma"


################################################################################

### Color palettes:

# One colour per group, in alphabetical order of the groups. For the DMR plots,
# the colours can also be named by group, e.g. c(Control="#1B9E77", Treated="#7570B3")

pal_discrete =  c("#1B9E77","#7570B3","#D95F02", "#E7298A", "#66A61E", "#E6AB02", "#A6761D", "#666666","#FF0010")


################################################################################

## Deconvolution:

# Deconvolution will predict the following cell types proportion:
# Leukocyte (leuk.prop), neutrophil (Neu), Monocytes (Mono), CD8T, CD4T, Natural Killer (NK), Bcell


################################################################################

## Variables for correlation analysis:
# By default: All variables
# variables='ALL'

# But you can specify the variables that you are interested in:
variables=c('Sample_Group','Sentrix_ID','Condition','predictedAge','predictedSex','CD4T','NK','Bcell','Mono','Neu','leuk.prop')


## PCA top variable:
topN <- c(100,1000,5000,10000)

# Variables to select for the Bplots
bplots_var<-c('Sample_Group','Sentrix_ID','Sentrix_Position','Condition','predictedSex','predictedAge',
              'CD4T','NK','Bcell','Mono','Neu','leuk.prop')


################################################################################

## Model:
group_var = "Sample_Group" # variable of interest

# Define the contrast interested in.
#Contrasts <- 'Control-Treated'
Contrasts <- NULL

# Covariates:
# covs<-c('Neu','predictedSex','age')
covs=NULL


########################################################################################

## Differential methylation analysis:

# Parameters for DMP:
mDiffDMP = 0.01
adjp.valueDMP =0.05
# P-value to filter by: "adjusted" (adjp.valueDMP) or "raw" (p.valueDMP). The raw
# p-value isn't corrected for the number of probes tested: expect many false
# positives. Use it for exploration only; the report says when it was used.
dmp_pvalue = "adjusted"
p.valueDMP = 0.05

# Parameters for DMR:
min.cpgDMR = 3
fdrDMR = 0.01
mdiffDMR = 0.05

# Number of top DMRs to plot per contrast (0: no plots). Groups are coloured with
# pal_discrete. The plots need an internet connection (genes from Ensembl).
n_dmr_plots = 10



################################################################################################

# Report options:

report_colab <- tibble::tibble(
  report_name = "report_colab",
  qc_include_analyst = "false",
  qc_include_collab = "true",
  corrplot_include = "false",
  parameter_tunning_plots = "false",
  code_fold = TRUE,
  show_warning = FALSE,
  shows_message = FALSE

)

report_analyst <- tibble::tibble(
  report_name = "report_analyst",
  qc_include_analyst = "true",
  qc_include_collab = "false",
  corrplot_include = "true",
  parameter_tunning_plots = "true",
  code_fold = FALSE,
  show_warning = TRUE,
  shows_message = TRUE

)

