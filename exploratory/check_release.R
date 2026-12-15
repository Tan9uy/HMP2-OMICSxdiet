# Verify internal consistency first, then compare every column of the extra
# aggregates to this release. Run from exploratory/ with two result folders.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L)
source("R/cohort.R")
source("reassessment/map.R")
source("reassessment/check.R")
source("reassessment/compare.R")
check_reassessment(args[1],args[2])
files <- list.files("reassessment/results",pattern="[.]csv$")
stopifnot(length(files)==18L)
n <- compare_tables("results",args[1],c(tree_core_files,"forward_tuning.csv"))
n <- n+compare_tables("reassessment/results",args[2],files)
cat("RELEASE_OK. Compared all columns in",n,"exploratory tables.\n")
