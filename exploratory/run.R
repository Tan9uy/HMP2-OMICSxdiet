# From the exploratory directory, invoke this file with Rscript --vanilla.
options(stringsAsFactors=FALSE,warn=1,digits=15)
if(!nzchar(Sys.setlocale("LC_COLLATE","C.UTF-8"))) stop("Use the C.UTF-8 locale on Linux or WSL.")
RNGkind("Mersenne-Twister","Inversion","Rejection")
stopifnot(requireNamespace("jsonlite",quietly=TRUE),requireNamespace("digest",quietly=TRUE),capabilities("cairo"))
for (f in sort(list.files("R",pattern="[.]R$",full.names=TRUE))) source(f)
args <- commandArgs(trailingOnly=TRUE)
if(!length(args) %in% 2:3) stop("Run Rscript --vanilla run.R RAW_DIRECTORY NEW_OUTPUT_DIRECTORY [CORES]")
run_project(args[1],args[2],if(length(args)>2) as.integer(args[3]) else 1L)
