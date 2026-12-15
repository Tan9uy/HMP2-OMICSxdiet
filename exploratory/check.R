# Run from exploratory. No raw inputs, internet or fitted objects needed.
args <- commandArgs(trailingOnly=TRUE)
out <- if(length(args))args[1] else "results"
source("R/cohort.R")
source("R/checks.R")
x <- audit_reference(out)
if(!all(x$passed)) {print(x[!x$passed,]);stop("Failed reproduction checks")}
read <- function(name) read.csv(file.path(out,paste0(name,".csv")))
stopifnot(sum(x$values)==42655L,length(unique(x$source))==41L,nrow(read("food_contrasts"))==660L,
  nrow(read("reverse_scores"))==342L,nrow(read("diagnosis_trials"))==120L,
  all((read("diagnosis_trials")$balanced_accuracy>=0 & read("diagnosis_trials")$balanced_accuracy<=1)),
  all(read("reverse_scores")$auc>=0 & read("reverse_scores")$auc<=1),
  abs(sum(read("gp_rho")$posterior_mass)-1)<1e-10,
  sum(with(read("whole_grain"),band_low>0|band_high<0))==0L,
  nrow(read("hierarchical_shifts"))==176L,all(read("hierarchical_shifts")$low<=read("hierarchical_shifts")$high))
cat("Matched",sum(x$values),"values across",length(unique(x$source)),"historical tables.\n")
cat("Largest absolute difference in the comparisons",max(x$max_abs_error),"\n")
cat("These comparisons cover the fields in reference/targets/fields.csv. They do not establish clinical validity.\n")
source("reference/verify_register.R",local=new.env())
source("R/register.R")
r <- register_check(out)
saved <- read.csv("reference/register_audit.csv",colClasses="character")
stopifnot(nrow(r)==1469L,sum(r$status=="matched")==949L,
          !any(r$status=="mismatch"),identical(saved$status,r$status),
          sum(r$protocol_reproduced=="True")==37L,all(r$status[r$protocol_reproduced=="True"]=="matched"))
cat("Initial check matched 949/1469 including 37/37 CD protocol anchors. Run check_reassessment.R for the other 520.\n")
