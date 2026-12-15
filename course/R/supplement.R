# Companion analyses from the frozen protocol and the archived CD tables.
bayes_check <- function(C,out) {
  check <- vapply(20261123:20261132,function(seed) {
    set.seed(seed)
    W <- matrix(rexp(20000L*nrow(C)),nrow=20000L,byrow=TRUE)
    abs(2^apply(abs(average_supported(C,W)),2,q95)/out$F-1)
  },numeric(ncol(C)))
  k <- which.max(apply(check,1,max))
  data.frame(other_seeds=ncol(check),F_rel_dev_max=max(check),F_rel_dev_median=median(check),
             coordinate_of_max=paste(out$direction[k],out$genus[k],sep="_"))
}
agreement <- function(t) {
  p <- t$primary
  records <- c(primary="primary_offset_1e-6",offset="offset_1e-4",window="recall_window_3_days",
               antibiotics="antibiotics_negative_both")
  do.call(rbind,lapply(names(records),function(tag) {
    z <- t[[tag]]
    stopifnot(identical(z[1:2],p[1:2]))
    i <- which.max(abs(p$estimate-z$estimate))
    data.frame(analysis=unname(records[tag]),correlation=cor(p$estimate,z$estimate),
      sign_changes=sum(sign(z$estimate)!=sign(p$estimate)),
      largest_shift_coordinate=if(tag=="primary") NA_character_ else paste(z$direction[i],z$genus[i],sep="_"),
      largest_shift_primary=if(tag=="primary") NA_real_ else p$estimate[i],
      largest_shift_here=if(tag=="primary") NA_real_ else z$estimate[i],
      pointwise_excluding_zero=sum(z$ci_low>0|z$ci_high<0),
      band_excluding_zero=if("band_low"%in%names(z)) sum(z$band_low>0|z$band_high<0) else NA_integer_)
  }))
}
extra_keys <- list(cochange_descriptives=c("arm","measure","statistic"),
    cochange_contrasts=c("measure","direction"),bayes_monte_carlo="coordinate_of_max",
    extension1_turnover="analysis",sensitivity_agreement="analysis")
extra_checks <- function(tables) {
  n <- 0L
  for (name in names(extra_keys)) {
    ref <- read.csv(file.path("course/reference",paste0(name,".csv")),na.strings=c("","NA"))
    obs <- tables[[name]]
    keys <- extra_keys[[name]]
    idx <- function(z) do.call(paste,c(z[keys],sep="\034"))
    stopifnot(identical(names(ref),names(obs)),!anyDuplicated(idx(ref)),!anyDuplicated(idx(obs)),
              setequal(idx(ref),idx(obs)))
    obs <- obs[match(idx(ref),idx(obs)),]
    for(f in setdiff(names(ref),keys)) {
      a <- obs[[f]]; b <- ref[[f]]
      if(!identical(is.na(a),is.na(b))) stop(name," ",f," has different missingness")
      if(is.numeric(b)) {
        k <- !is.na(b)
        err <- abs(a[k]-b[k])
        if(!all(is.finite(err)) || any(err>if(all(b[k]==round(b[k]))) 0 else 1e-10))
          stop(name," ",f," disagrees with the historical results")
        n <- n + sum(k)
      } else if(!identical(a,b)) stop(name," ",f," label mismatch")
    }
  }
  n
}
