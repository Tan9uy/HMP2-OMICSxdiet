rank_family <- function(q) {
  t <- subset(q,version=="levels")
  bind(lapply(split(t,paste(t$set,t$level)),function(z) {
    stopifnot(nrow(z)==22L)
    data.frame(set=z$set[1],level=z$level[1],max_deviation=max(abs(z$auc-.5)),
       simultaneous_exclusions=sum(z$sim_low>.5|z$sim_high<.5))
  }))
}
check_reassessment <- function(core_dir,new_dir) {
  read <- function(name,dir=new_dir) read.csv(file.path(dir,paste0(name,".csv")))
  H <- read("registry_520")
  m <- read("decisions")
  p <- read("reverse_paths")
  q <- read("path_support")
  b <- read("panel_scores")
  f <- read("panel_folds")
  y <- subset(read("reverse_scores",core_dir),item=="whole grain"&level==2)
  key <- function(z) paste(z$set,z$learner,z$direction)
  stopifnot(nrow(H)==520L,nrow(m)==520L,!anyDuplicated(H$row_id),
      identical(H$row_id,m$row_id),sum(is.finite(H$review_value))==90L,
      max(H$abs_error,na.rm=TRUE)<1e-8,all(is.finite(m$current)),
      nrow(p)==36L,nrow(y)==36L,!anyDuplicated(key(p)),
      setequal(key(p),key(y)),nrow(b)==36L,setequal(key(p),key(b)),
      all(abs(p$auc-y$auc[match(key(p),key(y))])<1e-9),
      nrow(q)==4L,q$variable_people[q$set=="All"]==47L,q$chains[q$set=="All"]==220L,
      nrow(f)==4L,sum(f$held_people)==76L,
      all(p$draws==999L),all(p$p_path>=.001&p$p_path<=1),
      all(abs(p$p_path-(1+p$at_least_observed)/(1+p$draws))<1e-12),
      max(abs(p$p_holm_36-p.adjust(p$p_path,"holm")))<1e-12,
      all(p$null_sd>0),all(b$auc>=0&b$auc<=1),
      sum(m$decision=="old test invalid")==36L,
      all(m$target[m$decision=="old test invalid"]=="reverse_paths.csv"),
      all(m$field[m$decision=="old test invalid"]=="p_holm_36"),
      all(m$quantity[m$decision=="old test invalid"]=="p"))
  x <- read.csv("reference/register_audit.csv",colClasses="character")
  stopifnot(identical(H$row_id,which(x$status!="matched")),identical(H$row,x$row[H$row_id]),
            identical(H$quantity,x$quantity[H$row_id]),identical(H$table,x$table[H$row_id]),
            all(abs(as.numeric(x$value[H$row_id])-H$value)<1e-8))
  current <- map_review(H,core_dir,new_dir)
  if(!isTRUE(all.equal(m,current,tolerance=1e-8,check.attributes=FALSE))) {
    mismatch <- abs(m$current-current$current)>1e-8*pmax(1,abs(current$current))
    for(i in head(which(mismatch),5L))
      cat("DIFF internal register",m$row_id[i],current$target[i],current$field[i],
          "saved",m$current[i],"calculated",current$current[i],"\n")
    stop("The register is inconsistent with its own underlying aggregate tables.")
  }
  a <- read("rank_refits")
  b0 <- read("rank_intervals",core_dir)
  stopifnot(identical(a$set,b0$set),identical(a$genus,b0$genus),all(a$refits==2000L),
    all(abs(a$auc-b0$auc_reversible)<1e-10),all(abs(a$low-b0$low)<1e-9),
    all(abs(a$high-b0$high)<1e-9),all(a$sim_low<=a$auc),all(a$sim_high>=a$auc),
    all(a$sim_low<=.5 & a$sim_high>=.5),sum(f$held_intervals)==766L,
    all(f$genera==c(21L,22L,21L,24L)),sum(m$decision=="changed method")==281L,
    sum(m$decision=="R reanalysis")==51L,sum(m$decision=="context only")==62L,
    sum(m$decision=="historical match")==90L,
    all(abs(H$review_value-H$value)<1e-8 | is.na(H$review_value)))
  cal <- read("calendar")
  mc <- read("uc_precision")
  initial <- subset(p,set=="UC" & learner=="ridge")
  bounds <- t(vapply(mc$at_least_observed,function(n)as.numeric(binom.test(n,9999)$conf.int),numeric(2)))
  stopifnot(nrow(mc)==3L,identical(key(mc),key(initial)),
    identical(mc$participant_directions,initial$participant_directions),all(mc$draws==9999L),
    all(abs(mc$auc-initial$auc)<1e-10),
    max(abs(mc$raw_mc-(mc$at_least_observed+1)/10000))<1e-10,
    max(abs(mc$mc_low_95-bounds[,1]))<1e-10,max(abs(mc$mc_high_95-bounds[,2]))<1e-10)
  stopifnot(identical(cal$item,items),sum(cal$intervals)==22094L,cal$CD[wg]==497L,cal$CD_L0[wg]==351L,
        cal$L2[wg]==766L,all(cal$L2<=cal$L0),all(cal$L0<=cal$intervals))
  n <- c(rank_refits=88L,rank_family=16L,rank_bands=1100L,food_calibration=3L,food_null=21L,
    position_null=4L,joint_holdout=6L,tree_repeats=8L,feature_bench=12L,profile_bench=25L)
  for(t in names(n)) {
    z <- read(t)
    stopifnot(nrow(z)==n[[t]],!anyNA(z),all(is.finite(as.matrix(z[vapply(z,is.numeric,TRUE)]))))
  }
  cat("1039/1469 historical matches including 90 audit-only replays. 430 other fields tracked separately.\n")
  cat("Checked 21 food calendars, 36 path tests, 9,999 extra UC ridge draws, panel sensitivities and all 520 decisions.\n")
}
