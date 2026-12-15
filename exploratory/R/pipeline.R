# Single canonical R analysis sequence. All exports are aggregate data frames.
cohort_flow <- function(d,v) {
  f <- function(g) {
    m <- d$m
    k <- m$group==g|g=="All"
    good <- k & m$usable & !is.na(d$F[,wg])
    q <- subset_set(v,g)
    c(n_id(m$id[k]),sum(k),n_id(paste(m$id[k],m$day[k])),sum(k&m$usable),sum(good),n_id(m$id[good]),
      nrow(q),n_id(q$id),sum(q$panel),sum(q$complete),n_id(q$id[q$complete]),sum(q$L0),n_id(q$id[q$L0]))
  }
  stages <- c("source participants","assays","participant-days","days with a positive full profile",
        "days also with a whole-grain answer","participants with such a day","eligible pairs",
        "participants with an eligible pair","pairs with positive panel abundance","pairs with all 21 items",
        "participants with all 21 items","primary pairs","primary participants")
  data.frame(stage=stages,CD=f("CD"),UC=f("UC"),nonIBD=f("nonIBD"),All=f("All"))
}
fit_tables <- function(mods) {
  gather <- function(key) bind(lapply(mods,"[[",key))
  delta <- gather("diff")
  names(delta)[names(delta)=="estimate"] <- "difference"
  list(eligibility=gather("count"),whole_grain=gather("tab"),rank_contrasts=gather("ranks"),direction_difference=delta)
}
variants <- function(a) {
  tags <- c(abx="antibiotics_change",imm="immunosuppressive_treatment_change",proc="procedure_change",
            hosp="hospital_stay_change",diarr="diarrhoea_change",CD="activity_change_CD",UC="activity_change_UC")
  joint <- a$joint_variants
  clinical <- subset(joint,model!="split")
  clinical$model <- ifelse(clinical$model=="clinical","clinical covariates added","same pairs, main model")
  i <- clinical$term %in% names(tags)
  clinical$term[i] <- unname(tags[clinical$term[i]])
  take <- function(word) {
    z <- joint[joint$model=="split" & endsWith(joint$term,paste0(", ",word)),]
    data.frame(set=z$set,item=sub(paste0(", ",word,"$"),"",z$term),genus=z$genus,estimate=z$estimate)
  }
  split <- merge(take("start"),take("stop"),by=c("set","item","genus"))
  names(split)[4:5] <- c("start","stop")
  split$start_plus_stop <- split$start+split$stop
  list(food_clinical=clinical,food_directions=split)
}
extra_foods <- function(d,v) {
  a <- diet_models(d,v)
  z <- variants(a)
  a$joint_variants <- NULL
  c(a,z)
}
assemble_runs <- function(d,v,cores,profile_file) {
  message("Refitting 16 whole-grain comparisons with 5,000 cluster resamples per fit")
  keys <- unlist(lapply(0:3,function(L)paste0(sets,L)))
  fits <- parallel::mclapply(seq_along(keys),function(i) {
    one_fit(d,v,sets[(i-1L)%%4+1L],(i-1L)%/%4L)
  },mc.cores=cores,mc.set.seed=FALSE)
  stopifnot(!any(vapply(fits,inherits,logical(1),"try-error")))
  mods <- setNames(fits,keys)
  message("Rebuilding eligibility, ranks and the food-by-food screen")
  ff <- food_fits(d)
  rank <- parallel::mclapply(sets,function(g)
    rank_diagnostic(d,mods[[paste0(g,2)]]$fit,g),mc.cores=cores,mc.set.seed=FALSE)
  stopifnot(!any(vapply(rank,inherits,logical(1),"try-error")))
  M <- c(technical_shares(d),position_checks(d,mods),
    list(diet_checks=bind(lapply(sets,function(g)diet_check(d,v,g))),cohort_flow=cohort_flow(d,v)),fit_tables(mods),
    list(rank_exchange=bind(rank),sensitivity=sensitivity(d,v),cochange=cochange(d,v),
         food_eligibility=ff$support,food_contrasts=ff$table),group_tests(d,mods))
  message("Fitting hierarchical, neighbourhood and Gaussian process models")
  M <- c(M,more_checks(d,mods,cores,profile_file),hierarchy(mods),list(hierarchical_holdout=response_validation(d,mods)),space_models(d,ff,cores))
  message("Fitting joint dietary models, forward and reverse tasks and group classifiers")
  M <- c(M,extra_foods(d,v),forward_runs(d,v,cores),
           list(reverse_scores=reverse_runs(d,v,ff,cores),diagnosis_trials=diagnosis_runs(d,ff,cores)))
  M
}
export_tables <- function(M,out) {
  stopifnot(!anyDuplicated(names(M)))
  for(n in names(M)) {
    z <- M[[n]]
    stopifnot(is.data.frame(z),nrow(z)>0,!anyDuplicated(colnames(z)),
          !any(grepl("^(id|person|subject|assay|participant|date|batch|interval|kit|sample|external_id)$",
                     names(z),ignore.case=TRUE)))
    write.csv(z,file.path(out,paste0(n,".csv")),row.names=FALSE,na="")
  }
}
run_project <- function(raw,out,cores=1L) {
  raw <- normalizePath(raw,mustWork=TRUE)
  paths <- verify_raw(raw)
  if(file.exists(out)) stop("Choose a new output directory.")
  stopifnot(is.finite(cores),cores>=1L,cores<=32L)
  if(.Platform$OS.type!="unix") cores <- 1L
  if(!dir.create(out,recursive=TRUE)) stop("Cannot create the output directory.")
  out <- normalizePath(out)
  message("Rebuilding the three cohorts and six metabolite features")
  meta <- read_meta(paths[1])
  d <- load_profiles(meta,paths)
  v <- intervals(d)
  acids <- load_acids(meta,paths)
  M <- c(merge_acid_checks(metabolomics(acids),acid_checks(acids)),assemble_runs(d,v,cores,paths[2]))
  export_tables(M,out)
  report <- verify_results(out)
  plots(M,out)
  writeLines(c("R analysis complete",R.version.string,
    paste("Numerical checks",sum(report$values)),
    paste("Largest absolute difference in the additional checks",format(max(report$max_abs_error),scientific=TRUE)),
    paste("Tables",length(M)),"Read the scope and limitations in README.md."),
    file.path(out,"VALIDATED.txt"))
  message("Reproduction checks passed")
  invisible(M)
}
