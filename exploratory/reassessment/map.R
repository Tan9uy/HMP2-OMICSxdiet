# A link to a new result is not a claim that the historical statistic matched.
# Require a unique row and a finite named statistic, never match on value.
map_review <- function(H,core_dir,new_dir) {
  key <- function(x) {
    u <- strsplit(strsplit(x,"; ",fixed=TRUE)[[1]]," = ",fixed=TRUE)
    stopifnot(all(lengths(u)==2))
    setNames(lapply(u,"[[",2),vapply(u,"[[","",1))
  }
  cache <- new.env()
  locate <- function(name,field,kind,note,...) {
    keys <- list(...)
    if(is.null(cache[[name]])) {
      paths <- file.path(c(core_dir,new_dir),paste0(name,".csv"))
      path <- unique(paths[file.exists(paths)])
      stopifnot(length(path)==1L)
      cache[[name]] <- read.csv(path,colClasses="character",na.strings=NULL)
    }
    T <- cache[[name]]
    if(!all(c(names(keys),field)%in%names(T))) stop("Absent column in ",name,": ",paste(setdiff(c(names(keys),field),names(T)),collapse=", "))
    i <- rep(TRUE,nrow(T))
    for(k in names(keys)) i <- i&T[[k]]==as.character(keys[[k]])
    if(sum(i)!=1L)stop("Unresolved target: ",name," / ",paste(names(keys),keys,collapse=", "))
    x <- as.numeric(T[[field]][i])
    stopifnot(is.finite(x))
    data.frame(target=paste0(name,".csv"),row_key=paste(names(keys),keys,sep=" = ",collapse="; "),
               field=field,current=x,decision=kind,interpretation=note)
  }
  link <- function(i) {
    k <- key(H$row[i]); f <- H$quantity[i]
    step <- sub("[.]csv$","",H$table[i])
    if(is.finite(H$review_value[i])) return(data.frame(target="registry_520.csv",
      row_key=paste("row_id =",H$row_id[i]),field="review_value",current=H$review_value[i],
      decision="historical match",interpretation=H$review[i]))
    alt <- function(name,field,note,...) locate(name,field,"changed method",note,...)
    sim <- function(name,field,note,...) locate(name,field,"R reanalysis",note,...)
    context <- function(name,field,note,...) locate(name,field,"context only",note,...)
    if(step=="step2_rank_based_summary") return(context("rank_family","max_deviation",
      "Maximum absolute AUC deviation from 0.5. Old global shuffle retired.",set=k$set,level=k$level))
    if(step%in%c("step2_rank_based","step8_leads_other_foods_fixed","step8_leads_by_food")) {
      type <- "levels"; item <- "whole grain"; L <- k$level
      if(step=="step8_leads_by_food") {
        lk <- strsplit(k$lead," in ",fixed=TRUE)[[1]]
        k$genus <- lk[1];k$set<-lk[2];item<-k$item;type<-"screen";L<-"2"
      }
      if(step=="step8_leads_other_foods_fixed") {
        if(k$model!="level 2") type <- "fixed"
        L <- "2"
      }
      if(type=="levels"&&L=="2")return(alt("rank_refits","auc",
        "Use the simultaneous interval with refits within each set of 22 genera.",set=k$set,genus=k$genus))
      return(alt("rank_bands","auc","See cluster bands. No unrestricted label shuffle.",
          set=k$set,level=L,version=type,item=item,genus=k$genus))
    }
    if(step=="step3_group_tests") {
      ask <- if(f=="p")sim else context
      return(ask("group_tests",if(f=="p")"exchange_tail" else "observed_sum_of_squares",
        if(f=="p")"Participant reassignment diagnostic." else "Observed statistic only. No simulated power claim.",
        pair=k$pair,level=2,coefficients="common to the three groups",age_class_and_sex_removed="True",test=k$test))
    }
    if(step=="step4_class_prediction"||step=="step8_trial_few_genera") {
      feat <- switch(k$features,"composition"="profile","response to whole grain"="response",
                       "directions available only"="availability","both"="combined")
      rule <- if(is.null(k$rule))k$genera else k$rule
      acc <- if(f=="accuracy") "accuracy" else "balanced_accuracy"
      if(feat=="availability"||rule%in%c("random forest","profiles of the hierarchical model")) {
        alg <- if(feat=="availability") "ridge" else if(rule=="random forest")"forest" else "shrinkage"
        return(alt("diagnosis_trials",acc,"Alternative R group classification.",item="whole grain",features=feat,learner=alg))
      }
      cap <- if(grepl("10 most",rule))10 else if(grepl("5 most|^5 genera|3 others",rule))5 else if(grepl("Blautia",rule))2 else switch(feat,profile=22,response=44,combined=66)
      return(alt("feature_bench",acc,"Ridge. Select coordinates within training only. No fixed post hoc shortlist.",features=feat,coordinates=cap))
    }
    if(step%in%c("step4_diagnosis_from_profile","step4_diagnosis_bayesian")) {
      x <- if(is.null(k$features)) k$model else k$features
      rule <- if(is.null(k$rule))k$model else k$rule
      panel <- if(grepl("22-genus",x))"common" else if(grepl("sex kept",x))"unadjusted" else "broad"
      alg <- if(grepl("centre and age",rule))"site_age" else if(grepl("nearest",rule))
        if(grepl("most specific",rule)) "centroid5" else "centroid10" else if(grepl("forest",rule))
        if(grepl("selected",rule))"forest5" else "forest" else if(grepl("spatial",rule))"kernel" else if(grepl("hierarchical",rule))
        if(grepl("selected",rule)) "shrinkage5" else "shrinkage" else "ridge"
      return(alt("profile_bench",sub("non-IBD","nonIBD",f),"Revised classifier and split. Several prototypes share one benchmark.",panel=panel,rule=alg))
    }
    if(step=="step4_hierarchical_holdout") {
      ask <- if(grepl("correlation",k$measure)) context else sim
      return(ask("hierarchical_holdout","mean_skill","Squared-error skill. Correlation is a different estimand.",
           model=if(startsWith(k$measure,"training"))"training_means" else "hierarchical"))
    }
    if(step=="step5_space") return(sim("position_null","tail","Unadjusted spatial diagnostic.",label=k$label))
    if(step=="step5_neighbour_check") return(context("moran_checks","moran_mean",
      "Moran statistic only. Conditional randomisation claims retired.",variant=k$variant))
    if(step=="step6_forward_gains") return(alt("tree_repeats",if(k$seed=="1")"first" else "mean_gain",
      "Participant-bootstrap trees or boosting. Shared output splits. Gain in fractions.",
      set=k$set,learner=if(k$learner=="gradient boosting")"boosting" else "forest"))
    if(step=="step6_reverse_auc") {
      if(f=="p")return(locate("reverse_paths","p_holm_36","old test invalid",
        "Path-conditional Holm tail over 36 comparisons. Check raw tail and support separately.",
        set=k$set,learner=k$learner,direction=k$direction))
      return(alt("reverse_paths","auc","Observed R score for the fixed 22-genus task.",
        set=k$set,learner=k$learner,direction=k$direction))
    }
    if(step=="step7_turnover")return(alt("turnover","slope_k3",
        "Participant bootstrap interval in target table replaces the former shuffle.",set=k$set,analysis=k$analysis))
    if(step=="step7_food_spreads")return(alt("food_null","reference_95",
      "Trajectory sign diagnostic for pooled RMS. Not a posterior scale.",food=k$food))
    if(step=="step7_calibration")return(alt("food_calibration","mean_null_flag_rate",
      "Fixed batch adjustment and time-only residual trajectory signs.",group=k$group))
    if(step=="step8_two_spaces")return(sim("space_comparison","p","Permutation reference for paired distances.",
      analysis=if(startsWith(k$analysis,"group, age"))"adjusted" else k$analysis))
    if(step=="step8_spatial_items")return(sim("spatial_foods","p","Descriptive spatial diagnostic.",
      space=k$space,set=k$set,item=k$item))
    if(step=="step8_holdout")return(alt("joint_holdout","skill",
      "Within-person centred loss relative to time alone. See participant interval in same row.",
      group=k$group,model=if(k$prediction=="pooled")"pooled" else "group"))
    if(step=="step8_trial_food_by_food") {
      ask <- if(f=="balanced_accuracy")alt else context
      return(ask("diagnosis_trials","balanced_accuracy","Descriptive held-out accuracy. No shuffle tail.",
        item=k$food,features="response",learner="ridge"))
    }
    if(step=="step9_whole_grain_acids")return(alt("acid_whole_grain","log2_ratio",
       "Use paired person bootstrap bounds in the same row.",group=k$group,acid=k$acid))
    if(step=="step9_food_by_food")return(alt("acid_single","log2_ratio",
       "Paired contrast and cluster bounds. No rank inference.",item=k$item,group=k$group,acid=k$acid))
    if(step=="step9_all_foods")return(context("acid_joint","log2_ratio",
       "Joint coefficient only. No rank or post-selection claim.",set=k$set,version=k$version,item=k$item,acid=k$acid))
    stop("Unknown register family ",step)
  }
  cbind(H[c("row_id","table","row","quantity")],bind(lapply(seq_len(nrow(H)),link)))
}
