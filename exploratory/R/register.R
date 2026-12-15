# Historical step 10. Comparison is by table, field and complete scientific key.
# Different learners or exchange schemes never pass by coincidental equality.
register_check <- function(out) {
  z <- read.csv("reference/history/step10_reference_values.csv",colClasses="character",check.names=FALSE)
  row_keys <- function(x) {
    if(!nzchar(x))return(list())
    s <- strsplit(strsplit(x,"; ",fixed=TRUE)[[1]]," = ",fixed=TRUE)
    stopifnot(all(lengths(s)==2))
    setNames(lapply(s,"[[",2),vapply(s,"[[","",1))
  }
  map <- c(step1_cohort_flow="cohort_flow",step1_adjustment_levels="eligibility",
    step1_batch_and_depth_summary="technical",step2_contrasts_summary="shift_summary",
    step2_contrasts="whole_grain",step2_rank_based="rank_contrasts",step3_group_tests="group_tests",
    step4_hierarchical_spreads="hierarchical_scales",step5_space="position_spread",
    step5_gaussian_process="gp_checks",step5_neighbour_check="moran_checks",
    step6_forward_gains="forward_gains",step7_turnover="turnover",step7_all_foods_checks="diet_checks",
    step8_leads_other_foods_fixed="other_foods_fixed",step8_leads_by_food="food_contrasts",
    step8_forward_gains="forward_gains",step8_two_spaces="space_comparison",
    step8_spatial_items="spatial_foods",step8_spatial_common_six="gp_six_summary",
    step9_visits="acid_visits",step9_whole_grain_acids="acid_whole_grain",
    step9_antibiotic_free="acid_antibiotic_free",step9_balance="acid_balance",
    step9_number_of_foods="acid_food_count",step9_all_foods="acid_joint",step9_food_by_food="acid_single")
  tabs <- setNames(lapply(unique(map),function(v)
    read.csv(file.path(out,paste0(v,".csv")),colClasses="character",check.names=FALSE)),unique(map))
  z$status <- "historical only"
  z$R_table <- ""
  z$R_value <- NA_real_
  for(i in seq_len(nrow(z))) {
    t <- sub("[.]csv$","",z$table[i])
    k <- row_keys(z$row[i]); a <- z$quantity[i]
    if(!t%in%names(map)) next
    target <- unname(map[t])
    if(z$generator[i]%in%c("numpy","learner")) {
      z$status[i] <- "different simulation or learner"
      next
    }
    if(t=="step1_cohort_flow"){a<-if(k$group=="non-IBD")"nonIBD" else k$group; k$group<-NULL}
    if(t=="step1_adjustment_levels"){k$set<-if(k$group=="non-IBD")"nonIBD" else k$group;k$group<-NULL}
    if(t=="step3_group_tests"){
      k$coefficients <- "common to the three groups"; k$age_class_and_sex_removed <- "True"
    }
    if(t=="step4_hierarchical_spreads")k$prior <- "half-normal, scale 1"
    if(t%in%c("step6_forward_gains","step8_forward_gains")){
      if(k$learner!="ridge, protocol inputs") {
        z$status[i] <- "different model specification"
        next
      }
      k$scope <- if(t=="step6_forward_gains")"whole grain" else "all foods"
    }
    if(t=="step8_leads_other_foods_fixed"){
      if(k$model=="level 2"){ target <- "rank_contrasts";k$level<-"2" }
      k$model<-NULL
    }
    if(t=="step8_leads_by_food"){
      fields <- strsplit(k$lead," in ",fixed=TRUE)[[1]]
      k$genus<-fields[1];k$set<-fields[2]; k$lead<-NULL
    }
    if(t=="step8_two_spaces" && startsWith(k$analysis,"group, age"))k$analysis <- "adjusted"
    x <- tabs[[target]]
    stopifnot(all(c(names(k),a)%in%names(x)))
    j <- rep(TRUE,nrow(x))
    for(f in names(k)) j <- j & x[[f]]==k[[f]]
    if(sum(j)!=1L)stop("Ambiguous or missing key for row ",i," in ",target)
    z$R_table[i] <- paste0(target,".csv")
    z$R_value[i] <- as.numeric(x[[a]][j])
    ref <- as.numeric(z$value[i])
    tol <- if(ref==round(ref))0 else 1e-8
    z$status[i] <- if(abs(z$R_value[i]-ref)<=tol)"matched" else "mismatch"
  }
  z
}
