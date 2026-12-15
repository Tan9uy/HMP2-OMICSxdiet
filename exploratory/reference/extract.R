# Optional maintenance operation for the original archive holder only.
# Run from exploratory with a path to the historical results folder and a
# fresh destination folder. Only the listed aggregate fields are extracted.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L,!file.exists(args[2]),dir.create(args[2]))
options(digits=16,stringsAsFactors=FALSE)
keys <- list()
extract <- function(old,new,key,fields,modify=identity) {
  path <- file.path(args[1],paste0(old,".csv"))
  data <- modify(read.csv(path,colClasses="character",check.names=FALSE))
  split <- function(x) strsplit(x," ",fixed=TRUE)[[1]]
  by <- split(key); cols <- split(fields)
  stopifnot(all(c(by,cols) %in% names(data)),!anyDuplicated(data[by]))
  t <- data[c(by,cols)]
  for(k in cols) t[[k]] <- as.numeric(t[[k]])
  stopifnot(all(is.finite(as.matrix(t[cols]))))
  z <- gzfile(file.path(args[2],paste0(old,".csv.gz")),"wt")
  write.csv(t,z,row.names=FALSE)
  close(z)
  keys[[old]] <<- data.frame(source=old,output=new,key=key,fields=fields,
     source_sha256=digest::digest(file=path,algo="sha256"),stringsAsFactors=FALSE)
}
change <- function(z,old,new) { names(z)[names(z)==old] <- new; z }
support <- "intervals participants starting_participants starting_switched starting_stable stopping_participants stopping_switched stopping_stable"
bands <- "boot_se ci_low ci_high band_low band_high"
ranks <- "auc_reversible auc_after_starting auc_after_stopping"
extract("step1_cohort_flow","cohort_flow","stage","CD UC nonIBD All",function(z)change(z,"non-IBD","nonIBD"))
extract("step1_adjustment_levels","eligibility","set level",support,function(z) {
  z$group[z$group=="non-IBD"] <- "nonIBD"; change(z,"group","set")
})
extract("step2_contrasts","whole_grain","set level direction genus",paste("contributors estimate",bands))
extract("step2_starting_minus_stopping","direction_difference","set level genus",paste("difference",bands))
extract("step2_rank_based","rank_contrasts","set level genus",ranks)
extract("step2_rank_based_influence","rank_contrasts","set level genus","leave_one_out_min leave_one_out_max",
  function(z)change(change(z,"without_one_participant_min","leave_one_out_min"),"without_one_participant_max","leave_one_out_max"))
extract("step2_sensitivity","sensitivity","set analysis level direction genus","contributors estimate")
extract("step2_cochange_contrasts","cochange","set measure direction","contributors switched_mean stable_mean difference ci_low ci_high")
extract("step3_group_tests","group_tests","pair level coefficients age_class_and_sex_removed test","observed_sum_of_squares")
extract("step4_hierarchical_spreads","hierarchical_scales","fit level prior spread",
        "median low high bound95 prob_above_0p2 prob_above_0p5 mass_at_grid_edge")
extract("step4_hierarchical_shifts","hierarchical_shifts","group direction genus","observed standard_error_used",
        function(z) z[z$group!="shared by the groups",])
extract("step5_gaussian_process_rho_posterior","gp_rho","rho","posterior_mass")
extract("step5_neighbours_by_genus","moran_genera","direction genus","moran")
for(i in c(6,8)) extract(paste0("step",i,"_forward_gains"),"forward_gains","scope set learner",
  "participants intervals loss_persistence loss_baseline loss_update gain gain_low gain_high participants_gain_positive relative_gain",
  function(z) {
    z <- z[z$learner=="ridge, protocol inputs",]
    z$scope <- if(i==6) "whole grain" else "all foods"
    z
  })
extract("step7_turnover","turnover","set analysis","intervals participants slope_k3 ci_low ci_high boot_se loo_min loo_max loo_sign_changes median_turnover median_K")
extract("step7_all_foods_support","food_support","set item","switches starts stops participants_switching")
extract("step7_all_foods_coefficients","joint_foods","set term genus","estimate")
extract("step7_all_foods_clinical","food_clinical","set term genus model","estimate")
extract("step7_all_foods_start_and_stop","food_directions","set item genus","start stop start_plus_stop")
extract("step8_support_by_item","food_eligibility","group item",paste(support,"least_participants_per_direction"))
extract("step8_food_by_food","food_contrasts","item set genus",paste("pairs participants can_start can_stop starting stopping",ranks))
extract("step8_leads_other_foods_fixed","other_foods_fixed","set genus",paste("starting stopping",ranks),
        function(z)z[z$model=="each other food held fixed",])
extract("step8_spatial_items","spatial_foods","space set item",
        "participants starting stopping moran_mean rho_median rho_low rho_high rho_bound_95 probability_rho_above_0_1 length_median_reference_units likelihood_ratio_rho_0",
        function(z) change(z,"length_median","length_median_reference_units"))
extract("step9_visits","acid_visits","group","kept_rows participants positive_all_six_acids whole_grain_answered all_items_answered all_items_participants median_days_between_visits consecutive_visits_7_to_28_days")
acid_fields <- "participants visits_y visits_o log2_ratio ci_low ci_high positive_participants median loo_min loo_max loo_sign_changes complete_participants complete_visits_y complete_visits_o unadjusted_same_visits adjusted"
extract("step9_antibiotic_free","acid_antibiotic_free","group acid",acid_fields)
extract("step9_food_by_food","acid_single","group acid item",acid_fields)
extract("step9_all_foods","acid_joint","set acid item version","participants visits log2_ratio")
extract("exploratory_blautia_species","blautia_species","component direction",
   "estimate se ci_low ci_high people people_positive offset_1e4 offset_1e4_low offset_1e4_high window_3d no_antibiotics no_abx_low no_abx_high")
extract("step2_contrasts_summary","shift_summary","set level",
   "pairs participants starting_participants stopping_participants both_directions band_critical pointwise_excluding_zero band_excluding_zero largest_shift median_abs_shift median_boot_se difference_band_critical difference_pointwise_excluding_zero difference_band_excluding_zero largest_difference correlation_starting_with_stopping")
extract("step1_batch_and_depth_summary","technical","kits","participants batches batch_share_median depth_share_median")
extract("step1_batch_and_depth_in_profiles","technical_by_genus","genus",
        "batch_share_of_within_participant_variation depth_share_of_within_participant_variation depth_log2_change_per_doubling")
extract("step5_space","position_spread","label","levels share_of_spread")
extract("step5_neighbour_check","moran_checks","variant","neighbours moran_mean")
extract("step5_gaussian_process","gp_checks","variant",
        "rho_median rho_low rho_high rho_bound_95 probability_rho_above_0_1 neighbour_correlation_median neighbour_correlation_low neighbour_correlation_high length_median likelihood_ratio_rho_0")
extract("step7_all_foods_checks","diet_checks","set","pairs participants items failed_draws draws max_abs_correlation max_inflation")
extract("step8_two_spaces","space_comparison","analysis","pairs correlation", function(z){ z$analysis[z$analysis=="group, age class and sex removed from both"] <- "adjusted"; z })
extract("step9_balance","acid_balance","group covariate","participants visits_y visits_o mean_at_visits_y mean_at_visits_o difference ci_low ci_high")
extract("step9_whole_grain_acids","acid_whole_grain","group acid",paste(acid_fields,"adjusted_low adjusted_high failed_draws"))
extract("step9_number_of_foods","acid_food_count","group acid version","participants visits median_items slope_per_3_items ci_low ci_high failed_draws")
extract("step8_spatial_common_six","gp_six_summary","space","rho_median rho_low rho_high rho_bound_95 probability_rho_above_0_1 likelihood_ratio_rho_0")
write.csv(do.call(rbind,keys),file.path(args[2],"fields.csv"),row.names=FALSE)
