# Cross-check against the earlier Crohn’s analysis

This table accounts for all 30 entries in the last protocol output directory, including its checksum file. All 29 source checksums listed there agreed. The archived outputs recorded R 4.5.1. The clean reproduction ran under R 4.5.0. Row order is immaterial when a scientific key is available.

| Historical tables or records | Treatment in the course branch |
| --- | --- |
| primary_contrasts, sensitivity_offset_1e-4, sensitivity_recall_window, sensitivity_antibiotics | All fields of the 44 rows in each table compared with primary, offset, window and antibiotics. |
| primary_summary, sensitivity_agreement | Support is available in the cohort flow and transition tables. The summary of four scenarios is checked in sensitivity_agreement. |
| primary_diagnostics_post_hoc | All 660 numerical cells checked separately in memory. Publish summary diagnostics only. |
| bayes_monte_carlo | Ten further seeds verify simulation stability. |
| cochange_contrasts, cochange_descriptives | Eight contrasts and 692 arm-level or starting-state summaries checked against the protocol. |
| extension1_turnover | Both the full and antibiotic-negative analyses checked. |
| extension2_butyrate, extension2_butyrate_post_hoc | Paired analysis and confidence interval checked. The earlier order statistics of individual extremes remain outside the release. |
| benchmark_folds, benchmark_inner_validation | Four outer folds and 32 inner-validation scores compared. |
| benchmark_summary, benchmark_extended_grid_post_hoc | Main loss, gains, uncertainty and expanded grid covered by selected comparison fields. The entire historical clipping log is not regenerated. |
| cohort_flow, panel, protocol_count_check | Core counts and panel reconstructed. The public cohort builder has 20 flow rows. The earlier 43-row flow and 64-row audit have a different layout. |
| input_manifest, fold_checksum, settings | Source hashes, fixed participant allocation, seeds and tuning settings are checked or encoded in the analysis. |
| inputs_genus_table, inputs_metabolomics, inputs_metadata_fields, inputs_metadata_subsets, metabolomics_table | Source audits. Input hashes, field selection, dimensions, linkage and peak annotation checked in code. The earlier profiling exports are not reproduced field by field. |
| outputs_sha256, software_versions | Reference provenance verified separately. The [validation record](results/validation.txt) reports the new computation. |

### Additional checks against the descriptive proposal

The two interval sets give identical counts and participant counts by transition. The four Shannon groups account for 682 days, including repeated measurements. All 187 genus prevalence estimates and the 22 panel flags agree by taxon name. Percent abundance is computed once from the daily composition. The mean shares sum to 100%. The earlier descriptive export summed to 10,000%.

[Transitions](results/transition_qc.csv) · [Diversity](results/shannon_qc.csv) · [Mean genus shares](results/genus_qc.csv) · [Plot](results/genus_qc.png)

Use the participant-averaged butyrate contrast and its interval for the biological context. The optional local export writes only to the ignored data directory. The shared table reports two state means and their visit counts.

### Additional time-ordered analysis

The follow-up analysis uses the same 187 genera as the primary predictive task. It joins complete intervals by sample ID and independently by person and receipt date. The join must agree and keep both intervals in the same outer fold. The bootstrap replicates draw whole people. [Results by split](results/prediction_splits.csv) include a stricter comparison on matched training triplets, with and without a later dietary update.
