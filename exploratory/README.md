# HMP2 · Dietary recall and gut microbiota

**Exploratory archive · 15 December 2026 · MCXA0046**

[Read the R notebook](HMP2_Explorations.md) · [Open its source](HMP2_Explorations.Rmd) · [Review the methods](METHODS.md) · [Browse the historical inventory](historical_inventory.csv)

The question behind this branch is whether a change in reported whole-grain intake coincides with a change in a person’s gut microbial profile. The Crohn’s disease analysis is the course reference. The other questions below are preserved so a collaborator can inspect, challenge or extend them. All analytical code, plots and published result tables in this directory were produced in R.

### Two leads for independent replication

In the [new rank analysis with refitting](reassessment/results/rank_refits.csv), the simultaneous bands within each set of 22 genera include 0.5 for both leads. Retain them as hypotheses. Read the [additional checks](reassessment/README.md) before extending these results.

![Within-person rank AUC for Blautia and simultaneous intervals for Collinsella](results/lead_checks.png)

At adjustment level 2, the within-person rank AUC for *Blautia* in Crohn’s disease (CD) was 0.661. Its 2,000-refit participant bootstrap interval was 0.537 to 0.755. The plotted range on the left shows how the estimate changes when a participant is omitted with adjustment held fixed. The plot on the right shows *Collinsella* after a change away from reporting whole grain yesterday. Across the four adjustment levels and four sets, every simultaneous band for a mean shift included zero. A band covers 44 shifts within one set and level.

A switch is a change in recall category. Intake amounts, the onset of a new diet, reversibility and causality cannot be inferred. The leads emerged from many analyses on the same cohort. An independent test would need a fixed population, exposure definition, direction, outcome and multiplicity rule.

### Revisit a question

Question | R results | A useful next experiment
--- | --- | ---
Which intervals and participants enter? | [Flow](results/cohort_flow.csv) · [Adjustment levels](results/eligibility.csv) | Compare levels on the same pairs to separate adjustment from loss of observations.
Could the *Blautia* finding depend on taxonomy or zero handling? | [Species breakdown](results/blautia_species.csv) · [Sensitivity analysis](results/sensitivity.csv) · [Rank intervals](results/rank_intervals.csv) | Freeze one taxonomic definition and test it in another cohort using a compatible profiling method.
Do symptoms or other foods change at the same time? | [Co-changes](results/cochange.csv) · [Other foods held fixed](results/other_foods_fixed.csv) | Compare the same participants under two explicitly defined adjustment strategies.
Do diagnostic groups differ? | [Group statistics](results/group_tests.csv) · [Coordinates](results/group_coordinates.csv) | Check calibration when participant counts and variances differ. Treat the exchange tails as exploratory.
Can groups share information? | [Hierarchical spreads](results/hierarchical_scales.csv) · [Posterior shifts](results/hierarchical_shifts.csv) · [Holdouts](results/hierarchical_holdout.csv) | Compare partial pooling to a zero contrast and simple group means on new people.
Are similar profiles associated with similar changes? | [Gaussian process](results/gp_rho.csv) · [Two distance spaces](results/spatial_foods.csv) · [Moran’s I](results/moran_genera.csv) | Estimate baseline positions from earlier samples only. Test whether they predict later contrasts.
Can a reported switch improve a model? | [Forward comparison](results/forward_gains.csv) · [Reverse AUC](results/reverse_scores.csv) · [Group trials](results/diagnosis_trials.csv) | Use blocked temporal validation. Read the [constrained path test](reassessment/README.md) and its support limits.
Which food comparisons are feasible? | [All 21 items](results/food_eligibility.csv) · [One food at a time](results/food_contrasts.csv) · [Joint model](results/joint_foods.csv) · [Turnover](results/turnover.csv) | Start with dairy versus whole grain and require adequate support for both directions in the same participants.
Do stool metabolites add context? | [Visits](results/acid_visits.csv) · [Six acids](results/acid_whole_grain.csv) · [Joint food model](results/acid_joint.csv) | Look for a dataset with diet, sequencing and metabolomics measured on a shared schedule.

### Run locally

From the `exploratory` directory, check the supplied aggregate results without raw data. This uses base R and works offline.

```bash
Rscript --vanilla check.R
Rscript --vanilla check_reassessment.R
```

To rebuild the analyses, place the three unchanged files listed in [the source register](data/sources.csv) in a local directory. Run from `exploratory` with a fresh output directory. The last argument is the number of workers on Linux. Omitting it uses one worker.

```bash
Rscript --vanilla run.R ../data/raw local/replay-01 4
Rscript --vanilla check.R local/replay-01
Rscript --vanilla reassess.R ../data/raw local/replay-01 local/revised-01 4
Rscript --vanilla check_reassessment.R local/replay-01 local/revised-01
```

The tested environment used R 4.5.0 on Linux, Cairo PNG support, `digest` 0.6.37, `jsonlite` 1.9.1 and the C.UTF-8 locale. No downloads or installations happen during analysis. To render the notebook, use `rmarkdown`, `knitr` and Pandoc.

```r
rmarkdown::render("HMP2_Explorations.Rmd")
```

### What was reproduced?

The [additional R analysis](reassessment/README.md) resolves the status of the 520 fields from the first review. It adds 90 matches, 36 path tests and a sensitivity analysis with training-only genus selection. The supplementary tables in the notebook use the separate directory named by `revised_dir`.

The [tree reproducibility note](reassessment/PORTABILITY.md) documents a discrepancy between runs and the reanalysis. Compare freshly computed scores to this release with [check_release.R](check_release.R).

The R scripts check 42,655 numerical fields from 41 original tables. [See the comparison results](results/reproduction_checks.csv) and [the scope of each check](reference/targets/fields.csv).

The [traceability guide](TRACEABILITY.md) covers the 244 historical entries, 166 aggregate reference files and all 1,469 entries of the historical register. The R implementations of tree ensembles and classifiers are separate reanalyses. See the [methods note](METHODS.md) for limitations.

### Try an idea without changing the snapshot

Use a fresh checkout. Fetching the source directly also works from a fork.

```bash
git fetch https://github.com/pierrebaumierresearch/HMP2-OMICSxdiet.git refs/heads/archive/exploration-2026-12-15
git switch -c explore/dairy-versus-grain FETCH_HEAD
```

Record the starting table, proposed change, comparison population, validation rule and what would change your interpretation. Keep raw inputs and person-level results local. Share only aggregate outputs. The archive is a single import based on [the course protocol commit](https://github.com/pierrebaumierresearch/HMP2-OMICSxdiet/commit/5f877f42e768794d1b4423a455b839e19b6a3917). Git records future changes from this snapshot.
