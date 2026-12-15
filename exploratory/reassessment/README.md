# Which findings survive a change of method?

[Notebook](../HMP2_Explorations.md) · [Decision for each field](results/decisions.csv) · [Old and reconstructed values](results/registry_520.csv) · [Checks](check.R)

These are sensitivity analyses on the original HMP2 participants. The original, narrower Crohn’s course question is on [project/course-r](https://github.com/pierrebaumierresearch/HMP2-OMICSxdiet/tree/project/course-r/course). The branch containing this page retains the other analyses for review.

## Receipt dates and analysis populations

The joined reference object now uses matching receipt dates for both assays. Rebuild any earlier copy. The 341 linked collections from 76 people yield 265 positive gaps, with only 12 in the 7–28 day window. The number 76 also occurs in the reverse task, which uses a different eligibility rule and participant set. Never infer identity from these two counts. The longitudinal metagenomic models use the complete metagenomic calendar. They identify adjacent days before filtering and check that study weeks increase. The metabolite analyses use their own dates. See [the data guide](../../docs/DATA.md).

The [independent calendar check](calendar.R) reconstructs the next distinct date from source rows without using the fitted interval indices. All 22,094 food–interval pairs across 21 foods matched, including the 497 Crohn’s prediction intervals and 351 level 0 intervals. The [counts by food](results/calendar.csv) overlap. In a separate check, changing held-out switch labels left the adjustment unchanged. Perturbing held-out profile values altered held-out changes without affecting the training changes.

## The 520 fields

The [initial register](../reference/register_audit.csv) compared 949 of 1,469 fields directly. The second pass accounts for each of the other 520. Join the two tables above on `row_id`, the one-based data row in that register. In the decision table, the target file is under [new results](results/) or [initial R results](../results/). Use its row key and column name. Several historical questions can lead to the same diagnostic.

| Decision | Fields | Meaning |
| --- | ---: | --- |
| Historical match | 90 | R recovered the old value within tolerance. The [isolated replay](history_only.R) includes earlier prediction choices solely to explain discrepancies. |
| R reanalysis | 51 | An R calculation addresses the same family of questions with different resampling, splits or implementation. |
| Changed method | 281 | The listed estimate uses a different statistic, algorithm or uncertainty calculation. Read the row and its interval together. |
| Context only | 62 | The linked result describes a related quantity. The previous inferential claim remains unsupported. |
| Old test invalid | 36 | Discard the historical reverse permutation probabilities. The new field points to a different conditional test with multiplicity adjustment. |

In total, 1,039 fields have a numerical match. Among the 90 additions, 44 recover earlier prediction variants and 46 cover other quantities. The legacy code recreates pooled age imputation and reuse of adjustments during inner tuning solely for comparison. Use training-only fitting for new work. Of the 430 fields without numerical equivalence, 68 depend on other learners and 362 on earlier simulation streams, including the 36 invalid tests. The 62 contextual links cover six group power diagnostics, 16 global rank tests, two holdout correlations, eight neighbourhood tests, six food classifier tails and 24 joint metabolite rank tests. A matching value establishes computational provenance only.

## Predicting a change of answer

The [numerical audit](PORTABILITY.md) covers the common rule for tied splits, the training-fold sensitivity and the rerun of all 999 draws. The aggregate register keeps the same 520 historical links.

The [observed scores and conditional probabilities](results/reverse_paths.csv) concern whole-grain recall at adjustment level 2. Each comparison averages AUCs within people and starting states, crediting ties by half. An eligible stratum has both a switch and a stable interval. A person can supply two strata. Starting and stopping refer to the recall categories. They cannot establish a dietary intervention.

Adjacent intervals can share a stool sample. The old label shuffle also retained adjustments that depended on the original labels. The [replacement](../R/path_test.R) works on visit answers and repeats the complete evaluation.

1. Form uninterrupted chains of eligible links before requiring a stable interval and a switch. Keep all links in a chain consistent at shared visits. A missing, unusable or nonadjacent visit breaks a chain.
2. Hold the first state and all four binary transition counts fixed within each chain. This also fixes the last state. For each state, sample uniformly from all positive integer compositions of its total number of visits into its observed number of runs. Uniform cut points give each admissible path the same probability. Recompute the switch labels, starting states and support. This preserves the number of eligible strata.
3. For each of 999 draws, reuse the same simulated histories for the separate groups and the pooled group. Keep entire people in one of four outer folds. Refit the technical correction and the state-specific regressions on training people, including the simulated switch in the adjustment fit. Subtract only nuisance contributions. Refit scaling and the learners. The ridge penalty is 0.1. Forest and boosting use 48 trees each and fixed learner seeds. Random paths have separate seeds.
4. Count simulated AUCs at least as large as observed, allowing a tolerance of 1e-12. Add one to the count and divide by 1,000. Report the raw tail, approximate Monte Carlo standard error and Holm adjustment over four populations, three rules and three direction summaries. These 36 comparisons exclude the rest of the archive.

**Scope of the null.** With a homogeneous first-order binary Markov model, paths with these counts and initial state have equal probability. The test asks whether the observed ranking is unusual if, under these constraints, the remaining order carries no association with profiles or other time-varying inputs. Trends, unequal visit gaps, concurrent food changes and longer memory can violate that assumption. The null permits no change in 29 of 76 people. Only 55 of 220 chains vary, covering 22 of 35 people with Crohn’s, 13 of 19 with ulcerative colitis and 12 of 22 without IBD. Read [support](results/path_support.csv) before interpreting a tail. This diagnostic cannot establish a causal or externally validated finding.

**Precision check after the initial analysis.** In ulcerative colitis, the ridge AUC pooled across directions was 0.742 among 25 participant-direction strata from 19 people. One of 999 random histories reached this score. The raw tail was 0.002 and the Holm value was 0.072. After the tree refit, 2 of 36 raw tails and 0 of 36 Holm-adjusted tails were at most 0.05. We used a [separate stream of 9,999 draws](results/uc_precision.csv) for all three UC ridge summaries. It repeats adjustment and scoring under the same null, using seeds 811001 through 820999. In this second stream, 35 of 9,999 scores reached the combined observed AUC. The raw estimate was 0.0036 after adding one to both the count and the number of draws. The 95% simulation interval was 0.00244–0.00486. Exact binomial intervals use the unmodified counts. They describe Monte Carlo uncertainty only. This post hoc diagnostic is separate from the 36 comparisons based on 999 common draws.

The historical target uses 22 genera selected once from the Crohn’s cohort. The path test conditions on this panel. In the separate [panel sensitivity](panel.R), the training participants with Crohn’s determine which genera occur on at least half the usable days in each outer fold. The four panels contain 21, 22, 21 and 24 genera. Rebuild usability and support for each panel before scoring. [Fold counts](results/panel_folds.csv) and [scores](results/panel_scores.csv) cover 766 held-out intervals and 76 people. The path probabilities apply only to the fixed panel.

## What changes under refitting?

For level 2, prefer [2,000 participant bootstrap refits](results/rank_refits.csv). The technical and within-person adjustments are estimated again in each draw. For each population, the 95th percentile of the maximum absolute deviation across 22 genera defines the simultaneous band. This protects one family at a time. The bands include 0.5 for all 88 population–genus combinations. *Blautia* in Crohn’s has AUC 0.661 (band 0.493–0.829) and *Collinsella* in ulcerative colitis has AUC 0.292 (0.030–0.553). The [fixed-adjustment bands](results/rank_bands.csv) exclude 0.5 in both cases. Those use 1,999 participant draws retaining each person’s directions and give less complete uncertainty estimates. [Family counts](results/rank_family.csv) summarise that sensitivity. The earlier label exchanges remain for historical comparison only.

[Three tree seeds](results/tree_repeats.csv) show unstable signs for some forward gains. In Crohn’s, boosting gives +0.536%, +0.169% and −0.171%. Entries in the file are fractions. Do not select the best seed.

[Profile classifiers](results/profile_bench.csv) compare 25 internal rules, including a site and age benchmark. Panel filters, adjustment, feature ranking and fitting use training people. Missing age class and sex have explicit indicators. The unadjusted variant omits demographic residualisation. [Twelve whole-grain feature comparisons](results/feature_bench.csv) use the fixed 22-genus target with fold-specific ranking. These are exploratory group comparisons. They have no clinical validation.

The [joint diet comparison](results/joint_holdout.csv) assesses held-out people against a time-only fit. It uses complete trajectories for centring within a person. All six gains were negative. Future samples would be unavailable in a prospective forecast. The [food reference](results/food_null.csv) and [calibration](results/food_calibration.csv) apply one random sign to a person’s entire residual trajectory after a time-only fit. Technical adjustment is fixed. The resulting root mean square spread is a diagnostic under sign symmetry. It differs from a posterior scale. The [position diagnostic](results/position_null.csv) reassigns group or demographic labels between people without adjustment. Neither procedure establishes a conditional association.

## Reproduce the results in R

From `exploratory/`, verify the supplied aggregate tables offline.

```bash
Rscript --vanilla check.R
Rscript --vanilla check_reassessment.R
```

For a new run, supply the three original files listed in [the manifest](../data/sources.csv). Use fresh output directories. The repeated simulations are the longest step. No data downloads are required by the scripts.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
Rscript --vanilla run.R ../data/raw local/core 4
Rscript --vanilla check.R local/core
Rscript --vanilla reassess.R ../data/raw local/core local/revised 4
Rscript --vanilla check_release.R local/core local/revised
```

The [path test](../../tests/test_paths.R) checks all 508 binary sequences of lengths two through eight. The [calendar test](../../tests/test_reference.R) checks order and alignment, including inconsistent dates and weeks. Also run the [tree tests](../../tests/test_tree_splits.R). These tests run from the repository root. See the [original snapshot](https://github.com/pierrebaumierresearch/HMP2-OMICSxdiet/tree/bd2045a1de6aa91957f5fdf7a06851c957aa76af/exploratory) to reproduce the earlier scope.
