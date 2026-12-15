# Does an updated whole-grain report improve the estimate of a gut microbial profile?

**MCXA0046 · AI in Health Environment · HMP2 · Crohn’s disease**

A participant reports eating whole grains yesterday. At the next stool
collection, would knowing their new answer help us estimate the
microbial profile? We asked this using the [HMP2 data](../docs/DATA.md).
Our primary association analysis asks a related question about changes
in individual genera. It uses a smaller set of intervals because each
participant must have a suitable comparison.

This notebook checked the supplied R results against the aggregate
reference tables. The [protocol](../docs/HMP2-analysis-plan.md) defines
eligibility and analysis choices.

## Which observations enter each comparison?

O includes every valid response other than yesterday, including no
consumption in the past week. Y includes either yesterday response. A
switch records a change in recency. The questionnaire gives no measure
of portions.

We form adjacent pairs by receipt date before applying endpoint filters.
Pairs must span 7–28 days and advance in study week. Ambiguous days
interrupt the sequence. A blank parent medication question cannot
establish the absence of antibiotics.

``` r
flow <- tab("flow")
chosen <- c("mgx_all_intervals","mgx_primary","mgx_whole_recall","mbx_butyrate_both_states")
table_of(flow[match(chosen,flow$stage),])
```

| stage                    | unit     |   n | participants |
|:-------------------------|:---------|----:|-------------:|
| mgx_all_intervals        | interval | 497 |           52 |
| mgx_primary              | interval | 351 |           35 |
| mgx_whole_recall         | interval | 412 |           52 |
| mbx_butyrate_both_states | visit    | 164 |           31 |

**Descriptive checks.** The 187 genus shares sum to 100% within each
valid day. On 722 days, the mean for *Bacteroides* is 53.19%. The
[Shannon summary](results/shannon_qc.csv) pools days within four recall
and antibiotic categories. Repeated days belong to the same
participants. These descriptive differences cannot establish a dietary
effect. [Prevalence and abundance](results/genus_qc.png)

The 341 linked collections in the earlier assay-linkage exercise have
separate eligibility criteria. They do not define any of these four
populations.

![](results/flow.png)<!-- -->

## What does the second answer add?

We predict the later profile for participants omitted from fitting. The
baseline uses the earlier profile, elapsed time and earlier answer. The
update adds the direction of the switch. Because it uses information
collected at the later visit, it estimates a concurrent profile. A
carry-forward prediction repeats the earlier profile unchanged.

The ridge models predict changes in square-root proportions for 187
genera. Each person stays in one of four outer folds. The other three
folds select the penalty by inner validation. Scaling uses training
data. We compute squared Hellinger loss per interval, average within
each person, then give each person the same weight. Positive gain means
lower loss.

``` r
b <- tab("benchmark")
other <- tab("earlier_check")
display <- rbind(other,b)
table_of(display[,c("model","comparator","loss","gain","ci_low","ci_high","improved")],6)
```

| model        | comparator   |     loss |      gain |    ci_low |  ci_high | improved |
|:-------------|:-------------|---------:|----------:|----------:|---------:|---------:|
| profile_time | carry        | 0.104938 |  0.004157 |  0.002719 | 0.005567 |       43 |
| baseline     | profile_time | 0.104919 |  0.000019 | -0.000102 | 0.000125 |       25 |
| baseline     | carry        | 0.104919 |  0.004176 |  0.002723 | 0.005593 |       43 |
| update       | baseline     | 0.105001 | -0.000082 | -0.000248 | 0.000093 |       20 |

Baseline ridge reduced loss by 3.83% relative to carry-forward. The
model using only the profile and time already achieved 3.81%. Adding the
later answer changed the gain relative to baseline by -0.08% (95%
interval -0.24% to +0.09%). This interval resamples participants within
folds and holds fitted predictions fixed.

![](results/gains.png)<!-- -->

``` r
splits <- tab("splits")
data.frame(partitions=nrow(splits),baseline_better=sum(splits$baseline_pct>0),
           update_better=sum(splits$update_pct>0))
```

    ##   partitions baseline_better update_better
    ## 1         25              25             5

Changing the partition reuses the same participants. The
profile-and-time comparison, expanded penalty grid and 24 alternative
splits are additional checks.

## Do individual genera change when the answer changes?

For each starting answer and participant, we compare the mean log-ratio
change on switched intervals with the mean on stable intervals. We use
22 common genera, an offset of 10⁻⁶ and centring across the panel. Every
contributor has equal weight within a direction.

``` r
p <- tab("primary")
d <- tab("diagnostics")
table_of(subset(p,genus %in% c("Blautia","Escherichia"),
    select=c(direction,genus,contributors,estimate,band_low,band_high,F)))
```

| direction | genus       | contributors | estimate | band_low | band_high |      F |
|:----------|:------------|-------------:|---------:|---------:|----------:|-------:|
| toward    | Blautia     |           29 |    1.029 |   -1.032 |     3.090 |  4.234 |
| toward    | Escherichia |           29 |    1.975 |   -0.603 |     4.553 |  9.601 |
| away      | Blautia     |           21 |   -0.924 |   -3.726 |     1.878 |  4.504 |
| away      | Escherichia |           21 |    3.299 |   -1.934 |     8.532 | 65.064 |

All 44 simultaneous 95% intervals include zero. The bands use 5,000
whole-participant bootstrap resamples and the largest standardised
deviation across the 44 estimates. The separate Bayesian bootstrap uses
20,000 shared draws of participant weights. F expresses the 95th
percentile of the absolute shift as a fold factor for one coordinate.
The median F was 3.72. Wide uncertainty leaves room for substantial
effects.

![](results/forest.png)<!-- -->

Of 15 people contributing in both directions, only 3 had the signs of
both average *Blautia* shifts. This limits an interpretation based on
individual reversibility. Zeros at either endpoint affected 89 of 113
away-from-yesterday comparisons for *Escherichia*.

``` r
table_of(tab("sensitivity_agreement")[,c("analysis","correlation","sign_changes","pointwise_excluding_zero")])
```

| analysis                  | correlation | sign_changes | pointwise_excluding_zero |
|:--------------------------|------------:|-------------:|-------------------------:|
| primary_offset_1e-6       |       1.000 |            0 |                        5 |
| offset_1e-4               |       0.905 |            4 |                        5 |
| recall_window_3_days      |       0.561 |           16 |                        1 |
| antibiotics_negative_both |       0.883 |            7 |                        9 |

The larger offset changes how zero values enter the calculation. The
three-day definition and the antibiotic restriction can also change the
contributing observations.

## Can a second earlier profile help?

We asked two follow-up questions after examining the original results.
First we retained all five recall categories at both visits. We then
used two prior profiles to estimate a third. Each triplet joins two
eligible intervals at the same middle sample. We kept each participant
in a single fold.

![](results/additional_prediction.png)<!-- -->

Among **49 participants with 353 triplets**, the normalised average of
the two earlier square-root profiles reduced mean squared Hellinger loss
by **+6.03%** relative to the original baseline ridge, scored on the
same third samples. Loss fell from 0.10205 to 0.09589. The rule improved
estimates for 35 people. Smoothing measurement noise or recovering a
stable personal profile could each explain the gain.

Retaining five dietary answers changed the loss by a relative gain of
-0.17% on all 497 intervals. In a separate check, training both ridge
models on triplets gave +6.72% for the two-profile starting point.
Adding the updated dietary report to that model gave -0.32%. This
retrospective comparison cannot establish a dietary effect.

The figure uses 5,000 paired participant resamples within the original
folds, holding fitted predictions and the observed denominator fixed.
The 97.5% intervals cover two follow-up comparisons with a Bonferroni
allocation. They do not address selection across the earlier analyses.
All 25 splits reuse participants. In [2,000 additional participant
resamples](results/refit_check.csv) we refitted the baseline including
penalty selection. Training sets then contained fewer distinct
participants, which may favour the fixed averaging rule. Independent
replication remains necessary.

[All comparisons](results/prediction_summary.csv) and [all
partitions](results/prediction_splits.csv)

## What else changed at the same time?

``` r
cc <- tab("cochange_contrasts")
table_of(cc[,c("measure","direction","contributors","difference","ci_low","ci_high")])
```

| measure                  | direction | contributors | difference |  ci_low | ci_high |
|:-------------------------|:----------|-------------:|-----------:|--------:|--------:|
| hbi_start                | toward    |           26 |      0.210 |  -0.337 |   0.707 |
| hbi_start                | away      |           19 |      0.473 |  -0.303 |   1.188 |
| hbi_change               | toward    |           26 |      0.235 |  -0.766 |   1.633 |
| hbi_change               | away      |           19 |     -1.342 |  -2.932 |  -0.138 |
| diarrhoea_onset_pct      | toward    |           29 |     -2.931 | -13.874 |  10.244 |
| diarrhoea_onset_pct      | away      |           19 |      3.070 | -14.819 |  22.917 |
| diarrhoea_resolution_pct | toward    |           29 |      2.549 |  -6.961 |  14.309 |
| diarrhoea_resolution_pct | away      |           19 |      5.965 |  -5.715 |  20.556 |

The symptom summaries use complete pairs for each variable. HBI is the
Harvey–Bradshaw Index. The diarrhoea contrasts are percentage points
among all complete pairs. These pointwise comparisons describe
concurrent changes. Symptoms can influence food choice. [Missingness,
medication and the other 20 foods by
transition](results/cochange_descriptives.csv)

## Wider diet and stool metabolites

``` r
table_of(tab("extension1_turnover")[,c("analysis","intervals","participants","slope_k3","ci_low","ci_high")])
```

| analysis                  | intervals | participants | slope_k3 | ci_low | ci_high |
|:--------------------------|----------:|-------------:|---------:|-------:|--------:|
| all_21_items              |       412 |           52 |    0.013 | -0.015 |   0.035 |
| antibiotics_negative_both |       286 |           48 |    0.015 | -0.014 |   0.039 |

``` r
table_of(tab("butyrate")[,c("participants","visits_y","visits_o","log2_difference","ci_low","ci_high")])
```

| participants | visits_y | visits_o | log2_difference | ci_low | ci_high |
|-------------:|---------:|---------:|----------------:|-------:|--------:|
|           31 |       63 |      101 |          -0.081 | -0.704 |    0.45 |

The first estimate is the change in Bray–Curtis dissimilarity per three
additional food items changing category, accounting for the interval
length. The second compares mean log₂ stool butyrate intensity on Y
versus O visits within the same person. Both intervals include zero.
Stool intensity alone cannot establish mediation.

## Interpretation

The earlier profile and elapsed time account for most of the predictive
improvement over carrying the earlier profile forward. We found no clear
added value from the second whole-grain answer in these participants.
The available precision and the coarse exposure measure limit what we
can conclude about diet itself. A future study could record portions,
timing, symptoms and treatment around each collection, then test the
fixed model in new participants.

[Study protocol](../docs/HMP2-analysis-plan.md) · [Validation
record](results/validation.txt) · [HMP2
study](https://doi.org/10.1038/s41586-019-1237-9)
