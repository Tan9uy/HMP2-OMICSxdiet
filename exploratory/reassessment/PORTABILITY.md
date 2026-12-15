# Why we refitted the exploratory trees

## What differed

A second Linux run completed the HMP2 fits and the internal checks. Its [decision register](results/decisions.csv) agreed with its own underlying tables. Comparing the same 520 fields with the initial release candidate found 24 differences in `current`, all tied to tree learners. The largest absolute difference was 0.03725 in the Crohn’s versus ulcerative colitis AUC for the common profile panel.

| Prior source of each value | Discrepant fields | What changed |
| --- | ---: | --- |
| [Reverse classifiers](results/reverse_paths.csv) | 14 | 12 forest and 2 boosting AUCs |
| [Profile comparison](results/profile_bench.csv) | 9 | 8 pairwise AUCs and 1 balanced accuracy for forests |
| [Group classification](../results/diagnosis_trials.csv) | 1 | Forest balanced accuracy on the whole-grain profile task |

The comparison covered 18 additional tables. Four differed, including the register. The [training-fold panel sensitivity](results/panel_scores.csv) also had 13 different AUCs. Several raw simulation tails changed. The 36 adjusted tails, all 12 reverse ridge scores and the separate 9,999-draw UC ridge check agreed between those two runs. These are counts from a comparison of the two prior runs. Changing the tree rule can change other tree estimates too.

## A reproducible numerical cause

We held the original inputs, R 4.5.0, model seeds and folds fixed while switching between Netlib BLAS and OpenBLAS. This reproduced the failure pattern. The precise BLAS used by the second Linux run is unknown. A fixed seed specifies which candidate features to try, but the order in which a library sums floating-point values can change which candidate appears best.

The [11-case test](../../tests/test_tree_splits.R) has two different partitions. Both put one event among five observations on the left and three among six on the right. Their mathematical gains are identical. In our test the earlier centred cross-product selected the first cut on one library and the second on the other. The difference in the two computed gains was below 1e-16. The resulting trees can differ at every subsequent split.

## Decision rule in this release

[Tree code](../R/learners.R) computes the same squared-error criterion. With node size n, left size m, total outcome sum T and left sum S, each outcome contributes `((n*S - m*T)/n)^2 / (m*(n-m))`. The numerator before division is integral for the binary and indicator outcomes here. Sums for continuous outcomes use a fixed column order. At gains within 1e-12 relative to the best, take the first proposed candidate. Preserve the existing leaf rule for a maximum gain at or below 1e-18.

The sampled training threshold t has an upper margin of `1e-10 * max(1, abs(t))` to place numerically indistinguishable predictor values on the same side. Training and held-out rows use the same threshold. This convention can affect genuinely close observations, so the release refits all affected models. The comparison tolerance of `1e-8 * max(1, abs(reference))` stays unchanged.

We compared all 342 reverse scores, 120 diagnostic trials, 32 forward comparisons, 8 seed summaries, 36 panel sensitivities and 25 profile comparisons after refitting under each of the two numerical libraries. All passed the release tolerance. We also compared all 36 scores for draws 1, 2, 3, 17, 37, 131, 498 and 999 across libraries. Those eight draws are a portability test. The inferential calculation uses all 999 common draws, recomputes all 36 tails, then applies Holm across the same family. The 9,999 additional UC ridge draws remain a separate post hoc check.

## How to check a local run

From the repository root, run `Rscript --vanilla tests/test_tree_splits.R` and `Rscript --vanilla tests/test_paths.R`. After the [full rebuild](README.md#reproduce-the-results-in-r), run the following from `exploratory/`.

```bash
Rscript --vanilla check.R local/core
Rscript --vanilla check_release.R local/core local/revised
```

[Release comparison](compare.R) checks the three model outputs, the tuning table and all 18 reassessment tables, including the complete register. The local recovery script also checks four course tables. It copies only named aggregate CSV files and makes a separate record of the discrepancies in the prior run. The optional [restart mechanism](../R/path_test.R) stores batches of at most 40 simulated aggregate AUC vectors outside Git. A changed run key, missing bytes or an invalid checksum prevents reuse. Neither reference scores nor comparison tolerances enter an estimation step.
