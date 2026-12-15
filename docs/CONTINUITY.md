# HMP2 · Course handoff

The course question concerns changes in reported whole-grain recency in Crohn’s disease. Use the [protocol](HMP2-analysis-plan.md) and [input manifest](../data/sources.csv). The [notebook](../course/HMP2_Course.md) contains the results. This branch builds on the cohort work at `c472e69`. It keeps the original cohort interfaces by default and requests additional in-memory variables only during analysis.

The three SHA-256 checks, participant allocation, cohort tests and 2,463 numerical comparisons passed on the supplied data under R 4.5.0 on Linux. See the [reproduction record](../course/results/validation.txt). The additional 819 checks include both co-change tables, turnover with and without the antibiotic restriction, Bayesian simulation stability and sensitivity agreement. They concern the same data. The 341 linked collections belong to a separate reconstruction.

The [exploratory branch](https://github.com/pierrebaumierresearch/HMP2-OMICSxdiet/tree/archive/exploration-2026-12-15/exploratory) keeps the cross-group work, classifiers and other hypotheses separate. Public outputs are limited to aggregate material. Author IDs and course-administration files stay outside this branch.

Before proposing integration, compare any unpublished local analysis, run the checks on the target machine and review the changes against the cohort branch. One prior analysis reports revision `9ae3807` which could not be resolved on the public upstream. This revision checks chronology by receipt date in both assays and separates the optional local butyrate table from the aggregate results. The separate plot proposal remains under review.

The exploration after the original analysis is documented in [the history comparison](../course/HMP2_Course.md#can-a-second-earlier-profile-help). Scoring uses 353 overlapping triplets in 49 people. Each of the 25 splits repeats the same individuals. The two-profile rule is a candidate comparator in a future independent cohort. Keep interpretation separate from the original question on whole grains. Rebuild the linked object before any further use. Validate the new tests locally before proposing a merge.
