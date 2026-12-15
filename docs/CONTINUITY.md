# HMP2 · Course handoff

The course question concerns changes in reported whole-grain recency in Crohn’s disease. Use the [protocol](HMP2-analysis-plan.md) and [input manifest](../data/sources.csv). The [notebook](../course/HMP2_Course.md) contains the results. This branch builds on the cohort work at `c472e69`. It keeps the original cohort interfaces by default and requests additional in-memory variables only during analysis.

The three SHA-256 checks, participant allocation, cohort tests and 2,463 numerical comparisons passed on the supplied data under R 4.5.0 on Linux. See the [reproduction record](../course/results/validation.txt). The additional 819 checks include both co-change tables, turnover with and without the antibiotic restriction, Bayesian simulation stability and sensitivity agreement. They concern the same data. The 341 linked collections belong to a separate reconstruction.

The [exploratory branch](https://github.com/pierrebaumierresearch/HMP2-OMICSxdiet/tree/archive/exploration-2026-12-15/exploratory) keeps the cross-group work, classifiers and other hypotheses separate. Public outputs are limited to aggregate material. Author IDs and course-administration files stay outside this branch.

Before proposing integration, compare any unpublished local analysis, run the checks on the target machine and review the changes against the cohort branch. One prior analysis reports revision `9ae3807` which could not be resolved on the public upstream. Review the separate descriptive-plot proposal for row-level exports and verify chronology in each cohort. No merge is implied by these results.
