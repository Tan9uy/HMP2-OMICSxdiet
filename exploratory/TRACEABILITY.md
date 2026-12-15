# How to trace a previous analysis

[All 244 result entries](historical_inventory.csv) · [39-table register](reference/by_table.csv) · [Field-level results](reference/register_audit.csv) · [R notebook](HMP2_Explorations.md)

Use the original filename to locate a table in the inventory. The reference column links it to its original aggregate benchmark. The R_result column identifies the new calculation when a defined set of numerical fields was checked. The resume column points to the nearest R code for an extension and does not imply equivalence. The SHA-256 column identifies the exact historical file.

## Coverage

The source archive contains 853 file entries in 24 top-level sections including its root README. Its SHA-256 is `81da66b83c32e2c05c75aaacd6ba78149d8e8617c91219f8158344414698b701`. It also includes drafts, working notebooks, caches, earlier reviews, copied handovers, exports and presentation material. A section count is available in [the source map](reference/sections.csv). The 244-entry inventory covers its results directory. Each of the 191 members of the 15 nested bundles there matched a standalone result by SHA-256. [Bundle membership](reference/bundles.csv)

| What is preserved | Files | How to use it |
| --- | ---: | --- |
| Aggregate historical CSV files | 166 | Read the original value or design a test. They are input benchmarks, separate from the R results. |
| Historical figures | 30 | Filenames and fingerprints only, including four individual-level figures. New figures are made in R. |
| Historical methods documents | 3 | Indexed by name and fingerprint. Use the [current methods](METHODS.md) to review the R code. |
| Nested ZIP files | 15 | Use the member index to find the corresponding direct entry. |
| Participant or batch files | 29 | Fingerprints and filenames only. |
| Working notebook | 1 | Original output withheld. Use the R Markdown notebook. |

The historical reference directory retains 41 source tables with verified fields, the step-10 register and 124 other aggregate tables. The different versions of food screening, simulated nulls, calibration runs and early models remain visible to the team. No raw inputs, patient identifiers, per-person predictions or earlier executable code are included.

## Two different comparisons

The R extension checks 42,655 numerical values in 41 tables. [Tested columns](reference/targets/fields.csv) · [Errors and tolerances](results/reproduction_checks.csv). All inputs to model fitting come from the three source datasets. References are used after fitting.

The historical step-10 register is a different selection. All 1,469 entries agree with their original rows in 39 tables. Exactly 949 match a directly comparable R calculation, including all 37 tagged CD protocol values. The remaining 520 are classified below. Counts from the two comparisons overlap.

| Status in the register | Values | Interpretation |
| --- | ---: | --- |
| Matched | 949 | 641 deterministic and 308 using compatible R draws. |
| Different model specification | 32 | The augmented ridge uses training-only handling of missing age and a different feature specification. |
| Different simulation or learner | 194 | A counterpart exists in the same family. Random draws, learners or exchange procedures differ. |
| Historical only | 294 | No field-level numerical equivalence was established. Examples include Bayesian diagnosis, earlier null simulations and the original reverse permutations. |

The reverse classifier reused label-dependent adjustment under permutation. Its earlier p-values are preserved for review only. The spatial analysis reports the dietary length scale in its own units and preserves the earlier convention for comparison. Findings selected across foods, groups, levels and outcomes require independent confirmation.

To extend a result, branch from this snapshot, choose a fixed population and outcome, define the comparison and its validation scheme, then retain the new R output with its provenance. Avoid reusing the historical p-values as confirmatory evidence.
