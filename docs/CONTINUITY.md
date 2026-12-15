# HMP2 exploratory archive

This branch preserves the [original exploratory results](../exploratory/TRACEABILITY.md), with 42,655 checks and a separate register of 1,469 fields. Rebuild the [linked reference](DATA.md) before further use. The calendar correction does not change the separate assay calendars in the fitted analyses.

The [R reassessment](../exploratory/reassessment/README.md) explains the 520 fields left open by the first comparison. Use the new conditional path tests, the training-fold panel sensitivity and the level 2 rank bands with full refits. Keep the 36 historical reverse probabilities only for provenance. The reanalysis still uses the same participants.

Use the [revised tree fits](../exploratory/reassessment/PORTABILITY.md) for all comparisons. Run [check_release.R](../exploratory/check_release.R) against independent outputs. The historical register and its match count retain their original scope.

Run the [offline checks](../exploratory/README.md) and compare the two revisions before proposing integration. For any new claim, specify the population, outcome and comparison before examining a new cohort. The [course analysis](https://github.com/pierrebaumierresearch/HMP2-OMICSxdiet/tree/project/course-r/course) remains separate.
