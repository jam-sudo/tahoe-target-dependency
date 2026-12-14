# Exploratory test at 0.5 µM

**Protocol dated December 10, 2026** · [Original Korean text](METHOD.md) · [Frozen version](https://github.com/jam-sudo/tahoe-target-dependency/blob/01a7e29d93afd6965a26664164fd805ffcbb64d9/results/exploratory/METHOD.md)

I translated this protocol on December 14, 2026. The original Korean record governs the analysis.

The [preregistered analysis](../../PREREGISTRATION.en.md) stopped at cohort selection. I will start this separate analysis from the 26 parent compounds and 38 models fixed before inspecting the results. For this exploration only, I will waive the minimum of 30 parents and the requirement to verify that the reported coefficients are unshrunk and have matching standard errors. I will keep the target, dose and gene criteria fixed regardless of the outcome.

My primary exploratory measure is L, the Euclidean length of the log₂ fold-change vector. For sensitivity analysis, I will apply the registered formula R to the same vector, subtracting the sum of squared reported standard errors from the squared length before clipping at zero and taking the square root.

For both measures, I will retain the original gene, cell count and complete-profile filters, the within-drug regression on cell counts and the background adjustment excluding the focal parent. I will use all selected treatments at 0.5 µM to define the fixed gene set and background. Each drug must have at least 20 models.

I will assess T, the median within-drug Spearman ρ, with a one-sided test using 9,999 permutations of model labels within lineage. Each draw will be shared across drugs. I will report the original positive control alongside T. If the control fails, I will still report the exploratory statistics and describe the limits on their interpretation. I will keep the summary tables in this directory.

[Exploratory results](README.md) · [Follow-up plan](FOLLOWUP.en.md)
