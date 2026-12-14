# Follow-up checks at 0.5 µM

**Plan dated December 13, 2026, New York** · [Original Korean text](FOLLOWUP.md) · [Frozen version](https://github.com/jam-sudo/tahoe-target-dependency/blob/ac61f374938b9ac4012d7b6006cad6135bddaa85/results/exploratory/FOLLOWUP.md)

I translated this plan on December 14, 2026. The original Korean record governs the analysis.

I specified these checks **after seeing the [initial exploratory results](README.md#within-drug-associations)**. I will keep the [preregistered decision](../../PREREGISTRATION.en.md), drugs, dose, genes and [initial exploratory test](METHOD.en.md) unchanged. I will not use these comparisons to adopt a new hypothesis or select a measure based on its result.

## What I already knew

- I retained 25 of 26 parent compounds, 17 targets and 916 observations. Median within-drug ρ was 0.0311 for L and 0.0473 for R. The positive control failed.
- Of 457 same-mechanism pairs, 201 involved DNA synthesis or repair inhibitors. I had reviewed medians by plate combination, drug composition by target, individual correlations and the effect of adjusting for cell counts. Median ρ between treated cell count and L was −0.555 before adjustment and 0.118 after adjustment.
- Plates 6 and 14 had no matched repeats at 0.5 µM. The treatment keys showed 20 treatment names with a single well on another plate. Of 21 comparisons against the primary plate, 18 involved plate 13. I had not compared the expression vectors from the extra wells.

## Repeat wells

The original repeat QC was limited to plates 6 and 14. To assess repeatability at this dose, I will create a separate table pairing each selected plate with every other plate that has exactly one well of the same formulation. I will keep the original gene order and apply the same QC on both sides. For each combination and panel cell line, I will record the first exclusion reason on each side. Extra wells will play no role in gene selection, background adjustment, the positive control or the dependency test.

1. Within a cell line, calculate Pearson r between the two logFC vectors. Compare the primary vector with all other single-well treatments on the second plate. Exclude the same parent. Take the median over formulations of each remaining parent first, then the median across parents. Count unknown parents by treatment name. Leave constant vectors and unavailable comparisons missing.
2. With at least 20 common cell lines, report the medians of the same-treatment correlations, the baseline correlations and their paired differences. Compare cell line ranks by L across plates. On the shared cell lines, regress L on the log treated and control counts separately for each plate and compare residual ranks too. Do not subtract a common background from both measurements.
3. For treatment names with several comparisons, take the median across comparisons so each name counts once. Summarize all treatments, the subset excluding plate 13 and the formulations in the initial exploratory test. Treat comparisons with few shared cell lines or drugs as descriptive.

## Positive control and adjustment

The initial control pooled drug pairs. I will retain each pair's score and sample size and calculate the medians for same and different mechanisms by plate combination. For each mechanism, I will compare pairs where both drugs have that mechanism with pairs where only one does. I will also exclude all pairs involving one mechanism or one plate at a time and record the difference. Pairs that share a drug are dependent. I will report no new p-values for this breakdown.

The original QC table recorded the adjusted response for R only. For both L and R, I will compare four measures on the same drug–cell line observations.

| Measure | Adjustment |
| --- | --- |
| Raw | Original magnitude |
| Cell counts | Residual after regressing on treated and control cell counts |
| Control count and background | Regress on the control count alone, then subtract the background |
| Full | Adjust for both counts and subtract the background as originally specified |

I included the third measure because the post-treatment cell count could itself reflect a drug response. I will keep the parent weights and minimum background size unchanged. For each measure, I will compute Spearman correlations with dependency, treated cell count and control cell count.

I will compare the original equal-drug median with an equal-target estimate that takes the median within each target first. I will drop all drugs for one target or all models in one lineage at a time and recompute the median within-drug ρ. Removing a target changes only the aggregation. After removing a lineage I will refit the cell count regressions and recompute the background on the remaining models. I will retain the minimum of 20 models per drug.

## Sample composition

The original permutations describe variation under the null. To assess sensitivity to sample composition, I will hold the final adjusted L and R responses fixed and draw 10,000 bootstrap samples for each scheme.

1. Sample targets with replacement, keeping their drugs together.
2. Sample observed cell lines with replacement within lineage, using the same draws for all drugs.
3. Sample targets and cell lines independently in the same draw.

Apply each drug's observation mask and recompute ranks with ties. Discard a draw if any sampled drug has fewer than 20 observations or an undefined correlation. Report the number of valid draws and the 2.5th and 97.5th percentiles of the median statistic. This excludes variation across independent wells and uncertainty from gene selection.

## Simulated power

I will simulate specified effects for the primary exploratory measure L. I will not derive power from the observed association.

1. Keep the observed drug–model masks and adjusted responses Y fixed. Generate a hypothetical dependency X by shuffling entire dependency rows within lineage across the 38-model panel. Share the shuffle across drugs.
2. Within each drug's observed models, subtract lineage means from X. Standardize that quantity and Y separately. Add β times standardized within-lineage X to standardized Y. Use β = 0, 0.05, 0.10, 0.15, 0.20, 0.30 and 0.50 with the same direction and magnitude for all drugs. β is an added standardized effect, distinct from a rank correlation.
3. Simulate 2,000 datasets per β. Recompute ranks in each dataset and calculate a one-sided p-value from a separate shared set of 9,999 within-lineage permutations. Record the fraction with T > 0 and p ≤ 0.05. Use β = 0 to check the null. Share the reference permutations across simulations to compare scenarios. These rates concern only the association test after adjustment. They exclude the probability of passing cohort selection or the positive control.

I will use NumPy PCG64 with seeds 20261213 for resampling, 20261214 for simulated datasets and 20261215 for reference permutations. I will sort drugs, genes, lineages and models lexicographically.

[Follow-up results](README.md#repeat-wells)
