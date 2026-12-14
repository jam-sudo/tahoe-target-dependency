# Target dependency and response at 0.5 µM

[Project overview](../../README.md) · [Exploratory protocol](METHOD.en.md) · [Follow-up plan](FOLLOWUP.en.md) · [Preregistered decision](../tables/h1.tsv)

I stopped the preregistered analysis at cohort selection. I ran neither the confirmatory test nor the three-dose comparison. For this **separate exploratory analysis**, I relaxed two requirements at 0.5 µM only. I allowed fewer than 30 parent compounds and used the released differential expression estimates despite uncertainty about coefficient shrinkage.

I chose response magnitude **L** because its formula does not use the reported standard errors. I retained the preregistered **R** as a sensitivity analysis. The median within-drug correlation was 0.0311 for L and 0.0473 for R. The positive control failed. After seeing these results, I planned the repeatability, adjustment, resampling and power checks below.

## Sample selection

I paired each primary treatment with all 38 cell lines in the fixed panel. I counted missing combinations separately from observations with fewer than 50 treated or control cells. The second row restricts the first to one formulation per eligible parent compound.

| Sample | Possible | Missing | Too few cells | Complete profiles | Adjusted L |
| --- | ---: | ---: | ---: | ---: | ---: |
| All 377 treatments | 14,326 | 15 | 611 | 13,700 | 13,688 |
| 26 eligible parents | 988 | 11 | 61 | 916 | 916 |

- **Genes.** I found 3,278 genes with a finite `baseMean` ≥ 10, a finite log₂ fold change and a positive finite standard error in at least 95% of 13,700 conditions. I kept the 1,000 genes with the highest median expression.
- **Treatments.** I required 20 cell lines per regression. The treatments below that threshold were Encorafenib (0), Erdafitinib (0), Pemigatinib (11), SBI-0640756 (1), with usable cell line counts in parentheses. For Encorafenib, the one eligible parent I lost at this step, all 27 observed cell lines had fewer than 50 treated cells.
- **Final sample.** I retained 916 observations across 25 drugs, 17 targets and 37 cell lines. No observations for ACH-000311 passed the cell count threshold.

[Missing combinations](missing_conditions.tsv) · [Counts and exclusion reasons](inputs/conditions.tsv) · [Gene order](inputs/genes.tsv) · [Gene selection](gene_qc.tsv) · [Response QC](response_qc.tsv) · [Dependencies](inputs/dependencies.tsv)

## Within-drug associations

I defined dependency as **X = −Chronos gene effect**. For each drug, I calculated Spearman ρ between X and the adjusted response across 35 to 37 cell lines. A positive ρ means that cell lines more dependent on the target tended to show larger responses. I gave each drug equal weight in the median.

| Response | Positive ρ | Median ρ | Permutations ≥ observed | One-sided p |
| --- | ---: | ---: | ---: | ---: |
| L · primary exploration | 14/25 | 0.0311 | 2,679 | 0.2680 |
| R · sensitivity | 16/25 | 0.0473 | 977 | 0.0978 |

For gene *g*, I used the published log₂ fold change *b* and standard error *s*.

$$
L = \sqrt{\sum_g b_g^2}, \qquad R = \sqrt{\max(0, \sum_g b_g^2 - \sum_g s_g^2)}
$$

The correction set R to zero in 27 of 13,700 complete profiles. For each drug, I regressed L and R separately on the natural logs of the treated and control cell counts. I then subtracted the cell line's mean residual across other parent compounds. I excluded every formulation of the focal parent and averaged the formulations of each remaining parent first. I required at least 20 models per regression and 20 other parents per background estimate.

I shuffled whole DepMap rows within 11 lineages across the 38-model panel 9,999 times. I used the same shuffle for all drugs in a draw, kept each drug's observed cell lines fixed and recomputed their ranks. I added one to both the upper-tail count and the number of permutations when calculating the one-sided p-value.

[Summary](summary.tsv) · [L observations](points_L.tsv) · [R observations](points_R.tsv) · [L correlations](drug_rho_L.tsv) · [R correlations](drug_rho_R.tsv) · [L null](null_L.tsv) · [R null](null_R.tsv)

## Repeat wells

The registered plate pair, 6 and 14, had no repeats at 0.5 µM. For this follow-up I matched each primary well to every other plate with exactly one well of the same formulation at that dose. I used the extra wells only for this check. Of 798 possible cell line comparisons, 30 fell below the cell count threshold on at least one plate.

![Profile correlations against other drugs on the same comparison plate, and repeatability of response ranks before and after cell count adjustment](repeats.png)

| Sample | Treatments | Plate pairs | Valid matches | Profile r | Paired Δr | Raw L ρ | Adjusted L ρ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| All repeats | 20 | 21 | 768 | 0.018 | 0.068 | 0.532 | 0.523 |
| Without plate 13 | 3 | 3 | 111 | 0.235 | 0.105 | 0.700 | 0.571 |
| Dependency analysis | 3 | 3 | 110 | −0.175 | −0.071 | 0.486 | 0.648 |

**Profile agreement.** I compared the two log₂ fold-change vectors for the same cell line using Pearson r. As a baseline, I compared the primary vector with other parent compounds on the second plate, taking the median within each parent first. I subtracted this baseline within each cell line before taking the median Δr. The median difference was positive for 11 of 20 treatments.

**Response ranks.** I compared the ranks of L across shared cell lines, then repeated the comparison after adjusting for cell counts separately on each plate. Subtracting a common background could induce correlation, so I left it out. I required 20 shared cell lines per comparison and took medians first across plate pairs for each treatment, then across treatments.

Plate 13 appeared in 18 of 21 comparisons. All 3 repeat comparisons for drugs in the dependency analysis involved plates 8 and 13. Removing plate 13 left only 3 other treatments.

[Huang's repeat-label analysis](https://arxiv.org/pdf/2611.01604#page=6) also reported low agreement for plate 13. That analysis ranked repeat wells using expression averaged across cell lines. I compared same-drug and other-drug profiles within each cell line. My comparison cannot establish a labeling error or estimate repeatability for the entire screen.

[Cell line matches and exclusions](inputs/repeat_pairs.tsv) · [Plate pairs](repeat_plates.tsv) · [Treatments](repeat_drugs.tsv) · [Repeat summary](repeat_qc.tsv)

## Positive control

I expected drugs with the same annotated mechanism to have more similar expression profiles. I used all eligible mechanism labels in Tahoe, including drugs outside the target analysis. I compared 9,559 cross-plate pairs spanning 161 drugs. Each pair's score was the median Pearson r across at least 20 shared cell lines.

The same-mechanism pairs covered 21 classes. Median similarity was 0.2108 for the same mechanism and 0.2187 for different mechanisms. I shuffled mechanism labels within plates 9,999 times (one-sided p = 0.3618).

| Pairs included | Same mechanism | Different mechanisms | Difference in medians |
| --- | ---: | ---: | ---: |
| All | 457 | 9,102 | −0.0080 |
| Excluding DNA synthesis or repair inhibitors | 256 | 6,510 | 0.0007 |
| Excluding plate 13 | 430 | 8,501 | −0.0081 |

DNA synthesis or repair inhibitors accounted for 201 of 457 same-mechanism pairs (44.0%). The difference stayed near zero when I removed them. It was positive for 5 of 10 plate combinations. Leaving out one plate at a time gave differences ranging from −0.035 to 0.015. I could not attribute the failure to a single class or plate. Since pairs share drugs, I treated this breakdown as descriptive.

[Control result](positive_control.tsv) · [Pair scores](inputs/control_pairs.tsv) · [Results by mechanism and plate](control_breakdown.tsv)

## Cell counts and sample composition

The number of cells recovered after treatment can itself reflect a drug response. I varied the adjustment while keeping the same 916 observations. Each entry is the median of the within-drug Spearman correlations.

| Adjustment | Dependency × L | Dependency × R | Treated cells × L | Treated cells × R |
| --- | ---: | ---: | ---: | ---: |
| None | −0.086 | 0.029 | −0.555 | −0.141 |
| Both cell counts | −0.018 | 0.030 | 0.261 | 0.107 |
| Control count and background | 0.045 | 0.037 | 0.075 | −0.004 |
| Both counts and background | 0.031 | 0.047 | 0.118 | 0.013 |

The median association between dependency and L changed sign after adjustment. It remained small when I left out the treated cell count. Removing a linear trend in log counts can leave a rank correlation with cell count.

When I excluded all 5 drugs targeting *EGFR*, the median ρ for L was 0.040. Leaving out one target at a time gave values from 0.015 to 0.048. When I dropped one lineage and refit both adjustments, the lowest value was −0.013 without Skin and the highest was 0.097 without Cervix.

| Resampling unit | Middle 95% for L | Middle 95% for R |
| --- | ---: | ---: |
| Targets | −0.037 to 0.122 | −0.042 to 0.118 |
| Cell lines within lineage | −0.050 to 0.100 | −0.036 to 0.132 |
| Targets and cell lines | −0.103 to 0.160 | −0.092 to 0.179 |

I held the fitted responses fixed for 10,000 bootstrap draws. I sampled drugs targeting the same gene together and shared the cell line draws across drugs. These ranges describe sensitivity to the observed sample composition. They exclude variation between independent wells and uncertainty in gene selection.

[Adjustment summary](adjustments.tsv) · [Drug estimates](adjustment_drugs.tsv) · [Cell count correlations](cell_count_correlations.tsv) · [Influence by target and lineage](influence.tsv) · [Bootstrap estimates](uncertainty.tsv)

## Simulated power

![Median correlations after leaving out each lineage and simulated detection rates across effect sizes](sensitivity.png)

I asked how often I could detect a signal of a given size in this sample. I shuffled dependency rows within lineage. Within each drug's observed cell lines, I centered dependency by lineage and standardized it. I added β times that standardized value to the standardized adjusted L. I used the same β for every drug. At β = 0.10, each standard deviation of within-lineage dependency added 0.10 standard deviations of response. I detected that signal in 64.55% of simulations.

| β | Median simulated ρ | Detections | Detection rate | 95% Monte Carlo interval |
| ---: | ---: | ---: | ---: | ---: |
| 0.00 | 0.008 | 99 | 4.95% | 4.1% to 6.0% |
| 0.05 | 0.047 | 508 | 25.40% | 23.5% to 27.4% |
| 0.10 | 0.085 | 1,291 | 64.55% | 62.4% to 66.6% |
| 0.15 | 0.121 | 1,863 | 93.15% | 92.0% to 94.2% |
| 0.20 | 0.159 | 1,990 | 99.50% | 99.1% to 99.7% |
| 0.30 | 0.225 | 2,000 | 100.00% | 99.8% to 100.0% |
| 0.50 | 0.337 | 2,000 | 100.00% | 99.8% to 100.0% |

At each β I simulated 2,000 datasets and tested each against 9,999 within-lineage permutations. I counted a detection when the median ρ was positive and the one-sided p-value was ≤ 0.05. The rate at β = 0 estimates false positives. The Wilson intervals describe simulation error conditional on the shared permutation set. Power may differ if only a subset of targets has an effect. The simulation starts after adjustment and excludes the probability of passing cohort selection or the positive control.

[Detection rates](power.tsv) · [Simulated statistics and tail counts](power_draws.tsv)

## Interpretation

The [release team](https://huggingface.co/datasets/tahoebio/Tahoe-100M/discussions/7#6b15ac60f45ac76aa002939c) pooled two DMSO wells per cell line and plate. They drew three multinomial pseudoreplicates per arm from pooled counts. The reported standard errors therefore reflect resampling of observed counts. They do not estimate variation across independent wells. The team described dispersion shrinkage but did not specify whether the published coefficients were unshrunk or whether the standard errors matched those coefficients.

Several cell lines shared each well, a drug can act on multiple targets, and treatment can change which cells remain. I cannot infer a causal target effect or drug sensitivity from this analysis.

[Zhang et al.](https://doi.org/10.1016/j.cell.2026.08.035) characterized transcriptional responses to drugs in Tahoe-100M. [Shen](https://doi.org/10.21203/rs.3.rs-10448056/v2) examined how responses vary across cell lines. [FORGE](https://doi.org/10.1038/s41467-026-73977-2) modeled target dependency and drug sensitivity (IC₅₀). I compared dependency with the magnitude of transcriptional change across cell lines exposed to the same drug.

## Reproduction

Run these commands from the [repository root](../../README.md#reproduce-the-results) after installing the locked environment.

| Command | Inputs and outputs |
| --- | --- |
| `make reproduce` | Verify the frozen cohort and [input tables](inputs). Recompute both analyses, resampling, simulations, figures and reports in a temporary directory and compare them with the committed files. |
| `make reproduce-full` | Start with the frozen cohort and regenerate the exploratory inputs from Tahoe and DepMap before running the same checks. With no key cache, this reads 88.9 GB of differential expression files. |
| `make explore` | Extract exploratory inputs and update the saved results, figures and reports. |
| `make report` | Recompute the preregistered decision and refresh both reports and figures from the saved exploratory tables. |

To rebuild the cohort, run `make manifest` and then `make targets`. The chemical curation step requires the archived responses or matching versions of the ChEMBL 37 and PubChem records. The [source manifest](../../config/sources.tsv) and [chemistry manifest](../../config/chemistry_sources.tsv) record versions and checksums.

[Model matching](../../scripts/panel.py) · [Response adjustment](../../scripts/responses.py) · [Permutation test](../../scripts/hypothesis.py) · [Repeats](../../scripts/repeatability.py) · [Resampling and power](../../scripts/resampling.py) · [Verification](../../scripts/reproduce.py)

## Data sources and terms

- **Tahoe-100M.** I used the [pinned metadata and pseudobulk differential expression release](https://huggingface.co/datasets/tahoebio/Tahoe-100M/tree/349e2a55f5538a3e73b32a06c6bdd8e9e87011e8/metadata) under [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/). I summarized profiles and counts by treatment and model. The [DE evidence table](../../config/de_methods.tsv) records the source and date of each clarification.
- **Broad DepMap (2024).** [DepMap 24Q4 Public, version 1](https://doi.org/10.25452/figshare.plus.27993248.v1) is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). I subset the model and gene effect tables and reversed the sign of Chronos scores.
- **ChEMBL 37.** I mapped formulations to parents and summarized target and mechanism records from [ChEMBL](https://www.ebi.ac.uk/chembl/). ChEMBL data and my adaptations of those records are available under [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). [Record-level references](../tables/mechanism_evidence.tsv)
- **PubChem and DailyMed.** I checked structures through [PubChem PUG REST](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest) and recorded the specific [DailyMed labeling references](../../config/mechanism_references.tsv) used in curation.
