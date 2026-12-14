# Drug target dependency and response in Tahoe-100M

[![CI](https://github.com/jam-sudo/tahoe-target-dependency/actions/workflows/ci.yml/badge.svg?branch=master)](https://github.com/jam-sudo/tahoe-target-dependency/actions/workflows/ci.yml) · [Preregistration](PREREGISTRATION.en.md) · [Exploratory analysis](results/exploratory/README.md) · [Reproduce the results](#reproduce-the-results)

**At the same dose of the same drug, do cancer cell lines that depend more on its target show a larger transcriptional response?**

I matched [Tahoe-100M](https://huggingface.co/datasets/tahoebio/Tahoe-100M) drug profiles to [DepMap](https://doi.org/10.25452/figshare.plus.27993248.v1) dependency scores. In [ALIVE](https://jam-sudo.github.io/#alive), I asked when I could trust a predicted CRISPRi response. Here I checked how strongly response size tracked cell count and whether the same treatment gave similar profiles on different plates.

- **[H1 · On hold.](results/tables/h1.tsv)** I preregistered a minimum of 30 parent compounds. Only 26 qualified. I also couldn't verify that the published log₂ fold changes were unshrunk estimates with matching standard errors. I stopped at cohort selection, so the test statistic and p-value are blank.
- **Exploratory analysis · 0.5 µM.** I found little evidence of a consistent positive association. Across 25 drugs, 17 targets and 37 cell lines, the median within-drug Spearman correlation was **ρ = 0.031** (one-sided permutation **p = 0.268**).

![Drug-level correlations, the permutation distribution and the sensitivity of the median to resampling](results/exploratory/association.png)

*Each row compares two ways of measuring response size. I used the length of the log₂ fold-change vector (L) as my main exploratory measure and adjusted for standard errors in a sensitivity analysis (R). The right panels show the permutation null and the effect of resampling targets and cell lines.*

## What the measurements could tell me

| Check | What I found |
| --- | --- |
| [Cell counts](results/exploratory/README.md#cell-counts-and-sample-composition) | After I adjusted for cell counts and responses to other drugs, the median correlation of response size with treated cell count shifted from −0.555 to 0.118. The correlation with target dependency shifted from −0.086 to 0.031. |
| [Repeat wells](results/exploratory/README.md#repeat-wells) | Across 20 repeated treatments, cell lines tended to keep their rank by count-adjusted response size (median ρ = 0.523). Gene expression patterns showed little agreement across plates (median r = 0.018). |
| [Positive control](results/exploratory/README.md#positive-control) | Drugs with the same mechanism had a median profile correlation of 0.211, compared with 0.219 for different mechanisms. The control failed (one-sided p = 0.362). |
| [Sampling uncertainty](results/exploratory/uncertainty.tsv) | When I resampled targets and cell lines together, the middle 95% of the 10,000 estimates ranged from −0.103 to 0.160. |

Even among the 5 drugs targeting *EGFR*, ρ ranged from −0.320 for Simotinib to 0.242 for Almonertinib (hydrochloride). Giving each target equal weight moved the overall median to 0.048.

Only 3 of the 25 drugs in the dependency analysis had repeat wells. With so few repeats and a failed positive control, I can't distinguish a weak association from a signal obscured by measurement noise. I'd prioritize independent wells at the same dose before drawing conclusions about target biology.

## How I made the comparison

In [my CRISPRi analysis](https://github.com/jam-sudo/perturbseq-de-depmap), I compared knockdowns within one cell line. Here I held the drug fixed and compared cell lines.

1. **Match cell lines.** I scanned 1,026 differential expression files with DuckDB and matched 38 models across 11 lineages to DepMap 24Q4 by model ID.
2. **Resolve drug targets.** I checked structures and salt forms against PubChem and ChEMBL 37. I kept inhibitors and antagonists with one matching human protein target and counted each parent compound once.
3. **Compare ranks.** I used negative Chronos gene effect as dependency and measured expression changes over 1,000 fixed genes. For each drug, I ranked cell lines by dependency and adjusted response. I tested the median correlation by shuffling whole DepMap rows within lineage, sharing each shuffle across drugs.

<details>
<summary>How I went from 379 treatment names to 916 drug–cell line observations</summary>

| Selection step | Count |
| --- | ---: |
| Treatment names | 379 |
| One primary well at 0.5 µM | 377 |
| One annotated Tahoe target | 141 |
| Complete Chronos scores with sample SD ≥ 0.15 | 54 |
| Formulations with a matching target and mechanism | 28 |
| Distinct parent compounds | 26 |
| Drugs with enough usable profiles for exploration | 25 |
| Drug–cell line observations | 916 |

[Drug decisions](config/drug_targets.tsv) · [Target evidence](results/tables/mechanism_evidence.tsv) · [Cell lines](config/panel.tsv) · [Exclusions](results/exploratory/README.md#sample-selection) · [Release team clarification](https://huggingface.co/datasets/tahoebio/Tahoe-100M/discussions/7#6b15ac60f45ac76aa002939c)

</details>

[Per-drug results](results/exploratory/drug_rho_L.tsv) · [Power simulations](results/exploratory/README.md#simulated-power) · [Exploratory protocol](results/exploratory/METHOD.en.md) · [Follow-up checks](results/exploratory/FOLLOWUP.en.md)

## Reproduce the results

I used Python 3.12, [uv](https://docs.astral.sh/uv/), Git and Make. A full clone includes the history and [original registration](https://github.com/jam-sudo/tahoe-target-dependency/blob/preregistration-original/PREREGISTRATION.md) needed for verification.

```sh
git clone https://github.com/jam-sudo/tahoe-target-dependency.git
cd tahoe-target-dependency
uv sync --locked --group curation
make lint
make test
make reproduce
```

`make reproduce` checks the frozen inputs against Git, then rebuilds the decisions, exploratory tables, figures and both reports in a temporary directory. It compares them with the committed results without downloading the raw data.

[Full rebuild](results/exploratory/README.md#reproduction) · [Source files and checksums](config/sources.tsv) · [Code guide](scripts/README.md) · [Tests](tests)

I release the code under the [MIT License](LICENSE). [Data sources and terms](results/exploratory/README.md#data-sources-and-terms) apply separately.
