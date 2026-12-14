# Preregistration of the target dependency analysis

**Registered December 4, 2026** · [Original Korean text](PREREGISTRATION.md) · [Tagged record](https://github.com/jam-sudo/tahoe-target-dependency/blob/preregistration-original/PREREGISTRATION.md) · [Decision](results/tables/h1.tsv)

I translated this document on December 14, 2026, after the analysis. The Korean text at `preregistration-original` is the authoritative record. I have kept the questions, rules and state of knowledge as of registration. The [exploratory test](results/exploratory/METHOD.en.md) and [later checks](results/exploratory/FOLLOWUP.en.md) have separate protocols.

## Question

At a fixed drug and dose, do cancer cell lines that depend more on the target gene show a larger transcriptional change? The unit of analysis is a drug–cell line pair. I define dependency as the negative of the DepMap Chronos gene effect. My confirmatory hypothesis is that the median within-drug rank correlation is positive and exceeds the values expected after permuting labels within lineage.

## What I checked before registration

| Source | Inputs to freeze |
| --- | --- |
| [Tahoe-100M](https://huggingface.co/datasets/tahoebio/Tahoe-100M/tree/349e2a55f5538a3e73b32a06c6bdd8e9e87011e8/metadata) | Revision `349e2a55f5538a3e73b32a06c6bdd8e9e87011e8`. Under `metadata/`, use the sample, drug, cell line and gene metadata Parquet files and `pseudobulk_differential_expression/train-*.parquet`. The 1,026 differential expression (DE) files total 88,859,715,303 bytes. |
| [DepMap 24Q4 Public v1](https://api.figshare.com/v2/articles/27993248/versions/1) | Model-level Chronos `CRISPRGeneEffect.csv` (Figshare file 51064667) and `Model.csv` (51065297). Check file IDs, sizes and MD5 digests against the release. |
| [ChEMBL](https://www.ebi.ac.uk/chembl/api/data/docs) and [PubChem](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest) | Use molecule, parent, mechanism, target component and reference records from ChEMBL 37. If the API version changes, use the [release 37 dump](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/). Check structures, salts and stereochemistry using Tahoe's PubChem CIDs. Record request URLs, retrieval dates and SHA-256 digests. |

### Preliminary counts

| Filter | Count | Scope |
| --- | ---: | --- |
| Treatment names at the primary dose | 379 | From 1,344 sample rows after excluding plate 14 and vehicle controls |
| A single well can be selected | 377 | Excludes Everolimus and Gemcitabine. Before formulation and profile checks, 178 drugs had known mechanisms of action (MoA), yielding 572 same-MoA cross-plate pairs in 21 classes. |
| One Tahoe target | 141 | 94 genes in the full drug table. The cell line metadata have 99 nonmissing ACH IDs, so the row count does not give the experimental panel size. |
| Preliminary overlap with DepMap | 38 | A sample of primary-dose keys from an earlier release contained 49 valid ACH IDs and the string `NA`. Of these, 38 models had both a Chronos row and a lineage. |
| Primary dose, one target, sample SD ≥ 0.15 in the preliminary panel | 54 | 32 genes before ChEMBL review |
| Matching ChEMBL structure, action and target | 28 formulations, 26 parents | 17 targets before final evidence review, a full key census of the current DE release and response QC |

In the [earlier single-file release](https://huggingface.co/datasets/tahoebio/Tahoe-100M/tree/5e2a6a77449d5f1a68bea56399b7dcf7bda0e74a/metadata), I identified row groups whose concentration range included 0.5. Starting with the first, I sampled every 28th such group in file order. I used only plate, drug, dose and model ID in 225 groups. I will rebuild the actual panel from all 1,026 shards in the pinned release.

Matching the original SMILES alone missed some stereoisomers, so I checked CID structures. I counted the two Almonertinib salts as one drug and the two Irinotecan formulations as one drug. These counts help check the implementation. They do not determine whether the final sample qualifies.

### Evidence for the DE method

The final [Cell article](https://www.sciencedirect.com/science/article/pii/S0092867426010081) describes 47 cell lines and repeats on plates 6 and 14. Its gene set normalization and cluster-level pyDESeq2 analysis and the repeat-plate correlations in the [authors' code](https://github.com/goodarzilab/tahoe100m_analysis/tree/4f4123d9e1ac6a02e2447935ba47b04fc2f061f8) serve different purposes. They do not establish the controls, replicates or shrinkage used in the released Parquet files. At registration, the authors had not answered a [question about these specific files](https://huggingface.co/datasets/tahoebio/Tahoe-100M/discussions/7).

I will look for evidence in the code that produced the files, release documentation or a public reply from the authors. I need to verify three points.

1. The drug and vehicle comparison uses the same cell line, with documented plate matching.
2. The unit of replication used to estimate the log fold change is known.
3. The log₂ coefficient is unshrunk and the reported standard error (SE) belongs to that same estimate.

All three points are unconfirmed at registration. I will record the evidence and decision for each when I freeze the cohort. A column name or numerical agreement with `stat ≈ logFC / lfcSE` is insufficient for the third point. The variance subtraction below depends on it. If the evidence remains insufficient, I will put H1 on hold.

## Cohort and fixed choices

I reviewed metadata, DepMap scores, compound structures and mechanism evidence before registration. I have not calculated condition-level transcriptional responses or the H1 statistic. After registration I will read treatment keys and model IDs to identify the full panel at the primary dose. I will commit the source list, target and formulation decisions, chosen plates and model panel before extracting responses.

| Decision | Fixed choice |
| --- | --- |
| H1 and unit | One profile per drug and model at 0.5 µM. I expect a larger adjusted response Y at larger target dependency X = −Chronos gene effect. |
| Coverage and variation | ≥ 50 cells per arm, ≥ 20 models per drug, complete target scores across the lineage-annotated panel, sample SD ≥ 0.15 (`ddof=1)), ≥ 30 eligible parent compounds. Thirty is the minimum for proceeding. |
| Test | Median within-drug Spearman ρ. One-sided α = 0.05. Enumerate up to 10,000 assignments, otherwise sample 9,999. Initialize NumPy PCG64 separately for the positive control and H1 with seed 20261204. |
| Exploration | One comparison across 0.05, 0.5 and 5.0 µM using common drugs and models. |

### Treatment keys

Parse `sample_metadata.drugname_drugconc` as a safe literal. Require one tuple of treatment name, concentration and unit. Count wells by unique `sample`. Keep the original string and trim only outer whitespace for joins. Only the exact name `DMSO_TF` denotes vehicle. `Trametinib (DMSO_TF solvate)` is a drug.

Normalize `plate1` and `1` to integer 1 and `uM`, `µM` and `μM` to µM. Match the three planned doses within an absolute tolerance of 0.00001. Record normalized key collisions in the drug table, combinations, unknown units and unmatched keys with reasons.

### Repeats and model panel

For each drug and dose, exclude plate 14 and take the lowest-numbered plate with exactly one treatment well. Exclude the treatment if none qualifies. Among `Cell_ID_DepMap` values actually observed for these primary-dose DE keys, accept only `ACH-` followed by six digits.

Read the unnamed first column of `CRISPRGeneEffect.csv` as `ModelID`. Intersect with `Model.csv.ModelID` and require a nonmissing `OncotreeLineage`. Require unique IDs and one lineage per model. Never fill missing IDs from cell line names. Use the same full panel to calculate target SDs and generate permutations.

### Target curation

Keep the name and parent mapping status of every drug for background correction and the positive control. Record inclusion or exclusion reasons for every drug with a Tahoe target.

1. Query PubChem by Tahoe CID for the full InChIKey and stereochemistry. Check connectivity and explicit stereocenters against the Tahoe SMILES. Identify the exact ChEMBL molecule and its `molecule_hierarchy.parent_chembl_id`. Combine salts only when the active component and counterion are clear. Use names to find candidates. Keep ambiguous stereoisomers, mixtures and prodrugs separate unless evidence supports merging them.
2. Read all mechanism records linked to the molecule and its parent. Require one human target of type `SINGLE PROTEIN` with one protein component. Every relevant human action must be `INHIBITOR` or `ANTAGONIST`. Document complexes, other human targets, conflicting actions and unresolved records. Collapse duplicate evidence for one target and retain the record and literature references.
3. Verify that the component's `GENE_SYMBOL` and Tahoe's single target identify the same human gene. Fix the Entrez ID from DepMap's `SYMBOL (Entrez)` header. Document official cross-references for aliases and exclude duplicate or unresolved mappings. Among formulations of the same parent meeting the primary-dose and target criteria, prefer the parent itself, then sort by normalized name. Use that formulation for the exploratory doses too.

### First decision

Resolve acquisition errors first. Record evidence for the SE and the eligible parent count separately. If either requirement fails, skip real-data DE response extraction and report H1 on hold. Keep the SD threshold, allowed actions and 30-parent minimum fixed regardless of preliminary counts.

## Gene set and response measures

### First pass

Use all selected treatments, plates and panel models at the primary dose. Read the treatment keys, `gene_name`, `baseMean`, `log2FoldChange`, `lfcSE`, `n_cells_trt` and `n_cells_ctrl`. A condition is a plate, treatment name, dose and model ID. Count identical condition–gene duplicates across all shards once. Exclude conditions with conflicting inputs or inconsistent cell counts. Apply the minimum cell counts.

- The denominator is the number of remaining distinct conditions, including conditions with a missing row for a given gene. Restrict symbols to those with one Ensembl ID in `gene_metadata`. In at least 95% of conditions, require finite `baseMean ≥ 10`, finite logFC and finite `lfcSE > 0` together.
- Rank genes by the median of all finite `baseMean` values across conditions, breaking ties by symbol. Compute the median from the pooled values for each gene. Do not average shard medians. Fix at most 1,000 genes and put H1 on hold if fewer than 500 qualify.

### Second pass

Apply the same gene list to selected treatments at all three doses and to repeat QC on plates 6 and 14. Recheck duplicates, conflicts and cell counts. Exclude a condition if any fixed gene lacks a finite logFC or positive finite SE. Do not filter expression separately by condition or replace missing values with zero. Report losses at the 95% gene filter and the complete-profile filter separately.

For the same drug, dose and model with one well on each repeat plate, calculate Pearson r between the two logFC vectors. Treat constant vectors as missing. Report the number of valid pairs and their median correlation as descriptive statistics.

### Adjustment for cell counts and background response

Use float64 and a fixed gene order.

1. Compute the raw length `L = sqrt(Σ logFC²)` and the primary length `R = sqrt(max(0, Σ(logFC² − lfcSE²)))`. Subtracting the estimated contribution of error to the sum of squares is an approximation. I do not assume the clipped square root is unbiased. Save L, R and the fraction clipped to zero.
2. Within each drug and dose with at least 20 models, calculate the least-squares residual e from `R ~ 1 + ln(n_cells_trt) + ln(n_cells_ctrl)`. Use the projection residual even with dependent columns. Exclude a drug and dose from the background and test if R is constant or the range of e is ≤ 1e−12.
3. In the same model and dose, exclude all formulations of the focal parent. Average residuals across formulations of each remaining parent before averaging across parents. Count unknown parents by normalized treatment name and include drugs with unknown targets. If at least 20 background drugs remain, set `Y = e − mean background residual`. Report within-drug rank correlations of cell counts with L, R and Y. Because post-treatment cell counts can reflect biology, restrict interpretation to the adjusted association.

## Positive control and H1

### Positive control

Start with primary-dose drugs that pass profile QC and have a known Tahoe `moa-fine`. Retain one formulation per known parent using the same priority rule. For drugs on different plates, compute Pearson r between gene-level logFC vectors for each shared model. Exclude constant vectors and require at least 20 shared models with valid correlations. The pair score is the median across models. H1 target status and the magnitude of R play no role in pair selection.

Subtract the median score for different-MoA pairs from the median for same-MoA pairs. Keep pairs and scores fixed. Shuffle MoA labels **within each plate**, using only drugs in valid pairs. A valid assignment must include same-MoA pairs in at least two classes and at least one different-MoA pair. If the observed assignment fails these criteria, the control is indeterminate.

- Within each plate, the number of distinct assignments is the factorial of the number of drugs divided by the product of the factorials of label frequencies. Multiply across plates. For a total ≤ 10,000, enumerate all assignments including the identity. Otherwise draw 9,999 independent assignments, shuffling without replacement within each plate.
- Record the number of valid assignments m and the number at least as extreme as observed b. Use p = b/m for enumeration and p = (1 + b)/(1 + m) for sampling. Do not replace invalid draws. The control is indeterminate for m < 20 under enumeration, m < 999 under sampling, or a range ≤ 1e−12 across the valid statistics including the observed value.
- Otherwise require a positive difference and p ≤ 0.05. After a failure, check keys, formulations, gene order and plates. Correct only verified processing errors. If the same criteria still fail on rerun, put H1 on hold.

### Observed H1 statistic

For each eligible drug, calculate Spearman ρ on models with X and Y using average ranks for ties. Exclude drugs with n < 20 or constant Y. As a conservative safeguard, also exclude a drug if any value of its target's X occurs at least n times across the full panel. This prevents constant X after permutation.

Fix the drug set before permutation. With at least 30 eligible parents, compute T as the median ρ with equal weight per drug. Report the number of distinct targets too.

### H1 null distribution

Sort model IDs, drugs, genes and lineages lexicographically and plates numerically. Shuffle **entire DepMap rows within each OncotreeLineage**. Share each draw across all drugs. Fix each drug's observed model mask, responses, background and target mapping. Keep singleton lineages in place.

The test assumes exchangeable dependency labels within lineage. Cell lines from a shared well do not count as independent treatment replicates.

Let N be the product of the factorials of lineage sizes. For N ≤ 10,000 enumerate all permutations including the identity. Otherwise sample 9,999 independent permutations. With b values at least as large as observed, use p = b/N for enumeration and p = (1 + b)/10,000 for sampling. Both permutation tests count absolute differences ≤ 1e−12 as ties for the upper tail.

H1 is indeterminate if N < 20 or the range of the null statistics including the observed value is ≤ 1e−12. Otherwise support H1 only when T > 0 and p ≤ 0.05. Report the direction of T and the p-value in all other evaluable cases. The 2.5th and 97.5th percentiles of the null distribution describe the null reference range. They do not estimate a confidence interval for the effect.

### Exploratory dose comparison

Only if H1 can be evaluated, compute Y at 0.05, 0.5 and 5.0 µM using the same procedure. For each primary drug, restrict the analysis to models shared across all three doses and recompute ρ at each dose. Keep drugs with at least 20 common models and all three correlations defined. Report medians for the same drug set and individual trajectories. If the set is empty, report counts and reasons for exclusion only. Do not add another hypothesis test.

## Reporting and changes

Report analysis versions, exclusions by step, model, drug and target counts, and the decision in the README and tables. If the test runs, show the drug-level correlations and null distribution of T in the first figure. Plot X against Y for the drug with the most eligible models in the second figure, breaking ties by treatment name. Include nonsignificant results.

If the design criteria fail, report the first stopping point and leave uncomputed statistics missing. Treat missing files, checksum errors and failed tests or reproduction checks as execution errors.

For any change after registration, append the date, old and new criteria, rationale and results seen by that point.
