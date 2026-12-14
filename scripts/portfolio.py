from collections import Counter
from pathlib import Path

from inputs import Row, index_rows, read_tsv, temporary_path


def number(value: str | float, decimals: int = 3) -> str:
    return f"{float(value):.{decimals}f}".replace("-", "−")


def interval(row: Row) -> str:
    return f"{number(row['q025'])} to {number(row['q975'])}"


def coverage(
    folder: Path, conditions: list[Row], labels: dict[str, Row], panel: list[Row]
) -> tuple[str, str]:
    """Account for each treatment and model once, including missing combinations."""
    absent = read_tsv(folder / "missing_conditions.tsv")
    pairs = index_rows(conditions + absent, "drug", "model")
    drugs = {d for d, _ in pairs}
    models = index_rows(panel, "model_id")
    if pairs.keys() != {(d, m) for d in drugs for m in models}:
        raise ValueError("Condition keys do not cover the fixed panel")
    targets = {d for d, row in labels.items() if row["decision"] == "eligible"}
    counts = Counter(r["drug"] for r in conditions if r["decision"] == "complete")
    rows = [
        r
        for r in read_tsv(folder / "cell_count_correlations.tsv")
        if r["cell_count"] == "trt" and r["response"] == "adjusted_L"
    ]
    adjusted = {d: int(r["n_models"]) for d, r in index_rows(rows, "drug").items()}
    if adjusted.keys() != counts.keys() or any(not 0 <= n <= counts[d] for d, n in adjusted.items()):
        raise ValueError("Inconsistent model counts before and after adjustment")

    def row(title, group):
        total = len(group) * len(panel)
        missing = sum(r["drug"] in group for r in absent)
        low = sum(r["drug"] in group and r["decision"] == "low_cell_counts" for r in conditions)
        complete = sum(counts[d] for d in group)
        fitted = sum(adjusted.get(d, 0) for d in group)
        if missing + low + complete != total:
            raise ValueError(f"Condition counts do not add up: {title}")
        return f"| {title} | {total:,} | {missing:,} | {low:,} | {complete:,} | {fitted:,} |"

    rows = [
        row(f"All {len(drugs)} treatments", drugs),
        row(f"{len(targets)} eligible parent{'s' if len(targets) != 1 else ''}", targets),
    ]
    short = [f"{d} ({counts[d]})" for d in sorted(drugs) if counts[d] < 20]
    return "\n".join(rows), ", ".join(short)


def report(folder: Path, h1: Row, flow: str, drugs: list[Row], panel: list[Row]) -> str:
    """Write the exploratory report and return the project overview from the same tables."""
    summary = index_rows(read_tsv(folder / "summary.tsv"), "metric")
    main = summary["L"]
    (control,) = read_tsv(folder / "positive_control.tsv")
    (genes,) = read_tsv(folder / "gene_qc.tsv")
    (responses,) = read_tsv(folder / "response_qc.tsv")
    repeats = index_rows(read_tsv(folder / "repeat_qc.tsv"), "scope")
    same, restricted, tested = (repeats[k] for k in ("all", "without_plate_13", "tested"))
    uncertainty = index_rows(read_tsv(folder / "uncertainty.tsv"), "metric", "unit")
    adjustments = index_rows(read_tsv(folder / "adjustments.tsv"), "metric", "method")
    influence = index_rows(read_tsv(folder / "influence.tsv"), "metric", "scope", "level")
    breakdown = index_rows(read_tsv(folder / "control_breakdown.tsv"), "scope", "level")
    power = read_tsv(folder / "power.tsv")
    rates = {float(r["beta"]): float(r["rate"]) for r in power}
    labels = index_rows(drugs, "drug")
    conditions = read_tsv(folder / "inputs/conditions.tsv")
    de = index_rows(read_tsv("config/de_methods.tsv"), "criterion")
    sample_rows, too_few = coverage(folder, conditions, labels, panel)
    n_lineages = len({r["lineage"] for r in panel})
    n_genes = int(genes["selected"])
    de_files = [
        r for r in read_tsv("config/sources.tsv") if "pseudobulk_differential_expression" in r["path"]
    ]
    n_files = len(de_files)
    de_bytes = sum(int(r["bytes"]) for r in de_files)
    base = influence["L", "drug_weighted", "all"]
    rho = {
        m: {r["drug"]: float(r["rho"]) for r in read_tsv(folder / f"drug_rho_{m}.tsv") if r["rho"]}
        for m in ("L", "R")
    }
    egfr = {d: r for d, r in rho["L"].items() if labels[d]["tahoe_targets"] == "EGFR"}
    first = min(egfr, key=lambda drug: egfr[drug])
    last = max(egfr, key=lambda drug: egfr[drug])
    ctrl = breakdown["all", "all"]
    dna = breakdown["moa", "DNA synthesis/repair inhibitor"]
    omit_dna = breakdown["without_moa", "DNA synthesis/repair inhibitor"]
    omit_13 = breakdown["without_plate", "13"]
    omitted = {k: r for (m, group, k), r in influence.items() if m == "L" and group == "without_lineage"}
    low = min(omitted, key=lambda k: float(omitted[k]["median_rho"]))
    high = max(omitted, key=lambda k: float(omitted[k]["median_rho"]))
    raw, full = adjustments["L", "raw"], adjustments["L", "full"]
    source = de["unshrunk_coefficient_and_se"]["source"]

    text = f"""# Drug target dependency and response in Tahoe-100M

[![CI](https://github.com/jam-sudo/tahoe-target-dependency/actions/workflows/ci.yml/badge.svg?branch=master)](https://github.com/jam-sudo/tahoe-target-dependency/actions/workflows/ci.yml) · [Preregistration](PREREGISTRATION.en.md) · [Exploratory analysis](results/exploratory/README.md) · [Reproduce the results](#reproduce-the-results)

**At the same dose of the same drug, do cancer cell lines that depend more on its target show a larger transcriptional response?**

I matched [Tahoe-100M](https://huggingface.co/datasets/tahoebio/Tahoe-100M) drug profiles to [DepMap](https://doi.org/10.25452/figshare.plus.27993248.v1) dependency scores. In [ALIVE](https://jam-sudo.github.io/#alive), I asked when I could trust a predicted CRISPRi response. Here I checked how strongly response size tracked cell count and whether the same treatment gave similar profiles on different plates.

- **[H1 · On hold.](results/tables/h1.tsv)** I preregistered a minimum of {h1["minimum_parents"]} parent compounds. Only {h1["cohort_parents"]} qualified. I also couldn't verify that the published log₂ fold changes were unshrunk estimates with matching standard errors. I stopped at cohort selection, so the test statistic and p-value are blank.
- **Exploratory analysis · 0.5 µM.** I found little evidence of a consistent positive association. Across {main["drugs"]} drugs, {main["targets"]} targets and {base["models"]} cell lines, the median within-drug Spearman correlation was **ρ = {number(main["median_rho"])}** (one-sided permutation **p = {number(main["one_sided_p"])}**).

![Drug-level correlations, the permutation distribution and the sensitivity of the median to resampling](results/exploratory/association.png)

*Each row compares two ways of measuring response size. I used the length of the log₂ fold-change vector (L) as my main exploratory measure and adjusted for standard errors in a sensitivity analysis (R). The right panels show the permutation null and the effect of resampling targets and cell lines.*

## What the measurements could tell me

| Check | What I found |
| --- | --- |
| [Cell counts](results/exploratory/README.md#cell-counts-and-sample-composition) | After I adjusted for cell counts and responses to other drugs, the median correlation of response size with treated cell count shifted from {number(raw["median_trt_rho"])} to {number(full["median_trt_rho"])}. The correlation with target dependency shifted from {number(raw["median_rho"])} to {number(full["median_rho"])}. |
| [Repeat wells](results/exploratory/README.md#repeat-wells) | Across {same["drugs"]} repeated treatments, cell lines tended to keep their rank by count-adjusted response size (median ρ = {number(same["median_rho_residual"])}). Gene expression patterns showed little agreement across plates (median r = {number(same["median_pearson"])}). |
| [Positive control](results/exploratory/README.md#positive-control) | Drugs with the same mechanism had a median profile correlation of {number(ctrl["same_median"])}, compared with {number(ctrl["other_median"])} for different mechanisms. The control failed (one-sided p = {number(control["p"])}). |
| [Sampling uncertainty](results/exploratory/uncertainty.tsv) | When I resampled targets and cell lines together, the middle 95% of the {int(uncertainty["L", "crossed"]["valid"]):,} estimates ranged from {interval(uncertainty["L", "crossed"])}. |

Even among the {len(egfr)} drugs targeting *EGFR*, ρ ranged from {number(egfr[first])} for {first} to {number(egfr[last])} for {last}. Giving each target equal weight moved the overall median to {number(influence["L", "target_weighted", "all"]["median_rho"])}.

Only {tested["drugs"]} of the {main["drugs"]} drugs in the dependency analysis had repeat wells. With so few repeats and a failed positive control, I can't distinguish a weak association from a signal obscured by measurement noise. I'd prioritize independent wells at the same dose before drawing conclusions about target biology.

## How I made the comparison

In [my CRISPRi analysis](https://github.com/jam-sudo/perturbseq-de-depmap), I compared knockdowns within one cell line. Here I held the drug fixed and compared cell lines.

1. **Match cell lines.** I scanned {n_files:,} differential expression files with DuckDB and matched {len(panel)} models across {n_lineages} lineages to DepMap 24Q4 by model ID.
2. **Resolve drug targets.** I checked structures and salt forms against PubChem and ChEMBL 37. I kept inhibitors and antagonists with one matching human protein target and counted each parent compound once.
3. **Compare ranks.** I used negative Chronos gene effect as dependency and measured expression changes over {n_genes:,} fixed genes. For each drug, I ranked cell lines by dependency and adjusted response. I tested the median correlation by shuffling whole DepMap rows within lineage, sharing each shuffle across drugs.

<details>
<summary>How I went from {len(drugs)} treatment names to {int(main["drug_models"]):,} drug–cell line observations</summary>

| Selection step | Count |
| --- | ---: |
{flow}
| Drugs with enough usable profiles for exploration | {main["drugs"]} |
| Drug–cell line observations | {int(main["drug_models"]):,} |

[Drug decisions](config/drug_targets.tsv) · [Target evidence](results/tables/mechanism_evidence.tsv) · [Cell lines](config/panel.tsv) · [Exclusions](results/exploratory/README.md#sample-selection) · [Release team clarification]({source})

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
"""

    def association_row(m, title):
        r = summary[m]
        positive = sum(x > 0 for x in rho[m].values())
        return (
            f"| {title} | {positive}/{r['drugs']} | {number(r['median_rho'], 4)} | "
            f"{int(r['exceedances']):,} | {number(r['one_sided_p'], 4)} |"
        )

    def repeat_row(r, label):
        return (
            f"| {label} | {r['drugs']} | {r['comparisons']} | {r['valid_pairs']} | "
            f"{number(r['median_pearson'])} | {number(r['median_excess'])} | "
            f"{number(r['median_rho_L'])} | {number(r['median_rho_residual'])} |"
        )

    def adjustment_row(key, label):
        a, b = (adjustments[m, key] for m in ("L", "R"))
        return (
            f"| {label} | {number(a['median_rho'])} | {number(b['median_rho'])} | "
            f"{number(a['median_trt_rho'])} | {number(b['median_trt_rho'])} |"
        )

    def interval_row(key, label):
        return f"| {label} | {interval(uncertainty['L', key])} | {interval(uncertainty['R', key])} |"

    def span(group, field="difference"):
        values = [float(r[field]) for r in group if r[field]]
        return f"{number(min(values))} to {number(max(values))}"

    differences = [r for (k, _), r in breakdown.items() if k == "plate_pair"]
    target_drops = [r for (m, k, _), r in influence.items() if m == "L" and k == "without_target"]
    n_treatment = sum(r["drug"] == "Encorafenib" and int(r["trt"]) < 50 for r in conditions)
    pairs = read_tsv(folder / "inputs/control_pairs.tsv")
    control_drugs = {r[k] for r in pairs for k in ("drug_a", "drug_b")}
    repeat_rows = read_tsv(folder / "repeat_plates.tsv")
    tested_plates = sorted(
        {int(r[k]) for r in repeat_rows if r["drug"] in rho["L"] for k in ("plate_a", "plate_b")}
    )
    n_repeats = len(read_tsv(folder / "inputs/repeat_pairs.tsv"))
    n_13 = int(same["comparisons"]) - int(restricted["comparisons"])
    n_qualify = int(genes["selected"]) + int(genes["above_cap"])
    points = read_tsv(folder / "points_L.tsv")
    n_models = Counter(r["drug"] for r in points)
    nonzero = sum(float(r["difference"]) > 0 for r in differences)
    model_excluded = {r["model_id"] for r in panel} - {r["model"] for r in points}
    power_rows = "\n".join(
        f"| {float(r['beta']):.2f} | {number(r['median_rho'])} | {int(r['detected']):,} | "
        f"{float(r['rate']):.2%} | {float(r['mc_low']):.1%} to {float(r['mc_high']):.1%} |"
        for r in power
    )
    detail = f"""# Target dependency and response at 0.5 µM

[Project overview](../../README.md) · [Exploratory protocol](METHOD.en.md) · [Follow-up plan](FOLLOWUP.en.md) · [Preregistered decision](../tables/h1.tsv)

I stopped the preregistered analysis at cohort selection. I ran neither the confirmatory test nor the three-dose comparison. For this **separate exploratory analysis**, I relaxed two requirements at 0.5 µM only. I allowed fewer than {h1["minimum_parents"]} parent compounds and used the released differential expression estimates despite uncertainty about coefficient shrinkage.

I chose response magnitude **L** because its formula does not use the reported standard errors. I retained the preregistered **R** as a sensitivity analysis. The median within-drug correlation was {number(main["median_rho"], 4)} for L and {number(summary["R"]["median_rho"], 4)} for R. The positive control failed. After seeing these results, I planned the repeatability, adjustment, resampling and power checks below.

## Sample selection

I paired each primary treatment with all {len(panel)} cell lines in the fixed panel. I counted missing combinations separately from observations with fewer than 50 treated or control cells. The second row restricts the first to one formulation per eligible parent compound.

| Sample | Possible | Missing | Too few cells | Complete profiles | Adjusted L |
| --- | ---: | ---: | ---: | ---: | ---: |
{sample_rows}

- **Genes.** I found {n_qualify:,} genes with a finite `baseMean` ≥ 10, a finite log₂ fold change and a positive finite standard error in at least 95% of {int(genes["primary_conditions"]):,} conditions. I kept the {n_genes:,} genes with the highest median expression.
- **Treatments.** I required 20 cell lines per regression. The treatments below that threshold were {too_few}, with usable cell line counts in parentheses. For Encorafenib, the one eligible parent I lost at this step, all {n_treatment} observed cell lines had fewer than 50 treated cells.
- **Final sample.** I retained {int(main["drug_models"]):,} observations across {main["drugs"]} drugs, {main["targets"]} targets and {base["models"]} cell lines. No observations for {", ".join(sorted(model_excluded))} passed the cell count threshold.

[Missing combinations](missing_conditions.tsv) · [Counts and exclusion reasons](inputs/conditions.tsv) · [Gene order](inputs/genes.tsv) · [Gene selection](gene_qc.tsv) · [Response QC](response_qc.tsv) · [Dependencies](inputs/dependencies.tsv)

## Within-drug associations

I defined dependency as **X = −Chronos gene effect**. For each drug, I calculated Spearman ρ between X and the adjusted response across {min(n_models.values())} to {max(n_models.values())} cell lines. A positive ρ means that cell lines more dependent on the target tended to show larger responses. I gave each drug equal weight in the median.

| Response | Positive ρ | Median ρ | Permutations ≥ observed | One-sided p |
| --- | ---: | ---: | ---: | ---: |
{association_row("L", "L · primary exploration")}
{association_row("R", "R · sensitivity")}

For gene *g*, I used the published log₂ fold change *b* and standard error *s*.

$$
L = \\sqrt{{\\sum_g b_g^2}}, \\qquad R = \\sqrt{{\\max(0, \\sum_g b_g^2 - \\sum_g s_g^2)}}
$$

The correction set R to zero in {responses["clipped"]} of {int(responses["complete_conditions"]):,} complete profiles. For each drug, I regressed L and R separately on the natural logs of the treated and control cell counts. I then subtracted the cell line's mean residual across other parent compounds. I excluded every formulation of the focal parent and averaged the formulations of each remaining parent first. I required at least 20 models per regression and 20 other parents per background estimate.

I shuffled whole DepMap rows within {n_lineages} lineages across the {len(panel)}-model panel {int(main["permutations"]):,} times. I used the same shuffle for all drugs in a draw, kept each drug's observed cell lines fixed and recomputed their ranks. I added one to both the upper-tail count and the number of permutations when calculating the one-sided p-value.

[Summary](summary.tsv) · [L observations](points_L.tsv) · [R observations](points_R.tsv) · [L correlations](drug_rho_L.tsv) · [R correlations](drug_rho_R.tsv) · [L null](null_L.tsv) · [R null](null_R.tsv)

## Repeat wells

The registered plate pair, 6 and 14, had no repeats at 0.5 µM. For this follow-up I matched each primary well to every other plate with exactly one well of the same formulation at that dose. I used the extra wells only for this check. Of {n_repeats} possible cell line comparisons, {n_repeats - int(same["matched_pairs"])} fell below the cell count threshold on at least one plate.

![Profile correlations against other drugs on the same comparison plate, and repeatability of response ranks before and after cell count adjustment](repeats.png)

| Sample | Treatments | Plate pairs | Valid matches | Profile r | Paired Δr | Raw L ρ | Adjusted L ρ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
{repeat_row(same, "All repeats")}
{repeat_row(restricted, "Without plate 13")}
{repeat_row(tested, "Dependency analysis")}

**Profile agreement.** I compared the two log₂ fold-change vectors for the same cell line using Pearson r. As a baseline, I compared the primary vector with other parent compounds on the second plate, taking the median within each parent first. I subtracted this baseline within each cell line before taking the median Δr. The median difference was positive for {same["positive_excess"]} of {same["drugs"]} treatments.

**Response ranks.** I compared the ranks of L across shared cell lines, then repeated the comparison after adjusting for cell counts separately on each plate. Subtracting a common background could induce correlation, so I left it out. I required 20 shared cell lines per comparison and took medians first across plate pairs for each treatment, then across treatments.

Plate 13 appeared in {n_13} of {same["comparisons"]} comparisons. All {tested["drugs"]} repeat comparisons for drugs in the dependency analysis involved plates {" and ".join(map(str, tested_plates))}. Removing plate 13 left only {restricted["drugs"]} other treatments.

[Huang's repeat-label analysis](https://arxiv.org/pdf/2611.01604#page=6) also reported low agreement for plate 13. That analysis ranked repeat wells using expression averaged across cell lines. I compared same-drug and other-drug profiles within each cell line. My comparison cannot establish a labeling error or estimate repeatability for the entire screen.

[Cell line matches and exclusions](inputs/repeat_pairs.tsv) · [Plate pairs](repeat_plates.tsv) · [Treatments](repeat_drugs.tsv) · [Repeat summary](repeat_qc.tsv)

## Positive control

I expected drugs with the same annotated mechanism to have more similar expression profiles. I used all eligible mechanism labels in Tahoe, including drugs outside the target analysis. I compared {len(pairs):,} cross-plate pairs spanning {len(control_drugs)} drugs. Each pair's score was the median Pearson r across at least 20 shared cell lines.

The same-mechanism pairs covered {control["same_classes"]} classes. Median similarity was {number(ctrl["same_median"], 4)} for the same mechanism and {number(ctrl["other_median"], 4)} for different mechanisms. I shuffled mechanism labels within plates {int(control["valid"]):,} times (one-sided p = {number(control["p"], 4)}).

| Pairs included | Same mechanism | Different mechanisms | Difference in medians |
| --- | ---: | ---: | ---: |
| All | {int(ctrl["same_pairs"]):,} | {int(ctrl["other_pairs"]):,} | {number(ctrl["difference"], 4)} |
| Excluding DNA synthesis or repair inhibitors | {int(omit_dna["same_pairs"]):,} | {int(omit_dna["other_pairs"]):,} | {number(omit_dna["difference"], 4)} |
| Excluding plate 13 | {int(omit_13["same_pairs"]):,} | {int(omit_13["other_pairs"]):,} | {number(omit_13["difference"], 4)} |

DNA synthesis or repair inhibitors accounted for {dna["same_pairs"]} of {ctrl["same_pairs"]} same-mechanism pairs ({int(dna["same_pairs"]) / int(ctrl["same_pairs"]):.1%}). The difference stayed near zero when I removed them. It was positive for {nonzero} of {len(differences)} plate combinations. Leaving out one plate at a time gave differences ranging from {span(r for (k, _), r in breakdown.items() if k == "without_plate")}. I could not attribute the failure to a single class or plate. Since pairs share drugs, I treated this breakdown as descriptive.

[Control result](positive_control.tsv) · [Pair scores](inputs/control_pairs.tsv) · [Results by mechanism and plate](control_breakdown.tsv)

## Cell counts and sample composition

The number of cells recovered after treatment can itself reflect a drug response. I varied the adjustment while keeping the same {main["drug_models"]} observations. Each entry is the median of the within-drug Spearman correlations.

| Adjustment | Dependency × L | Dependency × R | Treated cells × L | Treated cells × R |
| --- | ---: | ---: | ---: | ---: |
{adjustment_row("raw", "None")}
{adjustment_row("counts", "Both cell counts")}
{adjustment_row("control_background", "Control count and background")}
{adjustment_row("full", "Both counts and background")}

The median association between dependency and L changed sign after adjustment. It remained small when I left out the treated cell count. Removing a linear trend in log counts can leave a rank correlation with cell count.

When I excluded all {len(egfr)} drugs targeting *EGFR*, the median ρ for L was {number(influence["L", "without_target", "EGFR"]["median_rho"])}. Leaving out one target at a time gave values from {span(target_drops, "median_rho")}. When I dropped one lineage and refit both adjustments, the lowest value was {number(omitted[low]["median_rho"])} without {low} and the highest was {number(omitted[high]["median_rho"])} without {high}.

| Resampling unit | Middle 95% for L | Middle 95% for R |
| --- | ---: | ---: |
{interval_row("targets", "Targets")}
{interval_row("models", "Cell lines within lineage")}
{interval_row("crossed", "Targets and cell lines")}

I held the fitted responses fixed for {int(uncertainty["L", "crossed"]["attempted"]):,} bootstrap draws. I sampled drugs targeting the same gene together and shared the cell line draws across drugs. These ranges describe sensitivity to the observed sample composition. They exclude variation between independent wells and uncertainty in gene selection.

[Adjustment summary](adjustments.tsv) · [Drug estimates](adjustment_drugs.tsv) · [Cell count correlations](cell_count_correlations.tsv) · [Influence by target and lineage](influence.tsv) · [Bootstrap estimates](uncertainty.tsv)

## Simulated power

![Median correlations after leaving out each lineage and simulated detection rates across effect sizes](sensitivity.png)

I asked how often I could detect a signal of a given size in this sample. I shuffled dependency rows within lineage. Within each drug's observed cell lines, I centered dependency by lineage and standardized it. I added β times that standardized value to the standardized adjusted L. I used the same β for every drug. At β = 0.10, each standard deviation of within-lineage dependency added 0.10 standard deviations of response. I detected that signal in {rates[0.10]:.2%} of simulations.

| β | Median simulated ρ | Detections | Detection rate | 95% Monte Carlo interval |
| ---: | ---: | ---: | ---: | ---: |
{power_rows}

At each β I simulated {int(power[0]["simulations"]):,} datasets and tested each against {int(power[0]["permutations"]):,} within-lineage permutations. I counted a detection when the median ρ was positive and the one-sided p-value was ≤ 0.05. The rate at β = 0 estimates false positives. The Wilson intervals describe simulation error conditional on the shared permutation set. Power may differ if only a subset of targets has an effect. The simulation starts after adjustment and excludes the probability of passing cohort selection or the positive control.

[Detection rates](power.tsv) · [Simulated statistics and tail counts](power_draws.tsv)

## Interpretation

The [release team]({source}) pooled two DMSO wells per cell line and plate. They drew three multinomial pseudoreplicates per arm from pooled counts. The reported standard errors therefore reflect resampling of observed counts. They do not estimate variation across independent wells. The team described dispersion shrinkage but did not specify whether the published coefficients were unshrunk or whether the standard errors matched those coefficients.

Several cell lines shared each well, a drug can act on multiple targets, and treatment can change which cells remain. I cannot infer a causal target effect or drug sensitivity from this analysis.

[Zhang et al.](https://doi.org/10.1016/j.cell.2026.08.035) characterized transcriptional responses to drugs in Tahoe-100M. [Shen](https://doi.org/10.21203/rs.3.rs-10448056/v2) examined how responses vary across cell lines. [FORGE](https://doi.org/10.1038/s41467-026-73977-2) modeled target dependency and drug sensitivity (IC₅₀). I compared dependency with the magnitude of transcriptional change across cell lines exposed to the same drug.

## Reproduction

Run these commands from the [repository root](../../README.md#reproduce-the-results) after installing the locked environment.

| Command | Inputs and outputs |
| --- | --- |
| `make reproduce` | Verify the frozen cohort and [input tables](inputs). Recompute both analyses, resampling, simulations, figures and reports in a temporary directory and compare them with the committed files. |
| `make reproduce-full` | Start with the frozen cohort and regenerate the exploratory inputs from Tahoe and DepMap before running the same checks. With no key cache, this reads {de_bytes / 1e9:.1f} GB of differential expression files. |
| `make explore` | Extract exploratory inputs and update the saved results, figures and reports. |
| `make report` | Recompute the preregistered decision and refresh both reports and figures from the saved exploratory tables. |

To rebuild the cohort, run `make manifest` and then `make targets`. The chemical curation step requires the archived responses or matching versions of the ChEMBL 37 and PubChem records. The [source manifest](../../config/sources.tsv) and [chemistry manifest](../../config/chemistry_sources.tsv) record versions and checksums.

[Model matching](../../scripts/panel.py) · [Response adjustment](../../scripts/responses.py) · [Permutation test](../../scripts/hypothesis.py) · [Repeats](../../scripts/repeatability.py) · [Resampling and power](../../scripts/resampling.py) · [Verification](../../scripts/reproduce.py)

## Data sources and terms

- **Tahoe-100M.** I used the [pinned metadata and pseudobulk differential expression release](https://huggingface.co/datasets/tahoebio/Tahoe-100M/tree/349e2a55f5538a3e73b32a06c6bdd8e9e87011e8/metadata) under [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/). I summarized profiles and counts by treatment and model. The [DE evidence table](../../config/de_methods.tsv) records the source and date of each clarification.
- **Broad DepMap (2024).** [DepMap 24Q4 Public, version 1](https://doi.org/10.25452/figshare.plus.27993248.v1) is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). I subset the model and gene effect tables and reversed the sign of Chronos scores.
- **ChEMBL 37.** I mapped formulations to parents and summarized target and mechanism records from [ChEMBL](https://www.ebi.ac.uk/chembl/). ChEMBL data and my adaptations of those records are available under [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). [Record-level references](../tables/mechanism_evidence.tsv)
- **PubChem and DailyMed.** I checked structures through [PubChem PUG REST](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest) and recorded the specific [DailyMed labeling references](../../config/mechanism_references.tsv) used in curation.
"""
    with temporary_path(folder) as temp:
        temp.write_text(detail, encoding="utf-8")
        temp.replace(folder / "README.md")
    return text
