# Analysis code

I run the pipeline from the [repository root](../README.md#reproduce-the-results). The numbered scripts follow the [preregistered analysis](../PREREGISTRATION.en.md). The exploratory analysis starts from the frozen cohort and writes to its own directory.

## Preregistered analysis

| Command | Entry point | What it does |
| --- | --- | --- |
| `make manifest` | [01_manifest.py](01_manifest.py) | Pin release identifiers, file sizes and checksums. |
| `make targets` | [02_targets.py](02_targets.py) | Choose [wells](plates.py), intersect [model IDs](panel.py), check [Chronos variation](dependency.py) and resolve [structures](compound_identity.py) and [mechanisms](mechanisms.py). |
| `make gate` | [cohort_gate.py](cohort_gate.py) | Check the parent count and evidence for the DE method before reading responses. |
| `make profiles` | [03_profiles.py](03_profiles.py) | Project [DE shards](profile_shards.py), fix [genes and profiles](profiles.py) and adjust [response magnitudes](responses.py). |
| `make controls` | [04_controls.py](04_controls.py) | Compare [cross-plate drug pairs](controls.py) by mechanism of action. |
| `make h1` | [05_hypothesis.py](05_hypothesis.py) | Test the [median within-drug correlation](hypothesis.py) with [stratified permutations](permutations.py). |
| `make report` | [06_report.py](06_report.py) | Write the decision and render the reports and figures available for that decision. |

`make report` runs the stages from `gate` onward. A hold propagates downstream and leaves uncomputed statistics missing. The [decision table](../results/tables/h1.tsv) records the first unmet criterion. Acquisition and checksum errors stop execution.

## Exploratory analysis

1. [explore.py](explore.py) extracts the [six input tables](../results/exploratory/inputs) at 0.5 µM. The additional repeat wells enter only the repeatability check.
2. [associations.py](associations.py) reconstructs within-drug correlations and the positive control. [repeatability.py](repeatability.py) compares profiles and ranks across plates. [sensitivity.py](sensitivity.py) varies the adjustments, target weights and lineage composition.
3. [resampling.py](resampling.py) resamples targets and cell lines and simulates conditional power. [portfolio.py](portfolio.py) and [exploratory_figure.py](exploratory_figure.py) read the saved tables to render the [reports](../results/exploratory/README.md) and figures.

## Verification

[reproduce.py](reproduce.py) checks the original protocols, configuration and input tables against the commits that fixed them. It reruns the analysis in a temporary directory. Table comparisons match keys and missing values exactly and allow an absolute difference of 10⁻⁸ in numeric fields listed in `FLOAT_FIELDS`. The gene list and both reports must match byte for byte. Figures must match in dimensions, color mode, metadata and decoded pixels.

For the permutation histogram, I round the plotted values and bin edges to 12 decimal places. This keeps tied ranks in the same bin across platforms. The stored statistics and permutation tests retain their original precision.

`make reproduce` uses the committed input tables. [Rebuilding from the release files](../results/exploratory/README.md#reproduction) also checks the extraction step. The [tests](../tests) exercise the full decision path on synthetic data, including the branches the frozen cohort never reached.
