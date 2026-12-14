from pathlib import Path
from tempfile import TemporaryDirectory

from cohort_gate import METHOD_NOTES
from inputs import Row, read_tsv, temporary_path

FIGURES = ("hypothesis.png", "example.png")


def draw_figures(tables: Path, points: list[Row], folder: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    rho = [float(r["rho"]) for r in read_tsv(tables / "drug_rho.tsv") if r["decision"] == "eligible"]
    null = [float(r["T"]) for r in read_tsv(tables / "h1_null.tsv")]
    (h1,) = read_tsv(tables / "h1.tsv")
    fig, ax = plt.subplots(1, 2, figsize=(8.8, 3.7), layout="constrained")
    for panel, values, xlabel, ylabel in zip(
        ax,
        (rho, null),
        ("Within-drug Spearman ρ", "Permuted median ρ"),
        ("Parent compounds", "Permutations"),
        strict=True,
    ):
        panel.hist(values, bins=30, range=(-1.000001, 1.000001), color="#357583")
        panel.axvline(float(h1["T"]), ls="--", color="#9d411d", label=f"Observed T = {float(h1['T']):.3f}")
        panel.set(xlabel=xlabel, ylabel=ylabel)
    fig.legend(*ax[0].get_legend_handles_labels(), loc="outside upper center", frameon=False)
    fig.savefig(folder / FIGURES[0], dpi=160, metadata={"Software": None})
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(5.6, 4.3), layout="constrained")
    ax.scatter([float(r["X"]) for r in points], [float(r["Y"]) for r in points], color="#357583")
    ax.set(
        title=f"{points[0]['drug']} · {len(points)} models",
        xlabel="Target dependency (−Chronos gene effect)",
        ylabel="Adjusted transcriptomic response (Y)",
    )
    fig.savefig(folder / FIGURES[1], dpi=160, metadata={"Software": None})
    plt.close(fig)


def cohort_flow(drugs: list[Row], h1: Row) -> str:
    plates = {
        r["drug"]
        for r in read_tsv("config/plates.tsv")
        if float(r["dose_um"]) == 0.5 and r["decision"] == "selected"
    }
    single = [
        r for r in drugs if r["drug"] in plates and r["tahoe_targets"] and "," not in r["tahoe_targets"]
    ]
    forms = [r for r in drugs if r["decision"] in {"eligible", "duplicate_parent"}]
    steps = [
        ("Treatment names", len(drugs)),
        ("One primary well at 0.5 µM", len(plates)),
        ("One annotated Tahoe target", len(single)),
    ]
    if single and "variation_decision" in single[0]:
        steps.append(
            (
                "Complete Chronos scores with sample SD ≥ 0.15",
                sum(r["variation_decision"] == "eligible" for r in single),
            )
        )
    steps += [
        ("Formulations with a matching target and mechanism", len(forms)),
        ("Distinct parent compounds", int(h1["cohort_parents"])),
    ]
    return "\n".join(f"| {name} | {n} |" for name, n in steps)


def decision_text(h1: Row, control: Row) -> str:
    if h1["status"] in {"supported", "not_supported"}:
        label = h1["status"].replace("_", " ")
        return (
            f"**H1 {label}.** Across {h1['tested_parents']} parent compounds, the median within-drug "
            f"Spearman ρ was {float(h1['T']):.4g} (one-sided within-lineage permutation p = {float(h1['p']):.4g}). "
            f"The positive control gave a median difference of {float(control['difference']):.4g} "
            f"(one-sided p = {float(control['p']):.4g})."
        )
    if h1["status"] != "hold":
        raise ValueError(f"Unknown H1 status: {h1['status']}")
    stages = {
        "cohort": "cohort selection",
        "profiles": "profile quality control",
        "positive_control": "the positive control",
        "h1": "the hypothesis test",
    }
    reasons = {
        "insufficient_parents": f"Only {h1['cohort_parents']} parent compounds met the criteria. I required {h1['minimum_parents']}.",
        "unconfirmed_de_method": "I could not verify all the required details of the differential expression analysis.",
        "insufficient_genes": "Fewer than 500 genes met the criteria.",
        "insufficient_moa_pairs": "Too few mechanisms or drug pairs qualified for the positive control.",
        "failed_positive_control": "The positive control failed its prespecified test.",
        "insufficient_usable_parents": "Too few parent compounds had usable dependency and response ranks.",
        "insufficient_permutations": "Too few permutations were valid.",
        "constant_null": "The null statistic was constant.",
    }
    stage = stages[h1["first_unmet_stage"]]
    details = [f"**H1 on hold.** I stopped at {stage}."]
    details.extend(reasons[k] for k in sorted(h1["reason"].split("|")))
    details.extend(METHOD_NOTES[k] for k in h1["unconfirmed_methods"].split("|") if k)
    if h1["first_unmet_stage"] == "cohort":
        details.append(
            "I skipped profile extraction, the positive control, H1 and the dose comparison. T and p are missing."
        )
    return " ".join(details)


def dose_report(tables: Path) -> str:
    summaries = read_tsv(tables / "dose_summary.tsv")
    if summaries and summaries[0]["status"] == "computed":
        values = ", ".join(f"{float(r['median_rho']):.4g} at {r['dose_um']} µM" for r in summaries)
        result = f"Across the {summaries[0]['common_drugs']} drugs common to all three doses, the median ρ was {values}."
    else:
        result = "No drug had 20 shared models and a defined ρ at all three doses."
    return f"""{result} [Dose comparison](results/tables/dose.tsv)

![Within-drug correlations and permutation distribution](results/figures/hypothesis.png)

![Target dependency and adjusted response for the drug with the most models](results/figures/example.png)

"""


def build_report() -> None:
    tables = Path("results/tables")
    (h1,) = read_tsv(tables / "h1.tsv")
    (control,) = read_tsv(tables / "positive_control.tsv")
    drugs = read_tsv("config/drug_targets.tsv")
    panel = read_tsv("config/panel.tsv")
    tested = h1["status"] in {"supported", "not_supported"}
    flow = cohort_flow(drugs, h1)
    folder = Path("results/exploratory")
    if (
        h1["status"] == "hold"
        and h1["first_unmet_stage"] == "cohort"
        and set(h1["reason"].split("|")) == {"unconfirmed_de_method", "insufficient_parents"}
        and h1["unconfirmed_methods"] == "unshrunk_coefficient_and_se"
        and (folder / "summary.tsv").exists()
    ):
        from exploratory_figure import draw
        from portfolio import report

        text = report(folder, h1, flow, drugs, panel)
        draw(folder)
    else:
        text = f"""# Drug target dependency and transcriptional response

At a fixed dose of 0.5 µM, do cell lines that depend more on a drug's target show a larger transcriptional response?

{decision_text(h1, control)}

[H1 decision](results/tables/h1.tsv) · [Preregistration](PREREGISTRATION.en.md) · [Method evidence](config/de_methods.tsv)

| Selection step | Count |
| --- | ---: |
{flow}

I matched {len(panel)} cell lines across {len({r["lineage"] for r in panel})} lineages. The eligible parent compounds covered {h1["cohort_targets"]} distinct targets.

{dose_report(tables) if tested else ""}I compared cell lines within each drug. The cell lines shared a well, so this comparison cannot establish drug sensitivity or a causal target effect.
"""
    figs = Path("results/figures")
    figs.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=figs) as temp:
        if tested:
            points = read_tsv("data/derived/profiles/example_xy.tsv")
            draw_figures(tables, points, Path(temp))
        for name in FIGURES:
            if tested:
                (Path(temp) / name).replace(figs / name)
            else:
                (figs / name).unlink(missing_ok=True)
    with temporary_path(Path(".")) as temp:
        temp.write_text(text, encoding="utf-8")
        temp.replace("README.md")


if __name__ == "__main__":
    build_report()
