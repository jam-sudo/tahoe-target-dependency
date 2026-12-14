from pathlib import Path
from tempfile import TemporaryDirectory

from inputs import read_tsv, temporary_path


FIGURES = ("hypothesis.png", "example.png")


def draw_figures(tables, points, folder):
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
    fig.savefig(folder / FIGURES[0], dpi=160)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(5.6, 4.3), layout="constrained")
    ax.scatter([float(r["X"]) for r in points], [float(r["Y"]) for r in points], color="#357583")
    ax.set(
        title=f"{points[0]['drug']} · {len(points)} models",
        xlabel="Target dependency (−Chronos gene effect)",
        ylabel="Adjusted transcriptomic response (Y)",
    )
    fig.savefig(folder / FIGURES[1], dpi=160)
    plt.close(fig)


def build_report():
    tables = Path("results/tables")
    (h1,) = read_tsv(tables / "h1.tsv")
    (control,) = read_tsv(tables / "positive_control.tsv")
    drugs = read_tsv("config/drug_targets.tsv")
    panel = read_tsv("config/panel.tsv")
    plates = {
        r["drug"]
        for r in read_tsv("config/plates.tsv")
        if float(r["dose_um"]) == 0.5 and r["decision"] == "selected"
    }
    methods = read_tsv("config/de_methods.tsv")
    tested = h1["status"] in {"supported", "not_supported"}
    if tested:
        label = {"supported": "지지", "not_supported": "미지지"}[h1["status"]]
        decision = (
            f"**H1 {label}.** 모화합물 {h1['tested_parents']}개에서 약물별 Spearman ρ의 중앙값은 "
            f"{float(h1['T']):.4g}, 계통 내 단측 순열 p는 {float(h1['p']):.4g}였다. "
            f"양성 대조의 중앙값 차이는 {float(control['difference']):.4g}, 단측 p는 {float(control['p']):.4g}였다."
        )
    elif h1["status"] == "hold":
        stages = {
            "cohort": "코호트 선정",
            "profiles": "프로파일 품질 검사",
            "positive_control": "양성 대조",
            "h1": "H1 검정",
        }
        reasons = {
            "insufficient_parents": f"적격 모화합물 {h1['cohort_parents']}개가 사전등록 하한 {h1['minimum_parents']}개에 미달했다.",
            "unconfirmed_de_method": "공개 DE 표의 계수와 표준오차도 등록 기준을 충족하는지 확인할 수 없었다.",
            "insufficient_genes": "고정 유전자가 500개 미만이었다.",
            "insufficient_moa_pairs": "양성 대조에 필요한 동일·상이 작용 계열 쌍이 부족했다.",
            "failed_positive_control": "양성 대조의 차이 또는 단측 p가 통과 기준을 충족하지 못했다.",
            "insufficient_usable_parents": "완전한 반응과 의존성 순위를 얻은 모화합물이 하한에 미달했다.",
            "insufficient_permutations": "유효 순열 수가 등록 하한에 미달했다.",
            "constant_null": "귀무 통계량이 일정했다.",
        }
        details = []
        for reason in sorted(h1["reason"].split("|")):
            details.append(reasons[reason])
            if reason == "unconfirmed_de_method":
                if h1["unconfirmed_methods"] == "unshrunk_coefficient_and_se":
                    details.append("배포팀은 분산 축소를 설명했지만, log2FoldChange가 미축소 계수이고 lfcSE가 그 계수의 표준오차인지 명시하지 않았다.")
                else:
                    details.extend(r["finding"] for r in methods if r["status"] == "unconfirmed")
        decision = f"**H1 판정 보류.** 최초 중단 단계는 {stages[h1['first_unmet_stage']]}이다. " + " ".join(
            details
        )
        if h1["first_unmet_stage"] == "cohort":
            decision += (
                " 사전등록 절차에서는 실자료 반응 추출, 양성 대조, H1 순열검정과 세 농도 비교를 실행하지 않아 T와 p가 결측이다."
            )
    else:
        raise ValueError(f"알 수 없는 H1 판정 {h1['status']}")
    single = [
        r for r in drugs if r["drug"] in plates and r["tahoe_targets"] and "," not in r["tahoe_targets"]
    ]
    forms = [r for r in drugs if r["decision"] in {"eligible", "duplicate_parent"}]
    steps = [
        ("전체 처리명", len(drugs)),
        ("0.5 µM에서 한 well을 선택한 처리명", len(plates)),
        ("그중 Tahoe 단일 표적이 있는 처리명", len(single)),
    ]
    if single and "variation_decision" in single[0]:
        steps.append(
            (
                "패널 전체에 의존성 점수가 있고 표본 SD ≥ 0.15인 처리명",
                sum(r["variation_decision"] == "eligible" for r in single),
            )
        )
    steps += [
        ("작용과 표적이 일치하는 적격 제형", len(forms)),
        ("중복 제형을 합친 모화합물", int(h1["cohort_parents"])),
    ]
    flow = "\n".join(f"| {name} | {n} |" for name, n in steps)
    analysis = ""
    if tested:
        summaries = read_tsv(tables / "dose_summary.tsv")
        if summaries and summaries[0]["status"] == "computed":
            summary = ", ".join(f"{r['dose_um']} µM에서 {float(r['median_rho']):.4g}" for r in summaries)
            analysis = f"세 농도에 공통인 약물 {summaries[0]['common_drugs']}개의 ρ 중앙값은 {summary}였다."
        else:
            analysis = "세 농도에서 공통 모델 20개와 유효한 ρ를 모두 확보한 약물이 없었다."
        analysis += " [용량별 결과](results/tables/dose.tsv)\n\n![약물별 상관과 순열 귀무분포](results/figures/hypothesis.png)\n\n![대표 약물의 표적 의존성과 보정 반응](results/figures/example.png)\n\n"
    method_notes = " ".join(r["finding"] for r in methods if r["status"] == "confirmed" and r.get("finding"))
    if method_notes:
        method_notes += f" [배포팀 답변]({methods[0]['source']})\n\n"
    folder = Path("results/exploratory")
    if (
        h1["first_unmet_stage"] == "cohort"
        and set(h1["reason"].split("|")) == {"unconfirmed_de_method", "insufficient_parents"}
        and h1["unconfirmed_methods"] == "unshrunk_coefficient_and_se"
        and (folder / "summary.tsv").exists()
    ):
        from exploratory_figure import draw
        from portfolio import report

        text = report(folder, h1, flow, drugs, panel)
        draw(folder)
    else:
        text = f"""# 약물 표적 의존성과 전사체 반응

같은 약물을 0.5 µM로 처리했을 때, 표적 유전자에 더 의존하는 암세포주에서 전사체 반응이 더 큰지 살폈다.

{decision} [판정표](results/tables/h1.tsv) · [사전등록](PREREGISTRATION.md)

| 선정 단계 | 수 |
| --- | ---: |
{flow}

패널은 {len(panel)}개 세포주, {len({r["lineage"] for r in panel})}개 계통이다. 적격 모화합물의 고유 표적은 {h1["cohort_targets"]}개다.

{method_notes}{analysis}분석 단위는 한 약물 안의 세포주 비교다. 같은 well의 세포주들이 환경을 공유하므로 이 결과로 약물 감수성이나 표적의 인과 효과를 판단할 수 없다.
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
