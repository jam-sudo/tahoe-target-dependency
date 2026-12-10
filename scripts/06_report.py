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
    text = f"""# Tahoe 약물 반응과 표적 의존성

CRISPRi 브리지 연구에서 다룬 질문을 약물 처리로 옮겼다. 같은 약물을 0.5 µM로 처리했을 때, 표적 유전자에 더 의존하는 암세포주에서 전사체 반응이 더 큰가?

{decision} [판정표](results/tables/h1.tsv) · [사전등록 원본](https://github.com/jam-sudo/TahoeProject/tree/preregistration-original)

0.5 µM 실자료로 수행한 후속 탐색 검정의 약물별 상관과 단측 p값은 [탐색 보고서](results/exploratory/README.md)에 정리했다.

## 코호트

| 선정 단계 | 수 |
| --- | ---: |
{flow}

Tahoe-100M 처리 키를 DepMap 24Q4 Public v1과 모델 ID로 연결했다. 최종 패널은 {len(panel)}개 세포주, {len(set(r["lineage"] for r in panel))}개 계통이다. 적격 모화합물이 가리키는 고유 표적은 {h1["cohort_targets"]}개다. ChEMBL 37에서 같은 사람 단백질 하나에 대한 억제·길항 작용이 확인되고 Tahoe 표적과 일치하는 약물만 채택했다. 같은 모화합물의 제형은 한 번만 셌다. [처리별 판정](config/drug_targets.tsv) · [모델 패널](config/panel.tsv) · [작용 근거](results/tables/mechanism_evidence.tsv)

## 분석과 해석

표적 의존성 X는 DepMap Chronos gene effect의 부호를 뒤집은 값이다. 등록한 반응 Y는 고정 유전자들의 log2 변화량에서 추정 오차의 기여를 제곱합 단위로 빼고, 처리·대조 세포 수와 같은 세포주의 다른 약물에 대한 평균 반응을 보정한 값이다. H1의 단위는 한 약물 안의 세포주 비교다. [분석 기준](PREREGISTRATION.md)

{method_notes}{analysis}여러 세포주가 같은 well에서 약물에 노출되므로 well 환경을 공유한다. 살아남아 측정된 세포의 구성과 약물의 다른 표적에 대한 작용도 전사체 변화를 바꿀 수 있다. 따라서 이 설계에서 세포주별 상관을 약물 감수성이나 표적의 인과 효과로 해석할 수 없다. [공유 well 효과 분석](https://arxiv.org/abs/2611.01604)

Tahoe 원 논문과 Shen의 분석은 약물에 따른 전사체 반응과 농도별 패턴을 다뤘다. FORGE는 유전자 의존성과 약물 감수성(IC₅₀)을 함께 모델링했다. 여기서 다룬 비교는 동일 약물 내 표적 의존성과 전사체 반응 크기의 연관성이다. [Tahoe-100M](https://www.sciencedirect.com/science/article/pii/S0092867426010081) · [Shen](https://doi.org/10.21203/rs.3.rs-10448056/v2) · [FORGE](https://www.nature.com/articles/s41467-026-73977-2)

## 재현

Python 3.12, uv, Git, Make를 사용한다. 전체 Git 이력과 `preregistration-original` 태그가 있는 체크아웃에서 실행한다. 태그가 없으면 `git fetch origin tag preregistration-original`로 가져온다.

```sh
uv sync --locked --group curation
make test
make reproduce
```

`make reproduce`는 사전등록 문서와 고정 설정표를 Git 원본과 대조하고, 빈 임시 디렉터리에서 판정표부터 보고서까지 재생성해 저장된 결과와 비교한다. 코호트 선정 단계에서 보류된 실행은 DE 반응값을 내려받을 필요가 없다. `make report`는 현재 설정으로 결과표와 이 문서를 갱신한다.

코호트 자체를 다시 구축하려면 `make manifest`와 `make targets`를 차례로 실행한다. Tahoe DE 키 전수 확인은 캐시가 없을 때 약 88.9 GB를 읽는다. 원본 파일의 버전·체크섬과 화학 자료 조회 기록은 별도 표에 있다. 화학 큐레이션을 다시 수행하려면 보관한 조회 응답이나 체크섬이 일치하는 ChEMBL 37·PubChem 자료가 필요하다. [Tahoe·DepMap 입력](config/sources.tsv) · [ChEMBL·PubChem 조회](config/chemistry_sources.tsv) · [DE 방법 근거](config/de_methods.tsv)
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
