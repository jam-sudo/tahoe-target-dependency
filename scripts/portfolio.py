from collections import Counter

from inputs import index_rows, read_tsv, temporary_path


def number(value, decimals=3):
    return f"{float(value):.{decimals}f}".replace("-", "−")


def interval(row):
    return f"{number(row['q025'])}∼{number(row['q975'])}"


def coverage(folder, conditions, labels, panel):
    absent = read_tsv(folder / "missing_conditions.tsv")
    pairs = index_rows(conditions + absent, "drug", "model")
    drugs = {d for d, _ in pairs}
    models = index_rows(panel, "model_id")
    if pairs.keys() != {(d, m) for d in drugs for m in models}:
        raise ValueError("조건표의 세포주가 고정 패널과 다름")
    targets = {d for d, row in labels.items() if row["decision"] == "eligible"}
    counts = Counter(r["drug"] for r in conditions if r["decision"] == "complete")
    rows = [
        r
        for r in read_tsv(folder / "cell_count_correlations.tsv")
        if r["cell_count"] == "trt" and r["response"] == "adjusted_L"
    ]
    adjusted = {d: int(r["n_models"]) for d, r in index_rows(rows, "drug").items()}
    if adjusted.keys() != counts.keys() or any(not 0 <= n <= counts[d] for d, n in adjusted.items()):
        raise ValueError("약물별 보정 전후 관측 수 불일치")

    def row(title, group):
        total = len(group) * len(panel)
        missing = sum(r["drug"] in group for r in absent)
        low = sum(r["drug"] in group and r["decision"] == "low_cell_counts" for r in conditions)
        complete = sum(counts[d] for d in group)
        fitted = sum(adjusted.get(d, 0) for d in group)
        if missing + low + complete != total:
            raise ValueError(f"조건별 제외 수와 집계가 맞지 않음: {title}")
        return f"| {title} {len(group)}개 | {total:,} | {missing:,} | {low:,} | {complete:,} | {fitted:,} |"

    rows = [row("전체 처리명", drugs), row("적격 모화합물", targets)]
    short = [f"{d}({counts[d]}개)" for d in sorted(drugs) if counts[d] < 20]
    return "\n".join(rows), ", ".join(short)


def report(folder, h1, flow, drugs, panel):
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
    counts = Counter(r["decision"] for r in conditions)
    sample_rows, too_few = coverage(folder, conditions, labels, panel)
    n_lineages = len({r["lineage"] for r in panel})
    n_genes = int(genes["selected"])
    n_files = sum("pseudobulk_differential_expression" in r["path"] for r in read_tsv("config/sources.tsv"))
    base = influence["L", "drug_weighted", "all"]
    rho = {
        m: {r["drug"]: float(r["rho"]) for r in read_tsv(folder / f"drug_rho_{m}.tsv") if r["rho"]}
        for m in ("L", "R")
    }
    egfr = {d: r for d, r in rho["L"].items() if labels[d]["tahoe_targets"] == "EGFR"}
    first = min(egfr, key=egfr.get)
    last = max(egfr, key=egfr.get)
    ctrl = breakdown["all", "all"]
    dna = breakdown["moa", "DNA synthesis/repair inhibitor"]
    omit_dna = breakdown["without_moa", "DNA synthesis/repair inhibitor"]
    omit_13 = breakdown["without_plate", "13"]
    omitted = {k: r for (m, group, k), r in influence.items() if m == "L" and group == "without_lineage"}
    low = min(omitted, key=lambda k: float(omitted[k]["median_rho"]))
    high = max(omitted, key=lambda k: float(omitted[k]["median_rho"]))
    raw, full = adjustments["L", "raw"], adjustments["L", "full"]
    source = de["unshrunk_coefficient_and_se"]["source"]

    text = f"""# 약물 표적 의존성과 전사체 반응

**같은 약물을 같은 농도로 처리하면, 표적 유전자에 더 의존하는 암세포주에서 전사체가 더 크게 변할까?**

나는 CRISPRi 연구에서 다룬 질문을 약물 처리 자료로 옮겼다. [Tahoe-100M](https://huggingface.co/datasets/tahoebio/Tahoe-100M)에서 약물 처리군과 DMSO 대조군의 유전자별 발현 차이를, [DepMap 24Q4](https://plus.figshare.com/articles/dataset/DepMap_24Q4_Public/27993248/1)에서 Chronos 유전자 효과 점수를 가져왔다. 두 자료를 세포주 ID로 연결한 뒤, 약물마다 표적 의존성과 반응 크기의 순위가 얼마나 일치하는지 계산했다.

**사전등록한 가설의 판정은 보류했다.** 적격 모화합물이 {h1["cohort_parents"]}개로 사전에 정한 하한 {h1["minimum_parents"]}개에 못 미쳤다. 공개된 log₂ 변화량이 미축소 계수인지, 표준오차가 그 계수에 대응하는지도 확인할 수 없었다. 나는 코호트 선정 단계에서 확증 분석을 멈추고 [H1 판정표](results/tables/h1.tsv)의 통계량과 p값을 비워 뒀다.

**후속 탐색에서 일관된 양의 관계를 확인하지 못했다.** 0.5 µM에서 약물 {main["drugs"]}개, 표적 {main["targets"]}개, 세포주 {base["models"]}개가 남았다. 약물·세포주 조합 {int(main["drug_models"]):,}개에서 구한 **약물별 Spearman ρ의 중앙값은 {number(main["median_rho"])}**이었다. 같은 암 계통 안에서 의존성 점수를 세포주 단위로 섞어 검정했다(단측 **p = {number(main["one_sided_p"])}**).

[사전등록](PREREGISTRATION.md) · [탐색 보고서](results/exploratory/README.md) · [약물별 상관](results/exploratory/drug_rho_L.tsv) · [재현 방법](#재현)

![약물별 표적 의존성과 전사체 반응의 순위상관, 계통 내 순열분포와 표본 구성에 따른 변동](results/exploratory/association.png)

*왼쪽은 약물별 상관이다. 빨간 점은 발현 변화 벡터의 길이(L), 마름모는 표준오차를 반영한 길이(R)로 계산했다. 오른쪽 위는 계통 내 순열분포다. 아래의 점과 선은 표적과 세포주를 다시 뽑았을 때 추정치의 중앙값과 가운데 95%를 나타낸다.*

## 같은 표적에서도 방향이 갈렸다

*EGFR*을 표적으로 하는 약물 {len(egfr)}개에서 ρ는 {first}의 {number(egfr[first])}부터 {last}의 {number(egfr[last])}까지였다. 나는 약물이 많은 표적에 결과가 좌우되는지 확인하려고 표적별 중앙값을 먼저 구했다. 표적마다 한 표를 주면 전체 중앙값은 {number(influence["L", "target_weighted", "all"]["median_rho"])}이었다.

| 내가 확인한 질문 | 결과 |
| --- | --- |
| 세포 수와 다른 약물에 대한 반응을 보정하면? | 의존성과 L의 상관 중앙값은 {number(raw["median_rho"])}에서 {number(full["median_rho"])}로 바뀌었다. |
| 다른 plate에서 같은 처리를 반복하면? | {same["drugs"]}개 처리에서 발현 패턴의 상관 중앙값은 {number(same["median_pearson"])}, 세포 수 보정 후 반응 크기의 순위상관 중앙값은 {number(same["median_rho_residual"])}이었다. |
| 같은 작용기전의 약물은 발현 패턴이 더 비슷했나? | 유사도 중앙값은 같은 기전 {number(ctrl["same_median"])}, 다른 기전 {number(ctrl["other_median"])}였다. 양성 대조는 통과하지 못했다(단측 p = {number(control["p"])}). |
| 표적과 세포주를 함께 다시 뽑으면? | {int(uncertainty["L", "crossed"]["valid"]):,}회 복원추출했을 때 ρ 중앙값의 가운데 95%가 {interval(uncertainty["L", "crossed"])} 범위에 들었다. |
| 작은 신호도 검출할 수 있나? | 모든 약물에서 계통 내 의존성이 1표준편차 높을 때 보정한 L이 0.10표준편차 커진다고 가정하면 모의 검출률은 {rates[0.10]:.2%}였다. |

반복 측정이 있는 제형은 표적 분석에 쓴 {main["drugs"]}개 중 {tested["drugs"]}개뿐이었다. 양성 대조도 통과하지 못해, 작은 상관이 실제로 약한 관계를 반영하는지 측정의 한계에서 비롯됐는지 구분하기 어렵다. 나는 이 결과로 약물 감수성이나 표적의 인과 효과를 판단하지 않았다.

[반복 측정](results/exploratory/README.md#반복-측정) · [양성 대조](results/exploratory/README.md#양성-대조) · [보정과 표본 구성](results/exploratory/README.md#보정과-표본-구성) · [모의 검정력](results/exploratory/README.md#모의-검정력)

## 분석 설계

1. **세포주를 고정했다.** DuckDB로 차등발현 파일 {n_files:,}개의 처리 키를 전수 확인했다. DepMap 모델 ID와 계통이 확인된 {len(panel)}개 세포주, {n_lineages}개 계통을 기준으로 의존성의 변이를 계산했다.
2. **제형과 표적을 대조했다.** PubChem과 ChEMBL 37에서 화합물 구조와 염을 확인했다. 사람 단백질 하나를 억제하거나 길항하고 그 표적이 Tahoe의 단일 표적과 일치하는 약물만 남겼다. 같은 모화합물의 여러 제형은 한 번만 셌다.
3. **약물 안에서 비교했다.** Chronos gene effect의 부호를 뒤집어 의존성을 정의했다. 유전자 {n_genes:,}개를 고정해 log₂ 변화량 벡터의 길이(L)를 구했다. 처리·대조 세포 수와 같은 세포주의 다른 약물에 대한 평균 반응을 보정한 뒤 약물별 순위상관을 구했다.

<details>
<summary>처리명 {len(drugs)}개에서 모화합물 {h1["cohort_parents"]}개를 선정한 과정</summary>

| 선정 단계 | 수 |
| --- | ---: |
{flow}

[처리별 판정](config/drug_targets.tsv) · [표적 근거](results/tables/mechanism_evidence.tsv) · [세포주 패널](config/panel.tsv) · [배포팀의 분석 방법 답변]({source})

</details>

[세포주 매칭](scripts/panel.py) · [반응 크기 보정](scripts/responses.py) · [순열검정](scripts/hypothesis.py) · [반복 측정](scripts/repeatability.py) · [복원추출과 모의실험](scripts/resampling.py)

## 재현

Python 3.12, uv, Git, Make를 사용했다. 전체 이력과 [사전등록 원본](https://github.com/jam-sudo/TahoeProject/blob/preregistration-original/PREREGISTRATION.md)이 있는 저장소에서 실행한다. 태그가 빠졌다면 `git fetch origin tag preregistration-original`로 가져온다.

```sh
uv sync --locked --group curation
make test
make reproduce
```

`make reproduce`는 고정한 코호트와 [분석 입력표](results/exploratory/inputs)로 사전등록 판정, 탐색 결과, 그림과 두 보고서를 임시 폴더에서 재생성해 저장본과 비교한다. 원자료를 다시 내려받을 필요는 없다.

[원자료부터 재현하는 방법](results/exploratory/README.md#재현) · [입력과 체크섬](config/sources.tsv) · [첫 탐색 설계](results/exploratory/METHOD.md) · [후속 점검 기준](results/exploratory/FOLLOWUP.md)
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
        return f"{number(min(values))}∼{number(max(values))}"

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
        f"{float(r['rate']):.2%} | {float(r['mc_low']):.1%}∼{float(r['mc_high']):.1%} |"
        for r in power
    )
    detail = f"""# 표적 의존성과 전사체 반응의 탐색 분석

[프로젝트 개요](../../README.md) · [첫 탐색 설계](METHOD.md) · [결과를 본 뒤 정한 점검 기준](FOLLOWUP.md) · [사전등록 판정](../tables/h1.tsv)

사전등록 분석은 코호트 단계에서 멈췄다. H1 검정과 세 농도 비교는 실행하지 않았다. 나는 0.5 µM 후속 탐색에서만 모화합물 {h1["minimum_parents"]}개 하한과 미축소 계수·표준오차 확인 조건을 풀었다. 표준오차가 어떤 계수에 대응하는지 불확실해, 표준오차를 쓰지 않는 반응 크기 L을 주 지표로 정했다. 표준오차를 반영하는 등록식 R은 민감도 분석에만 썼다.

0.5 µM에서 표적에 더 의존하는 세포주일수록 반응이 크다는 일관된 증거는 얻지 못했다. 약물별 상관 중앙값은 L에서 {number(main["median_rho"], 4)}, R에서 {number(summary["R"]["median_rho"], 4)}이었다. 양성 대조도 통과하지 못했다. 이 결과를 본 뒤 반복 측정과 양성 대조를 점검하고, 보정 방법과 표본 구성에 따른 변동, 가정한 신호 크기별 검정력을 살폈다.

## 분석에 남은 표본

주 plate를 정한 각 처리명과 세포주 {len(panel)}개를 짝지었다. 원자료에 조합이 없는 경우와 처리군이나 대조군의 세포 수가 50개 미만인 경우를 구분했다. 둘째 행은 첫째 행에서 표적 선정 기준을 통과한 제형만 남긴 결과다.

| 범위 | 가능한 조합 | 미관측 | 세포 수 미달 | 벡터 완성 | L 보정 완료 |
| --- | ---: | ---: | ---: | ---: | ---: |
{sample_rows}

- **유전자 선정**에 쓴 {counts["complete"]:,}개 조건 중 95% 이상에서 평균 발현량(`baseMean`)이 10 이상이고 유한한 계수와 양의 유한한 표준오차를 갖는 유전자는 {n_qualify:,}개였다. 발현량 중앙값이 큰 순으로 {n_genes:,}개를 고정했다.
- **세포 수 회귀**에 필요한 세포주 20개를 확보하지 못한 처리는 {too_few}였다. 이 중 적격 모화합물인 Encorafenib은 관측한 {n_treatment}개 세포주 모두에서 처리군의 세포 수가 50개 미만이었다.
- **최종 표본**은 약물 {main["drugs"]}개, 표적 {main["targets"]}개, 고유 세포주 {base["models"]}개, 약물·세포주 조합 {int(main["drug_models"]):,}개다. 세포주 {", ".join(sorted(model_excluded))}에서는 세포 수 기준을 통과한 관측이 없었다.

[미관측 조합](missing_conditions.tsv) · [조건별 세포 수와 제외 사유](inputs/conditions.tsv) · [고정 유전자와 순서](inputs/genes.tsv) · [유전자 선정](gene_qc.tsv) · [반응 보정](response_qc.tsv) · [의존성 점수](inputs/dependencies.tsv)

## 약물 안에서의 순위상관

약물마다 {min(n_models.values())}∼{max(n_models.values())}개 세포주에서 **X = −Chronos gene effect**와 보정한 반응의 Spearman ρ를 구했다. ρ가 양수이면 표적에 더 의존하는 세포주에서 반응이 큰 경향이 있다. 각 약물에 한 표를 주고 ρ의 중앙값을 검정했다.

| 반응 크기 | 양의 ρ | ρ 중앙값 | 관측값 이상인 순열 | 단측 p |
| --- | ---: | ---: | ---: | ---: |
{association_row("L", "L · 주 탐색")}
{association_row("R", "R · 민감도")}

각 유전자 g의 log₂ 변화량을 b, 표준오차를 s로 두었다.

$$
L = \\sqrt{{\\sum_g b_g^2}}, \\qquad R = \\sqrt{{\\max(0, \\sum_g b_g^2 - \\sum_g s_g^2)}}
$$

R이 0으로 절단된 조건은 {int(responses["complete_conditions"]):,}개 중 {responses["clipped"]}개였다. 각 약물에서 L과 R을 각각 처리·대조 세포 수의 자연로그에 회귀했다. 그 잔차에서 같은 세포주의 다른 모화합물에 대한 평균 잔차를 뺐다. 이때 해당 모화합물의 제형은 모두 제외하고 다른 모화합물의 여러 제형은 먼저 평균을 냈다. 회귀에는 세포주 20개 이상, 배경 보정에는 다른 모화합물 20개 이상이 필요하다.

{n_lineages}개 계통 안에서 패널 {len(panel)}개 모델의 DepMap 행을 {int(main["permutations"]):,}회 섞었다. 각 회차에 모든 약물에 같은 순열을 적용했다. 약물마다 원래 관측된 세포주만 남기고 순위를 다시 매겼다. 단측 p는 관측값 이상인 횟수와 순열 수에 각각 1을 더한 뒤 나눈 값이다.

[검정 요약](summary.tsv) · [L 관측값](points_L.tsv) · [R 관측값](points_R.tsv) · [약물별 L](drug_rho_L.tsv) · [약물별 R](drug_rho_R.tsv) · [L 순열분포](null_L.tsv) · [R 순열분포](null_R.tsv)

## 반복 측정

사전등록에서 지정한 plate 6과 14 사이에는 0.5 µM 반복이 없었다. 나는 같은 처리명이 다른 plate에도 단일 well로 있는 경우를 찾아, 선정한 주 plate와 나머지 plate를 하나씩 비교했다. 추가 well은 반복 확인에만 썼다. 처리명·plate 쌍·세포주 조합 {n_repeats}개 중 {n_repeats - int(same["valid_pairs"])}개는 한쪽 이상에서 세포 수 기준에 미달했다.

![동일 처리와 다른 처리의 발현 패턴 유사도, 반복 plate 간 세포주별 반응 크기 순위](repeats.png)

| 범위 | 처리명 | plate 비교 | 유효 쌍 | 패턴 r | 다른 처리 대비 Δr | 크기 ρ | 세포 수 보정 후 ρ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
{repeat_row(same, "전체")}
{repeat_row(restricted, "plate 13 제외")}
{repeat_row(tested, "표적 분석 제형")}

**발현 패턴**은 같은 세포주의 두 logFC 벡터 사이의 Pearson r이다. 같은 세포주에서 주 plate의 발현 패턴과 상대 plate의 다른 모화합물들을 비교한 r의 중앙값을 기준으로 삼았다. 같은 모화합물의 여러 제형은 먼저 중앙값으로 묶었다. Δr은 세포주마다 같은 처리의 r에서 비교 기준을 뺀 뒤 집계했다. Δr이 양수인 처리명은 {same["drugs"]}개 중 {same["positive_excess"]}개였다.

**반응 크기의 일치도**는 공통 세포주에서 L의 순위가 plate 간에 얼마나 유지되는지 나타낸다. 각 plate에서 세포 수를 따로 보정했다. 배경을 공유하는 데서 생길 수 있는 상관을 피하려고 이 비교에서는 다른 약물의 평균을 빼지 않았다. 공통 세포주가 20개 이상인 plate 쌍마다 통계를 구했다. 여러 쌍이 있는 처리명은 쌍별 값의 중앙값으로 한 번만 세고, 마지막으로 처리명 간 중앙값을 구했다.

{same["comparisons"]}개 비교 중 {n_13}개에 plate 13이 들어간다. 특히 표적 분석에 쓴 제형 {tested["drugs"]}개의 반복은 모두 plate {"·".join(map(str, tested_plates))} 조합이었다. plate 13을 빼면 다른 처리명 {restricted["drugs"]}개만 남는다.

[Huang의 반복 라벨 점검](https://arxiv.org/pdf/2611.01604#page=6)에서도 plate 13의 일치도가 낮았다. 그 연구는 세포주 평균 발현으로 반복 well의 순위를 살폈다. 나는 세포주별로 같은 처리와 다른 처리의 유사도를 비교했다. 이 결과만으로 라벨 오류를 판단하거나 전체 약물의 반복 일치도를 추정하기는 어렵다.

[세포주별 비교와 탈락 사유](inputs/repeat_pairs.tsv) · [plate별 결과](repeat_plates.tsv) · [처리명별 결과](repeat_drugs.tsv) · [반복 요약](repeat_qc.tsv)

## 양성 대조

Tahoe의 작용기전 분류가 있는 약물 중 서로 다른 plate에서 공통 세포주가 20개 이상인 약물 쌍을 골랐다. 약물 {len(control_drugs)}개에서 {len(pairs):,}쌍을 비교했다. 쌍마다 세포주별 발현 벡터 간 Pearson r의 중앙값을 구했다.

같은 기전의 쌍은 {control["same_classes"]}개 계열에서 나왔다. 유사도 중앙값은 같은 기전에서 {number(ctrl["same_median"], 4)}, 다른 기전에서 {number(ctrl["other_median"], 4)}이었다. 각 plate 안에서 기전 라벨을 {int(control["valid"]):,}회 섞어 차이를 검정했다(단측 p = {number(control["p"], 4)}).

| 포함한 쌍 | 같은 기전 | 다른 기전 | 중앙값 차이 |
| --- | ---: | ---: | ---: |
| 전체 | {int(ctrl["same_pairs"]):,} | {int(ctrl["other_pairs"]):,} | {number(ctrl["difference"], 4)} |
| DNA 합성·복구 억제제가 들어간 쌍 제외 | {int(omit_dna["same_pairs"]):,} | {int(omit_dna["other_pairs"]):,} | {number(omit_dna["difference"], 4)} |
| plate 13이 들어간 쌍 제외 | {int(omit_13["same_pairs"]):,} | {int(omit_13["other_pairs"]):,} | {number(omit_13["difference"], 4)} |

같은 기전 {ctrl["same_pairs"]}쌍 중 {dna["same_pairs"]}쌍({int(dna["same_pairs"]) / int(ctrl["same_pairs"]):.1%})이 DNA 합성·복구 억제제였다. 이 계열을 제외해도 차이는 0에 가까웠다. plate 조합 {len(differences)}개 중 {nonzero}개에서 차이가 양수였다. 한 plate씩 제외한 차이는 {span(r for (k, _), r in breakdown.items() if k == "without_plate")}였다. 어느 한 계열이나 plate가 실패의 원인이라고 특정하기 어렵다. 같은 약물이 여러 쌍에 들어가므로 이 분해에는 별도 검정을 붙이지 않았다.

[양성 대조 판정](positive_control.tsv) · [약물 쌍별 점수](inputs/control_pairs.tsv) · [기전·plate별 비교와 제외 결과](control_breakdown.tsv)

## 보정과 표본 구성

처리 후 세포 수에는 약물이 생존 세포 구성에 미친 영향이 섞일 수 있다. 같은 {main["drug_models"]}개 관측을 유지하고 보정 방법만 바꿨다. 아래 값은 약물 안에서 각각 구한 순위상관의 중앙값이다.

| 보정 방법 | 의존성 × L | 의존성 × R | 처리 세포 수 × L | 처리 세포 수 × R |
| --- | ---: | ---: | ---: | ---: |
{adjustment_row("raw", "보정 전")}
{adjustment_row("counts", "처리·대조 세포 수")}
{adjustment_row("control_background", "대조 세포 수와 배경")}
{adjustment_row("full", "처리·대조 세포 수와 배경")}

표적 의존성과 L의 상관 중앙값은 보정에 따라 부호가 바뀌었다. 로그 세포 수에 대한 선형 관계를 제거해도 순위상관이 0이 된다는 보장은 없다. 처리 후 세포 수를 보정에서 빼도 의존성과의 상관은 작았다.

*EGFR* 표적 약물 {len(egfr)}개를 함께 빼면 L과 의존성의 상관 중앙값은 {number(influence["L", "without_target", "EGFR"]["median_rho"])}이었다. 한 표적씩 제외하면 {span(target_drops, "median_rho")} 범위에 머물렀다. 한 계통씩 제외하고 보정부터 다시 계산했을 때는 {low} 계통을 뺀 값이 가장 낮았고({number(omitted[low]["median_rho"])}), {high} 계통을 뺀 값이 가장 높았다({number(omitted[high]["median_rho"])}).

| 복원추출 단위 | L의 가운데 95% | R의 가운데 95% |
| --- | ---: | ---: |
{interval_row("targets", "표적")}
{interval_row("models", "계통 내 세포주")}
{interval_row("crossed", "표적과 세포주")}

최종 보정값을 고정하고 {int(uncertainty["L", "crossed"]["attempted"]):,}회 다시 뽑았다. 같은 표적의 약물은 함께 뽑고 세포주는 모든 약물에 공통으로 뽑았다. 이 범위는 관측한 표본 구성이 달라질 때의 변동을 보여준다. 독립 well 간 오차나 유전자 선정에 따른 변동은 포함하지 않는다.

[보정별 비교](adjustments.tsv) · [약물별 보정 효과](adjustment_drugs.tsv) · [처리·대조 세포 수와의 상관](cell_count_correlations.tsv) · [표적·계통별 영향](influence.tsv) · [복원추출 결과](uncertainty.tsv)

## 모의 검정력

![한 계통을 제외하고 다시 적합한 상관 중앙값과 가정한 신호 크기별 검출률](sensitivity.png)

현재 표본에서 어느 정도의 신호를 검출할 수 있는지 확인했다. 계통 안에서 세포주별 의존성 점수를 섞은 뒤, 약물마다 관측된 세포주에서 계통별 평균을 빼고 표준화했다. 보정한 L도 표준화하고, 앞에서 구한 의존성에 β를 곱해 더했다. β는 의존성이 1표준편차 높을 때 더하는 반응의 크기다. 모든 약물에 같은 β를 적용했다.

| β | 모의 ρ 중앙값 | 검출 횟수 | 검출률 | 모의 오차 95% 구간 |
| ---: | ---: | ---: | ---: | ---: |
{power_rows}

신호별로 {int(power[0]["simulations"]):,}개 자료에 각각 {int(power[0]["permutations"]):,}회 계통 내 순열검정을 적용했다. 상관 중앙값이 양수이고 단측 p ≤ 0.05일 때 검출로 셌다. β = 0의 검출률은 오탐률이다. 표와 그림의 Wilson 구간은 공통 순열 묶음에 조건부인 모의 오차를 나타낸다. 실제 효과가 일부 표적에만 있다면 검정력은 달라질 수 있다. 이 계산에는 코호트 선정과 양성 대조를 통과할 확률이 들어가지 않는다.

[신호별 검출률](power.tsv) · [회차별 통계량과 꼬리 횟수](power_draws.tsv)

## 해석 범위와 자료 출처

[배포팀 답변]({source})에 따르면 같은 세포주·plate의 DMSO 두 well을 합쳐 대조로 썼다. 합산 카운트에서 군별로 가상 반복 3개를 만들었으므로 표준오차는 관측 카운트의 재표집에 조건부다. 미축소 계수와 표준오차의 대응은 미확인이다. 여러 세포주가 한 well을 공유하고, 약물이 다른 표적에도 작용할 수 있다. 측정값에는 처리 후 살아남은 세포의 구성도 반영된다. 나는 이 결과를 표적의 인과 효과나 생존율 변화로 해석하지 않았다.

[Zhang 등](https://doi.org/10.1016/j.cell.2026.08.035)은 약물 처리에 따른 전사체 변화를, [Shen](https://doi.org/10.21203/rs.3.rs-10448056/v2)은 반응이 세포주에 따라 달라지는 양상을 분석했다. [FORGE](https://doi.org/10.1038/s41467-026-73977-2)는 표적 의존성과 약물 감수성(IC₅₀)을 함께 모델링했다. 내가 비교한 값은 동일 약물 안에서의 표적 의존성과 전사체 반응 크기다.

## 재현

[저장소 루트](../../README.md#재현)에서 환경을 준비한 뒤 실행한다.

| 명령 | 입력과 동작 |
| --- | --- |
| `make reproduce` | 고정 설정과 [분석 입력표](inputs)에서 판정, 순열, 민감도, 복원추출, 모의 검정력, 그림과 두 보고서를 재생성해 저장본과 비교한다. |
| `make reproduce-full` | 고정 코호트에서 시작해 Tahoe 차등발현 파일과 DepMap 원자료로 분석 입력표까지 다시 만들고 비교한다. 키 캐시가 없으면 차등발현 파일 약 88.9 GB를 읽는다. |
| `make explore` | 원자료에서 탐색 결과와 보고서를 갱신한다. |
| `make report` | 사전등록 판정을 다시 계산하고 저장한 탐색표로 보고서와 그림을 갱신한다. |

코호트 자체를 재구축하려면 `make manifest`와 `make targets`를 순서대로 실행한다. 화학 큐레이션에는 보관한 응답이나 체크섬이 일치하는 ChEMBL 37·PubChem 자료가 필요하다. [버전과 체크섬](../../config/sources.tsv) · [화학 자료 조회](../../config/chemistry_sources.tsv) · [차등발현 방법의 근거](../../config/de_methods.tsv)
"""
    with temporary_path(folder) as temp:
        temp.write_text(detail, encoding="utf-8")
        temp.replace(folder / "README.md")
    return text
