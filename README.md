# 약물 표적 의존성과 전사체 반응

**같은 약물을 같은 농도로 처리하면, 표적 유전자에 더 의존하는 암세포주에서 전사체가 더 크게 변할까?**

나는 CRISPRi 연구에서 다룬 질문을 약물 처리 자료로 옮겼다. [Tahoe-100M](https://huggingface.co/datasets/tahoebio/Tahoe-100M)에서 약물 처리군과 DMSO 대조군의 유전자별 발현 차이를, [DepMap 24Q4](https://plus.figshare.com/articles/dataset/DepMap_24Q4_Public/27993248/1)에서 Chronos 유전자 효과 점수를 가져왔다. 두 자료를 세포주 ID로 연결한 뒤, 약물마다 표적 의존성과 반응 크기의 순위가 얼마나 일치하는지 계산했다.

**사전등록한 가설의 판정은 보류했다.** 적격 모화합물이 26개로 사전에 정한 하한 30개에 못 미쳤다. 공개된 log₂ 변화량이 미축소 계수인지, 표준오차가 그 계수에 대응하는지도 확인할 수 없었다. 나는 코호트 선정 단계에서 확증 분석을 멈추고 [H1 판정표](results/tables/h1.tsv)의 통계량과 p값을 비워 뒀다.

**후속 탐색에서 일관된 양의 관계를 확인하지 못했다.** 0.5 µM에서 약물 25개, 표적 17개, 세포주 37개가 남았다. 약물·세포주 조합 916개에서 구한 **약물별 Spearman ρ의 중앙값은 0.031**이었다. 같은 암 계통 안에서 의존성 점수를 세포주 단위로 섞어 검정했다(단측 **p = 0.268**).

[사전등록](PREREGISTRATION.md) · [탐색 보고서](results/exploratory/README.md) · [약물별 상관](results/exploratory/drug_rho_L.tsv) · [재현 방법](#재현)

![약물별 표적 의존성과 전사체 반응의 순위상관, 계통 내 순열분포와 표본 구성에 따른 변동](results/exploratory/association.png)

*왼쪽은 약물별 상관이다. 빨간 점은 발현 변화 벡터의 길이(L), 마름모는 표준오차를 반영한 길이(R)로 계산했다. 오른쪽 위는 계통 내 순열분포다. 아래의 점과 선은 표적과 세포주를 다시 뽑았을 때 추정치의 중앙값과 가운데 95%를 나타낸다.*

## 같은 표적에서도 방향이 갈렸다

*EGFR*을 표적으로 하는 약물 5개에서 ρ는 Simotinib의 −0.320부터 Almonertinib (hydrochloride)의 0.242까지였다. 나는 약물이 많은 표적에 결과가 좌우되는지 확인하려고 표적별 중앙값을 먼저 구했다. 표적마다 한 표를 주면 전체 중앙값은 0.048이었다.

| 내가 확인한 질문 | 결과 |
| --- | --- |
| 세포 수와 다른 약물에 대한 반응을 보정하면? | 의존성과 L의 상관 중앙값은 −0.086에서 0.031로 바뀌었다. |
| 다른 plate에서 같은 처리를 반복하면? | 20개 처리에서 발현 패턴의 상관 중앙값은 0.018, 세포 수 보정 후 반응 크기의 순위상관 중앙값은 0.523이었다. |
| 같은 작용기전의 약물은 발현 패턴이 더 비슷했나? | 유사도 중앙값은 같은 기전 0.211, 다른 기전 0.219였다. 양성 대조는 통과하지 못했다(단측 p = 0.362). |
| 표적과 세포주를 함께 다시 뽑으면? | 10,000회 복원추출했을 때 ρ 중앙값의 가운데 95%가 −0.103∼0.160 범위에 들었다. |
| 작은 신호도 검출할 수 있나? | 모든 약물에서 계통 내 의존성이 1표준편차 높을 때 보정한 L이 0.10표준편차 커진다고 가정하면 모의 검출률은 64.55%였다. |

반복 측정이 있는 제형은 표적 분석에 쓴 25개 중 3개뿐이었다. 양성 대조도 통과하지 못해, 작은 상관이 실제로 약한 관계를 반영하는지 측정의 한계에서 비롯됐는지 구분하기 어렵다. 나는 이 결과로 약물 감수성이나 표적의 인과 효과를 판단하지 않았다.

[반복 측정](results/exploratory/README.md#반복-측정) · [양성 대조](results/exploratory/README.md#양성-대조) · [보정과 표본 구성](results/exploratory/README.md#보정과-표본-구성) · [모의 검정력](results/exploratory/README.md#모의-검정력)

## 분석 설계

1. **세포주를 고정했다.** DuckDB로 차등발현 파일 1,026개의 처리 키를 전수 확인했다. DepMap 모델 ID와 계통이 확인된 38개 세포주, 11개 계통을 기준으로 의존성의 변이를 계산했다.
2. **제형과 표적을 대조했다.** PubChem과 ChEMBL 37에서 화합물 구조와 염을 확인했다. 사람 단백질 하나를 억제하거나 길항하고 그 표적이 Tahoe의 단일 표적과 일치하는 약물만 남겼다. 같은 모화합물의 여러 제형은 한 번만 셌다.
3. **약물 안에서 비교했다.** Chronos gene effect의 부호를 뒤집어 의존성을 정의했다. 유전자 1,000개를 고정해 log₂ 변화량 벡터의 길이(L)를 구했다. 처리·대조 세포 수와 같은 세포주의 다른 약물에 대한 평균 반응을 보정한 뒤 약물별 순위상관을 구했다.

<details>
<summary>처리명 379개에서 모화합물 26개를 선정한 과정</summary>

| 선정 단계 | 수 |
| --- | ---: |
| 전체 처리명 | 379 |
| 0.5 µM에서 한 well을 선택한 처리명 | 377 |
| 그중 Tahoe 단일 표적이 있는 처리명 | 141 |
| 패널 전체에 의존성 점수가 있고 표본 SD ≥ 0.15인 처리명 | 54 |
| 작용과 표적이 일치하는 적격 제형 | 28 |
| 중복 제형을 합친 모화합물 | 26 |

[처리별 판정](config/drug_targets.tsv) · [표적 근거](results/tables/mechanism_evidence.tsv) · [세포주 패널](config/panel.tsv) · [배포팀의 분석 방법 답변](https://huggingface.co/datasets/tahoebio/Tahoe-100M/discussions/7#6b15ac60f45ac76aa002939c)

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
