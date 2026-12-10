# Tahoe 약물 반응과 표적 의존성

CRISPRi 브리지 연구에서 다룬 질문을 약물 처리로 옮겼다. 같은 약물을 0.5 µM로 처리했을 때, 표적 유전자에 더 의존하는 암세포주에서 전사체 반응이 더 큰가?

**H1 판정 보류.** 최초 중단 단계는 코호트 선정이다. 적격 모화합물 26개가 사전등록 하한 30개에 미달했다. 공개 DE 표의 계수와 표준오차도 등록 기준을 충족하는지 확인할 수 없었다. 배포팀은 분산 축소를 설명했지만, log2FoldChange가 미축소 계수이고 lfcSE가 그 계수의 표준오차인지 명시하지 않았다. 사전등록 절차에서는 실자료 반응 추출, 양성 대조, H1 순열검정과 세 농도 비교를 실행하지 않아 T와 p가 결측이다. [판정표](results/tables/h1.tsv) · [사전등록 원본](https://github.com/jam-sudo/TahoeProject/tree/preregistration-original)

0.5 µM 실자료로 수행한 후속 탐색 검정의 약물별 상관과 단측 p값은 [탐색 보고서](results/exploratory/README.md)에 정리했다.

## 코호트

| 선정 단계 | 수 |
| --- | ---: |
| 전체 처리명 | 379 |
| 0.5 µM에서 한 well을 선택한 처리명 | 377 |
| 그중 Tahoe 단일 표적이 있는 처리명 | 141 |
| 패널 전체에 의존성 점수가 있고 표본 SD ≥ 0.15인 처리명 | 54 |
| 작용과 표적이 일치하는 적격 제형 | 28 |
| 중복 제형을 합친 모화합물 | 26 |

Tahoe-100M 처리 키를 DepMap 24Q4 Public v1과 모델 ID로 연결했다. 최종 패널은 38개 세포주, 11개 계통이다. 적격 모화합물이 가리키는 고유 표적은 17개다. ChEMBL 37에서 같은 사람 단백질 하나에 대한 억제·길항 작용이 확인되고 Tahoe 표적과 일치하는 약물만 채택했다. 같은 모화합물의 제형은 한 번만 셌다. [처리별 판정](config/drug_targets.tsv) · [모델 패널](config/panel.tsv) · [작용 근거](results/tables/mechanism_evidence.tsv)

## 분석과 해석

표적 의존성 X는 DepMap Chronos gene effect의 부호를 뒤집은 값이다. 등록한 반응 Y는 고정 유전자들의 log2 변화량에서 추정 오차의 기여를 제곱합 단위로 빼고, 처리·대조 세포 수와 같은 세포주의 다른 약물에 대한 평균 반응을 보정한 값이다. H1의 단위는 한 약물 안의 세포주 비교다. [분석 기준](PREREGISTRATION.md)

동일 세포주·plate의 DMSO 두 well을 합쳐 같은 plate의 약물·농도와 비교했다. 처리·대조의 합산 카운트에서 각각 3개의 다항 가상 반복을 뽑았다. 표준오차의 범위는 관측 카운트의 재표집이며 well 간 변동은 추정하지 않는다. [배포팀 답변](https://huggingface.co/datasets/tahoebio/Tahoe-100M/discussions/7#6b15ac60f45ac76aa002939c)

여러 세포주가 같은 well에서 약물에 노출되므로 well 환경을 공유한다. 살아남아 측정된 세포의 구성과 약물의 다른 표적에 대한 작용도 전사체 변화를 바꿀 수 있다. 따라서 이 설계에서 세포주별 상관을 약물 감수성이나 표적의 인과 효과로 해석할 수 없다. [공유 well 효과 분석](https://arxiv.org/abs/2611.01604)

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
