# MAPK-Harness

**한국어** · [English](README.en.md)

KRAS G12D 변이를 가진 세포들이 같은 약물 농도에서 다르게 반응하는 이유를 시뮬레이션으로 분석하는 도구입니다.

KRAS G12D는 암에서 자주 나타나는 변이이고, ERK는 세포 성장 신호를 전달하는 단백질입니다.
화합물 구조로 약효를 예측한 뒤, 약물 처리에 따른 ERK 신호 감소량과 세포 간 차이를 계산합니다.

SMILES와 농도를 입력하면 세포 활성 RF → 연결부 → MAPK ODE·Gillespie SSA를 거쳐,
약물에 대한 ERK 활성 반응과 세포 간 편차를 확인할 수 있습니다.

*연결부 보정에 필요한 농도반응 데이터를 확보하지 못했습니다. 배율을 임의로 추정하지 않고 미보정 상태로
표기하며, 민감도 분석으로 결과의 범위만 제시합니다.*

<img src="docs/architecture.svg" alt="SMILES와 농도가 세포 RF로 들어가고, 미보정 연결부를 거쳐 MAPK ODE와 Gillespie SSA로 이어져 AUC 감소와 세포 간 편차를 만든다. 아래에 검증 3층이 있다." width="100%">

![약물 유무에 따른 가상 세포 8개의 ERK 활성 비교 화면](docs/screenshot.png)

*검증 예시 1, 3,000 nM, 37분 시점. 미보정 연결부를 적용한 결과이며, 신호가 진동하므로 시점에 따라 차이가 달라집니다.*

## 결과

**모델 성능** — 무작위 5분할 × 시드 5개 평균.
IC50은 신호를 절반으로 줄이는 농도이고, pIC50은 −log10(IC50)입니다. RF는 랜덤 포레스트입니다.

| 경로 | R² | MAE (pIC50) | Spearman |
|---|---:|---:|---:|
| **세포 pERK 직접 RF** | **0.708** | **0.468** | 0.780 |
| 결합 RF → 선형 환산 | 0.657 | 0.529 | 0.794 |
| 결합 RF → 중앙배수 환산 | 0.561 | 0.587 | 0.795 |
| 학습 데이터 평균 (기준선) | −0.040 | 0.956 | — |

유사 화합물 분리 검증 (Butina 군집 23개, GroupKFold): R² **0.647** · MAE **0.539**

직접 RF의 성능이 더 높은 주된 이유는 입체화학 특징을 별도로 분리한 것입니다. 이전 모델에서는 분자 지문이
같은 7쌍 중 4쌍이 반경을 10까지 늘려도 구분되지 않았습니다. Example 325와 326은 실측 IC50이 24.75배
차이 나지만 예측값이 같았습니다. 지문의 비트 수를 늘려도 해결되지 않아, 입체화학 특징 2,048개를 별도
입력으로 추가했습니다.

**시스템 검증**

| 항목 | 값 |
|---|---|
| ODE vs 원본 SBML/COPASI | 전체 상태 변수 최대 오차 **9.8e-7 nM** |
| 하네스 `adaptive_rules` | **8/8** 통과 · 고장 검출 100% · 누출 0% |
| 기준선 `fixed_workflow` | 4/8 통과 · 검출 50% · 누출 50% |

두 정책 모두 LLM을 사용하지 않는 규칙 기반입니다. Gemini를 이용한 고장 주입 평가는 API 서버 오류(503)와
예산 제한으로 **완료하지 못해 결과를 제시하지 않습니다.**

## 검증 방법

1. **계산 단계** — 적분과 SSA 반복마다 값의 유한성, 비음수 조건, 총량 보존, 정수 조건을 검사합니다.
   하나라도 위반하면 결과 전체를 폐기하며, **일부 결과나 임의의 대체값을 반환하지 않습니다.**
2. **전달 단계** — 계약 검사 12개로 RF 예측값과 시뮬레이터 입력값의 일치 여부를 확인합니다
   (`rel_tol=1e-12`, `drive`는 독립적으로 재계산). 후속 비교 검사 11개는 요약값을 **원본 표본에서
   재계산하여 대조**합니다.
3. **테스트** — 푸시마다 CI에서 108개(Python 78 · 프런트 30)를 실행합니다.

입력 스키마에 IC50 필드가 없어 클라이언트가 활성값을 임의로 지정할 수 없습니다. 적용 범위를 벗어난 분자에는
예측값 대신 거절 응답을 반환합니다. 계약 검사에는 연결부 상수의 기댓값을 고정해 두어, 상수가 변경되면
검사가 실패합니다.

## 검증 범위와 한계

| 구분 | 내용 |
|---|---|
| 검증 완료 | 공개 모형과의 수치 일치, 불변량, 재현성, 단일 실험·단일 골격 안의 교차검증 |
| 미검증 | 새 골격·세포주·환자 대상 외부 검증, RF→상류 억제 대응, 실제 단일세포 분포, 세포 사멸 |
| 범위 외 | 종양 감소, 환자 반응, 양자 계산에 의한 약효 개선, 변동의 원인별 기여율 분해 |

API 응답에도 같은 정보를 `status`, `scope`, `limitations[]`, `biological_validation` 필드로 제공합니다.

연결부는 측정된 세포 IC50을 모형의 상류 반감농도와 같다고 가정합니다.

- **측정량 불일치** — RF는 3시간 AGS pERK IC50, 기본 계산은 120분 ERK AUC
- **오차 증폭** — 1,000 nM에서 실측값 대신 RF 예측값을 사용하면 AUC 감소율 차이가 중앙값 3.06%p, 최대 97.72%p
- **약물 구분 불가** — 상대 농도가 같으면 약물이 달라도 같은 `drive`, 같은 결과

| 시도 | 결과 | 결정 |
|---|---|---|
| 3시간 종점으로 배율 역산 | ODE 신호가 진동하여 반감점 교차가 15회 발생, 대응 관계를 하나로 특정할 수 없음 | 기각 · [study/41](study/41-g12d-bridge.md) |
| 기본 모형을 HeLa 재현 모형으로 교체 | 공개된 적합 결과는 재현되나, 암종·약물·ODE가 모두 달라 G12D 연결부를 검증할 수 없음 | 별도 보관 · [study/50](study/50-hela-mapk-reproduction.md) |
| 서비스에서 연결부 제거 | 보정 문제는 해결되지 않고 시뮬레이션 기능만 사용할 수 없게 됨 | 유지, `assumed_not_calibrated`로 표기 · [ADR-014](docs/adr/ADR-014-current-scope-closure.md) |

보정에는 해당 화합물 계열의 농도반응 원자료와 시간별 pERK 측정값이 필요하지만 확보하지 못했습니다.
연구 동기는 췌장암이지만 세포 자료는 G12D 변이 위암 세포주(AGS)이고, ODE는 KRAS·RAF가 명시되지 않은
Mos–MEK–ERK입니다.

## 실행

```sh
python3.11 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m flask --app backend.main run --host 127.0.0.1 --port 5051   # /stochastic
```

```sh
.venv/bin/python -m unittest discover -s tests      # 78개. 로컬 pooled v3 모델이 없으면 5개 skip
node --test tests/frontend_*.test.cjs               # 30개
.venv/bin/python -m harness.run                     # 오프라인 기준선, API 호출 없음
```

예측과 시뮬레이션은 LLM 키 없이 동작합니다. 노트북과 별도 연구는 `requirements-research.txt`,
전자구조 계산은 `experiments/g12d/requirements.txt`를 사용합니다.
Gemini 설정(선택): [.env.example](.env.example) · [harness/README.md](harness/README.md).

## 구조

| 경로 | 내용 |
|---|---|
| `backend/` | Flask 앱, ODE, Gillespie SSA, 가상 집단, 연결부, 작업공간 UI |
| `molbind/` | 세포·결합 RF 예측기, 특징 생성, 적용 범위 검사 |
| `harness/` | 계약 검사, 도구 사용 평가, LLM 어댑터, 오프라인 기준선 |
| `notebooks/` | 데이터셋 구성과 점검, 모델 학습과 평가 |
| `experiments/` | G12D 접촉 VQE, HeLa 재현, 위상 진단, 이전 Sotorasib 실험 |
| `docs/`, `study/` | 의사결정 기록과 연구 노트 — **[인덱스](docs/)** |

## 참고 문헌

| 사용한 부분 | 출처 |
|---|---|
| MAPK ODE 모형 | Kholodenko, B. N. (2000). Negative feedback and ultrasensitivity can bring about oscillations in the mitogen-activated protein kinase cascades. *Eur. J. Biochem.*, 267(6), 1583–1588. [DOI](https://doi.org/10.1046/j.1432-1327.2000.01197.x) · [BioModels BIOMD0000000010](https://www.ebi.ac.uk/biomodels/BIOMD0000000010) |
| 확률 시뮬레이션(SSA) | Gillespie, D. T. (1977). Exact stochastic simulation of coupled chemical reactions. *J. Phys. Chem.*, 81(25), 2340–2361. [DOI](https://doi.org/10.1021/j100540a008) |
| 세포 pERK IC50 데이터 | Mirati Therapeutics, Array BioPharma. KRas G12D inhibitors. [US11453683B1](https://patents.google.com/patent/US11453683B1/en) |
| MRTX1133 관련 데이터 검토 | Wang, X. et al. (2022). Identification of MRTX1133, a noncovalent, potent, and selective KRAS<sup>G12D</sup> inhibitor. *J. Med. Chem.*, 65(4), 3123–3133. [DOI](https://doi.org/10.1021/acs.jmedchem.1c01688) |
| 민감도 분석 방법 | Saltelli, A., Annoni, P. (2010). How to avoid a perfunctory sensitivity analysis. *Environ. Model. Softw.*, 25(12), 1508–1517. [DOI](https://doi.org/10.1016/j.envsoft.2010.04.012) |
| HeLa 모형 재현 | Fiedler, A. et al. (2016). Tailored parameter optimization methods for ordinary differential equation models with steady-state constraints. *BMC Syst. Biol.*, 10, 80. [DOI](https://doi.org/10.1186/s12918-016-0319-7) |
