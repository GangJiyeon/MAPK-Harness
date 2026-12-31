# MAPK-Harness

**한국어** · [English](README.en.md)

같은 KRAS G12D 변이 세포들이 같은 약물 농도에서 왜 다르게 반응하는지를 계산으로 비교하는 도구입니다.

KRAS G12D는 암에서 자주 나타나는 변이이고, ERK는 세포 성장 신호를 전달하는 단백질입니다.
화합물 구조로 약효를 예측하고, 약을 넣었을 때 ERK 신호가 얼마나 줄고 세포마다 얼마나 다른지 계산합니다.

SMILES와 농도를 입력하면 세포 활성 RF → 연결부 → MAPK ODE·Gillespie SSA를 거쳐,
약물에 대한 ERK 활성 반응과 세포 간 편차를 확인할 수 있습니다.

*연결부 보정에 필요한 농도반응 데이터가 없어, 배율을 맞추는 대신 미보정을 명시하고
민감도 격자로 범위만 보고합니다.*

<img src="docs/architecture.svg" alt="SMILES와 농도가 세포 RF로 들어가고, 미보정 연결부를 거쳐 MAPK ODE와 Gillespie SSA로 이어져 AUC 감소와 세포 간 편차를 만든다. 아래에 검증 3층이 있다." width="100%">

![약물 유무에 따른 가상 세포 8개의 ERK 활성 비교 화면](docs/screenshot.png)

*검증 예시 1, 3,000 nM, 37분 시점. 미보정 연결부를 쓴 계산 결과이며 신호가 진동해 시점마다 차이가 다릅니다.*

## 결과

**모델 성능** — 무작위 5분할 × 시드 5개 평균.
IC50은 신호를 절반으로 줄이는 농도이고, pIC50은 −log10(IC50)입니다. RF는 랜덤 포레스트입니다.

| 경로 | R² | MAE (pIC50) | Spearman |
|---|---:|---:|---:|
| **세포 pERK 직접 RF** | **0.708** | **0.468** | 0.780 |
| 결합 RF → 선형 환산 | 0.657 | 0.529 | 0.794 |
| 결합 RF → 중앙배수 환산 | 0.561 | 0.587 | 0.795 |
| 학습 집합 평균 | −0.040 | 0.956 | — |

근접 유사체 보류 (Butina 23군집, GroupKFold): R² **0.647** · MAE **0.539**

직접 RF가 환산 경로를 앞선 주된 이유는 입체 특징을 따로 둔 것입니다. 이전 모델에서는 같은 지문을
갖는 7쌍 중 4쌍이 반경 10까지 가도 구분되지 않았고, Example 325·326은 실측 IC50이 24.75배 차이인데
예측값이 같았습니다. 비트 수 확대로 해결되지 않아 입체 전용 특징 2,048개를 별도 채널로 분리했습니다.

**시스템 검증**

| 항목 | 값 |
|---|---|
| ODE vs 원본 SBML/COPASI | 전 상태 최대차 **9.8e-7 nM** |
| 하네스 `adaptive_rules` | **8/8** 통과 · 고장 검출 100% · 누출 0% |
| 기준선 `fixed_workflow` | 4/8 통과 · 검출 50% · 누출 50% |

두 정책 모두 비LLM 규칙 기반입니다. 실제 Gemini 고장 평가는 제공자 503과 API 예산으로
**끝내지 못해 인용할 수치가 없습니다.**

## 어떻게 검증하는가

1. **계산 중** — 적분과 SSA 반복마다 유한·비음수·총량 보존·정수성을 검사하고, 하나라도 실패하면
   결과를 폐기합니다. **부분 결과도, 조용한 대체값도 없습니다.**
2. **인계 시** — 계약 검사 12개가 "예측한 값이 곧 시뮬레이터에 들어간 값"임을 확인합니다
   (`rel_tol=1e-12`, `drive` 독립 재계산). 후속 비교 11개는 보고된 요약값을 **원본 표본에서
   다시 계산해 대조**합니다.
3. **테스트** — 108개(Python 78 · 프런트 30)가 푸시마다 CI에서 돕니다.

입력 단계의 허용 필드에 IC50이 없어 클라이언트가 활성값을 주입할 수 없고, 적용 범위 밖 분자는
수치 대신 거절이 반환됩니다. 계약 검사는 연결부 상수를 **리터럴로 박아 두어**, 연결부를 바꾸면
조용히 통과하지 않고 실패합니다.

## 검증 범위와 한계

| 구분 | 내용 |
|---|---|
| 확인함 | 공개 모형과의 수치 일치, 불변량, 재현성, 단일 실험·단일 골격 안의 교차검증 |
| 확인하지 못함 | 새 골격·세포주·환자 대상 외부 검증, RF→상류 억제 대응, 실제 단일세포 분포, 세포 사멸 |
| 다루지 않음 | 종양 감소, 환자 반응, 양자 계산에 의한 약효 개선, 변동의 원인별 기여율 분해 |

이 구분은 API 응답에도 `status`, `scope`, `limitations[]`, `biological_validation`으로 나옵니다.

연결부는 측정된 세포 IC50을 모형의 상류 반감농도와 같다고 둡니다.

- **측정량 불일치** — RF는 3시간 AGS pERK IC50, 기본 계산은 120분 ERK AUC
- **오차 증폭** — 1,000 nM에서 실측 대신 RF 예측을 넣으면 AUC 감소율이 중앙값 3.06%p, 최대 97.72%p 차이
- **약물 구분 불가** — 상대 농도가 같으면 약물이 달라도 같은 `drive`, 같은 결과

| 시도 | 결과 | 결정 |
|---|---|---|
| 3시간 종점으로 배율 역산 | 진동하는 ODE에서 반감점이 15회 교차, 단일 근은 대응을 식별하지 못함 | 기각 · [study/41](study/41-g12d-bridge.md) |
| HeLa 재현 모형으로 메인 교체 | 공개 적합은 재현되나 암종·약물·ODE가 모두 바뀌고 G12D 연결부를 검증하지 못함 | 별도 보존 · [study/50](study/50-hela-mapk-reproduction.md) |
| 연결부를 운영 경로에서 제거 | 아무것도 해결하지 않고 작업공간만 무력화 | 유지하되 `assumed_not_calibrated` · [ADR-014](docs/adr/ADR-014-current-scope-closure.md) |

보정에는 해당 계열의 원 농도반응 곡선과 시간경과 pERK가 필요한데, 확보하지 못했습니다.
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
전자구조 계산은 `experiments/g12d/requirements.txt`를 씁니다.
Gemini 설정(선택): [.env.example](.env.example) · [harness/README.md](harness/README.md).

## 구조

| 경로 | 내용 |
|---|---|
| `backend/` | Flask 앱, ODE, Gillespie SSA, 가상 집단, 연결부, 작업공간 UI |
| `molbind/` | 세포·결합 RF 예측기, 특징 생성, 범위 밖 거절 |
| `harness/` | 계약 검사, 도구 사용 평가, LLM 어댑터, 오프라인 기준선 |
| `notebooks/` | 데이터셋 구성, 감사, 모델 학습과 평가 |
| `experiments/` | G12D 접촉 VQE, HeLa 재현, 위상 진단, 보존된 Sotorasib 작업 |
| `docs/`, `study/` | 의사결정 기록과 연구 노트 — **[인덱스](docs/)** |
