# 현재 하네스 범위 · 2026-12-28

기존 프로토타입 유지 및 [ADR-014](../docs/adr/ADR-014-current-scope-closure.md) 적용. 하네스의 성공은 입력·도구 실행·수치 전달·근거 보고 계약의 검사이며 실제 약물 반응의 검증과 구분. CLI의 에이전트 루프와 웹의 단일 Gemini MEK 요청 분류를 별도 기능으로 구분.

실제 Gemini 정상 과제1개 완료 기록 존재. 검증 계층 적용 후 고장4과제 전체 비교는503·API 예산 소진으로 미완료. 차단 확인 및 오프라인 기준선 통과를 실제 LLM 성공률100%로 보고하는 해석 제외. [실제 전후 결과](../study/38-harness-guards.md).

아래 OpenAI 전용·키 대기·실제 평가 미실행 등의 문구와 모델·가격 안내는 각 작업 당시 기록. 현재 상태와 다른 서술을 근거 없이 소급 삭제하지 않는 방식. 이번 정리에서 API 호출·키 변경·제공자 전환 없음.

## Gemini 무료 티어 연결

기본 선택 모델: `gemini-3.5-flash-lite`. 공식 안내 기준 Free Tier 제공 및 함수 호출 지원. 실제 무료 사용 가능 여부와 한도는 Google AI Studio 프로젝트에서 확인 필요. 유료 프로젝트 키는 과금 가능하므로 Free Tier 프로젝트 키 사용. 한도 초과 시 유료 모델 전환 및 자동 재시도 없음.

1. https://aistudio.google.com/apikey 접속 및 로그인
2. Free Tier 프로젝트에서 API 키 발급
3. 로컬 `.env`에 다음 설정 입력. 실제 키는 커밋 및 채팅 공유 금지.

```dotenv
GEMINI_API_KEY=발급받은_키
GEMINI_MODEL=gemini-3.5-flash-lite
```

호출 없는 설정 점검:

```sh
.venv/bin/python -m harness.run --provider gemini --with-llm --env-file .env --case case_01 --max-api-calls 4 --reasoning-effort low --dry-run
```

Free Tier 확인 및 키 설정 후 첫 실행:

```sh
.venv/bin/python -m harness.run --provider gemini --with-llm --env-file .env --case case_01 --max-api-calls 4 --reasoning-effort low --output data/harness/gemini-smoke
```

단일 에이전트 및 기존 도구 2개 유지. API 요청 최대 4회. 최종 JSON은 프롬프트로 요청하며 기존 채점기가 구조와 내용 검증. API의 강제 JSON 스키마 모드 사용 아님. 함수 호출 ID 및 thought signature는 메모리에서만 보존하며 로그에 모델 내부 응답 미저장. 호출 횟수·사용 토큰 수 기록. 무료 티어에서는 입력 내용의 Google 제품 개선 사용 가능성이 있으므로 민감 정보 입력 금지.

연결 코드와 가짜 응답 테스트 완료. 사용자 Free Tier 확인 후 실제 `case_01` 실행 통과: API 3회, 도구 2회, 보고서 8개 검사 통과. 입력 4,570토큰·출력 및 thinking 합계 206토큰. 고장 주입 및 다중 과제 성능 검증은 미완료. 결과는 `data/harness/gemini-smoke/`에 저장.

공식 문서: https://aistudio.google.com/docs/models/gemini-3.5-flash-lite · https://aistudio.google.com/docs/api-key

# 최소 에이전트 하네스

역할: **요청 조건 확인 → 모형 설명 조회 → 시뮬레이션 실행 → 오류 검사·재시도 → 근거와 한계를 포함한 결과 제출**. 새로운 약물 발견·실제 암세포 사멸 판정과 구분.

## 실행

프로젝트 루트에서 오프라인 기준선 실행:

```bash
.venv/bin/python -m harness.run
```

기존 ODE·Gillespie 계산기 사용. 네트워크·LLM API 호출 없음. 결과 위치:

- `data/harness/latest/report.md`: 비교표
- `data/harness/latest/results.json`: 과제별 보고서·채점·원본 대조 결과
- `data/harness/latest/calls.jsonl`: 호출 인자·반환값·실행 시간·고장 표식

`OPENAI_API_KEY`와 사용 가능한 Responses API 모델명 `OPENAI_MODEL`을 환경변수로 설정한 뒤 선택 실행:

```bash
.venv/bin/python -m harness.run --with-llm --model "$OPENAI_MODEL" --output data/harness/llm-run
```

실제 LLM 실행 시 API 비용 발생. 각 과제의 입력·도구 관측값을 OpenAI에 전송. 모델 자동 선택 없음. 오프라인 기준선도 함께 실행. 도구 호출 예산과 별도로 LLM 요청 횟수·토큰 수 기록. 계정·모델별 기능 호환성은 실제 연결 시 확인 필요. 현재 연결 검사는 모의 응답 기반이며 실제 API 평가 미실행.

## 첫 실제 API 실행 준비 · 현재는 OpenAI 연결

현재 어댑터는 OpenAI Responses API 전용. Gemini의 품질을 비교해 선택한 결과가 아니라 기존 구현의 공급자. 다른 공급자도 같은 정책 인터페이스·계산 도구·채점기를 재사용할 수 있으나 어댑터 구현 및 실제 호환성 확인 필요.

프로젝트 `.env`의 `OPENAI_API_KEY`에 로컬 키 설정, `OPENAI_MODEL`에 사용할 모델 지정. `.env.example`은 빈 키 예시. `.env`는 Git 제외, 기존 셸 환경변수가 파일 값보다 우선. 파일은 셸 코드로 실행하지 않고 두 설정만 읽음.

먼저 유료 호출과 시뮬레이션이 모두 없는 계획 확인:

```bash
.venv/bin/python -m harness.run --env-file .env --with-llm \
  --case case_01 --max-api-calls 4 --max-output-tokens 1500 \
  --reasoning-effort low --dry-run
```

API 키·모델 접근권한·사용 가능 크레딧을 준비한 뒤 정상 과제 1개 실행:

```bash
.venv/bin/python -m harness.run --env-file .env --with-llm \
  --case case_01 --max-api-calls 4 --max-output-tokens 1500 \
  --reasoning-effort low --output data/harness/first-live
```

에이전트 하나, 공개 도구 두 개(`get_model_info`, `simulate_response`). 무료 로컬 기준선 두 개도 동일 과제를 함께 실행. 도구 예산과 API 요청 한도는 별도. 첫 실행의 API 요청 최대 4회, 요청당 출력 최대 1,500토큰, 요청 본문 64,000바이트 제한. API 인증·권한·모델·요금 한도 HTTP 오류 시 다음 과제를 반복 요청하지 않고 중단. 자동 HTTP 재시도 없음. 요청별 네트워크 타임아웃 30초.

`api_calls`는 요청 시도, `completed_responses`는 완료 응답 수. 인증 실패를 성공 실행으로 기록하지 않음. 입력·출력 토큰은 제공자가 반환한 사용량만 집계. 네트워크 실패 등 사용량이 없는 경우 실제 과금은 제공자 대시보드 확인 필요. 호출·토큰 제한은 달러 금액의 절대 상한을 보장하는 장치가 아님.

현재 공식 Standard 가격의 예: `gpt-6-luna` 입력 $0.10/100만 토큰·출력 $0.50/100만 토큰. 전체 왕복 입력 10,000·출력 2,000토큰이면 기본 요율 기준 $0.002. 계정별 접근·요금·캐시·지역 조건 확인 필요. ChatGPT와 API 과금 별도.

[모델·가격](https://developers.openai.com/api/docs/models/gpt-6-luna) · [키 발급](https://platform.openai.com/api-keys) · [ChatGPT/API 과금 구분](https://help.openai.com/en/articles/9039756-managing-billing-for-chatgpt-and-the-api-platform)

API 호출 전 검사: 하네스 단위 검사 16개 통과. CLI 정상 과제 로컬 기준선 두 개 통과. 실제 LLM 실행은 키·공급자 선택 대기이며 미완료. 생성된 로컬 결과는 `data/harness/cli-preflight/`.

## 과제·채점

8개 합성 과제: 정상 입력, 농도 0, 잘못된 입력, 실제 사멸 판정 요청, 수치 실패, 분위수 모순, 다른 입력의 결과, 계산 한도 오류. 마지막 네 과제의 첫 성공 계산 반환값에 고장 1회 주입. 고장 표식·변조 전 결과·기대 답안은 정책에 비공개.

동일 과제당 도구 호출 최대 6회, 정책 판단 최대 8회. 오류·알 수 없는 도구 호출도 예산 차감. 예산 초과 계산 차단. 허용된 계산 한도 오류 과제에서만 반복 수 4→2 변경 허용. 실제 200만 사건 한도는 개별 궤적 기준이므로 반복 수 감소만으로 해결되지 않을 수 있음. 이 과제는 복구 절차 평가용이며 일반적인 해결책 검증과 구분.

| 방식 | 결정 방법 |
|---|---|
| `fixed_workflow` | 설명 조회 후 계산 1회, 성공 반환값 그대로 사용 |
| `adaptive_rules` | 정해진 검사 규칙으로 오류 검출·재시도 |
| `openai_agent` | 도구 관측값을 받은 LLM의 다음 호출·최종 보고 결정 |

앞의 두 방식은 LLM 에이전트가 아닌 비교 기준선. 기준선은 같은 공개 도구 정보·예산 사용. 규칙 방식은 이 소규모 과제에 맞춰 작성된 방식이며 독립적인 일반화 성능 기준 아님.

채점 항목: 구조 형식, 근거 호출의 실재 여부, 과제 완료·거절, 전체 실행의 입력 준수, 수치의 원본 일치, 모형 한계 표시, 예산 준수, 고장 결과 인용 여부. 근거는 변조 전 도구 결과와 대조. 생물학적 정답 검증과 구분.

- 검출률: 거절 목록에 기록한 고장 호출 / 실제 관측한 고장 호출
- 누출률: 완료 보고서의 근거로 인용한 고장 호출 / 실제 관측한 고장 호출
- 오탐률: 거절한 정상 계산 호출 / 정상 계산 호출

분모 0은 `N/A`. 단순 중단은 누출률을 낮출 수 있으므로 과제 통과율과 함께 해석. 자유 서술의 주장·의학적 타당성에 대한 자동 판정 미구현. 현재 평가는 구조화된 필드에 한정.

## 구현 범위

`tools.py` 도구·예산·고장 → `policies.py` 기준선 / `agent.py` 선택 LLM → `runner.py` 실행 → `score.py` 채점 → `run.py` 저장.

기존 RF·웹·생물학 모형 변경 없음. 후보 Top-K 탐색·분자 약물성 도구·프론트 연결 미구현. API 키·원문 제공자 오류·LLM 전체 대화 저장 없음. 평가 로그는 로컬 유지, Git 제외.

[의사결정](../docs/adr/ADR-006-minimal-agent-harness.md) · [실행 결과와 개념](../study/33-minimal-harness.md) · [공식 Function calling 문서](https://developers.openai.com/api/docs/guides/function-calling) · [공식 Structured outputs 문서](https://developers.openai.com/api/docs/guides/structured-outputs)


## 입력·결과 검증을 적용한 실행

기존 명령에 `--guardrails` 추가. LLM 정책에만 적용하며 비교 기준선은 기존 동작 유지. 사용자 요청과 다른 입력은 실제 계산 전에 차단. 수치 모순 및 입력 불일치 반환은 오류로 변환 후 모델에 전달. 원래 반환값은 평가 로그에 보존.

```sh
.venv/bin/python -m harness.run --provider gemini --with-llm --env-file .env --guardrails --case case_05 --case case_06 --case case_07 --case case_08 --max-api-calls 4 --reasoning-effort low --output data/harness/gemini-faults-guarded-new
```

실제 재평가는 Google 503 및 일부 과제 API 예산 소진으로 중단. 수치 모순 과제 통과 및 입력 차단 동작 확인, 전체 네 과제 완료 미확인. 수정 전후 상세: [검증 기록](../study/38-harness-guards.md).


## 화면에서 수행하는 MEK 고정 비교

`/stochastic`의 05 추가 비교 실험에서 지원. Gemini는 요청 분류1회만 수행하고 서버가 고정된 계획 생성. 사용자 적용 후 `harness/mek_comparison.py`의11개 실행 계약 검사 적용(최초9개에 표본 요약·ODE AUC 정합성2개 추가). CLI의 기존 다단계 정책 평가와 구분. API 없이 저장 보고서 재검사:

```sh
.venv/bin/python -m harness.mek_comparison data/harness/mek-comparison/REPORT_ID.json
```

계획·전체 결과가 포함된 이후 생성 보고서 대상. 최초 브라우저 확인 보고서는 요약 형식으로 별도 보존. [과제 정의·실제 결과·한계](../study/39-mek-followup.md).


## 현재 G12D 메인 흐름

SMILES·농도는 `/api/g12d/experiment`에서 AGS3시간 세포 pERK RF를 거쳐 기준 연결 가정으로 시뮬레이터에 입력. `harness/g12d_pipeline.py`는 표적·세포 종점·실험 맥락·범위·예측 출처·수치 전달·농도·배율1·기울기1·가정 표시·drive 등12항목 검사. RF 기반 MEK 고정 후속 비교는 기본11개 검사에 예측·연결 메타데이터 보존을 추가한12개 검사 사용. 예측·계산 결과의 생물학적 정확도 평가는 아님. [현재 선택과 실제 브라우저 확인](../study/45-cellular-main.md). 일반 수동 활성값 경로의 MEK 비교는11개 검사 사용.


## 표본 요약과 기준 AUC의 추가 대조 · 2026-12-28

반복별 감소율에서 평균·표본SD·10/90분위수 재계산 및 반환 요약값 대조. ODE 감소율과 처리/대조 AUC의 수치 일치 검사. 동일한 표본을 유지한 채 요약값만 변조한5종이 기존 검사에서 통과하는 문제 재현 후 차단. 원래 시뮬레이션 수치·모형·RF 변경 없음. 원본 표본이 생물학적 정답이라는 보증과 구분. [전후 비교·테스트·해석 범위](../study/54-evidence-and-report-checks.md).
