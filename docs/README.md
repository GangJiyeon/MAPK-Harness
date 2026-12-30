# 문서 인덱스

결정은 ADR에, 실행·검증 기록은 `study/`에 있습니다. 둘 다 **작성 당시 상태**를 보존하므로, 하위
문서의 "현재"는 그 작업 시점의 현재입니다. 충돌하면 최신 범위 결정인
[ADR-014](adr/ADR-014-current-scope-closure.md)가 우선합니다.

## 먼저 읽을 것

| 문서 | 내용 |
|---|---|
| [ADR-014 · 현재 범위 확정](adr/ADR-014-current-scope-closure.md) | 기존 프로토타입 유지와 연결부 미해결의 명시. **현 상태의 기준 문서** |
| [study/55 · 전체 구성](../study/55-project-overview.md) | 각 부분의 역할, 내재적/외재적 변동의 정의, 마무리 범위 |
| [study/51 · 구현·검증·미해결 목록](../study/51-current-scope-closure.md) | 부분별로 무엇이 확인됐고 무엇이 안 됐는지 |
| [개발 기록](DEVELOPMENT_LOG.md) · [로드맵](PROJECT_CONTEXT.md) | 의사결정 이력 전체 |

## 결정 기록 (ADR)

| | |
|---|---|
| [000](adr/ADR-000-data-availability.md) 자료 가용성 · [001](adr/ADR-001-mapk.md) MAPK 기준 모형 | [002](adr/ADR-002-manual-population.md) 수동 집단 · [003](adr/ADR-003-visualization-and-experiment.md) 시각화 |
| [004](adr/ADR-004-stochastic-comparison-scope.md) 확률 비교 범위 · [005](adr/ADR-005-gillespie-implementation.md) Gillespie 구현 | [006](adr/ADR-006-minimal-agent-harness.md) 최소 하네스 · [007](adr/ADR-007-molecular-inspection-scope.md) 분자 관찰 범위 |
| [008](adr/ADR-008-mek-followup.md) MEK 후속 비교 · [009](adr/ADR-009-g12d-series.md) G12D 제한 RF | [010](adr/ADR-010-cellular-endpoint.md) 세포 종점 · [011](adr/ADR-011-bridge-sensitivity.md) 연결부 민감도 |
| [012](adr/ADR-012-cellular-main.md) 세포 RF 메인 채택 · [013](adr/ADR-013-workspace-presentation.md) 화면 구성 | [014](adr/ADR-014-current-scope-closure.md) **현재 범위 확정** |

## 연구 노트 (`study/`, 전체 목록은 [study/README.md](../study/README.md))

**연결부 — 미해결의 핵심**
[41 근거 점검](../study/41-g12d-bridge.md)(반감점 15회 교차로 역산 기각) ·
[44 탐색 민감도](../study/44-bridge-sensitivity.md) ·
[48 RF 오차 전파](../study/48-rf-error-propagation.md)(최대 97.72%p) ·
[52 후속 자료 요건](../study/52-existing-bridge-followup.md)

**모델과 수치 검증**
[42 원본 ODE 대조](../study/42-ode-baseline-audit.md)(최대차 9.8e-7 nM) ·
[43 세포 RF 평가](../study/43-cellular-rf.md) ·
[40 G12D 계열 RF](../study/40-g12d-series.md) ·
[29 Gillespie 구현](../study/29-stochastic-implementation.md) ·
[53 초기 위상 진단](../study/53-phase-readout-diagnostic.md)

**하네스와 LLM**
[33 최소 하네스](../study/33-minimal-harness.md) ·
[38 입력 차단·결과 검증](../study/38-harness-guards.md)(실제 고장 4과제 평가 미완료) ·
[39 MEK 후속 비교](../study/39-mek-followup.md) ·
[54 보고서 정합성 검사](../study/54-evidence-and-report-checks.md) ·
[harness/README.md](../harness/README.md)

**채택하지 않은 대안 — 시도와 기각 사유**
[49 ASP2453 실행 가능성](../study/49-drug-response-feasibility.md) ·
[50 HeLa 실험 재현](../study/50-hela-mapk-reproduction.md) ·
[56 대체 반응 자료 조사](../study/56-response-data-options.md)(GDSC2 확인, 전환 미시행)

**자료 감사와 초기 모델링**
[11 원표 감사](../study/11-source-audit.md) · [06 특허 감사](../study/06-patent-audit.md) ·
[01 입체 구조 충돌](../study/01-stereo-audit.md) · [08 v3 재검증](../study/08-validation.md) ·
[02 RF·GCN 비교](../study/02-gcn.md) · [03 필수 개념](../study/03-concepts.md)

**화면과 분자 상세**
[57 증거 구분 UI](../study/57-evidence-ui.md) · [47 세포 드릴다운](../study/47-cell-drilldown.md) ·
[34 분자·VQE 사례](../study/34-molecular-case.md) · [experiments/g12d](../experiments/g12d/README.md)

## 보존 자료

[archive/](archive/) — 재작성 전 README 전문 3종. 이전 설명과 실행 지침을 원문 그대로 보존합니다.
