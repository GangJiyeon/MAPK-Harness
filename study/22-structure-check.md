# Example 83·381·50 원문 구조 대조

## 대조 범위

US11453683B1의 각 EXAMPLE 제목 바로 다음 구조 그림, 해당 Example 합성 설명, 원표 대조 기록, 현재 Ligand SMILES 및 molbind.parse/vector 결과 확인. 그림 식별자와 Example 번호 불일치 주의. Example 83은 C00271, 381은 C00777, 50은 C00233. C00083 등의 그림 사용 금지.

[특허 원문](https://patents.google.com/patent/US11453683B1/en). [추적 CSV](22-structure-check.csv) 및 data/raw/patents/structure_checks/의 원본 PNG 보존. 시각·명칭 기반 수동 대조이며 원문 그림의 독립적인 MOL 전사 후 그래프 동형성 검산 미실시.

## 결과

| Example | 기본 연결 구조 | 입체·시료 상태 | 판단 |
|---|---|---|---|
| 83 | 융합 방향족 고리·Cl/F 위치·중앙 헤테로고리·측쇄 lactam 연결에서 명백한 불일치 미발견 | 원문 bis-TFA salt, SMILES 중성 모체. 측쇄 입체표기는 원문 그림에서도 미지정 | 단순 다른 화합물 등록 근거 미발견. 염 형태 정보는 입력에서 제외 |
| 381 | ethyl/F 치환 나프탈렌·중앙 헤테로고리·F 치환 pyrrolizidine 연결에서 명백한 불일치 미발견 | 최종 합성 설명까지 racemic, trans 및 di-TFA salt 명시. SMILES는 두 지정 입체중심의 한 배치와 CXSMILES r 표기 포함 | 시료 조성과 모델 표현의 불일치 확인. 단일 절대 배치 입력만으로 원측정 시료 설명 불충분 |
| 50 | OH 위치·융합 고리·중앙 헤테로고리·pyrrolidine 연결에서 명백한 불일치 미발견 | 원문 명칭 (S)-pyrrolidin-2-yl, RDKit 해당 중심 S. CXSMILES r 표기는 원문 S와 함께 해석 필요 | 핵심 입체중심 일치. r 표기만으로 라세미 판정 금지 |

세 화합물의 공통 bicyclic 부분은 원문 이름에 (1R,5S) 포함, 현재 SMILES에서 해당 중심 미지정. 고리 구조의 허용 배치와 대칭성 확인 없이 잘못된 입체이성질체라고 단정 불가.

## 표현 문제 확인

Example 381·50의 원래 문자열과 r 확장표기를 제거한 문자열에 대해 현재 molbind.vector가 완전히 동일. 원문 시료의 상대·절대 입체 구분이 입력 특징에 별도로 반영되지 않음.

[Chemaxon 공식 설명](https://docs.chemaxon.com/lts-silicon/formats_chemaxon-extended-smiles-and-smarts-cxsmiles-and-cxsmarts.html)에서 r은 분자 수준 absolute flag 부재 표시. r만으로 혼합물 또는 라세미로 확정 불가. Example 381의 라세미 판단은 최종 합성 문구에 근거.

단순히 @ 제거 또는 전체 입체 반전으로 수정하는 방식의 근거 부족. 현재 기록 보존 후 absolute·relative·racemate·unknown을 출처와 함께 기록하는 구조 표준화 필요. 전체 자료에 적용 후 재평가 필요. 이 1건이 오차 233배의 원인인지 또는 수정으로 성능이 개선되는지는 미확인.

원표 수치와 대응은 기존 21번 분석에서 확인. Example 83·50의 큰 오차를 구조 연결 오류만으로 설명할 근거 미발견. 실험의 정확성·재현성 자체를 입증하는 결과는 아님.

## 후속 구현 판단

RF와 별도로 ODE·가상 집단·민감도·UI 개발 진행 가능. 현재 /api/simulate는 dose_nM, ic50_nM, mek_scale을 받으므로 예측 모델과 기술적으로 분리 가능. backend.ode_model의 모형은 Mos–MEK–ERK이며 drive=IC50/(IC50+dose)는 검증 전 상류 조절 가정. 결합 IC50 입력만으로 KRAS 약물 반응 검증 완료 판정 불가. 생물학적 검증 상태 및 입력값 출처를 결과와 함께 관리할 필요.

현재 기존 ODE 테스트 5개 통과. 수치 적분·보존량·API 입력·기준점 검증 결과이며 췌장암 약물 반응의 검증과 구분. 뒤 모듈 구현 및 시험에는 가정한 입력 범위 사용 가능. 실제 약물 효능 주장은 비교 실험 자료 검증 후 판단.

## 재현

저장소 루트에서 `.venv/bin/python -m notebooks.49_structure_check` 및 `.venv/bin/python -m unittest tests.test_ode` 실행.
