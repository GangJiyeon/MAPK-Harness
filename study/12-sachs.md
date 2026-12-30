# Sachs 단일세포 자료 검토

## 판정

자극 15분 후 처리군과 대조군의 ERK 신호 분포 비교에 한정한 조건부 채택. 개별 세포의 변화량, 반응 차이의 원인, 암세포의 약물 내성 및 ODE 시간 경과 검증에는 근거 부족.

## 출처 대조

- [Sachs 등, Science 2005, 표 1 및 그림 2](https://arep.med.harvard.edu/pdf/Sachs05.pdf#page=3) 기준 인간 일차 naïve CD4+ T세포, CD3/CD28 자극 후 15분 시점 고정, 유세포 분석. U0126의 표적은 MEK1/2. 대조군도 CD3/CD28 자극 적용.
- [Zenodo 재배포본](https://zenodo.org/records/7681811)의 설명란과 동봉 Rmd에서 U0126을 PKC 활성화로 잘못 표기. [후속 연구 부록](https://staff.science.uva.nl/j.m.mooij/articles/UAI2021_boeken21a-merged.pdf#page=16)의 조건별 세포 수와 파일명 대조 결과 대조군 853개, U0126군 799개 일치. 원 실험 파일과 행별 동일성 미확인. 모의 자료로 표시된 ICAM2 병용 파일 전부 제외.
- 두 파일 모두 측정 열 11개, 결측·무한값 및 완전 중복 행 없음. 공여자·실험 반복·처리 전후 연결 식별자 부재. 세포 수와 독립 실험 반복 수 구분 필요.

## 해석 한계

ERK 중앙값은 대조군 14.90, 처리군 2.71. 처리군 147/799개(18.4%)에서 관측 최솟값 1 기록. 대조군은 1/853개. 측정 하한 또는 전처리 여부 미확인. 최솟값 이하의 차이 추정 및 완전 억제 판정 보류. 높은 ERK 값만으로 내성 세포 분류 불가. 처리 전 상태 차이와 약물에 따른 변화량의 분리 불가.

## 재현

Zenodo의 sachs.zip을 data/raw/sachs/sachs.zip에 저장 후 `.venv/bin/python notebooks/42_sachs_check.py` 실행. 배포 MD5 검증 포함. [검사 코드](../notebooks/42_sachs_check.py) · [ERK 분포 요약](12-sachs.csv)
