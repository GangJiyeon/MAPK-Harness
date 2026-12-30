# 다중 KRAS 약물 비교 자료 조사

## 조사 목적

기존 약물 예측 → MAPK ODE → 가상 집단 → 민감도 분석 → Harness 구조 유지. 동일 연구 내 약물 비교, 인간 KRAS G12D 췌장암 조건, 공개 수치 및 시간별 MAPK 측정 기준 조사.

## 우선 후보

### Concurrent inhibition of oncogenic and wild-type RAS-GTP for cancer therapy

[Nature 원문](https://www.nature.com/articles/s41586-024-07205-6). MRTX1133와 RMC-7977의 KRAS G12D 췌장암 모델 직접 비교. Figure 4a 및 공개 원본 PPTX에서 PANC-1, PA14C, PA16C의 pERK·총 ERK·vinculin과 2·4·24·48시간 확인. 모델별 인간 유래 여부와 개별 처리 농도 추가 대조 필요. Figure 4a 수치 시트는 원본 블롯 파일 안내만 포함. 시간별 정량 곡선 직접 제공 아님. 이미지 정량 시 배경·적재 대조·반복 불확실성 기록 필요.

공개 Source Data의 Figure 2에 KRAS–CYPA 형성 및 KRAS–CRAF 해리 NanoBRET 시간 수치, AsPC-1·HPAC의 RMC-7977 pERK 농도 반응 수치 존재. 시간별 NanoBRET는 KRAS G12V 조건으로 G12D 췌장암 조건과 구분 필요. 해당 엑셀 내 Figure 1은 생화학 RAS–RAF 저해 및 결합 관련 수치 포함. RMC-7977의 CYPA 의존 삼중복합체 기전 때문에 기존 단순 억제계수와의 연결 검증 필요.

판정은 ODE의 다중 약물 비교 검증 우선 후보. 두 약물만으로 새로운 분자 구조의 활성을 예측하는 RF 학습 표본 부족. pERK와 증식 측정값의 구분 유지.

### HDAC5 deficiency induces intrinsic resistance to KRAS inhibition by disrupting c-Myc acetylation-ubiquitination homeostasis

[JCI 원문](https://www.jci.org/articles/view/195814) · [공개 엑셀 안내](https://www.jci.org/articles/view/195814/sd/3).
Figure 1B에서 PANC-1·AsPC-1, 대조군 및 두 HDAC5 knockdown 조건, KRAS 약물 5개 비교. 원 엑셀의 2개 열씩 60개 수치 추출. Figure 1C에는 MRTX1133의 농도별 생존율 포함. 조건별 처리 시간 및 반복의 독립성 세부 확인 필요.

논문 TH-Z835와 엑셀 TH-Z816 명칭 충돌. 해당 12개 수치는 identity_uncertain으로 기록. 나머지 약물은 MRTX-1133, HRS-4642, RMC9805, GFH-375 표기 보존. 원본 단위 PANC-1 μM, AsPC-1 nM. Figure 1B와 1C는 별도 실험으로 수치 통합 보류.

판정은 여러 약물과 내재적 요인에 따른 반응 비교 후보. 생존 IC50의 MAPK 속도상수 직접 사용 근거 없음. 약물별 pERK 시간 곡선 및 결합 활성와의 연결 미확인.

### Pan-KRAS inhibitor disables oncogenic signalling and tumour growth

[Nature 원문](https://www.nature.com/articles/s41586-023-06123-3).
Figure 1 원수치에서 BI-2865·precursor 1·BI-0474의 같은 KRAS 변이별 증식 비교 확인. BaF3 기반으로 인간 췌장암 실험과 구분. Figure 4 원수치의 KRAS–CRAF 해리 속도상수에 G12D 포함. Figure 4c는 시간별 원점이 아닌 추정 속도상수 및 상·하한. 단일 약물의 기전 참고 자료로 선정.

## 현재 판단

인간 췌장암의 여러 약물·활성·농도·시간·내외재적 요인을 모두 갖추고 대규모 분자 예측과 ODE를 동시에 학습·검증할 단일 자료 미확보. Nature 2024를 약물 기전 및 신호 반응 검증에, JCI를 내재적 요인 비교에 우선 검토. 서로 다른 실험의 IC50 임의 통합 보류. 외재적 요인의 동일 조건 자료는 이번 후보에서 미확보.

공개 원자료는 data/raw/kras_comparison/에 보존. [추출 수치](19-kras-comparison.csv) 및 [원파일 해시](19-source-hashes.csv). 논문별 수치 표는 탐색 자료이며 학습 데이터셋 확정 전. 기존 예측 모델과 ODE의 연결 성공 여부 미검증.
