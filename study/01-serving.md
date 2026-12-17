# G 모델 학습과 로컬 예측

프로젝트 루트에서 실행한다. 기존 v2 데이터 1,635행을 모두 사용하며 성능 평가와 최종 학습은 분리했다. 바깥 5회 중 4회 선택된 max_features 0.1, min_samples_leaf 1을 채택했다. 트리 300개와 최종 seed 42를 사용했다. Nested CV 평균 R² 0.628은 설정 선택 절차의 내부 검증 결과다.

```sh
.venv/bin/python -m molbind.train
.venv/bin/python -m unittest discover -s tests
.venv/bin/python -m backend.main
```

이미 학습했다면 마지막 명령만 실행하고 [로컬 화면](http://127.0.0.1:5050/)을 연다. 모델과 메타데이터는 data/processed/v2/model_g.joblib 및 model_g.json에 저장하며 Git에는 포함되지 않는다. 직접 생성한 신뢰할 수 있는 joblib만 사용한다. 모델을 교체하면 서버를 재시작한다.

```python
from molbind import predict
result = predict("CCO")  # 호출 형식 확인용
print(result)
```

POST /api/predict 에 JSON 객체 `{"smiles":"CCO"}`를 보내도 된다. predicted_pIC50은 결합·교환 실험을 함께 학습한 추정치다. ic50_nM은 10 ** (9 - predicted_pIC50)으로 환산한다. max_tanimoto는 훈련 자료 중 가장 비슷한 반경 2 지문과의 유사도다. in_training은 표준 입체 SMILES 일치, stereo_collision은 서로 다른 학습 구조와 G 입력 벡터가 일치함을 뜻한다. 경고가 없어도 학습 자료에 없는 구조끼리의 충돌은 감지하지 못한다.

[예측 모듈](../molbind/__init__.py) · [학습 코드](../molbind/train.py) · [Flask](../backend/main.py)

## 3D 분자 보기

- 예측 후 기본 3D 표시, 2D·3D 전환 가능
- 드래그 또는 방향키로 회전, 휠 또는 `+`·`-` 키로 확대·축소, 자동 회전·수소 표시·초기화 지원
- `POST /api/conformer` 요청 예시 `{"smiles":"CCO"}` · 응답 항목 `elements` 원소, `xyz` 좌표, `bonds` 원자 번호 쌍과 결합 차수, `method` 계산 방법
- 여러 조각으로 분리된 구조, 수소 추가 전 원자 150개 초과, 좌표 생성 실패 시 2D 표시
- Example 325·326 비교 시 입체 표기 차이와 동일한 예측값 확인 가능. [3D 좌표의 해석 범위](03-concepts.md) 및 [미구분 4쌍](01-stereo-audit.md) 참조
