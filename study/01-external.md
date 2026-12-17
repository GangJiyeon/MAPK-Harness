# KRAS G12D 외부 검증 후보 조사

2026-12-17에 조회했다. 기존 F의 652행과 개발 자료 전체를 구분했다. 활성값으로 모델을 평가하거나 튜닝하지 않았다.

## 범위

- [ChEMBL](https://www.ebi.ac.uk/chembl/api/data/assay.json?target_chembl_id=CHEMBL2189121&description__icontains=G12D&limit=1000)에서 human KRAS 단일 표적, 설명에 G12D가 들어간 실험 108개를 찾았다. 41개 실험의 IC50 3461행 중 표준 단위 nM, 관계 = 인 2647행을 확인했다.
- [PubChem](https://www.ncbi.nlm.nih.gov/pcassay/?term=KRAS%5BTitle%5D+AND+G12D%5BTitle%5D) 제목 검색 1090건의 출처는 ChEMBL 1030, BindingDB 53, Broad 6, Ras Initiative 1이었다. ChEMBL 원 실험 ID로 연결했다. BindingDB 10844_2와 AID 1806843은 실험 수준 대응이다. PubChem의 개별 측정 행 일치를 가정하지 않았다.
- 명시적으로 교환 또는 결합 경쟁을 기술한 논문 실험 11개와 특허 실험 1개를 선별했다. 세포 실험, 변이·측정 방식이 모호한 설명 등은 후보에서 제외했다. 두 DB 전체를 망라한 수치는 아니다. PubChem 고유 실험 전체의 물질별 비교는 하지 않았다.
- RDKit 최대 조각 선택 및 전하 중화 후 입체 표준 SMILES로 고유 구조를 세고, InChIKey 앞 14자리로 연결 구조를 비교했다. 골격은 기존 방식과 같은 Murcko 기준이다. 특허 계열 및 논문 원자료 재사용은 추가 확인이 필요하다.

| 범위 | 측정 행 | 고유 구조 | F와 같은 구조 | F에 없는 구조 | F에 없는 골격을 가진 구조 |
|---|---:|---:|---:|---:|---:|
| 논문 9편 | 139 | 111 | 9 | 102 | 101 |
| US11453683 | 675 | 441 | 0 | 441 | 441 |
| 합집합 | 814 | 540 | 9 | 531 | 530 |

두 출처 사이에도 12개 구조가 겹친다. 논문 중 G12D 분류 자료 3881행과 연결 구조가 다르고 F와 골격이 다른 구조는 87개다. KRAS 전체 30278행으로 확대하면 이들까지 모두 같은 연결 구조가 있다. 이는 같은 변이·활성값·실험이 학습됐다는 뜻이 아니다.

## 검토할 사항

US11453683의 10844_2는 로컬에서 675행 모두 cellular로 분류됐지만 설명에 GDP-loaded KRAS와 Cy5 tracer를 쓰는 TR-FRET displacement가 명시됐다. 기존 분류를 보존했다. 이 자료는 과거 cellular 및 mixed 분석에 포함됐으므로 새 외부 자료로 취급하지 않는다.

[측정 ID 목록](01-external-ids.csv)에서 source는 DOI 또는 특허, aid는 관련 PubChem 실험, structure_group은 동일 구조 그룹이다. seen_structure, seen_connectivity, seen_scaffold는 F 기준, seen_pool은 G12D 분류 자료, seen_kras는 전체 KRAS 연결 구조 기준이다. candidate는 가장 엄격한 조건이다. [분석 코드](../notebooks/22_external_overlap.py)는 로컬 data/extcheck API 스냅샷과 data/processed 파일을 사용한다.
