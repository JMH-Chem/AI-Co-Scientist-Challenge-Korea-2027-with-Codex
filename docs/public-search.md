# 공개 구조의 추가 탐색과 복원 점검

[정밀 탐색 P](refit.md) · [보정 모형과 개발용 84.70%](recovery.md)

## 새 출처의 고정 범위

2026-12-25 KST. 기존 CFID-AFLOW-1 포함 DB의 마지막 대표 구조 ID는 4,294,225다. 아래 순서로 추가하며 기존 구조 번호와 앞부분의 회절선은 보존한다. 개발용 입력에서 주어진 원소 집합에 대해 계산하므로 별도 평가 입력에서는 원소 필터링부터 다시 해야 한다. 대회 소속 구조 목록과 PXRDBench의 구조 파일·분할은 읽지 않는다.

| 순서 | 추가 자료 | 선별 기준 |
|---|---|---|
| 1 | NOMAD의 AFLOW | 공개 2차 이완 자료의 격자로 [사전 설정](refit.md#후속-공개-db-검색의-고정-조건)에 따라 좌표를 수집 |
| 2 | Alexandria PBEsol | PBE와 동일 ID도 유지, [5개 파일](../pxrd/expand/additions.json) |
| 3 | Alexandria SCAN | 같은 기준으로 5개 파일 |
| 4 | Materials Project 2026-09-28 | 아래 BY-C 조건과 기존 원소 필터를 적용 |

- [Materials Project](https://materialsproject.org/)의 [공개 Summary 2026.09.28](https://materialsproject-build.s3.amazonaws.com/collections/summary/version=2026-09-28/part-00000-2cc5f2cc-2a79-4051-b013-2f9dec6a302e-c000.zstd.parquet)을 사용했다. A. Jain 외, *APL Materials* 1, 011002 (2013), [DOI](https://doi.org/10.1063/1.4812323). 원본 414,503,512바이트의 SHA-256은 `669e5a3bdf1644633f8c771a98b434bf449451a9aa6ce2556d0901ba1dff235b`다.
- [이 배포본의 가공 자료](https://huggingface.co/datasets/materials-toolkits/materials-project)에서 개별 라이선스 정보가 빠진 것을 확인했다. 원본의 개별 표시를 읽어 `deprecated == false`이고 `builder_meta.license == BY-C`인 154,377건만 [변환](../pxrd/expand/import_db.py)했다. 280,159건에서 갱신 제외 8,834건, 다른 라이선스 표시 116,948건을 제외했다. 원소 조건을 통과한 것은 104,259건이다. 격자와 원자 좌표, 원자 번호, 공개 ID를 보존한다.
- 과거 숫자형 MP ID와 이번의 영문 ID를 문자열로 대조하면 현 조건에서 일치가 없다. [장식 셀 서명 비교](../pxrd/expand/survey.py)에서 기존 4,294,225개 DB와 68,909건이 겹쳤고, 나머지 안에서 3건이 중복됐다. 이 자료를 단독으로 추가했을 때의 신규 대표는 35,347개다. 전체 62,708종 기약 조성 중 새 조성은 2종이다. 다른 출처를 먼저 추가하면 일부가 중복될 수 있다. 격자의 미세한 반올림 하나로도 서명이 달라질 수 있다.

```bash
# 기존 398만 구조 DB를 구성한 작업 폴더
python -m pxrd.expand.import_db mp26c
python -m pxrd.expand.survey afdb/expanded.db staging/mp26c.db
python -m pxrd.expand.precompute --workers 1 mp26c
```

## 별도 출처를 제외한 모의 시험

[출처 전체를 제외하는 방법](recovery.md#다른-공개-출처-전체를-제외하는-시험)으로 CFID-AFLOW-1을 제외했다. 구조군을 나눈 합성 조정 600건에서 얻은 결과다. 후보 보존은 S까지 추가한 목록이다. 이 실험의 구조 번호를 개발용 추론에 넘기지 않는다.

| 실제 상 수 | 시료 | 기존 DB 가능 | 후보 보존 | P | S | Q |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 300 | 238 | 215 | 164 | 189 | 189 |
| 2 | 100 | 69 | 64 | 30 | 45 | 47 |
| 3 | 100 | 86 | 68 | 26 | 42 | 48 |
| 4 | 100 | 84 | 67 | 43 | 53 | 53 |
| 전체 | 600 | 477 | 414 | 263 | 329 | 337 |

상 수 일치는 P 466, S 514, Q 571건이다. 기존 자료에 동치 대체물이 있는 경우가 477건으로, 한 행을 무작위로 가린 실험의 401/1,200과 차이가 있다. 단일상 300건에서 상 수를 알려 주고 입방정계 색인을 사용한 예비 실험도 했다. 엄격한 90% 개선 기준에서 13건이 채택됐고 6건을 얻고 1건을 잃어 189건에서 194건으로 늘었다.

## 다음 비교

1. 새 DB가 완성되면 P를 그대로 사용해 기존 P와 비교한다. Q·RQ 및 대칭 보정 M·RM도 같은 조건으로 평가한다. 각 모형의 후보 선택은 입력만으로 동결한다. 같은 입력의 여러 모형을 채점한 뒤 시료별 정답을 골라내지 않는다. 공개 원천 추가 효과는 DB별 이론적 상한, 후보 확보율, 실제 채점을 함께 집계한다.
2. 새 구조 생성 가설은 결정 대칭 보정을 마친 M에서 검증한다. 먼저 점검하는 주 조건은 이탈도가 120을 초과해 개선되고 8,501을 뺀 초과분의 90%도 초과해 개선된 경우다. 60%, 97% 문턱의 결과는 민감도 비교에 둔다. 원본 포함 및 누락 조정의 3대1 가중합이 늘면 같은 조건을 독립 점검으로 넘긴다. 대체 공개 출처 시험에는 Q를 적용한다.
3. 별도의 약한 상 실험에서는 [pymatgen을 이용한 독립 합성](recovery.md#두-파장을-별도로-계산한-합성-결과)의 계수 잡음이 큰 관측을 살핀다. 시료마다 예측해야 할 상 수 및 모든 구조가 맞았을 때를 기준으로 삼는다. 실제 상의 크기, 수, 조성과 기기 조건은 합성 사후 집계 때에만 사용한다.

## 병합 검증 및 재현

[무결성 점검](../pxrd/expand/integrity.py)은 실제 기존 DB와 추가 DB의 시스템 표, 별칭의 대상과 공개 ID, 회절선 파일의 기존 바이트, 오프셋, 원소 집합 순서를 대조한다. 각 파일 SHA-256과 SQLite quick_check도 검사한다. 3,983,209개에서 4,294,225개로 바뀐 앞선 실험 폴더로 먼저 점검했다. 기존 대표와 별칭의 변경 없이 대표 4,294,225개, 별칭 239,989개, 선 499,415,882개, 원소 집합 127,219개가 확인됐다.

[신규 병합](../scripts/recovery_bank.sh)은 398만 구조 폴더에서 시작한다. 원본 공개 메타데이터 스냅샷이 달라질 수 있으므로 6,788,692개 항목을 확인한다. API가 일시적으로 실패한 경우 받은 메타데이터와 좌표 배치를 캐시에서 재사용한다. 페이지별 색인을 새로 만드는 명령이므로 기존 작업 경로에 같은 이름의 색인이 있으면 건너뛰거나 덮어쓰지 않고 중단한다. 진행 중 미리 받은 좌표는 최종 순위 조건에 해당할 때만 포함된다.

```bash
# refit.md에서 정한 실행 환경과 확장 모듈을 사용한다.
# work는 합성 학습 경로, bank는 새 출력 폴더, repo는 저장소 경로다.
python -m pxrd.expand.integrity "$afdb" --base .
bash "$repo/scripts/recovery_bank.sh" "$afdb" "$work" "$bank" 2
cd "$bank"
mkdir -p pxrd-challenge
ln -s "$dev/inputs" pxrd-challenge/inputs
# PYTHONPATH에서 최신 pxrd_cpu, pxrd_response, pxrd_lattice를 불러올 수 있어야 한다.
bash "$repo/scripts/recovery_predict.sh" "$work" n 2
# 동결 목록과 해시 확인 후 채점한다.
bash "$repo/scripts/recovery_score.sh" "$dev" "$score_python" n
bash "$repo/scripts/recovery_direction_score.sh" "$dev" "$score_python" n
bash "$repo/scripts/recovery_audit.sh" "$dev/reference" n "$w80_folder" "$afdb" 2
python -m pxrd.expand.incremental "$dev/reference" aflow1 nomad_final alex_ps alex_scan mp26c
```

[추가 자료 순서별 상한](../pxrd/expand/incremental.py)도 공식 채점 이후에만 측정한다. DB에 실제로 추가한 순서의 효과로, 같은 구조가 여러 출처에 있으면 맨 먼저 등장하는 자료에 기여분이 귀속된다. 한 조성이 반복된 혼합물에서는 서로 다른 후보를 찾아 일대일 대응이 되는지 확인한다. 개별 정답의 구조 번호를 출력하지 않는다.
