# 추가 공개 구조와 새로운 격자 후보

[기준 실험과 85.60%](public-search.md) · [평가 원칙과 합성 분할](refit.md) · [최초 비교](retry-validation.md)

## 비교 계획

2026-12-25 KST. 기존 FC의 개발용 오답 288건 중 220건은 사용한 공개 구조로 조합이 불가능했다. 먼저 데이터베이스의 범위를 넓힌다. 한편 최종 순위에서 놓친 40건과 탐색에서 놓친 23건, 후보 보존 후 상 수가 틀린 5건에 대해서도 별도 가설을 검토한다. 오류의 단계별 총계만 연구 방향에 사용한다. 정답 파일과 시료별 채점값은 학습·검색·추론 경로에 두지 않는다. 공식 개발용으로 반복해서 실험하므로 결과를 독립 성능 추정치로 제시하지 않는다.

- N은 [앞서 지정한 4종](public-search.md#새-출처의-고정-범위)을 순서대로 추가한다. NOMAD의 AFLOW 자료는 6,788,692개 메타데이터에서 합성 조정으로 정한 기준을 적용한다.
- H는 N 뒤에 [과거 OQMD](public-search.md#다른-계산-시점의-oqmd), JARVIS-DFT 2025, COD를 이 순서로 더한다. 각각의 출처가 추가하는 대표 구조 수와 정답 조합 포함 수를 따로 집계한다. P로 DB 자체 효과를 비교한다. Q, RQ, M, RM, F, C, FC의 설정은 유지한다.
- 모든 시료에 같은 규칙을 사용한다. 추가 자료의 원소 필터와 격자 검색은 관측 입력에 의존한다. 새 평가 입력이 주어지면 원소 필터부터 다시 실행해야 한다. 검색용 구조와 관측값, 정답 파일, 시료별 출력은 Git에서 제외한다. 외부 요청은 공개 자료의 파일 주소, 행 번호, 공개 ID만 이용한다.

## JARVIS-DFT의 업데이트

[JARVIS-DFT](https://doi.org/10.6084/m9.figshare.6815699)의 [2025-09-24 구조 파일](https://ndownloader.figshare.com/files/64391379)을 사용했다. [관련 논문](https://doi.org/10.1016/j.commatsci.2025.114063). 기존에는 이전 배포본을 사용했다. 새 압축 파일은 48,447,610바이트이고 SHA-256은 `f9e0a3309f0000d5de1ec9e49c93963109ea45e63f451103f8f6595d2eabf7f5`다. Figshare API의 해당 자료에 라이선스 표시가 비어 있어 원본은 재배포하지 않는다.

| 항목 | 구조 수 |
|---|---:|
| 읽은 기록 | 93,902 |
| 원소 조건 통과 | 68,565 |
| 기존 4,294,225개 DB와 서명 일치 | 56,290 |
| 추가분 내 중복 | 18 |
| 단독 추가 시 새 대표 | 12,257 |

기약 조성 44,215종 중 271종이 새 조성이며 해당 대표는 272개였다. 같은 원천의 다른 판에서 격자 반올림만 달라져도 서명은 달라질 수 있다. 신규 정답 구조 수는 채점 뒤 별도로 확인한다.

## 실험 결정구조 데이터베이스

[Crystallography Open Database](https://www.crystallography.net/cod/)의 [2026-07-06 CC0 스냅숏](https://huggingface.co/datasets/LMucko/crystallography-open-database/tree/7d0b1c92860e8092ac469c6d3780f9666c305692)을 사용한다. Gražulis 외, *Nucleic Acids Research* 40, D420–D427 (2012), [DOI](https://doi.org/10.1093/nar/gkr900).

1. [메타데이터 수집](../pxrd/expand/cod.py)에서 30,397,863,592바이트 파일의 맨 끝 560,190바이트와 격자·화학식이 든 54개 범위 42,391,739바이트만 먼저 요청했다. 순서대로 이어 붙인 SHA-256은 `9ba575f4a22c7fded400f4129ad4439f82bef43e25f0f5dadc87f0705406e136`이다.
2. 533,486개 중 [정수로 판독할 수 없는 셀 조성](../pxrd/lattice/experimental.py) 106,831개, 원소 조건 불일치 297,480개, 원자 수·변 길이·부피·각도 조건 불일치 24,387개를 제외했다. 104,788개 격자와 768,501개 관측-후보 쌍을 비교했다.
3. CFID-AFLOW-1 추가 후 P에서 기존 [NOMAD와 같은 조건](refit.md#후속-공개-db-검색의-고정-조건)으로 관측과 잔차 중 큰 점수를 사용했다. 483건에서 최대 5개, 나머지 1,517건에서 최대 1개로 제한하고 점수가 양수인 후보를 합쳤다. [선택한 435개 공개 ID](../pxrd/lattice/cod_cells.py)의 SHA-256은 `c9df53225a2ea3d267abbb011a71328bf4bc23cc5cecb4c55c4ff408220fcb45`다. 나중에 서로의 후보를 사용할 수 있다.
4. 원문 170건을 받은 뒤 스냅숏의 행 조회 서비스가 일부 큰 행 그룹을 거절해 전체 자료의 SVN 판본 열도 읽었다. 끝부분과 해당 열을 이은 SHA-256은 `9d633ce3cf8b2aad1ac0143b3a5cf38f5e4731644a3789a73cbbca9e13784bea`다. 처음 받은 170건이 모두 해당 판본과 일치했다. 나머지는 [그라나다 대학의 COD 미러](https://qiserver.ugr.es/cod/)에서 같은 ID와 SVN 판본인 파일을 사용한다. 판본이 바뀌거나 CIF가 온전하지 않으면 제외한다.
5. [좌표 검증](../pxrd/expand/experimental.py)에서 무질서 점유, 선언한 셀 조성과 다른 원소 및 원자 수, 원자당 부피 2 Å³ 미만, 서로 다른 원자 사이 거리 0.55 Å 미만을 제외한다. COD의 실험 조건과 계산 구조의 차이가 크므로 검색에 넣은 효과는 별도로 기록한다.

기존 확장 DB 작업 폴더에서 아래 순서로 실행한다. 입력과 P 로그를 가진 afdb는 CFID-AFLOW-1까지의 작업 경로다. 임시 파일을 위한 희소 파일 지원과 이전 단계의 네이티브 모듈이 필요하다. 미러가 갱신되면 사용 가능한 판본 수가 바뀔 수 있다.

```bash
python -m pxrd.expand.import_db jarvis25
python -m pxrd.expand.precompute --workers 1 jarvis25
python -m pxrd.expand.survey afdb/expanded.db staging/jarvis25.db
python -m pxrd.expand.cod cod
(
  cd afdb
  python -m pxrd.lattice.experimental ../cod/metadata.parquet ../cod/public
  python -m pxrd.lattice.screen ../precision/lattice.txt af1.jsonl ../cod/public \
      --predictions af1-pred.jsonl --workers 2
  python -m pxrd.lattice.cod_cells ../cod/public af1.jsonl af1-pred.jsonl \
      ../cod/chosen --public-mirror ../cod
)
python -W ignore -m pxrd.expand.import_db cod_exp
python -m pxrd.expand.precompute --workers 1 cod_exp
python -m pxrd.expand.survey afdb/expanded.db staging/cod_exp.db
```

## 공개 원형에 원소를 바꿔 배치하는 실험

검색한 공개 구조가 관측을 충분히 설명하지 못할 때 한 상의 원소 배열과 격자를 새로 제안한다. 기준은 [입방정계 C](public-search.md#자동-상-수에서-원형으로-한-상-생성)와 같다. 생성에는 합성 정답과 누락 정보도 전달하지 않는다. 통계 계산에서만 실제로 숨긴 구조와 모든 정답 상을 비교한다.

### 두 축의 길이를 찾는 방법

[정방·육방 설정의 원형 130개](../pxrd/prototypes/axial.py)를 더하는 조건을 FCA로 정했다. M이 선택한 구조의 적합 잔차에서 시도한 합성 조정 결과다. 구조를 바꿀 때는 이탈도의 초과분이 90%보다 크게 줄고 절대 감소량도 120보다 클 것을 함께 요구했다.

| M에 추가한 원형 | 원본 포함 / 1,200 | 원본 하나 누락 / 1,200 | 누락에서 교체 | 누락에서 얻음 / 잃음 | 포함 3배 + 누락 |
|---|---:|---:|---:|---:|---:|
| 없음 | 1,181 | 307 | 0 | — | 3,850 |
| 입방 | 1,181 | 318 | 19 | 11 / 0 | 3,861 |
| 두 축 | 1,181 | 329 | 47 | 22 / 0 | 3,872 |
| 입방과 두 축 | 1,181 | 336 | 59 | 29 / 0 | 3,879 |

두 종류를 함께 쓰면 입방에서 18건 늘어 독립 점검으로 진행했다. 원본 포함 점검에서는 엄격한 조건에서 교체가 없었고 1,190건을 맞혔다. 개발용에서는 RM의 잔차에서 구조를 만들고, 고른 원형이 조건을 통과하지 못하면 F를 사용한다.

### 별도의 공개 표본으로부터 얻은 익명 원형

1. [CFID-AFLOW-2에서 추출](../pxrd/prototypes/donors.py)한다. 기존 합성 학습·조정·점검과 별도 출처 합성 조정·점검의 구조 번호를 모두 제외했다. 남은 282,989개에서 시드 20410619로 75,000개를 비복원 추출했다. 원자료의 행이 겹치지 않도록 했다. 다른 DB에 같은 결정형이 있을 수 있고, 같은 공간군과 Wyckoff 자리를 가진 구조도 있다. 원형 자체를 모두 가린 실험으로 해석할 수 없다.
2. spglib 허용 오차 0.04 Å에서 표준 셀 48원자 이하와 1~4종 원소를 대상으로 공간군·표준 셀 원자 수·원소별 Wyckoff 문자에 따라 1,354개 군을 만들었다. 표준화할 수 없거나 조건에 맞지 않은 763개를 제외했다. 각 군에서 부피로 정규화한 격자와 거리 분포가 성분별 중앙값에 가장 가까운 구조를 쓴다. 45회 이상 나온 163개 군은 69,422개 표본을 포함한다.
3. 원소와 부피, 공개 ID를 제거한 뒤 입방 30개, 두 축 77개, 사방 44개, 낮은 대칭 12개를 얻었다. 원소 수로는 1종 3개, 2종 127개, 3종 33개다. 이 조건에서 4종 원형은 남지 않았다. 압축 전 원형 목록 SHA-256은 `7f847944ac725fa23bb7914880100caf7220de24794f853bcd9ab2420d60057e`다.
4. [격자 탐색](../pxrd/prototypes/rings.cpp)은 각 반사의 역격자 방향으로 sin²θ를 길이별 기여로 나눈다. 1~3개의 독립적인 반사와 관측 피크를 대응시켜 세 축의 제곱 역수 배율을 계산한다. 원자당 부피와 축비 변화를 제한하고 두 잡음 가정에서 분말 회절 신호에 대한 설명력을 평가한다.
5. [결정구조 재계산](../pxrd/prototypes/decorate.py)에서 원자 거리가 지나치게 짧은 후보를 제거하고 대칭에 따른 미세한 격자 변화와 세기, 공통 피크 폭을 보정한다. 분율 좌표는 이 단계에서 고정한다. 사방정계보다 대칭이 낮은 경우는 근사 모형이며 독립 각도를 모두 자유롭게 탐색하지 않는다. 생성 CIF는 공식 채점과 같은 방식으로 읽어 다시 대조한다.

이 원형을 더한 조건을 FCAG로 정했다. FCA와 같은 3대1 합성 조정 가중합에서 3,879를 초과하고 원본이 있는 조건에서 후퇴하지 않을 때만 독립 점검 및 개발용 비교로 넘긴다. 공통 원형이 있으면 이탈도가 더 작은 한 개를 제안하고, 개선 조건은 유지한다. 여러 설정의 시료별 채점 결과를 교체 기준으로 쓸 수 없다.

```bash
# 기존 합성 경로에서 실행한다. 최신 pxrd_cpu와 pxrd_response가 필요하다.
g++ -O3 -std=c++17 -march=native -Wall -fPIC -shared -fvisibility=hidden \
    $(python -m pybind11 --includes) "$repo/pxrd/prototypes/rings.cpp" -o pxrd_rings.so
python -m pxrd.prototypes.donors donor75.json --exclude split/{train,tune,test}.json \
    ../afdb/cross/{tune,test}.json --workers 2
for mode in full miss; do
  name="tune-$mode"
  shift_type=none
  if [[ "$mode" == miss ]]; then shift_type=single; fi
  python -m pxrd.prototypes.complete split/tune "tune-metric-$mode.jsonl" \
      "m-tune/$mode.jsonl" "public-$name.jsonl" --workers 2 --family public --donors donor75.json
  python -m pxrd.prototypes.freeze "cubic-$name.jsonl" "axial-$name.jsonl" \
      "public-$name.jsonl" --combine "all-$name.jsonl"
  python -m pxrd.prototypes.check split/tune.json "all-$name.jsonl" --shift "$shift_type"
done
```

공식 개발용 비교 스크립트는 [후보 작성](../scripts/extension_index.sh)과 [동결 후의 채점](../scripts/extension_score.sh)을 분리했다. AFLOW-1까지의 폴더에서는 `bash "$repo/scripts/extension_index.sh" af axial 2`로 FCA를 만든다. FCAG 진행 시 `bash "$repo/scripts/extension_index.sh" af public 2 ../precision/donor75.json`을 추가한다. 두 결과의 목록을 기록한 뒤 `bash "$repo/scripts/extension_score.sh" "$dev" "$interpreter" af fca fcag`를 실행한다.

## 첫 추가 자료 검증과 비교 조건

### 실험 CIF 검증

모든 435개가 같은 공개 파일 ID와 판본으로 확인됐다. 캐시에는 기존 스냅숏의 170개와 그라나다 대학 미러의 265개가 있다. 원문 캐시 연결 SHA-256은 `66b9f02bf434c6cf14fe9f7256729cc5846faaeb029813852baf11e416f643bb`이다. SVN 날짜 주석의 언어가 미러에 따라 달라질 수 있어 변환한 좌표와 회절선도 확인했다.

| COD 확인 결과 | 수 |
|---|---:|
| 무질서 점유 | 67 |
| 선언과 다른 셀 조성 | 15 |
| CIF 해석 실패 | 4 |
| 기하학적 부적합 | 3 |
| 최종 좌표 변환 | 346 |
| 추가분 내 중복 | 4 |
| CFID-AFLOW-1까지의 DB에 단독 추가 시 새 대표 | 342 |

306종 기약 조성 중 28종이 새 조성이며 해당 대표는 29개였다. 변환한 임시 SQLite의 SHA-256은 `e89946e695b80d2f4937bfd2159a51bca1d988d8285a167792bb4d00d39daa68`, 회절선은 `dbf556ff897da0c300b025c8d13650d931f3afb3856a5267e35acc4495320c14`다.

### 두 축 후보의 독립 점검

합성 원본 한 행을 숨긴 독립 점검에서 M이 맞힌 291건을 기준으로 비교한다. 모든 상이 일대일로 일치한 시료 수다.

| 원형 | 1상 / 600 | 2상 / 200 | 3상 / 200 | 4상 / 200 | 합계 | 교체 | 얻음 / 잃음 |
|---|---:|---:|---:|---:|---:|---:|---:|
| M | 151 | 51 | 47 | 42 | 291 | — | — |
| 입방 | 167 | 51 | 47 | 42 | 307 | 31 | 16 / 0 |
| 두 축 | 154 | 54 | 47 | 43 | 298 | 30 | 7 / 0 |
| 두 종류 결합 | 170 | 54 | 47 | 43 | 314 | 54 | 23 / 0 |

합성 조정에서 입방 대비 18건이었던 순증은 7건으로 줄었다. 결합안의 60% 조건은 25건을 얻고 2건을 잃었으며, 97% 조건은 16건을 얻고 0건을 잃었다. 사전 지정한 90% 조건을 적용한다.

### 익명 원형의 추가 검증

- FCAG는 원본 포함 조정 1,200건에서 1,181건 중 1건을 잃었다. [이미 정한 조건](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/2572ce1)을 만족하지 못했기 때문에 이 설정은 개발용에서 평가하지 않는다.
- [새 확인 절차](../pxrd/prototypes/confirm.py)를 붙인 실험을 FCAT로 부른다. FCA가 이미 채택한 구조는 유지한다. 별도 공개 표본에서 제안된 후보는 앞서 정한 90%와 120 기준을 통과해야 한다. 이후 새로 쓴 CIF에서 좌표를 읽어 기존 공개 후보와 각각 영점, 이중선 비율, 폭, 로렌츠 성분을 같은 방법으로 보정한다. 두 모형의 예측 평균을 사용해 계수 분산과 추가 오차 분산을 계산한다. [기존 합성 교란](../pxrd/refit/simulate.py)의 세기 표준편차 0.085, 폭의 ±6% 변화, 영점 0.006°, 상대 격자 변화 0.0001을 가정해 강한 피크 주변의 과도한 지지를 줄인다. 보정 뒤에도 기존 기준을 통과하며 공통 분산으로 나눈 제곱오차 합도 120보다 크게 줄 때만 교체한다.
- 이 규칙은 앞서 관찰한 실수를 고려해 만들었다. 같은 원본 포함 조정에서 잃었던 한 건을 보존했다는 사실은 독립 검증이 아니다. 원본 누락 조정에서 FCA 336건을 넘어야 독립 점검을 진행한다. 독립 점검 원본 포함 1,190건을 유지하며 누락 314건보다 나아질 때 개발용에서도 실험한다. 별도 출처 실험은 CFID-AFLOW-1 전체를 가린 뒤 Q로 상 수를 선택한 600건에서 비교한다. 해당 결과에서 문턱을 고르지 않는다.

```bash
python -m pxrd.prototypes.confirm split/tune tune-metric-full.jsonl public-tune-full.jsonl \
    trust-tune-full.jsonl --primary cubic-tune-full.jsonl axial-tune-full.jsonl
python -m pxrd.prototypes.check split/tune.json trust-tune-full.jsonl --shift none
```

## FCA 개발용 제출물 동결

기존 CFID-AFLOW-1까지의 4,294,225개 DB를 그대로 사용했다. 두 축 검색 조건은 합성 실험과 같다. RM에서 기준을 충족한 334건에 1,384회 시도했고 두 축 단독의 엄격한 기준을 만족한 경우는 15건이었다. 결합안은 2,000건에 3,982개 상을 예측했으며 생성한 구조가 들어간 경우는 22건이다. F에서 22건, FC에서 13건의 제출 경로가 바뀌었다. 아직 이 조건의 정답은 대조하지 않았다.

- `runs/affca.sha256`은 검색·선택 기록 네 개, 예측 JSON 한 개와 CIF 3,978개를 기록한다. SHA-256은 `f9bd782b4f9a1da067c1ba6c5d4cfccfda3c842145aae4653ed43ebe64c5fb7b`다. 목록의 3,983개 파일을 전부 대조했다.
- [동결 후 비교](../scripts/extension_score.sh)는 `bash "$repo/scripts/extension_score.sh" "$dev" "$interpreter" af fca`로 실행한다. 이 실험은 공개 표본 163종의 추가 원형을 사용하지 않는다.

## 검색 색인의 공유와 검증

DB를 늘릴 때마다 앞선 회절선을 다시 저장하는 비용을 줄였다. [병합](../pxrd/expand/append.py)의 기본 동작은 독립적인 단일 파일이다. `--share-lines`를 붙이면 [앞부분의 파일을 참조](../pxrd/expand/segments.py)하고 새 회절선만 저장한다. 참조한 파일을 그대로 보존해야 한다. 검색 시 전체 레코드를 작업자 생성 전에 연속 버퍼로 한 번 읽고 읽기 전용으로 바꾼다. 단일 파일의 메모리 매핑에 비해 버퍼 용량만큼 RAM이 더 필요하다. 시스템 표, 별칭, 회절선 위치와 원소 집합은 기존과 같다.

[실자료 비교](../pxrd/expand/verify_lines.py)를 3,983,209개에서 4,294,225개로 확장했던 자료로 수행했다. 앞의 2,880,962,928바이트를 참조하고 나머지 115,532,364바이트를 별도로 저장했다. 연속 파일과 공유 버퍼의 회절선 499,415,882개가 같았고, 고정 난수 벡터 하나로 계산한 대표 구조 4,294,225개의 검색 점수가 전부 같았다.

| SHA-256 대조 | 값 |
|---|---|
| 회절선 바이트 전체 | `67148fd47fdf3d6b494f9d5977de8476a2683cf980327431b66e10a2d7b9c21c` |
| 검색 점수 벡터 | `47effefb110aaf242b424426eee069823c099d11b671d6ca47a8b8de1dfa4e5e` |

```bash
python -m pxrd.expand.verify_lines . afdb
python -m pxrd.expand.append ndb nomad_final alex_ps alex_scan mp26c --base afdb --share-lines
python -m pxrd.expand.integrity ndb --base afdb
python -m pxrd.expand.append hdb oqmd21 jarvis25 cod_exp --base ndb --share-lines
python -m pxrd.expand.integrity hdb --base ndb
```

설치 환경에서 심볼릭 링크를 지원하지 않으면 두 명령의 `--share-lines`를 생략하면 된다. 물리 파일별 해시는 달라지지만 [무결성 검사](../pxrd/expand/integrity.py)의 `logical_lines_sha256`은 일치해야 한다.

## 두 축 후보의 공식 개발용 채점

[동결한 FCA](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/fcfe981)에서 **1,716/2,000건, 85.80%**를 맞혔다. FC보다 4건, F보다 11건을 더 맞혔고 두 비교에서 모두 잃은 정답은 없었다. FC와의 차이는 0.20%p다. 양측 정확 McNemar 검정의 보정하지 않은 p는 0.125로, 같은 개발용 자료를 반복해 사용한 작은 차이다.

| FCA | 완전 일치 | 현재 공개 조합 부재 | 탐색 탈락 | 보존 후 상 수 오류 | 보존 후 순위 오류 |
|---|---:|---:|---:|---:|---:|
| 1상 | 931 | 54 | 1 | 0 | 14 |
| 2상 | 295 | 30 | 3 | 2 | 4 |
| 3상 | 253 | 60 | 4 | 2 | 14 |
| 4상 | 237 | 73 | 14 | 1 | 8 |
| 합계 | 1,716 | 217 | 22 | 5 | 40 |

전체 상 수는 1,945건에서 맞았으며 과소 36건, 과대 19건이었다. 생성한 구조를 포함한 예측 22건 중 12건이 정답이었다. F와 비교해 공개 구조로 조합이 불가능하던 10건과 탐색 탈락 1건을 새로 맞히고 기존 정답 한 건을 유지했다. 생성 전 DB 자체의 부재는 227건으로 같다. 점수 차이는 생성한 모든 원자 위치가 정확하다는 근거로 사용할 수 없다.

```bash
python -m pxrd.prototypes.outcome "$dev/reference" f-af.jsonl f-audit.json aff_contrast_wls affca
python -m pxrd.refit.bundle runs/affca runs/affca.sha256 pxrd-FCA-dev.zip
```

ZIP을 새 경로에 풀어 공식 채점기에 다시 넣었다. 공식 결과 JSON 두 개가 바이트 단위로 같았다. 관련 SHA-256은 다음과 같다.

| 파일 | SHA-256 |
|---|---|
| FCA 공식 결과 | `68eae0d2328df0eb0969cb704b96fa67824d457ac625b891dce50d37dafaab77` |
| FCA ZIP | `e5dae37bf62635052fa00a87d4111415fb5510bc49742ad5007386558cfb6f0e` |

후속 연구는 [약한 상을 포함하는 새 합성 조정과 후보 선택](weak-selection.md)에서도 진행한다.

## 원자 위치를 조정하기 전의 합성 비교

조정용 시료만으로 [기기와 세기 오차 확인](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/9c30124) 전후를 비교했다. 사용한 공개 구조와 상 수는 모두 M에서 고른 것이다.

| 생성 후 사용 규칙 | 원본 포함 / 1,200 | 원본 누락 / 1,200 | 누락에서 얻음 / 잃음 |
|---|---:|---:|---:|
| 생성 전 | 1,181 | 307 | — |
| 입방·두 축 원형 | 1,181 | 336 | 29 / 0 |
| 익명 원형 포함 후 이탈도 최소 | 1,180 | 363 | 56 / 0 |
| 익명 원형 추가에만 오차 보정 재확인 | 1,181 | 359 | 52 / 0 |

추가 검증을 거친 FCAT는 누락 조건에서 앞선 두 종류의 교체 59건을 유지하고 새로 46건을 교체했다. 합성 원본 포함·누락 조정 기준을 모두 통과해 별도 구조군 점검으로 넘겼다. 원본 포함 1건을 잃었던 FCAG는 개발용에서 사용하지 않는다. 확정된 원형 목록만 사용할 수 있도록 [동결 스크립트](../scripts/extension_index.sh)에서 SHA-256을 대조한다. FCAT의 실행 인자는 `af confirmed 2 ../precision/donor75.json`이다.

## 대칭을 유지한 위치 보정의 사전 조건

기존 원형은 분율 좌표를 고정한다. 같은 공간군의 고체라도 격자 길이와 별개로 바뀔 수 있는 원자 위치는 회절선의 세기를 바꾼다. 이전 조건을 통과하지 못한 시료의 생성 후보에 [내부 좌표 보정](../pxrd/prototypes/sites.py)을 추가했다.

1. 정수 회전과 분율 이동을 각 원자에 작용시키고 원소가 같은 원자에 일대일 대응시킨다. 직교 좌표에서 모든 대칭 연산을 평균한 뒤 강체 평행이동을 제거한다. 이 연산에서 보존되는 방향만 원자 위치의 자유도로 사용한다. 12개를 넘으면 생략한다.
2. 표준 단위로 대칭을 보존하는 변형률 0.25%와 내부 모드 변위 0.1 Å을 사용한다. 다른 상과 배경 성분을 제거한 뒤 원자 위치를 바꿀 때마다 구조인자와 격자를 다시 계산한다. 한 원자의 이동은 0.28 Å 미만, 주축별 변형률은 1.8% 미만으로 제한한다. 공간군이 달라지거나 원자가 너무 가깝게 배치된 결과는 버린다.
3. [새 CIF의 채택](../pxrd/prototypes/relax.py)은 기존 FCAT에서 고른 새 구조를 모두 유지한다. 다른 시료에서 이탈도의 초과분이 20%보다 크게 줄고 절대 감소량도 120보다 큰 후보를 보정한다. 내부 좌표 수에 ln(8,501)을 곱한 값과 변위 비용을 추가하고 90%·120 기준과 FCAT의 추가 검증을 적용한다.
4. 조정에서는 원본 포함 1,181건을 유지하며 누락 359건을 넘어야 별도 구조군에서 비교한다. 별도 구조군의 두 조건에서 FCAT에 비해 후퇴하지 않고 누락에서 늘어야 개발용 비교를 진행한다. 앞선 결과에 추가되는 시료가 극소수라면 공개 원천 확대와 합쳐 평가하고, 시료 한 건의 정오를 역산할 수 있는 별도 개발용 채점은 생략한다.

[제어 예제](../tests/test_sites.py)에서 NaCl은 내부 위치 자유도 0개, 세 원자의 일반적인 P1 셀은 평행이동을 제외한 6개, 우르츠광형 ZnO는 1개가 나왔다. ZnO의 분율 변수를 0.372에서 시작해 0.389로 만든 무잡음 혼합 프로필에 맞추자 격자 길이의 오차가 0.0001 Å 이내였다. 이 시험은 계산 검증용이다.

```bash
python -m pxrd.prototypes.relax split/tune tune-metric-miss.jsonl trust-tune-miss.jsonl \
    sites-tune-miss.jsonl {cubic,axial,public}-tune-miss.jsonl --workers 1
python -m pxrd.prototypes.check split/tune.json sites-tune-miss.jsonl --shift single
```

## 위치 보정의 조정 결과

원본 포함 합성 조정에서 FCAT가 1,181/1,200건을 맞힌 결과가 유지됐다. 원본 누락 조정에서는 517건을 검토해 27건의 구조를 추가로 바꿨다. 359건에서 366건으로 8건을 얻고 1건을 잃었다. 원본 포함 별도 점검에서도 FCAT와 추가 보정안 모두 M의 1,190/1,200건을 유지했다. 추가 보정안을 FCAV로 표기한다. 별도 출처 전체를 가린 조정 600건에서 Q의 337건에 입방·두 축 원형을 함께 적용할 때 37건을 얻고 5건을 잃어 369건을 맞혔다. 합성 점검의 조건은 그대로 유지한다.

## 공개 AFLOW의 다른 계산 단계

[JARVIS-ML-CFID-AFLOW-1](https://doi.org/10.6084/m9.figshare.13139690.v1)의 파일 25236956은 3,131,222,372바이트다. ZIP 앞 4 MiB를 압축 해제해 완전히 읽을 수 있던 569건의 auid 중 481건이 사용 중인 CFID-AFLOW-1의 대표 구조, 23건이 중복 출처에 해당했다. 다른 65건에는 원소 조건에서 제외된 기록이 포함될 수 있다. 앞부분 표본만 보고 전체 중복도를 단정하지 않는다.

N은 원래 정한 대로 NOMAD의 2차 이완 자료만 사용한다. [다른 단계 조사](../pxrd/lattice/stages.py)에서 공개 계산의 상위 폴더를 기준으로 관측 원소 조건과 격자 조건을 만족하는 2차 이완 기록이 없는 경우만 집계한다. 같은 폴더에 대안이 둘 이상이면 정적 계산, 밴드 계산, 1차 이완 순으로 선택하고 같은 단계라면 공개 ID의 사전순을 따른다. 예측의 성패에 따라 선택하지 않는다. 추가 실험을 진행하면 N, 이어지는 OQMD·JARVIS·COD 비교와 구분한다.

```bash
python -m pxrd.lattice.stages nomad/meta nomad/alternatives.json
```

## 다른 출처에서 추출한 익명 구조

[공개 원형 추출](../pxrd/prototypes/donors.py)에 다른 출처를 선택하는 옵션을 더했다. 기존 CFID-AFLOW-2 추출은 같은 시드와 조건을 사용한다. 이번에는 기존 3,983,209개 DB의 대표 출처가 AFLOW인 행을 빼고 시드 20489117로 150,000개를 비복원 추출한다. 기존의 합성 학습과 조정·점검, 출처 전체 제외 실험, 새 약한 상 자료에서 사용한 공개 구조 행을 모두 제외한다. 같은 물질의 다른 계산까지 완전히 배제하지는 못한다. 25번 이상 반복된 종류만 사용하며 원자 번호와 원래의 단위셀 부피를 버린다.

[합성 비교](../scripts/diverse_study.sh)에서는 앞선 순차 조건을 통과한 마지막 단계의 출력을 유지한다. 재확인과 내부 좌표 보정을 모두 통과했다면 `sites`, 재확인까지만 통과했다면 `trust`, 둘 다 통과하지 못했다면 `both`를 사용한다. 이미 채택한 생성 후보를 고정한 뒤 나머지만 새로 탐색한다. 이탈도 감소량과 공통 오차에 의한 재확인은 앞서 사용한 FCAT 기준을 유지한다. 새 원형에서 직접 채택하지 못한 후보에는 동일한 내부 좌표 보정을 한 번 시도한다. 원본 포함에서 후퇴가 없고 누락에서 증가해야 다음 점검으로 넘기며 별도 점검도 같은 조건을 사용한다.

```bash
python -W ignore -m pxrd.prototypes.donors diverse150.json --source other --size 150000 \
    --minimum 25 --exclude split/{train,tune,test}.json ../afdb/cross/{tune,test}.json \
    faint/{tune,test}.json --workers 1
# 예시. 이전 단계의 점검 결과에 따라 마지막 인자 앞의 기준 파일을 정한다.
bash "$repo/scripts/diverse_study.sh" tune miss sites 1
```

## 채점 전 제출물의 차이

[파일 비교](../pxrd/refit/changes.py)는 상의 순서를 무시하고 시료별 CIF 내용의 SHA-256을 중복 횟수와 함께 비교한다. 경로만 바뀐 경우는 같은 것으로 센다. 바이트가 달라도 결정학적으로 동치일 수 있다. 두 폴더에 동일한 입력 키가 있는지 확인하고 총 차이와 상 수가 바뀐 건수만 출력한다. 참조 구조와 채점 결과를 입력받지 않는다.

```bash
python -m pxrd.refit.changes runs/{aff_contrast_wls,affc,affca}
```

기존 F와 FC는 9건, F와 FCA는 22건, FC와 FCA는 14건이 달랐다. 각각 0, 1, 1건에서 상 수도 달랐다. 같은 입력에 대해 신규 변형이 이전에 채점한 변형과 파일 기준으로 한 건만 달라지면 그 하나의 정오를 역산할 수 있으므로 별도 개발용 채점을 하지 않는다. 이후 독립적으로 예측한 전체 실험에 포함할 수 있다.

## 익명 구조와 좌표 보정의 독립 합성 점검

원본 포함 점검은 1상 600건, 2상 200건, 3상 196건, 4상 194건으로 세 단계 모두 1,190/1,200건을 유지했다. 원본 누락 점검에서는 각 혼합물의 원래 공개 구조 한 행을 가렸다. 표의 교체와 정답 증감은 모두 같은 M과 비교했다.

| 누락 실험 | 1상 / 600 | 2상 / 200 | 3상 / 200 | 4상 / 200 | 합계 / 1,200 | 교체 | 얻음 / 잃음 |
|---|---:|---:|---:|---:|---:|---:|---:|
| M | 151 | 51 | 47 | 42 | 291 | 0 | — |
| 입방과 두 축 | 170 | 54 | 47 | 43 | 314 | 54 | 23 / 0 |
| 공개 원형 재확인 추가 | 182 | 56 | 47 | 43 | 328 | 83 | 37 / 0 |
| 내부 좌표 보정 추가 | 184 | 56 | 47 | 43 | 330 | 95 | 40 / 1 |

FCAT의 추가 29건 중 14건이 정답으로 바뀌었다. FCAV에서 한 번 더 12건을 교체해 3건을 얻고 1건을 잃었다. 2건 순증에는 불확실성이 크다. [사전 기준](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/b08a7db)에 따라 두 방법 모두 개발용 예측을 생성한다. 한 건만 바꾸는 변형은 앞서 정한 원칙에 따라 별도로 채점하지 않는다. 다양한 출처를 사용하는 다음 합성 실험의 시작점은 `sites`로 확정했다.

[실험 재현 안내](replay.md)에서 기본 DB와 추가분을 합치는 과정, 실행 환경과 예측 단계, 별도 채점 절차를 정리했다.

## FCAT 개발용 예측의 사전 동결

원래 CFID-AFLOW-1까지 합친 4,294,225개 색인을 그대로 사용했다. 334건의 관측에서 총 1,384개 조건을 탐색했다. FCAT에서 앞서 채택한 22건을 유지하고 15건을 추가했다. 총 3,982개 상을 예측했고 FCA와 비교해 변경된 15건의 상 수는 같다. CIF를 읽을 때 pymatgen이 유한 정밀도의 일부 분율 좌표를 이상값으로 반올림한다는 경고를 보였다. 확인 과정과 공식 채점 모두 저장한 CIF를 사용한다.

| 파일 | SHA-256 |
|---|---|
| FCAT 전체 동결 목록 | `3d2ff7a729781670f563ed5ef720e067f91340935483b4cb38fafa4df4d7481c` |
| FCAT 예측 JSON | `9b546924bfbf5fec2fbb609433ba1c3916f5601179b911600a830bf9227edb31` |
| 재확인 로그 | `be0ff903d0deb06b0eb720c4c783c223e82d3f314eb02f4805b0d69ec708fd4c` |

내부 좌표 보정 FCAV는 이전 37건을 유지하고 205개 후보를 검토했다. 비용이 낮아진 후보는 91개였으나 추가 채택 기준을 통과한 경우는 없었다. FCAV 동결 목록은 `14284d6b063b7a694e354d4497a8510f77238454f518876b758c3fd2978521a3`이다. 파일 경로가 달라 목록 해시가 다르다. 두 예측 JSON과 모든 시료의 CIF 내용이 같아 FCAT만 공식 채점한다.

## FCAT 공식 개발용 채점

[예측 동결 9445426](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/9445426) 후 채점했다. 공식 결과의 SHA-256은 `68eae0d2328df0eb0969cb704b96fa67824d457ac625b891dce50d37dafaab77`이다. FCA와 결과 JSON이 바이트 단위로 같았다.

| 방법 | 1상 | 2상 | 3상 | 4상 | 완전 일치 | 생성 후보 중 정답 |
|---|---:|---:|---:|---:|---:|---:|
| FCA | 931 | 295 | 253 | 237 | 1,716/2,000 (85.80%) | 12/22 |
| FCAT | 931 | 295 | 253 | 237 | 1,716/2,000 (85.80%) | 12/37 |

기존 정답 손실은 없고 새로 맞힌 시료도 없었다. 첫 실패 집계 역시 조합 부재 217건, 탐색 탈락 22건, 상 수 오류 5건, 보존 후 순위 오류 40건으로 같았다. 별도 합성 누락 실험에서의 순증 14건은 이 개발 자료에서 나타나지 않았다. 같은 4,294,225개 DB에서 권장하는 방법은 앞선 FCA로 유지한다.

```bash
bash "$repo/scripts/extension_index.sh" af confirmed 2 ../precision/donor75.json
bash "$repo/scripts/extension_index.sh" af refined 2
python -m pxrd.refit.changes runs/{affca,affcat,affcav}
# 사전 동결과 비교를 마친 뒤 채점했다.
bash "$repo/scripts/extension_score.sh" "$dev" "$score_python" af fcat
python -m pxrd.prototypes.outcome "$dev/reference" f-af.jsonl f-audit.json aff_contrast_wls affcat
```

다음 공개 자료 추가 효과는 [NOMAD 전체 공개 메타데이터와 새 DB](nomad.md)에서 별도 비교한다.

## 출처 전체를 빼고 원형 생성 결과 재확인

[별도 합성 자료](public-search.md#별도-출처를-제외한-모의-시험)의 CFID-AFLOW-1을 통째로 가렸다. 기존 DB에서 선택한 Q의 상 수를 유지한 결과다. 조정과 점검에서 이 비교를 위한 문턱은 따로 맞추지 않았다. 얻음과 잃음은 같은 열의 Q 기준이다.

| 방법 | 조정 / 600 | 얻음 / 잃음 | 별도 점검 / 600 | 얻음 / 잃음 |
|---|---:|---:|---:|---:|
| Q | 337 | — | 331 | — |
| 입방·두 축 | 369 | 37 / 5 | 338 | 11 / 4 |
| 공개 원형 재확인까지 | 384 | 54 / 7 | 350 | 29 / 10 |
| 내부 좌표 보정까지 | 391 | 65 / 11 | 358 | 41 / 14 |

별도 점검에서 Q가 결정한 상 수는 579건에서 맞았다. 마지막 방법의 상 수별 완전 복원은 201, 59, 52, 46건이다. 조정에서 54건, 점검에서 27건을 순증했으나 원본이 전부 빠진 모의 자료의 결과다. 기존 실제 개발용 FCAT의 순증은 0건이다. 별도 점검에서 정답을 잃은 경우가 있어 더 많은 구조를 생성하는 방식에 일괄 가산점을 주지 않는다.

| 출처 제외 점검 예측 목록 | SHA-256 |
|---|---|
| 입방·두 축 | `230586c91b082bd900f85a109d6ee53764a06fe39d17152cec8c0744c87e7f20` |
| 재확인 | `ba53cfafa9ddd632fd982bcf0a64eb8cee1d9543d393db73a4a32cbf0b57bded` |
| 좌표 보정 | `98318097ac5e6631283252b658419a380c51324378eb4b67ac171f71b1c2c94d` |

[다른 출처의 구조](#다른-출처에서-추출한-익명-구조) 15만 개 중 106,237개가 원자 수와 원소 수 등 선택 기준을 만족했다. 13,179개 집단에서 입방 71종, 두 축 346종, 직교 200종, 경사 212종을 남겼다. 총 829종의 파일 SHA-256은 `fe38afe6696f9645ddad6e5f38ebff66cfdbca0915e51c9dae94a0348e21b3a7`이다.

## 다른 공개 출처의 원형 829종을 사용한 DIVERSE

[추가 원형](#다른-출처에서-추출한-익명-구조)의 합성 조정 결과다. 원본을 포함하면 두 방법 모두 1,181/1,200건을 맞혔고 추가로 채택한 구조가 없었다.

| 원본 한 개 제외 | 1상 | 2상 | 3상 | 4상 | 정답 / 1,200 | 생성물 채택 |
|---|---:|---:|---:|---:|---:|---:|
| FCAV | 209 | 63 | 46 | 48 | 366 | 132 |
| DIVERSE | 239 | 71 | 50 | 51 | 411 | 216 |

추가한 84건에서 정답이 46건 늘고 기존 정답을 1건 잃었다. 동결 목록의 SHA-256은 원본 포함 `f433144c226383f67fe5a074646121cc1cbb78163375391ab44baa1ec6a37a81`, 한 건 제외 `642bf619c7204a055be6e3d0e45ded26795c7f1fb509e5fe3dd298f1886e2288`이다. 사전에 정한 비감소와 순증을 충족해 별도 점검을 시작했다. 점검에서 각각 1,190건 이상과 330건 초과인 경우에 N과 J의 FBV에서 공개 후보 부분에 기존 FB를 유지하고 구조 생성 부분에 DIVERSE를 사용한다. 원소 치환 후보와 섞지 않는다.

## WINDOW를 유지하면서 외부 원형을 더하는 비교

위 합성 조정 결과를 본 뒤 추가로 설계한 가설이다. DIVERSE와 WINDOW의 이득이 겹칠 수 있어 단순히 더하지 않는다. [DIVERSEWINDOW](../scripts/diverse_window.sh)는 WINDOW에서 이미 채택한 60% 조건의 구조와 공존 상을 전부 유지한다. 생성물을 채택하지 않은 경우에만 위 829종으로 새로 찾은 제안에 [같은 구간 제외 검사](substitution.md#window의-합성-조정)를 적용한다. 내부 좌표 벌점과 가장 기여가 큰 2° 구간 제외 후 요구하는 개선량은 그대로다. 제안이 출발한 공개 조합, 기기 적합, 사전 파일과 해시를 확인한다.

- 합성 조정에서 WINDOW 대비 원본 포함 1,181/1,200건 이상과 원본 한 개 제외 552/1,200건 초과를 모두 요구한다. 그 뒤 AFLOW-1 출처를 통째로 숨긴 조정에서도 410/600건 이상이어야 별도 점검으로 넘긴다. 제안만 먼저 만들 때는 합성 정답을 읽지 않는다.
- 별도 점검에서 같은 순서로 각각 1,190건 이상, 537건 초과, 383건 이상을 요구한다. 추가 방법의 조정을 마치기 전에 그 방법의 별도 점검 결과를 열지 않는다. 두 방법의 직접 비교를 위해 DIVERSE 자체도 점검을 통과해야 한다.
- 통과한 비교를 N과 J 양쪽에 적용한다. 각각의 기존 예측과 시료별 CIF 집합이 최소 두 건 달라진 제출물만 공식 채점한다. 조정·점검 자료를 공유한 방법 간 결과는 독립적인 반복으로 세지 않는다.

```bash
# precision 폴더에서 DIVERSE의 두 조건을 먼저 고정한다.
part=tune
for bank in full miss; do
    bash "$repo/scripts/diverse_study.sh" "$part" "$bank" sites 2
    bash "$repo/scripts/diverse_window.sh" "$part" "$bank" 1 window
done
# 앞의 두 조건을 충족한 뒤 출처 제외 조건을 검사한다.
bash "$repo/scripts/diverse_window.sh" "$part" cross 2 prepare
bash "$repo/scripts/diverse_window.sh" "$part" cross 1 window
# 각 방법이 통과한 조건에 따라 part=test로 반복한다.
# 별도 점검까지 통과한 방법만 ndb와 jdb에서 각각 실행한다.
bash "$repo/scripts/diverse_window.sh" predict n 2 strict
bash "$repo/scripts/diverse_window.sh" predict n 1 window
```

### DIVERSEWINDOW의 원본 포함 및 누락 조정

[기준 등록](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/3c8f5f9) 후 원본 포함에서 1,181/1,200건과 시료별 선택을 전부 유지했다. 한 원본 제외에서는 WINDOW가 이미 생성 구조를 선택한 414건을 유지하고 67건을 더 채택했다. 552건에서 575건으로 23건을 얻고 기존 정답은 잃지 않았다. 1·2·3·4상 정답은 각각 351·89·71·64건이다. 동결 목록의 SHA-256은 원본 포함 `b24ac41623e3d99d13eabe2b0cd8e49e9e0031b6384902d3503d42b08ca755e2`, 한 원본 제외 `b0314adcc1f99a68240632a58097e912982288311d13fcbb8cc3e6772946a699`이다.

같은 분할에서 DIVERSE가 FCAV에서 추가한 정답 수를 WINDOW에 더하면 중복 계산하게 된다. 출처 전체를 빼고 동일한 방향의 효과를 확인하는 조정으로 진행한다.

### DIVERSEWINDOW의 출처 전체 제외 조정 및 중단

AFLOW-1을 통째로 숨긴 600건에서 WINDOW 410건, DIVERSEWINDOW 407건이다. 생성 구조 298건을 유지하고 18건을 더 채택해 2건을 얻고 5건을 잃었다. 1·2·3·4상 정답은 231·57·62·57건이다. 동결 목록 SHA-256은 `b08b1d1759bd884b3f177cd3df86d8e37216dd3c29153fcf0a414b00659fc6b9`다.

원본 한 건을 뺐을 때의 순증 23건이 출처 제외에서는 재현되지 않았다. [사전 기준](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/3c8f5f9)을 충족하지 못해 DIVERSEWINDOW의 별도 점검과 개발용 평가를 중단한다. DIVERSE 단독의 90% 채택 비교는 원래의 두 조건으로 별도 검증하며, 서로 다른 두 방법의 결과를 합치지 않는다.

### DIVERSE 단독의 별도 합성 점검

[사전 조건](#다른-공개-출처의-원형-829종을-사용한-diverse)을 적용했다. 원본 포함 1,200건에서 대조와 마찬가지로 1,190건을 맞혔다. 한 원본을 가린 1,200건에서는 330건에서 366건으로 늘었다. 84건을 추가 채택해 37건을 얻고 1건을 잃었다. 조정에서 얻은 순증 45건보다는 작았다.

| 원본 제외 | 1상 | 2상 | 3상 | 4상 | 정답 |
|---|---:|---:|---:|---:|---:|
| FCAV | 184 | 56 | 47 | 43 | 330 |
| DIVERSE | 206 | 65 | 51 | 44 | 366 |

동결 목록 SHA-256은 원본 포함 `a158565de3f859a056174ad22e02a77d5f0ce752765d7585aea24f24830c1ece`와 원본 한 건 제외 `699ac51d1643ee31508327b9fca2b658ff768aed5c0d41bb4cc2e8f6f5d49607`이다. 두 조건을 모두 충족했으므로 N과 J에서 90% 기준의 단독 추가 효과를 FBV와 비교한다. 별도 가설인 DIVERSEWINDOW는 출처 제외 조정에서 중단한 결정을 유지한다.

```bash
# ndb와 jdb에서 각각 실행한다.
bash "$repo/scripts/diverse_window.sh" predict n 1 strict
bash "$repo/scripts/diverse_window.sh" predict j 1 strict
```

### J의 DIVERSE 예측 동결

입력 2,000건의 시료별 CIF를 순서와 무관하게 이전 예측과 대조했다. [등록한 비교](../pxrd/refit/lineup.py)의 SHA-256은 `418b2ecb02b42e283c72ca87887aeef1b448457928b757320b9df9b78015963d`다.

| 방법 | 가장 가까운 앞선 비교 | 변경 시료 | 처리 | 동결 목록 SHA-256 |
|---|---|---:|---|---|
| DIVERSE | J FBV | 15 | 채점 | `5b17398acbe37acaf5f89c1d2fd26a8d98bd191b826539cd99b82e532a9974d6` |

### J의 DIVERSE 공식 개발용 채점

| 방법 | 1상 | 2상 | 3상 | 4상 | 정답 / 2,000 | 완전 복원율 | FBV 대비 얻음 / 잃음 |
|---|---:|---:|---:|---:|---:|---:|---:|
| FBV | 938 | 300 | 261 | 248 | 1747 | 87.35% | 0 / 0 |
| DIVERSE | 938 | 300 | 261 | 248 | 1747 | 87.35% | 0 / 0 |

[채점 전 등록](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/4666611)한 J DIVERSE는 J FBV와 상 수가 모두 같았다. 제출 파일이 15건에서 달랐으나 시료별 정오는 2,000건 모두 같았다. 외부 원형 829종의 효과가 이 구성의 개발용 점수에서는 보이지 않았다. 공식 결과 JSON SHA-256은 `13a924f72b6ce56393239cb21c6aaaf536e26aa3b9a0d0d309a1137860c323c8`이다.

### N의 DIVERSE 예측 동결

입력 2,000건의 시료별 CIF를 순서와 무관하게 이전 예측과 대조했다. [등록한 비교](../pxrd/refit/lineup.py)의 SHA-256은 `b86c716ad8d26df499ae79619de40a78387cba00882faae43755e17d58f6ea07`다.

| 방법 | 가장 가까운 앞선 비교 | 변경 시료 | 처리 | 동결 목록 SHA-256 |
|---|---|---:|---|---|
| DIVERSE | N FBV | 15 | 채점 | `0d154d2535c211589c2530fb404562b8f2e000476f30bcbe6e47eab332bbadde` |

### N의 DIVERSE 공식 개발용 채점

| 방법 | 1상 | 2상 | 3상 | 4상 | 정답 / 2,000 | 완전 복원율 | FBV 대비 얻음 / 잃음 |
|---|---:|---:|---:|---:|---:|---:|---:|
| FBV | 938 | 298 | 261 | 247 | 1744 | 87.20% | 0 / 0 |
| DIVERSE | 938 | 298 | 261 | 247 | 1744 | 87.20% | 0 / 0 |

[N도 동결 후](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/548adaf) 공식 개발용 채점을 진행했다. J에서와 마찬가지로 제출 파일은 15건에서 바뀌었고 상 수나 정오가 달라진 시료는 없었다. N DIVERSE의 공식 결과 JSON SHA-256은 `8d386e24467463af13ebf57fcc0e2bad11417f584e3e1e3b0e06fe0f56ec98d9`다. 원형 829개를 더해도 이 두 DB에서 FBV의 완전 정답 수가 늘지 않았다.
