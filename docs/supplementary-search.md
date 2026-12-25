# 공개 자료의 추가분을 잔차에서만 찾는 실험

[주 DB 확장](nomad.md) · [합성 출처 제외 실험](public-search.md) · [치환 방법](substitution.md)

## 목적과 한계

전체 공개 자료를 초기 탐색부터 넣는 방식은 행 번호와 모든 시료의 후보 순위를 바꿀 수 있고 계산량이 크다. 이미 고정한 공개 DB에서 추정한 상들을 이용해, 별도 자료의 결정구조가 남은 신호를 설명하는지만 확인하는 보조 방법을 검토한다. 이 방식은 초기 탐색에서 틀린 상을 여러 개 선택했거나 누락 신호가 작을 때 새 구조를 찾기 어렵다. 주 DB에 추가한 N, H, J의 결과와 구분한다.

[별도 회절선 검색](../pxrd/prototypes/shards.py)은 원소 집합이 같은 공개 구조 중 배경과 다른 상의 기여를 뺀 뒤 적합한 후보를 찾는다. 분산 가중 잔차와 가중하지 않은 잔차에 피크 폭·이중선 연산의 전치를 적용한다. 자료별·잔차별로 상위 12개까지 남긴다. 희소 회절선 파일의 행 길이와 구조 서명을 검사하고 구조인자와 브래그 각을 공개 좌표에서 다시 계산한다. 가장 우수한 후보 다섯 개까지 기존의 상과 함께 적합한 뒤 기기·배경을 바꿔 재확인한다. 공개 구조 자체의 격자와 좌표를 바꾸지 않는다. 전체 혼합물을 모두 다시 찾는 방법과 달리 이 단계에서 넣을 수 있는 새 구조는 최대 한 개다.

## 사전 비교 조건

1. 양성 대조로 CFID-AFLOW-1을 사용한다. 초기 398만 구조 검색에서 제외한 그 출처를 나중에 따로 제공한다. 이 출처가 들어 있는 관측을 쓴 합성 조정·점검 각 600건에서 [이전 방법](extension.md#출처-전체를-빼고-원형-생성-결과-재확인) 391건 및 358건을 각각 넘어야 한다. 이 실험에서는 마지막 단계에 실제 원본이 들어 있고 모든 단계에서 출처를 제외한 실험과 성격이 다르다. 기존 생성물의 채택을 유지한다.
2. 일반 합성 원본을 초기 DB에서 그대로 사용할 때 양성 대조의 별도 자료가 기존 FCAV에서 맞힌 수를 줄이지 않는지 점검한다. 기준은 조정 1,181/1,200 및 별도 점검 1,190/1,200이다. 위 양성 대조와 이 조건은 조정에서 먼저 확인한다.
3. [Alexandria PBE 1차원](https://alexandria.icams.rub.de/data/pbe_1d/) 1개 파일과 [2차원](https://alexandria.icams.rub.de/data/pbe_2d/) 2개 파일을 별도 자료로 준비한다. 결정 모사에서 공간 분리를 위해 도입된 진공층으로 인해 3차원 분말 회절과 가정이 맞지 않을 수 있다. 이 자료의 효과를 검토할 경우 일반 합성과 CFID-AFLOW-1이 빠진 합성 양쪽에서 기존 FCAV 대비 정답이 줄지 않아야 한다. 양성 대조 조건과 이 조건을 모두 통과한 경우에만 개발용 대안으로 살펴본다. 이전에 확정한 결과는 유지하며 실제 변경이 한 건 이하이면 개별 채점하지 않는다.
4. 추정·재확인 출력은 별도 파일로 보존하고 각 자료에 대해 동일한 기준을 적용한다. 특정 시료의 참조 구조가 어떤 자료에 있는지 비교해서 검색 목록을 정하지 않는다. 출처별 원자료와 시료별 데이터는 보관 경로에서만 사용한다.

## 재현 절차

```bash
# 공개 DB 준비 경로. 다운로드 시 각 파일의 등록 해시를 검사한다.
python -m pxrd.expand.import_db alex_1d alex_2d
python -m pxrd.expand.precompute --workers 1 alex_1d alex_2d

# 기존 FCAV 합성 결과가 있는 경로
cd precision
for bank in full cross; do
    bash "$repo/scripts/shard_study.sh" tune "$bank" aflow1 1
    bash "$repo/scripts/shard_study.sh" tune "$bank" layers 1
done
```

[등록한 출처와 해시](../pxrd/expand/additions.json) · [회절선과 구조의 대응 검사](../tests/test_shards.py)

## GNoME를 이용한 별도 연구 조건

비상업 연구용 비교를 위해 Merchant 외, *Nature* 624, 80–85 (2023), [DOI](https://doi.org/10.1038/s41586-023-06735-9)의 [GNoME 공개 구조](https://github.com/google-deepmind/materials_discovery/blob/main/DATASET.md)를 조사했다. 데이터의 [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) 조건에 유의해야 한다. [읽기 코드](../pxrd/expand/gnome.py)는 별도 요청 시에만 동작한다. 이 자료는 기본 DB, N·H·J, 이전 예측과 재현용 묶음에서 분리해 둔다. 원자료와 그 구조 파일은 저장소에 올리지 않는다. 계산으로 제안된 구조에 대해 실험적 안정성을 보장할 수 없다.

- 배포자가 제공한 `by_id.zip`은 455,074,116바이트이고 [등록한 SHA-256](../pxrd/expand/additions.json)은 `2020b4a5012c526184be1e3771b69a658d9ab8359fb721fdfbcbc722cbaba397`이다. 원격 객체의 체크섬도 확인했다. 압축을 파일 시스템에 풀지 않고 P1 전 원자 좌표, 단위 점유율, 격자 부피, 행 수와 유일한 공개 ID를 검사한다.
- 공개 구조 554,054개 중 입력 원소 조건을 통과한 69,595개를 보존했다. 원소 종류가 2·3·4·5·6개인 구조가 각각 1,666·32,528·32,830·2,521·50개다. 현행 잔차 검색의 원소 수 상한은 4개이므로 이 단계에서 5~6종 구조는 실제 후보에 들어가지 않는다.
- 기존 저차원 자료와 동일한 조건으로 조정·별도 점검을 비교한다. 양성 대조가 통과하고 원본 포함과 출처 제외 양쪽에서 FCAV의 정답 수가 줄지 않을 때만 비상업 연구용 개발 비교를 고려한다. 이 자료를 쓰는 결과는 출처를 분리해 표시한다. 이 조건도 기존 제출물과 같은 경우 또는 단 한 건만 다른 경우 단독 채점을 생략한다.

```bash
# 데이터 사용 조건을 확인한 뒤 별도 연구 경로에서 실행한다.
python -m pxrd.expand.import_db gnome
python -m pxrd.expand.precompute --workers 1 gnome
cd precision
for bank in full cross; do
    bash "$repo/scripts/shard_study.sh" tune "$bank" gnome 1
done
```

## Alexandria 저차원 배포본의 전처리 결과

| 자료 | 원본 수 | 입력 원소 조건 통과 | 회절선 파일 바이트 |
|---|---:|---:|---:|
| PBE 1차원 | 13,295 | 13,180 | 20,582,970 |
| PBE 2차원 | 137,833 | 110,792 | 232,583,682 |

## OQMD API와 배포본의 표본 비교

[OPTIMADE API](https://oqmd.org/optimade/v1/structures?page_limit=100) 응답의 버전은 1.2.0이고 전체 크기는 1,407,395건이다. 기존 OQMD 자료는 1,407,269건이다. [대조 코드](../pxrd/expand/api_sample.py)로 가져온 순서의 첫 100건을 배포본의 `entry_id`와 대응시켰다. 전체 목록의 다른 위치는 오프셋 350,000 요청과 재시도가 HTTP 502로 실패해 비교하지 못했다. 편의 표본에 불과하다.

100건 모두 같은 ID가 있었고 24건은 계산 ID가 달랐다. 원자당 부피의 상대 차이가 0.01% 이내인 구조 77개, 0.01% 초과 0.1% 이하 4개, 0.1% 초과 1% 이하 16개, 1% 초과 3개다. 100건 모두 StructureMatcher의 기본 조건으로 기존 구조와 일치했다. 첫 페이지에서 추가할 근거는 찾지 못했다. 같은 구조 판정을 받았어도 회절선은 달라질 수 있다.

```bash
curl --fail --output oqmd-current-100.json 'https://oqmd.org/optimade/v1/structures?page_limit=100'
python -m pxrd.expand.api_sample oqmd-current-100.json
```

시간에 따라 달라지는 응답 메타데이터를 제외하고 `data`의 정렬된 키와 공백 없는 JSON으로 해시를 확인한다. 스냅샷이 바뀔 경우 중단한다.

## Alexandria PBE 3개 연도 판본의 공개 표본

[공개 배포본](https://alexandria.icams.rub.de/data/pbe/)별로 번호가 0, 20, 40인 파일에서 공개 재료 ID의 수 부분을 97로 나눈 나머지가 0인 행을 고정 표본으로 삼았다. [9개 파일의 해시](../pxrd/expand/vintage.sha256)를 확인하고, 개발용에서는 원소 목록만 사용했다. 3,983,209개 DB에서 동일한 Alexandria ID의 대표와 별칭을 모두 검사했다. 첫 탐색에서 서명이 달랐던 공개 구조를 확인하기 위해 전체 9개 표본을 [같은 코드](../pxrd/expand/vintage.py)로 다시 읽었다.

| 판본 | 읽은 행 | 표본 | 원소 조건 통과 | 같은 서명 | 서명은 다르나 동치 |
|---|---:|---:|---:|---:|---:|
| 2023.12.29 | 300,000 | 3,043 | 1,399 | 1,391 | 8 |
| 2024.12.15 | 300,000 | 3,081 | 1,402 | 1,397 | 5 |
| 2025.07.02 | 300,000 | 3,098 | 1,482 | 1,478 | 4 |

4,283건 모두 기존 공개 자료에서 재료 ID를 찾았다. 이 중 17건은 서명이 달랐지만 원자당 부피의 상대 차이가 0.01% 이내이고 StructureMatcher의 ltol=0.2, stol=0.3, angle_tol=5°에서 일치했다. 연도 간 중복이 있는 표본으로 전체 자료 간 중복률을 추정할 수 없다. 이 표본에서는 추가할 만한 과거 구조를 찾지 못해 같은 판본 전체를 주 DB에 중복으로 더하지 않았다.

```bash
# 처음 3,983,209개가 있는 경로에서 실행한다. 입력 원소 목록 이외에 대회 자료는 쓰지 않는다.
python -W ignore -m pxrd.expand.vintage surveys --download
```

## 잔차 검색의 첫 양성·음성 대조

[예측 전에 정한 기준](#사전-비교-조건)에 따라 첫 두 출처를 각각 같은 출발점에서 조정했다. 원본 포함 1,200건에서 두 방법 모두 기존 생성 2건을 유지했고 정답 1,181건에 변동이 없었다.

| 조정에서 초기 DB에 없던 출처의 상을 포함하는 합성 시료 | 1상 | 2상 | 3상 | 4상 | 전체 / 600 | 얻음 / 잃음 |
|---|---:|---:|---:|---:|---:|---:|
| FCAV | 225 | 56 | 54 | 56 | 391 | — |
| 출처 원본 추가, AFLOW-1 | 266 | 67 | 63 | 60 | **456** | **65 / 0** |
| 저차원 구조만 추가 | 225 | 56 | 54 | 56 | 391 | 0 / 0 |

조건에 들어간 308건에서 AFLOW-1의 공개 구조를 찾은 결과, 138건이 적합 조건을 통과하고 이 중 136건이 기기·배경 재확인까지 통과했다. 기존 156건에서 채택을 유지했다. 저차원 구조로 바뀐 경우는 없었다. 양성 대조의 65건은 일부러 제외했던 실제 자료를 마지막에 제공한 효과다.

| 방법 | 원본 포함 동결 목록 SHA-256 | 출처를 초기에 뺀 동결 목록 SHA-256 |
|---|---|---|
| AFLOW-1 | `de7b45a4bf3b8f2c54b87521e7444a6e944a29a77d5da2db3cddb4fe8062faba` | `abfa04083e8c888937324bae3038aa2aeed6841c5114b3154c211685fd9ebf9a` |
| 저차원 | `754090bdb75f5683005635bf47ce4ae83084d43c732e8565d5927aa8b515837e` | `55370992b7c3802153eedec9f9eaf28250b62d5f5df5194567317ef7539bdcc7` |

## MC3D 공개 구조의 추가 비교 조건

잔차에 실제 실험에서 보고된 구조의 계산판이 맞는지 보기 위해 Huber 외의 [Materials Cloud Three-Dimensional Crystals Database](https://doi.org/10.24435/materialscloud:rw-t0)와 [이후 배포 자료](https://doi.org/10.24435/materialscloud:23-ge)를 조사했다. 저장소 논문 자료의 라이선스는 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)이다. [Materials Cloud OPTIMADE의 공개 자료](https://www.materialscloud.org/optimade/main/v1/links)에서 PBE 1판, PBEsol 1판·2판을 사용한다. 계산이 끝난 격자와 원자 위치로 분말 회절선을 다시 계산한다.

- [전체 자료 읽기](../pxrd/expand/mc3d.py)는 관측 조건을 전송하지 않는다. 판별 ID의 오름차순으로 500건씩 받는다. ID의 유일성과 순서, 원소 목록과 자리 수, 제공한 경우 셀 부피의 일치, 3차원 주기와 비특이 격자를 검사한다. 최종 좌표는 분율 좌표로 변환한다. 원본은 포함하지 않는다.
- 세 판을 함께 사용해 저차원 자료와 동일한 합성 통과 기준을 적용한다. AFLOW-1 양성 대조 및 해당 자료의 조정·별도 점검이 모두 통과해야 한다. 통과한 조건은 **N의 FBV**를 출발점으로 원소 치환과 독립적으로 비교한다. 이 조건은 저차원 및 GNoME에도 적용한다. [개발용 예측](../scripts/shard_predict.sh)은 기존 FBV에서 채택한 생성물은 유지하며 동일 또는 한 건 차이는 따로 채점하지 않는다.
- 초기 전체 검색에 들어갔을 때의 효과를 나타내지는 않는다. 격자 최적화나 원소 치환을 수행하지 않으므로 계산 방법 간 격자 길이 차이가 크면 관측을 설명하기 어렵다.

```bash
python -m pxrd.expand.mc3d surveys mc3d-pbe-v1 mc3d-pbesol-v1 mc3d-pbesol-v2 --fetch
python -m pxrd.expand.import_db mc3d_pbe_v1 mc3d_pbesol_v1 mc3d_pbesol_v2
python -m pxrd.expand.precompute --workers 1 mc3d_pbe_v1 mc3d_pbesol_v1 mc3d_pbesol_v2
cd precision
for bank in full cross; do
    bash "$repo/scripts/shard_study.sh" tune "$bank" mc3d 1
done
```

### MC3D의 원자료 검증

공개 API 버전 1.2.0에서 PBE 1판 34,970개, PBEsol 1판 34,111개, 2판 33,142개를 읽었다. 세 판을 합한 102,223건에는 같은 물질의 반복 계산이 있다. PBEsol 2판의 8건은 별도 셀 부피 필드가 비어 있었다. 격자 벡터는 모두 존재해 행렬식의 절댓값으로 부피를 계산했다. 부피 필드가 제공된 행에서는 상대 오차 0.0002% 조건을 함께 검사했다. [고정한 해시](../pxrd/expand/mc3d.json)는 각 자료의 선택 필드를 키 순으로 정렬해 JSON 한 줄에 하나씩 직렬화한 값이다. API의 현재 시각이나 페이지 메타데이터는 제외했다.

### GNoME의 조정 결과

원본 포함 1,181/1,200건, AFLOW-1을 처음에 뺀 조건 391/600건으로 FCAV와 같았다. 새롭게 고른 구조가 없었다. 해시는 각 조건에서 `66e95b50440f5043db84b292fba3933f565ea8ebe8799be75ca8b85b0286abe9`, `1df5aa93cfdc188a3fc2d7bb08c497e93ded8d9b450e65fc04f6d62f63a78761`이다. 합성 별도 점검의 대상으로 남긴다.

| MC3D 판본 | 입력 원소 조건 통과 | 회절선 파일 바이트 |
|---|---:|---:|
| PBE 1 | 25,099 | 21,936,534 |
| PBEsol 1 | 25,472 | 26,252,682 |
| PBEsol 2 | 24,845 | 24,021,336 |

## 별도 자료에서 길이가 다른 격자 찾기

같은 물질을 서로 다른 조건에서 계산하면 격자와 회절각이 변할 수 있다. 원래 격자 그대로의 적합을 먼저 시도하고, 적용할 자료를 MC3D에 한정해 [미세 격자 보정](../pxrd/prototypes/shard_metric.py)을 별도로 평가한다. 검증용으로 길이만 바꾼 AFLOW-1을 만들어 이완 방법 간의 차이 중 일부를 단순화했다. 실제 계산 사이의 이방성 변형이나 내부 좌표 변화는 더 어려울 수 있다.

- [인위적 배율 대조](../pxrd/expand/stress_cell.py)는 AFLOW-1의 335,018개 전체 행을 사용한다. 시드 20480131의 독립 부호와 1.2~3.2% 균등 난수로 구조마다 세 축을 같은 비율로 늘리거나 줄인다. 각도·원자 종류·분율 좌표는 유지한다. 회절선을 새로 계산하고 검색에는 원래의 길이나 개별 변형량을 제공하지 않는다. 검증용 자료는 실제 DB에 넣지 않는다.
- 기존 조합이 설명하지 못하는 회절 신호를 사용한다. 분산 가중 여부별로 브래그 위치를 길이 배율 −4.5~+4.5%, 간격 0.15%p에서 조회한다. 각 배포본에서 각각 10·6개까지 고른 뒤 강도를 다시 계산한다. 원자 96개 이하에 대해 상위 10개까지 결정 대칭이 허용하는 변형을 맞추고 상위 4개에서 회절선 폭과 모든 상의 진폭을 함께 적합한다. 이전 방법이 채택한 생성물과 보정 없이 찾은 구조는 교체하지 않는다. 내부 원자 위치는 고정한다.
- **조정 및 별도 점검**에서 길이를 바꾼 자료만 쓸 때보다 보정으로 정답이 증가하고, 초기 FCAV 대비 양성 대조의 순증 중 절반 이상을 회복해야 한다. 이 조건을 확인할 때 해당 분할에서 앞서 시행한 변형 없는 AFLOW-1의 결과를 사용한다. 원본 포함에서도 정답이 줄지 않아야 한다.
- MC3D에서 유효성을 따로 확인한다. 원본 포함과 AFLOW-1 출처 제외 합성에서 원래 MC3D의 결과를 유지하거나 개선해야 한다. 인위적 배율 대조 조건을 통과하고, MC3D 보정 전후 모두 두 분할에서 조건을 충족한 경우에만 개발용 N에 적용한다. 보정한 결과를 MCELL로 표시한다. 완전 동일·한 건 차이는 별도 채점하지 않는다.

```bash
python -m pxrd.expand.stress_cell staging
python -m pxrd.expand.precompute --workers 1 stress_aflow1
cd precision
for bank in full cross; do
    bash "$repo/scripts/shard_study.sh" tune "$bank" stress 1 raw
    bash "$repo/scripts/shard_study.sh" tune "$bank" stress 1 aligned
    # MC3D 기본 적합이 끝난 후 수행한다.
    bash "$repo/scripts/shard_study.sh" tune "$bank" mc3d 1 aligned
done
```

## 출처를 나중에 제공하는 별도 합성 점검

조정에서 비교한 것과 분리해 둔 600건 중 기존 FCAV에서 138건에 채택한 생성물을 보존했다. 새 후보를 찾은 330건 중 양성 대조의 160건이 90% 기준을 넘었고 재확인이 끝난 154건을 추가로 채택했다. 양성 대조의 결과가 [사전 조건](#사전-비교-조건)을 충족했다. 저차원과 GNoME에서는 추가 채택이 없었다. 원본을 처음부터 포함한 별도 1,200건에서는 세 경우 모두 1,190건을 유지했다.

| 별도 점검, AFLOW-1 초기 제외 | 1상 | 2상 | 3상 | 4상 | 합계 / 600 | 얻음 / 잃음 |
|---|---:|---:|---:|---:|---:|---:|
| FCAV | 201 | 59 | 52 | 46 | 358 | — |
| AFLOW-1을 마지막에 제공 | 250 | 72 | 59 | 53 | **434** | 76 / 0 |
| 저차원 | 201 | 59 | 52 | 46 | 358 | 0 / 0 |
| GNoME | 201 | 59 | 52 | 46 | 358 | 0 / 0 |

| 방법 | 원본 포함 동결 목록 SHA-256 | 출처를 초기에 뺀 동결 목록 SHA-256 |
|---|---|---|
| AFLOW-1 | `e794dae666a5e3539178c74ead195bf28b4236718a8fd9514dd8fa608cb27028` | `d1679080c5f410b367d909aa73c2c19d87e601a09849a0df200da49f512516d9` |
| 저차원 | `b1a2c4a4de9d60bb39ecb4ec74949ce06904fbc073a14090a4d2122c1edc0bce` | `d5c9e2110bec4a7e77a383d06b2f9849931200dfe2708346135d993bb8ebff0f` |
| GNoME | `f0df22f43534e2c23b88aa294d263d793ba840252544bf1cbbace7be43701799` | `0060bc7061d4ba50a34c63e59ab9d6bab69e488cf6d52a48c3862f44565b6114` |

배율 보정 시험에 필요한 최소 정답은 조정 424건, 별도 점검 396건이다. 인위적 배율 변경 DB와 회절선의 SHA-256은 각각 `22f3fdcd634e0f40a7e57793884c1fe7c74578c6318b6a88115169dd4f52acc7`, `69eb5d16fc90601ba64a728a344aedd79fdedad71cffb7fb3b292cd4ef197ad5`다.

## 후속 조정의 두 대조 조건

| 방법 | 원본 포함 / 1,200 | AFLOW-1 초기 제외 / 600 | 추가 채택 |
|---|---:|---:|---:|
| MC3D 원래 격자 | 1,181 | 391 | 0 |
| 인위적으로 배율을 바꾼 AFLOW-1, 보정 전 | 1,181 | 391 | 0 |

MC3D 조정의 원본 포함 및 초기 제외 동결 목록 SHA-256은 `7a14341c162a4ed64e09e65cd52d2fc536ba1d9e6692fe54e2ede7bcb8aac3dd`, `4a1a41db4bf995138c6156a834b736c72548c07757ff72fbf8aeb2669eda1eab`다. 배율 대조의 해당 값은 `30dcf675d1556af19c03afce8a8e86605ccd2e9da7235a05cc1f2ea35d04ed65`, `59d5f35ea9f9a70a2d2071ac657a801cb49792138e18ef44ac1b4a481fbd57c0`다.

## 동일 물질의 다른 이완 계산과 별도 원본 좌표

[Materials Project](https://materialsproject.org/)의 [공개 AWS 배포](https://registry.opendata.aws/materials-project/)에서 2026-09-28 판의 `materials` 자료를 조사했다. 기존에 사용한 `summary`는 물질별 대표 구조다. 이번에는 GGA, GGA+U, PBEsol, SCAN, R2SCAN 및 HSE 계산별로 완료된 구조가 남아 있는지 확인한다.

- [원격 읽기](../pxrd/expand/mp_relax.py)에서 공개 열 목록과 Parquet 메타데이터로 요청 범위를 정한다. 1,068,053,572바이트와 85,541,109바이트인 두 파일에서 각각 170,572,903바이트와 14,309,998바이트를 읽는다. 각 ETag와 푸터 해시를 확인하고, 푸터를 앞에 두고 실제 요청한 구간을 오름차순으로 이어 [SHA-256](../pxrd/expand/mp_relax.json)을 검사한다. 자료별로 선택한 열을 읽기 위한 희소 임시 파일이다.
- [선별](../pxrd/expand/alternates.py)에서 이전과 같이 `deprecated == false`, `builder_meta.license == BY-C`인 공개 레코드만 사용한다. 대표 및 계산 전 좌표를 후보에 넣지 않는다. 별도 계산에서 얻은 원자 위치, 점유율, 격자, 셀 부피를 확인한다. 원소 조건을 통과한 구조 중 동일 배포판의 대표 회절선 파일에서 이미 같은 구조 서명을 찾은 경우, 추가분 안에서 반복되는 경우를 뺀다. 다른 공개 DB와 중복될 수 있다.
- 별도 자료 MPRELAX와 [NOMAD의 두 번째 XML 복구](nomad.md) NXML을 독립적으로 비교한다. 앞선 양성 대조가 통과했으며, 새 자료별로 원본 포함 및 초기 AFLOW-1 제외의 합성 조정에서 1,181/1,200 및 391/600 이상이어야 별도 점검을 실시한다. 별도 점검도 각각 1,190/1,200 및 358/600 이상인 경우에만 N FBV에서 개발용 예측을 보조한다. 이전 생성물을 보존한다. 같은 제출 내용 또는 한 건만 바뀐 출력의 개별 채점을 생략한다. 두 자료는 N·H·J 정식 DB와 분리한다.

```bash
# N의 추가 자료를 복원한 경로에서 계산한다.
python -m pxrd.expand.mp_relax --fetch
python -m pxrd.expand.import_db mp_relax
python -m pxrd.expand.precompute --workers 1 mp_relax
# nomad_extra는 NOMAD 두 번째 목록의 원본 좌표 복구 명령을 먼저 수행한다.
cd precision
for extra in mp_relax nomad_extra; do
    for bank in full cross; do
        bash "$repo/scripts/shard_study.sh" tune "$bank" "$extra" 1
    done
done
```

### MPRELAX의 공개 좌표 선별 결과

[두 열 묶음의 해시](../pxrd/expand/mp_relax.json)를 다시 확인했다. 280,159건에서 갱신 제외 8,834건과 그 밖의 라이선스 116,948건을 빼고 BY-C 154,377건을 확인했다. 정해진 여섯 종류의 계산 방법 중 이 조건에서 구조가 있는 계산은 234,059건이었다. 원소 조건을 충족한 167,287건 중 같은 버전의 대표 구조와 서명이 일치한 경우 105,994건, 남은 자료 안에서 중복된 경우 576건이다.

| 계산 방법 | 읽은 계산 구조 수 | 원소 필터 및 중복 제거 뒤 |
|---|---:|---:|
| GGA | 109,622 | 25,185 |
| GGA+U | 42,805 | 2,424 |
| PBEsol | 36,691 | 26,887 |
| SCAN | 7,812 | 6,221 |
| R2SCAN | 37,129 | 0 |
| HSE | 0 | 0 |
| 전체 | 234,059 | **60,717** |

중복 시 같은 물질 안에서는 표 순서대로 먼저 나온 구조가 남는다. 계산별 구조 수에는 같은 물질의 다른 계산이 포함된다. 구조 파일 SHA-256은 `f9eab646b089625423f55ff6eda98427d4c53a9e4ee93e98415a28d98a615a17`, 회절선 파일 55,829,058바이트의 SHA-256은 `7e261e1831d45b3597fdec91dbcff1591a7466fd1256828412c71d4104ff3b51`이다.

### 개발용 저차원 및 GNoME 예측, MC3D 원격자 별도 합성 점검

[개발용 제출물 대조](substitution.md)에서 저차원과 GNoME 각각 2,000건 모두 N FBV와 같은 구조를 출력했다. 기존에 생성한 30건 외에 새 후보를 추가하지 않았다. 같은 것을 다시 채점하지 않았다. GNoME의 계산 구조가 최종 제출물에 포함되지 않았다.

MC3D는 원본 포함 및 초기 AFLOW-1 제외의 별도 합성 점검에서 각각 1,190/1,200과 358/600을 유지했다. 동결 목록 SHA-256은 `db095be5f06f8587c421c07c370f79253e30b20bf15d1cf5427368a92e00337e`, `d3888f00e5438a323863c2cd1417eda3644850785510fd4ecd1dd47e6a7b3493`다. 원래의 MC3D 구조를 개발용 보조 검색에서 검토한다.

### 두 번째 NOMAD XML 복구와 다른 MP 계산 구조

조정 및 별도 점검에서 한 건도 달라지지 않은 경우도 기록한다. 두 자료는 서로 독립적으로 추가했다. 원본 포함과 AFLOW-1 제외의 시료 수는 각각 1,200건과 600건이다.

| 자료 | 분할 | 원본 포함 정답 | AFLOW-1 제외 정답 | 추가로 선택한 구조 |
|---|---|---:|---:|---:|
| NXML | 조정 | 1,181 | 391 | 0 |
| NXML | 별도 점검 | 1,190 | 358 | 0 |
| MPRELAX | 조정 | 1,181 | 391 | 0 |

두 자료 모두 조정에서 앞선 결과를 보존했다. NXML의 복구분 124개는 별도 점검도 통과해 N FBV의 개발용 입력에서 보조 자료로 시험한다.

| 자료와 분할 | 원본 포함 동결 목록 SHA-256 | AFLOW-1 제외 동결 목록 SHA-256 |
|---|---|---|
| NXML 조정 | `f097f9fd4c6e1efe6b3766ad13725f1a312b4b1f57c0945b8d1d3a5797ed517f` | `0a59e20bd1310993566779bff1b659b5e643e4cd9583724df81406ec98a8c521` |
| NXML 별도 점검 | `51d5bf3adae0a4b71500b7d2f26821c9bdd0983dc14bcbb9d34c2fca360c203c` | `86985f57245fda4cff5596ee9b7d083bdcc2f0a3f8e02c2033d098185ad77c46` |
| MPRELAX 조정 | `c8777ca6f82296a1ed9b1234e59d9eed50ab0ee3dc9a6fd3874332a83a002783` | `019a0734453b1e6ca87daae7c90a9c066188faac961d45eebe8bc2e331bd61f6` |

## NOMAD 소장 OQMD와 Materials Project

NOMAD의 공개 문헌 분류에서 OQMD 623,129건, Materials Project 282,648건을 확인했다. [공개 API](https://nomad-lab.eu/prod/v1/api/v1/extensions/docs)에서 데이터베이스 이름과 공개 순서만 지정했다. 각 출처의 첫 100건에서 검색 메타데이터에 원래 격자 정보가 있는 경우가 각각 96건과 0건이었다. 두 출처에서 처음 24건의 원본 보관 자료도 조회했다. OPTIMADE에 격자·원소 자리·위치 필드가 있는 경우가 22건과 23건이었다. 좌표의 유효성을 확인하기 전의 편의 표본이다. 같은 시기 OQMD의 별도 공개 API에서 추가로 시도한 목록의 처음·중간·끝 페이지는 시간 초과 또는 HTTP 502·503으로 수집하지 못했다.

### 미리 정한 수집 및 비교 기준

- [메타데이터 수집](../pxrd/expand/nomad.py)은 NOMAD의 `external_db` 필드에서 두 출처를 각각 고정해 공개 ID 오름차순으로 진행한다. 5,000건 단위의 페이지 순서, 원래 총수 및 출처를 검증한다. 기존 AFLOW 수집 명령과 메타데이터 필드는 유지한다. 대회나 PXRDBench의 구조·목록을 수집하지 않는다.
- [로컬 선별](../pxrd/expand/archived.py)에서는 원자 1~120개, 원소 6종 이하이며 화학식과 원자 수가 일관된 계산 기록을 대상으로 한다. 관측 원소 집합에 포함되는지 로컬에서 확인한다. 기존 N에서 같은 출처의 대표 행 중 기약 조성이 같고 원자당 부피의 자연로그 차이가 0.00001 이내인 경우 건너뛴다. 이 선별은 계산 비용을 줄이기 위한 근사다. 부피가 같고 배치가 다른 구조를 놓칠 수 있고, 다른 출처로 중복 제거된 구조를 다시 받을 수 있다.
- 격자 정보가 없는 기록의 부피는 좌표를 받아서 판단한다. [좌표 요청](../pxrd/lattice/acquire.py)에는 공개 ID와 공개 DB 이름만 보내고 각 시료의 원소·신호·식별자·정답을 보내지 않는다. OPTIMADE의 Å 단위 격자와 직교 좌표를 쓴다. 계산 파일 경로와 원자 수를 대조한다. OQMD의 일부 자리 이름은 `Na_pv`나 `Er_3`처럼 퍼텐셜 이름을 포함한다. 알려진 접미사를 제거한 뒤 독립적인 원소별 기약 원자 수와 일치해야 한다. 입력 격자와 보관 좌표 양쪽에서 부피가 제공되면 로그 차이가 0.0001 이하여야 한다.
- 유효한 자료를 출처별로 따로 보존한다. 부피 선별을 재확인하고 장식된 단위셀의 서명이 같은 경우에는 가장 앞선 공개 ID를 유지한다. 별도 자료를 NOQ와 NMP로 부르며 [보조 검색](../scripts/shard_study.sh)의 기존 초기 격자 조건을 쓴다. N, H, J의 기존 대표 행과 색인은 그대로 둔다.
- 두 자료는 서로 독립적으로 원본 포함과 초기 AFLOW-1 제외의 기존 합성 조정 1,181/1,200과 391/600 이상을 요구한다. 통과하는 출처만 별도 점검 1,190/1,200과 358/600 이상을 요구한다. 모두 통과한 출처에 한해 N FBV의 기존 생성 후보를 보존하고 개발용 입력만으로 예측한다. 이전과 두 시료 이상 다른 출력만 동결 뒤 공식 채점한다.
- [OQMD](https://oqmd.org/), [Materials Project](https://materialsproject.org/)와 [NOMAD](https://nomad-lab.eu/)의 원자료, 인용 요구와 이용 조건을 함께 확인해야 한다. 원본 계산 자료는 로컬에 둔다.

```bash
# 기본 DB 경로에서 N 및 대회 입력이 준비된 상태로 실행한다.
python -m pxrd.expand.nomad nomad/oqmd --source OQMD
python -m pxrd.expand.nomad nomad/mp --source "Materials Project"
for source in oqmd mp; do
    python -m pxrd.expand.archived "$source" prepare
    python -m pxrd.expand.archived "$source" download
    python -m pxrd.expand.archived "$source" stage
    python -m pxrd.expand.precompute --workers 1 "nomad_$source"
done
cd precision
for source in nomad_oqmd nomad_mp; do
    for bank in full cross; do
        bash "$repo/scripts/shard_study.sh" tune "$bank" "$source" 1
    done
done
```

### MPRELAX 별도 점검과 격자 보정 중간 결과

MPRELAX는 원본 포함과 초기 AFLOW-1 제외의 별도 합성 점검에서 1,190/1,200과 358/600을 유지했다. 두 비교에서 변경한 예측은 없었다. 동결 목록의 SHA-256은 각각 `b333a59dfbe5e0fb2bc7e5fb940d89013f4a4b4dbee30c1edec27dbc821e773e`와 `7f43909535e3e0d291d40f333e34e03300137d030cc3a1af473709d5f4acd2d3`다. N FBV의 개발용 입력에서 독립 보조 자료로 검토한다.

MC3D에 [격자 보정](#별도-자료에서-길이가-다른-격자-찾기)을 적용한 합성 조정에서 원본 포함은 1,181/1,200을 유지했다. 초기 AFLOW-1 제외의 600건 중 추가 31건을 선택했지만 정오 판정은 모두 같아서 391건을 맞혔다. 동결 목록은 각각 `a032d16d78467f19f7a2eaff3454c9372d1d46ce1bc70fcf1072c5426bdc55e3`과 `0fdb6bed3f3547e6273dd57fc9e289d183ef4eadf8da4c46594aac52c4c11727`이다. 별도 점검과 인위적 배율 대조를 모두 통과해야 개발용에 적용한다.

## 공개 배포본에서 출처를 확인할 수 있는 AFLOW 구조

[MateriaViva Open](https://huggingface.co/datasets/AI4QC/MateriaViva-Open/tree/1193a3f1db5bbe18065df51906de05448c39a912)은 여러 자료에서 동일한 구조 지문으로 분류된 경우를 묶어 공개한다. 자료 설명에 따르면 AFLOW 유래로 표시된 1,146,355개 구조에는 같은 구조 지문을 갖는 공개 출처가 있다. 동일 지문이 같은 원자 좌표를 보장하지는 않는다. 이번 대조를 VAF로 표시한다.

- [고정한 6개 파일](../pxrd/expand/viva.json)은 464,478,935바이트다. 44개 구조 파일의 열 통계에서 AFLOW 원본이 있을 수 있는 32~37번을 순서대로 읽고 실제로 `origin_source=aflow`인 행의 전체 수를 검증한다. 네이티브 계산에 넣기 전 행의 `licence`가 CC BY 4.0 또는 CC0 1.0이고, 사전에 지정한 공개 기관과 그 기관의 독립적인 접근 번호가 있는지 확인한다. 해당 출처와 번호는 로컬에서 구조와 함께 보존한다.
- [행 선별 및 CIF 처리](../pxrd/expand/viva.py)는 대회 입력의 원소 조건을 통과한 6원소·120원자 이하의 순수 점유 P1 명시 좌표만 다룬다. 원소, 셀 부피 및 원자 수를 재확인하고, 파일별 유효한 첫 5개와 이후 10,000개 간격 표본을 pymatgen과 대조한다. 이 배포본의 물성 예측, 분할 정보, 통합 자료의 ID, 원본 출처 미확정 자료, 대회나 PXRDBench의 구조·분할 파일은 읽지 않는다.
- 기존 자료와 겹치는 경우가 많아 VAF의 행 수를 추가된 고유 구조 수로 해석할 수 없다. 분리한 자료에서 최초 격자 조건으로 시험한다. N의 FBV 생성 후보와 동일한 합성 기준으로 조정에서 원본 포함 1,181/1,200 및 초기 AFLOW-1 제외 391/600 이상, 별도 점검에서도 1,190/1,200 및 358/600 이상을 모두 요구한다. 별도 출처에서 AFLOW 구조를 다시 제공하는 실험이므로 AFLOW 계열 전체를 보지 못했다는 해석은 불가능하다. 모두 통과해야 개발용 보조 검색을 진행한다. 한 건 이하의 변경은 별도 채점하지 않는다.
- 저장된 좌표의 출처에는 공개 원본 표시가 없는 AFLOW 기록이 포함된다. 배포자가 명시한 동일 지문의 공개 보유처 및 이용 조건과 [AFLOW 원 제공자](https://aflow.org/documentation/)의 이용 조건은 구별한다. VAF는 이 연구의 로컬 비교용이다. 원자료와 파생 구조, 실행 자료는 GitHub에 올리지 않는다. 외부 배포나 출품에 앞서 사용된 행의 인용 및 이용 조건을 다시 검토할 필요가 있다.

```bash
python -W ignore -m pxrd.expand.viva
python -m pxrd.expand.precompute --workers 1 viva_aflow
cd precision
for bank in full cross; do
    bash "$repo/scripts/shard_study.sh" tune "$bank" viva_aflow 1
done
```

### N의 MC3D·MPRELAX·NXML 예측 동결

입력 2,000건의 시료별 CIF를 순서와 무관하게 이전 예측과 대조했다. [등록한 비교](../pxrd/refit/lineup.py)의 SHA-256은 `63c779faaf7a36693c95c3ec19c168ed46728469f32e4fc14fd89758d7bb2483`다.

| 방법 | 가장 가까운 앞선 비교 | 변경 시료 | 처리 | 동결 목록 SHA-256 |
|---|---|---:|---|---|
| MC3D | N FBV | 0 | 동일 | `a99cf2deb13f6e2105f238ccf4d8926a4b72c1a443abf1cf7a32d79b2e36ad68` |
| MPRELAX | N FBV | 0 | 동일 | `3a4a1488b77e3197d6928f9c577ee45299a1d261e42a37d8d65f5568470b5168` |
| NXML | N FBV | 0 | 동일 | `dc169301392d0f731711b3375ee13f5fb939c92ebe8b71333f060d0768af4bd0` |

세 보조 검색 모두 개발용 2,000건에서 N FBV와 시료별 제출 내용이 동일해 별도 채점은 하지 않았다. MC3D의 원래 셀을 그대로 사용한 경우다. 원좌표를 더 확보해도 기존 회절선과 겹치거나 개선 조건을 통과하지 못하면 실제 선택은 그대로일 수 있다.

### 인위적으로 바꾼 셀 크기와 검색 보정

AFLOW-1의 셀 길이를 인위적으로 바꾼 합성 조정에서 원본 포함은 1,181/1,200건을 유지했다. 초기 AFLOW-1 제외의 보정 전 391/600에서 보정 후 455/600으로 64건을 새로 맞히고 잃은 정답은 없었다. 137건을 추가로 선택했다. 1·2·3·4상은 265·67·63·60건이었다. 이 시험에서 보조 자료가 같은 원자 배치를 담고 있었고, 원래 크기를 유지한 양성 대조는 456건을 맞혔다. 다른 계산 방법 또는 누락된 결정에서 같은 순증을 기대할 수 없다. 동결 목록의 SHA-256은 각각 `e6427bf0ccacd9475a46da2989b95d9c89e7c39eb73ca623fa69557951515402`와 `b027fac326447e8df34ee595afea27021f6f0d8bfe26e441e09729c323f29b17`다.

### NOMAD의 Materials Project 메타데이터

자료 57페이지, 282,648건을 모두 검증했다. 원자 수 조건과 자료 미비로 각각 5,054건과 24건, 원소 조건으로 73,908건, 부피가 매우 가까워 525건을 제외했다. 203,137건을 조회 대상으로 골랐다. 이 중 203,072건은 부피 정보가 없어 원좌표를 읽고 중복 여부를 다시 판단한다. 다운로드 요청 간격을 유지하고 240건 단위로 처리한다.

- 공개 메타데이터의 SHA-256은 `2bb5d4e628cad7915e2388bca814b545e8037a8959db73bc0bfd19b893a90e95`다.
- 공개 ID별 선택 목록의 SHA-256은 `0a4d24b74c287a53df84bef84554272efc737b33ab275b36360091aa30129454`다.

### MateriaViva 구조 선별

출처가 AFLOW라고 명시된 1,146,355개에서 원소와 셀 조건으로 470,553개를 제외했고, 이용 조건 또는 원출처 표기를 충족하지 못한 388개를 제외했다. 남은 675,414개 중 94개를 별도 CIF 해석 결과와 대조했다. 출처 표기와 좌표를 순서대로 결합한 SHA-256은 `756941950e2e80ae8f48ffc85aa36c87ec65ab9bd9ce1a19d53d99aa90c05b90`이다.

동일 지문으로 연결된 공개 자료는 NOMAD 666,502개, JARVIS-QETB 8,476개, MC3D 428개, PhononDB 5개, COD 2개 및 Carolina 1개다. 한 자료의 선별 개수를 N에 없는 구조 수로 볼 수 없다.

## 독립 배포본의 OQMD 좌표 비교

[LeMaterial의 LeMat-Bulk](https://huggingface.co/datasets/LeMaterial/LeMat-Bulk/tree/0dc17eea904b860ad7288141e9870f67f8e6bb2c)는 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 조건으로 공개한 모음이다. [OQMD 원자료](https://oqmd.org/)의 계산 구조를 사용하며 [배포 설명](https://huggingface.co/datasets/LeMaterial/LeMat-Bulk/blob/0dc17eea904b860ad7288141e9870f67f8e6bb2c/README.md)의 표기상 OQMD 구조는 1,076,926개다.

1. LMO는 [파일 23개의 크기와 SHA-256](../pxrd/expand/lemat.json)을 검증하고, 4개 분류의 총 6,725,590개 행 중 공개 ID가 `oqmd-숫자`인 구조만 사용한다. 배포본의 다른 출처와 에너지, 힘, 자성 및 예측 정보는 사용하지 않는다. 다운로드에는 공개 파일명만 사용한다.
2. [검증 코드](../pxrd/expand/lemat.py)가 3방향 주기성, 120원자 및 6원소 이하, 원소별 완전 점유, 기약식과 원자 수의 일치를 확인한다. 직교 좌표를 격자 행 벡터 기준의 분율 좌표로 변환하고 직교 좌표로 역변환해 대조한다.
3. N의 OQMD 대표 구조와 기약식이 같고 원자당 부피의 로그 차이가 `1e-5` 이내인 경우를 제외한다. 같은 조성과 부피의 서로 다른 다형을 놓칠 수 있고 다른 출처에 이미 포함된 자료가 남을 수 있다. 선별된 행의 자료는 로컬에서만 사용한다.
4. 기존 NOQ와 별도의 보조 검색으로 평가한다. 단독으로 FBV에 추가해 원본 포함과 AFLOW-1 제외 조정에서 1,181건 및 391건 이상, 동일한 조건의 별도 점검에서 1,190건 및 358건 이상일 때만 N에서 예측한다. 제출물이 2건 이상 달라질 때만 공식 채점한다. 합성 원본과의 출처 중복 가능성이 있어 이 실험으로 일반화 성능을 추정하지 않는다.

```bash
python -m pxrd.expand.lemat
python -m pxrd.expand.precompute --workers 1 lemat_oqmd
# precision 경로에서 조정부터 시작한다.
for bank in full cross; do
  bash "$repo/scripts/shard_study.sh" tune "$bank" lemat_oqmd 1
done
# 두 조건을 모두 만족한 뒤 tune을 test로 바꾸어 실행한다.
# 통과했을 때만 ndb에서 실행한다.
bash "$repo/scripts/shard_predict.sh" n lemat_oqmd 1
```

### VAF의 합성 조정

회절선 파일은 224,691,696바이트다. 원본 포함에서는 1,181/1,200으로 이전 선택과 같았다. AFLOW-1 전체를 원래 DB에서 제외했을 때는 600건 중 391건에서 417건으로 늘었다. 29건을 추가로 바꿔 26건을 더 맞히고 0건을 잃었다. 1·2·3·4상별로는 225→241, 56→62, 54→55, 56→59건이다. 조정 통과에 따라 별도 합성 점검을 진행한다.

VAF의 동결 목록 SHA-256은 원본 포함 `751bde1edd8eb45cae197053d2476993661abfe36b1fb4d88ceb972ffd4befa7`, 출처 제외 `6ee1542d7c00b7df94eb87ffd9585221a88b9f25290f46ec4fafc7efd3edd482`다. 이는 AFLOW 구조를 다른 공개 배포 경로에서 회수한 경우를 포함한다. 기존 개발용 N에는 이미 AFLOW-1과 NOMAD의 일부가 있으므로 이 차이를 개발용 예상 개선 폭으로 사용할 수 없다.

### LMO의 구조 선별

6,725,590행에서 OQMD ID를 가진 구조 1,076,926개를 확인했다. 원소 조건으로 621,782개, 기존 N의 OQMD와 기약 조성 및 부피가 겹쳐 448,390개, 구조 조건 및 무결성 검사로 159개를 제외했다. 남은 구조 6,595개의 공개 ID와 좌표를 결합한 SHA-256은 `ce1348c1d75747239edd81c7fe8ba42aa850f52cf78a0525ffdd6924a2be5a16`이다.

### MC3D에서 격자까지 맞춘 합성 별도 점검

원본 포함 1,190/1,200건과 AFLOW-1 제외 358/600건으로 기존 MC3D 방식과 정오가 모두 같았다. 출처 제외에서 보정 후 19건을 추가 선택했고 한 건은 재확인에서 보류했다. 전체 점수는 늘지 않았다. 개발용 비교에는 별도로 등록한 격자 변경 양성 대조의 개선도 필요하다. 동결 목록의 SHA-256은 각각 `d7118131ae5b32c404695281accfdeb6c779bdac36159c7799fc8925a0e94691`, `c97781c472f5d3bc01053f5b300d7542ae44adf07c753d8c60ffb93c20b0e03a`이다.

## VAF의 격자 보정 및 생성 구조와의 비교

기본 VAF 조정에서 26건을 추가 복원한 후, 이 자료로 두 가지를 더 확인한다. 두 방법을 서로 합치지 않는다. 표본을 반복 사용하는 탐색적 비교다.

- **VCELL**은 기존 VAF가 선택한 후보를 유지한다. 남은 시료에서 MC3D와 똑같은 [배율 탐색과 대칭적 격자 보정](../pxrd/prototypes/shard_metric.py)으로 다시 찾아본다. 원본 포함에서는 VAF 이상이어야 하고, AFLOW-1 전체 제외에서는 VAF보다 정답이 늘어야 한다. 조정과 별도 점검에서 이 기준을 각각 만족하고 격자 변경 양성 대조도 통과할 때만 N에 적용한다.
- **VWINDOW**는 [WINDOW](substitution.md)의 기존 4개 생성법에 VAF의 최초 격자 후보를 추가한다. SUB가 채택한 구조는 그대로 둔다. 추가 후보도 동일한 내부 좌표 보정과 피크 구간 제외 검사를 거친다. 채택한 원형이 바뀔 수 있어 [짝지은 합성 평가](../pxrd/prototypes/paired.py)로 WINDOW 대비 손익을 확인한다. 원본 포함에서는 VAF와 WINDOW의 높은 값 이상, AFLOW-1 전체 제외에서는 두 방법의 높은 값보다 커야 한다. 합성 조정과 별도 점검에 모두 적용한다.
- 두 비교 모두 같은 합성 및 개발용 VAF의 기존 적합이 필요하다. 원본 한 개를 제외하는 합성 점검에는 원본과 같은 출처의 구조를 다시 넣을 수 있으므로 이 공개 배포본 비교의 기준으로 쓰지 않는다. N에서는 기존의 동결 목록 및 제출물 차이 2건 이상을 요구한다. 개발용 결과를 따로 보고 합성 출처 제외 결과와 섞지 않는다.

```bash
for bank in full cross; do
    bash "$repo/scripts/shard_study.sh" tune "$bank" viva_aflow 1 aligned
    bash "$repo/scripts/window_study.sh" tune "$bank" 1 vwindow
done
# 조정 통과 후 test로 반복한다. 별도 점검까지 통과한 방법에 한해 ndb에서 실행한다.
bash "$repo/scripts/shard_predict.sh" n viva_aflow 1 aligned
bash "$repo/scripts/window_study.sh" predict n 1 vwindow
```
