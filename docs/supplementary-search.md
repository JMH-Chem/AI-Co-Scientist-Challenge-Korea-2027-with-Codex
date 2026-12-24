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
