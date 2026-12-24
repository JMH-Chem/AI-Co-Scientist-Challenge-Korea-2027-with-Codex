# 공개 DB 누락과 약한 상의 복원

[기준 P와 개발용 84.10%](refit.md) · [초기 재실험](retry-validation.md)

## 비교 범위

2026-12-25 KST. CFID-AFLOW-1까지 포함한 P의 공식 개발용 결과는 1,682/2,000이다. 이 문서의 초기 실험은 그 이후의 가설 검증이다. 아래 상한 분석은 개발용 참조를 사용한 사후 집계이고, 누락 실험과 학습·조정용 점수는 합성 자료에서 측정했다. 개발용 참조를 통한 가중치 학습이나 특정 오답에 대한 구조 검색은 하지 않는다.

| 공식 채점 후 4,294,225개 DB 점검 | 조성 갖춤 | 모든 상의 구조 있음 | 개별 상 있음 / 전체 |
|---|---:|---:|---:|
| 1상 | 989 | 941 | 941 / 1,000 |
| 2상 | 331 | 302 | 636 / 668 |
| 3상 | 325 | 270 | 931 / 999 |
| 4상 | 324 | 260 | 1,248 / 1,332 |
| 전체 | 1,969 | 1,773 | 3,756 / 3,999 |

조성은 기약 원자비가 같은 후보가 필요한 수만큼 있는지를 나타낸다. 조성 부족 31건, 조성을 갖췄지만 일대일 구조 대응에 실패한 196건으로 나뉜다. 공개 데이터의 다른 계산 조건과 결정형을 더 조사하고, 남는 후보를 순위에 따라 선택하는 과정에서 발생하는 손실도 줄여야 한다.

## 등방 격자 변화

[검색](../pxrd/refit/rescue.py)은 원래 적합이 불충분한 경우 한 번에 한 상을 교체한다. 설명하지 못한 원소가 있거나, 최선의 유효한 적합의 이탈도가 8,501×1.09를 넘거나, 잔차의 양의 피크가 8을 넘으면 검색한다. 한 상을 뺀 나머지 조합을 고정한 채 부족한 원소를 모두 포함하는 후보만 허용한다. 깊이가 다른 상위 해에서도 기여도가 큰 부분 조합을 가져온다.

1. [격자 배율](../pxrd/refit/strain.py)은 브래그 식에서 면간 거리만 1+ε배로 바꾼다. 원래 5~90° 범위 안의 반사만 옮기며 구조인자와 새로 들어오는 반사는 근사한다. λ와 FWHM으로 잔차를 먼저 필터링해 전체 후보의 배율 73개를 비교한다. 범위는 ±3.6%, 간격은 0.1%p다.
2. 분산 가중 여부별로 10개씩 뽑고 고정된 상을 투영해 제거한 뒤 각 배율을 연속 최적화한다. 앞의 세 후보는 피크 폭과 진폭, 배경까지 다시 맞춘다. 이탈도에 3(ε/0.01)²를 더한 값이 기존보다 80 이상 낮아야 바꾼다. 원소를 다 설명하지 못한 기존 해에서는 이 조건을 완화한다. 제출하는 CIF는 공개 DB의 격자를 유지한다.
3. 보수적 비교는 [추가 제한](../pxrd/refit/guard.py)으로 기존 이탈도에서 8,501을 뺀 초과량의 60% 이상이 개선된 경우만 허용한다. 모든 방법이 같은 후보를 고르게 하지는 않았다. 추가 검색의 계산 비용을 지불한다.

합성 조정 목록의 1,200건에서 원본 구조 행을 하나씩 가렸다. 모든 상을 맞힐 수 있는 사례는 401건이다. 각 방법에서 자동으로 상 수를 정했다.

| P 혼합 상 수 모델 | 실제 깊이 보존 | 상 수 일치 | 구조 일치 | 기본 대비 얻음 / 잃음 |
|---|---:|---:|---:|---:|
| 기본 | 347 | 749 | 237 | — |
| 배율 탐색 | 361 | 812 | 280 | 60 / 17 |
| 배율 탐색과 60% 제한 | 361 | 791 | 272 | 40 / 5 |

보존은 추가 후보까지 합친 목록 기준이다. 제한은 목록을 바꾸지 않고 최종 선택에 적용된다. 기본에서 배율 탐색으로 바꾸면 1~4상 구조 일치가 132, 38, 30, 37건에서 각각 149, 54, 35, 42건으로 변했다. 원본 행을 모두 둔 1,200건에서는 세 방법 모두 1,183건으로 정오 판정의 변경도 없었다. 배율 변경 후보를 3,222개 깊이에서 선택했고 제한 후 617개를 유지했다. 원본이 있는 경우는 각각 334개와 126개다.

```bash
# 기존 398만 구조 폴더에서 docs/refit.md의 합성 목록과 후보 로그를 사용
python -m pxrd.refit.rescue split/tune tune-missing.jsonl strain-missing.jsonl --omit --workers 3
python -m pxrd.refit.rescue split/tune tune1.jsonl strain-full.jsonl --workers 3
python -m pxrd.refit.guard tune-missing.jsonl strain-missing.jsonl safe-miss.jsonl
python -m pxrd.refit.guard tune1.jsonl strain-full.jsonl safe-full.jsonl
for mode in strain-missing strain-full safe-miss safe-full; do
  python -m pxrd.refit.select train1.jsonl split/train.json "$mode.jsonl" "$mode-pred.jsonl"
done
python -m pxrd.refit.paired split/tune.json strain-missing.jsonl --masked \
  --arm base missing-pred.jsonl mixed --arm scale strain-missing-pred.jsonl mixed \
  --arm guard safe-miss-pred.jsonl mixed
python -m pxrd.refit.paired split/tune.json strain-full.jsonl \
  --arm base tune1-pred.jsonl mixed --arm scale strain-full-pred.jsonl mixed \
  --arm guard safe-full-pred.jsonl mixed
```

### 다음 비교의 규칙

- 상 수 추정에 [두 종류의 학습 자료](../pxrd/refit/robust.py)를 쓴다. 같은 합성 구조를 사용한 정상과 한 행 누락 사례에 3대1의 가중치를 준다. 비교군은 두 분류기의 확률 평균 및 원래 혼합 판정에서 이탈도에 따라 확률 평균으로 연속 전환하는 방식이다. 단일 모델의 결과는 참고한다.
- 기존 P, 배율 탐색, 보수적 제한 각각에서 정상 조정 완전 일치 수의 3배와 누락 조정 완전 일치 수를 합산한다. 동률이면 정상 사례, 그다음 누락 사례에서 기본 P가 맞힌 답을 더 많이 보존하는 쪽을 우선한다. 기존 P와 비교해 독립 누락 점검 및 개발용에서 사용할 조건을 별도로 기록한다.
- Cu 이중선에서 두 파장의 상대 세기를 모형의 자유도로 두는 방법도 비교한다. 개발용 입력에서 초기 적합의 잔차가 작았던 이중선의 위치와 강도를 조사했다. 표준 파장 1.54056 Å, 1.54439 Å를 사용한다. 이중선 중 첫 파장의 강도 비율에 평균 0.65, 표준편차 0.03의 정규 사전분포를 가정한다. [적합 모형](../pxrd/refit/spectral.py)은 한 시료의 모든 상에 공통인 상대 세기와 피크 폭을 변수 투영법으로 최대 네 번 갱신한다. 최종 계수와 배경 추정은 P와 같다.
- [추가 합성](../pxrd/refit/independent.py)은 구조 목록을 그대로 유지하고 pymatgen의 XRDCalculator로 두 파장의 회절선을 따로 계산한다. 생성기에서 복원기의 C++ 커널과 응답 표를 공유하지 않는다. 세기 비율 범위는 0.585~0.725다. 약 1/3은 보이트 함수와 영점 이동을 사용한다. 다상 시료 약 2/3에서 한 성분의 높이를 다른 성분에 비해 작게 만든다. 추가 실험은 같은 구조를 새 조건으로 관측한 민감도 비교다.
- [Alexandria PBEsol](https://alexandria.icams.rub.de/data/pbesol/)과 [SCAN](https://alexandria.icams.rub.de/data/scan/) 계산 구조도 조사한다. PBE의 mat_id가 같아도 다른 계산 조건의 격자와 좌표를 [보존](../pxrd/expand/import_db.py)한다. [파일별 해시](../pxrd/expand/additions.json)로 다운로드를 검증한다. NOMAD의 AFLOW 2차 이완 공개 격자 선별 조건은 [후속 검색 계획](refit.md#후속-공개-db-검색의-고정-조건)에 정했다.

## 결정 대칭에 맞춘 격자 변화

[표준 커널](../pxrd/expand/kernel.cpp)에 등가 회절선을 합치기 전의 역격자 벡터 방향과 강도를 반환하는 함수를 추가했다. 기존 DB를 재생성할 필요가 없다. [결정 대칭 보정](../pxrd/refit/metric.py)은 spglib 0.10 Å 허용 오차에서 얻은 점군 연산에 대해 대칭인 3×3 텐서만 남긴다. 등방 배율 하나면 충분한 입방 대칭에는 추가 자유도를 쓰지 않는다. 대칭 정보를 얻지 못하면 일반 대칭 텐서를 쓴다. 원자 좌표와 산란 강도는 그대로 두고 각 회절선의 이동만 근사한다.

- 역격자 벡터의 단위 방향을 n, 대칭 변화량을 E로 두면 sin θ를 √(1+nᵀEn)배로 바꾼다. 전체 배율 ε의 출발점은 E = ((1+ε)⁻²−1)I다. 공통 배율을 포함해 2~6개 변수를 쓴다. 주축 방향의 길이 변화를 ±5% 안으로 제한한다.
- [선택 과정](../pxrd/refit/elastic.py)은 잔차가 큰 시료에 한한다. 먼저 등방 배율을 적용한 후 각 상 수에서 변화시킬 상을 최대 두 개 검토한다. 각 시도에서 한 상만 바꾼다. 이미 맞춘 계수의 기여를 투영한 뒤 3.2배, 1.7배, 원래 폭 순서로 피크 폭을 좁히며 가우스-뉴턴 갱신을 한다. 추가 자유도당 35의 비용과 변화량에 대한 정규화를 포함해 이탈도가 80 넘게 줄어들 때 채택한다. 충분히 긴 목록을 확보하기 위해 각 시도에서 후보 다섯 개까지 본다. 2,500개가 넘는 반사는 계산 비용 때문에 이 단계에서 제외했다.
- 제출물은 이 적합에 사용한 공개 구조의 원래 CIF다. 미지 구조에서 원자 배치를 결정했거나 실제 응력 또는 격자 변형을 측정한 것으로 해석하지 않는다.

### 작동 점검과 1상 예비 실험

원래 DB의 무작위 350건에서 등방 자유도만 필요한 경우와 반사가 없거나 1,000개를 넘는 경우를 뺀 263건을 확인했다. [수치 점검](../pxrd/refit/metric_check.py)은 구조와 초기 등방 배율을 알려 주고, 대칭을 지킨 방향별 변형이 있는 잡음 없는 모형을 복원한다. 원래 미변형 곡선과 회절선을 분리한 곡선의 정규화 후 L2 차이 최댓값은 4.69×10⁻⁶이었다. 가중 배경 제거 후 코사인 유사도 중앙값은 0.77670에서 0.9999999994로 올랐고 260/263건에서 0.99를 넘었다. 같은 모형을 생성과 복원에 쓴 수치 실험이다.

합성 조정의 원본 누락 사례에서 **1상임을 알려 준** 600건에 대해서만 별도로 비교했다. 원본을 제외한 DB에 대체 구조가 있는 상한은 205건이다. 기본 136건, 등방 배율 155건, 결정 대칭 반영 164건이 맞았다. 기본 대비 등방은 32건을 얻고 13건을 잃었다. 대칭 반영은 35건을 얻고 7건을 잃었다. [앞선 단일상 예비 실험](refit.md#원본-구조를-찾을-수-없는-경우)의 156건과 달리 여기서는 탐색 시작 조건과 배율 비용을 적용한 실제 복원 경로를 썼다. 다음 단계에서 자동 상 수와 다상 자료에 효과가 유지되는지 점검한다. 3대1 기준을 적용한 주 비교와 구분해 추가 실험으로 집계한다.

```bash
g++ -O3 -march=native -std=c++17 -fPIC -shared -fvisibility=hidden \
  $(python -m pybind11 --includes) "$repo/pxrd/expand/kernel.cpp" -o pxrd_cpu.so
python -m pxrd.refit.metric_check
python -m pxrd.refit.elastic split/tune strain-missing.jsonl directional-pilot.jsonl \
  --workers 2 --cap 5 --omit --first
python -m pxrd.refit.paired split/tune.json directional-pilot.jsonl --masked --depth 1 \
  --arm stationary tune-missing.jsonl rows --arm isotropic strain-missing.jsonl rows \
  --arm crystal directional-pilot.jsonl rows
python -m pxrd.refit.elastic split/tune strain-missing.jsonl tune-metric-miss.jsonl --cap 5 --omit
python -m pxrd.refit.elastic split/tune strain-full.jsonl tune-metric-full.jsonl --cap 5
```

## 이중선 보정의 사전 확인

AFLOW를 추가한 P의 원래 후보 목록에서 초기 이중선 판정은 1,359건이었다. 이 목록을 다시 적합하고 각 시료에 대해 기존 P가 예측한 상 수의 최상위 적합을 비교했다. 개발용 입력에서 이탈도가 감소한 것은 1,291건이다. 같은 상 수에서 구조도 같은 1,260건에 한정하면 1,198건에서 감소했다. 이 1,260건의 이탈도/8,501 중앙값은 1.02565에서 1.01140으로 줄었다. 첫 파장 비율 추정값의 10, 50, 90백분위는 0.619, 0.651, 0.689였다. P의 혼합 상 수 판정까지 다시 실행했을 때 최종 후보는 101건에서 바뀌었고 그중 상 수 변경은 4건이다. 여기까지는 정답이 필요 없는 신호 적합 통계다.

```bash
python -m pxrd.refit.independent split separate tune
python -m pxrd.refit.run separate/tune other-tune-p.jsonl --workers 2 --retain
python -m pxrd.refit.spectral separate/tune other-tune-p.jsonl other-tune-r.jsonl
for mode in p r; do
  path="other-tune-$mode"
  python -m pxrd.refit.select train1.jsonl split/train.json "$path.jsonl" "$path-pred.jsonl"
  python -m pxrd.refit.evaluate "$path.jsonl" separate/tune.json --predictions "$path-pred.jsonl"
done
```

조정 자료의 프로필 배열 SHA-256은 `c05a8518c89b7e5155f5f7857e15579b3393753d74ef5d5a5a4c356bf8acdc65`다. 1,200건 중 364건이 가장 약한 상과 가장 강한 상의 높이 비율 0.1 미만이다.

## 상 수 재학습과 다음 공식 비교 조건

[2c449bd의 조정 규칙](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/tree/2c449bd)대로 평가했다. 합성 학습 6,000건과 누락 6,000건을 짝지어 학습했다. 새 모형은 Extra Trees와 LightGBM의 상 수별 확률 평균이다. 아래 '전환'은 최소 유효 이탈도를 8,501로 나눈 값이 1.06 이하라면 P, 1.24 이상이라면 새 평균을 쓰며 그 사이는 선형으로 섞는다. 합계는 정상 일치 수의 3배에 누락 일치 수를 더한 비교용 점수다. 각 칸의 괄호는 기본 P에서 새로 얻고 잃은 수다.

| 후보 변경 | 상 수 | 정상 / 1,200 | 원본 누락 / 1,200 | 합계 |
|---|---|---:|---:|---:|
| 없음 | P | 1,183 | 237 | 3,786 |
| 없음 | 새 평균 | 1,180 (+1 / −4) | 258 (+24 / −3) | 3,798 |
| 없음 | 전환 | 1,181 (+0 / −2) | 257 (+23 / −3) | 3,800 |
| 배율 | P | 1,183 (+0 / −0) | 280 (+60 / −17) | 3,829 |
| 배율 | 새 평균 | 1,180 (+1 / −4) | 293 (+71 / −15) | 3,833 |
| **배율** | **전환** | **1,181 (+0 / −2)** | **292 (+70 / −15)** | **3,835** |
| 60% 제한 | P | 1,183 (+0 / −0) | 272 (+40 / −5) | 3,821 |
| 60% 제한 | 새 평균 | 1,180 (+1 / −4) | 287 (+56 / −6) | 3,827 |
| 60% 제한 | 전환 | 1,181 (+0 / −2) | 285 (+55 / −7) | 3,828 |

두 상위 설정의 합계 차이가 2로 작다. 선택한 조건을 **Q**라 부른다. 같은 두 분류기를 쓰는 경우에도 깨끗한 시료에서 기존 선택을 유지하는 비중이 크다. 누락 분포를 바꾸면 선택 결과도 바뀔 수 있다.

- 독립 합성의 원본 누락 시험은 P와 Q가 주 비교다. 동일한 표의 모든 대조군도 보고하되 독립 점검 결과로 Q를 다시 선택하지 않는다. 원본이 있는 점검 패턴은 앞서 P의 독립 점검에서 이미 한 번 사용했다.
- 개발용 CFID-AFLOW-1 포함 DB에서는 동결된 P와 Q가 주 비교다. 배율만 반영한 S, 이중선 보정만 한 R, R을 적용하고 이어서 Q를 사용한 RQ를 분리한다. 배율이 바뀌어도 제출 CIF는 원본 그대로다. 위 세 비교를 포함해 모든 예측을 확정하고 나서 채점한다. R은 추가 물리 가설이다. 원소 정보와 입력 강도, P의 후보 이외의 정보는 사용하지 않는다.
- 결정 대칭을 반영하는 추가 모형은 별도로 평가한다. 정상·누락 조정 집계에서 Q보다 나은 경우에만 이 모형을 적용한 추가 비교를 한다. 공식 채점의 시료별 성공 여부로 교체하지 않는다.
- 다음 공개 자료 비교의 주 분석은 동일한 P를 유지할 때의 DB 추가 효과다. Q와 RQ의 폭, 보정 조건, 상 수 모델도 고정한 채 추가 효과를 별도 비교한다.

```bash
python -m pxrd.refit.withhold split train train-missing.jsonl --workers 3
# 각 split의 기존 P 예측 이름은 tune1, test1이다.
# 아래 준비 스크립트는 빈 출력 경로에서 실행한다.
bash "$repo/scripts/recovery_prepare.sh" tune 3
bash "$repo/scripts/recovery_compare.sh" tune
bash "$repo/scripts/recovery_prepare.sh" test 2
bash "$repo/scripts/recovery_compare.sh" test
```

실제 조정 작업에서는 1차 실험에서 계산한 같은 파일들을 이름만 맞춰 연결해 재사용했다. [준비](../scripts/recovery_prepare.sh)와 [비교](../scripts/recovery_compare.sh) 스크립트가 같은 구성을 생성한다. 합성 출력 경로는 공식 채점 경로와 분리한다.

### 다른 공개 출처 전체를 제외하는 시험

기약 조성과 원자 배치 사이에 생기는 오차를 조사하기 위해 CFID-AFLOW-1을 검색에서 통째로 제외한다. [추출](../pxrd/refit/catalogue_gap.py)은 AFLOW 추가 DB에서 하고 복원은 기존 398만 DB에서 한다. 한 시료마다 추가 출처의 원본 한 개와 기존 출처의 나머지 상을 선택한다. 이전 합성 실험에서 사용한 행은 다시 고르지 않는다. 익명 구조군 분할은 유지했다.

- 조정과 점검은 각각 600개 시료, 1,200개 구조다. 시드는 20301015다. CFID-AFLOW-1의 구조군은 각각 122, 133개다. 나머지 구조군은 각각 189, 218개다. 같은 분할 안에서 양쪽에 공통으로 나타나는 구조군이 있을 수 있다.
- 조정 목록 SHA-256은 `d3902b923c2f8e93b44b23aefce1883e72b87ef3bed93971851072322e93a22f`, 점검 목록은 `1565fda62e58f9d209774b0e698b2538ac36f10fbd2696a5202c9c9d3ffb78ef`다.
- 입력 파일만 기존 DB의 복원기에 준다. 비교를 위한 확장 DB를 읽는 단계에서는 기존 번호 범위 안에 있는 구조만 대체물로 인정한다. 앞의 1,200건에서 한 행을 임의로 뺀 시험과는 누락 분포가 다르다.
