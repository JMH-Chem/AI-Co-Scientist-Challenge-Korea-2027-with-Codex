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

## 두 파장을 별도로 계산한 합성 결과

독립된 회절 계산기로 만든 **조정 자료**에서 후보 생성은 동일하게 유지했다. 약한 상은 최대 피크 높이의 비가 0.1보다 작은 성분을 하나라도 포함한 경우다. 복원은 상 수와 전 상의 결정구조가 일치할 때로 정의했다. 1상은 정의상 약한 상군에 속하지 않는다.

| 구분 | 전체 | 후보 보존 | P 복원 | R 복원 | R의 상 수 일치 | R과 가중 최소제곱 |
|---|---:|---:|---:|---:|---:|---:|
| 1상 | 600 | 598 | 597 | 598 | 600 | 598 |
| 2상 | 200 | 199 | 187 | 188 | 200 | 191 |
| 3상 | 200 | 195 | 186 | 187 | 198 | 187 |
| 4상 | 200 | 193 | 183 | 189 | 200 | 189 |
| 전체 | 1,200 | 1,185 | 1,153 | 1,162 | 1,198 | 1,165 |
| 약한 상 있음 | 364 | 353 | 322 | 330 | 362 | 333 |
| 그 외 | 836 | 832 | 831 | 832 | 836 | 832 |

P에서 R로 바꾸며 10건을 얻고 1건을 잃었다. 4상과 약한 상에서 개선이 컸다. 상 수를 정답으로 고정하면 P와 R은 각각 1,154건, 1,163건을 맞혔다. 가중 최소제곱을 적용한 R의 3건 차이는 추가 검토 대상이다. 같은 조정 자료의 영향과 기기 조건 의존성을 고려해 개발용 비교의 지정 조건은 바꾸지 않는다.

## 다른 공공 자료와의 중복 확인

- [Alexandria PBE](https://alexandria.icams.rub.de/data/pbe/)의 2023.12.29 배포본 0·22·44번, 2024.12.15 및 2025.07.02 배포본 각 0·25·50번 파일에서 첫 레코드를 건너뛰고 3,000개씩 읽었다. 총 27,000행 중 기존 입력의 원소 조건을 통과한 12,618개에서 같은 단위셀 서명 12,569개를 찾았다. 파일 접두부 편의 표본이며 서로 다른 배포본에 같은 물질이 반복될 수 있다. 구버전 전량 수집에 앞서 다른 계산 조건을 우선했다.
- PBEsol과 SCAN은 각각 다섯 파일의 415,419개 중 240,029개가 원소 조건을 통과했다. 다른 계산 조건 사이의 중복을 제거하기 전 수치다. 두 회절선 조각 파일은 각각 104,416,938바이트와 104,425,458바이트다.
- CFID-AFLOW-1 포함 P를 [독립 ZIP](../pxrd/refit/bundle.py)으로 내보냈다. 2,000개 시료의 목록과 4,149개 CIF가 들어 있다. ZIP의 SHA-256은 `f867f8a1dd101cafea9fe4dd64b0c61aa18eeede9c4e7f4d87001534e91c664f`다. 다른 폴더에 풀어 다시 공식 채점기를 실행했고 결과 파일은 원래 채점 JSON과 바이트 단위로 일치했다.

## 추가 공식 채점 전 동결

4,294,225개 구조에서 [4647502](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/tree/4647502)의 사전 비교를 적용했다. [동결](../scripts/recovery_freeze.sh)과 [채점](../scripts/recovery_score.sh)을 분리했다. 각 목록은 시료별 후보 기록과 예측, 모든 CIF를 포함한다. 하나의 구조 파일을 여러 시료가 공유할 수 있다. 총 상 수를 공개 분포로 조정하지 않았다.

| 설정 | 제출한 상 | 목록 파일 수 | 목록 SHA-256 |
|---|---:|---:|---|
| S | 4,133 | 4,133 | `228349234507647c51b89e2808ab22666a1b3940218a5318e7d6676fe63f0ed2` |
| R | 4,159 | 4,151 | `10bc4a05ac5626ff8ef3b5f037a97acd0e03f82d935602685be0663d9c56c6e8` |
| Q | 3,975 | 3,974 | `b272bc8360ffddb939f7d588ea4bd8d58c0ee27a184d3c4e415748eb651d11d6` |
| RQ | 3,980 | 3,979 | `10aba4d65f9b5f6c765e125645272382fe89dfebb7ffa51d88f5e6f1ada60ffb` |

## 공개 구조가 없을 때의 입방정계 후보 생성

[입방정계 색인](../pxrd/prototypes/cubic.py)은 pymatgen에 포함된 AFLOW 원형을 사용한다. 원자 수 64개 이하의 순서가 정해진 입방 관용셀을 표준화하고 1~4종 원소를 배치할 수 있는 57개 원형을 얻었다. 각각 11, 35, 9, 2개다. 원소별 자리를 바꿔 가며 원자 반지름, 원자당 부피와 최소 거리의 범위를 확인한다. 기존 DB의 조성 목록에 없는 원소 조합도 가능하다.

관측에서 추정한 피크 폭과 파장을 적용해 가중 및 비가중 신호의 강한 봉우리를 각각 최대 10개 검출한다. 입방 대칭에서 d√(h²+k²+l²)가 격자 상수인 관계를 이용해 이들을 각 원형의 강한 회절선 최대 8개와 연결한다. 상위 14개씩의 격자 길이를 국소 연속 최적화하고 5개의 우수 후보에서 다시 구조인자와 배경, 진폭과 피크 폭을 계산한다. 시료의 이탈도와 잔차가 이미 작으면 계산을 건너뛴다. 얻은 후보를 CIF로 저장했다가 읽은 뒤 일치 여부를 확인한다.

| 합성 조정 1상 600건, 원본 한 행 제외 | 자동 교체 | 기존 대비 얻음 / 잃음 | 일치 |
|---|---:|---:|---:|
| 등방 보정 | 0 | — | 155 |
| 이탈도 개선 120 초과 | 171 | 11 / 6 | 160 |
| 위 조건과 초과 이탈도의 60% 초과 | 29 | 10 / 2 | 163 |
| 위 조건과 초과 이탈도의 90% 초과 | 19 | 9 / 1 | 163 |

[진단](../pxrd/prototypes/diagnostic.py)에서 실제 1상임을 알려 줬다. 초과 이탈도는 기존 이탈도에서 8,501을 뺀 값이다. 새 구조를 제시한 506건 중 21건에서 구조가 일치했다. 원본이 있는 600건은 제안 72건, 세 조건 모두 교체 2건이며 정오 판정 변화 없이 595건을 유지했다. 가린 원본의 원자 좌표와 대칭, 격자 길이는 후보 생성에 사용하지 않았다. 원형으로 만들 수 있는 후보는 한정돼 있고 자유 좌표를 최적화하지 않았다. 다상과 자동 상 수 조건은 따로 시험해야 한다.

```bash
python -m pxrd.prototypes.diagnostic split/tune strain-full.jsonl --workers 1
python -m pxrd.prototypes.diagnostic split/tune strain-missing.jsonl --workers 1
# AFLOW를 추가한 폴더에서 아래 명령으로 별도 출처 실험을 재현한다.
python -m pxrd.refit.catalogue_gap --draw "$work/split" cross
bash "$repo/scripts/recovery_transfer.sh" "$work" tune 2
python -m pxrd.prototypes.diagnostic cross/tune "$work/cross-tune-scale.jsonl" --workers 2
```

앞의 AFLOW 출처 시험에서 사용한 원본 목록과 동일한 폴더가 있으면 추출 단계는 생략한다. 원래 DB 폴더가 `$work`다.

## 네 가지 보정의 개발용 공식 채점

[동결 커밋 e786d51](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/tree/e786d51) 이후 동일한 2,000건에 공식 채점기를 적용했다. DB는 4,294,225개로 고정했다. 사전 지정 주 비교는 P와 Q다. 세 가지 추가 조건을 같은 표에 실었다.

| 설정 | 1상 / 1,000 | 2상 / 334 | 3상 / 333 | 4상 / 333 | 전 상 일치 | 정답률 | P 대비 얻음 / 잃음 |
|---|---:|---:|---:|---:|---:|---:|---:|
| P | 925 | 291 | 245 | 221 | 1,682 | 84.10% | — |
| S | 925 | 291 | 248 | 227 | 1,691 | 84.55% | 12 / 3 |
| R | 925 | 291 | 247 | 224 | 1,687 | 84.35% | 7 / 2 |
| Q | 925 | 292 | 248 | 226 | 1,691 | 84.55% | 12 / 3 |
| **RQ** | **925** | **292** | **249** | **228** | **1,694** | **84.70%** | **18 / 6** |

| 설정 | DB 부재 | 탐색 탈락 | 보존 후 상 수 | 보존 후 순위 | 상 수 일치 | 과소 / 과대 | W80 대비 얻음 / 잃음 |
|---|---:|---:|---:|---:|---:|---:|---:|
| P | 227 | 44 | 10 | 37 | 1,872 | 3 / 125 | 223 / 16 |
| S | 227 | 35 | 8 | 39 | 1,893 | 5 / 102 | 231 / 15 |
| R | 227 | 44 | 10 | 32 | 1,873 | 3 / 124 | 226 / 14 |
| Q | 227 | 35 | 5 | 42 | 1,943 | 40 / 17 | 231 / 15 |
| RQ | 227 | 35 | 6 | 38 | 1,942 | 38 / 20 | 232 / 13 |

- 주 비교 P와 Q의 양측 정확 McNemar 검정 p=0.0352다. 이중선 보정도 더한 RQ와 P 사이에는 p=0.0227이었다. RQ는 Q보다 7건을 얻고 4건을 잃었다(p=0.549). 개발용을 반복해서 확인했고 다중 비교를 보정하지 않은 수치다. 세 건 차이를 일반화 성능 차이로 확정하기 어렵다.
- S에서 Q로 상 수 분류만 바꾸면 50건의 순증이 발생하지만 전 상 일치는 한 건을 얻고 한 건을 잃었다. 정답 구조가 이미 후보에 없으면 상 수만 맞혀도 점수는 오르지 않는다.
- RQ의 1~4상별 DB 부재는 59·32·63·73건, 탐색 탈락은 4·5·7·19건이었다. 후보 보존 후 상 수 오류는 0·2·2·2건, 순위 오류는 12·3·12·11건이었다. 이 결과는 전체 원인 집계에만 사용한다.

| 공식 결과 | SHA-256 |
|---|---|
| afs_mixed | `09b27ca5cc3a74d6f5d08ca3542f4fbebac327b10f852be168bb627bc1c82f19` |
| afr_mixed | `81843c6fc39a620848b26da5ec27d3fa56509cc05462953a4d6a0d67dbf418f7` |
| afq_gated | `44d1a99d03f09729eea6a0cfeab6a9732c58b9a636d0065cf0daf55870b8c92b` |
| afrq_gated | `6768b82103b579952cf294c8b80e05f4e2d091aa5fe03bd46bdca53d78a5366e` |

RQ 제출 ZIP의 SHA-256은 `5aa4c2d6ba39b859c4a92356f667787311f82dc158b062d6e4269f86236fd3f8`이다. 예측 2,000건과 CIF 3,976개가 들어 있다. 새 경로에 풀고 원본 파일 목록 검증 후 다시 채점해 이전 JSON과 바이트 단위로 일치했다.

```bash
# AFLOW 확장 폴더. af1.jsonl, af1-pred.jsonl은 refit.md에서 생성했다.
python -m pxrd.refit.rescue pxrd-challenge/inputs af1.jsonl scale-af.jsonl --workers 2
python -m pxrd.refit.spectral pxrd-challenge/inputs af1.jsonl spectral-af.jsonl --workers 2
python -m pxrd.refit.rescue pxrd-challenge/inputs spectral-af.jsonl sr-af.jsonl --workers 2
for stem in scale spectral sr; do
  python -m pxrd.refit.select "$work/train1.jsonl" "$work/split/train.json" \
    "$stem-af.jsonl" "$stem-af-pred.jsonl"
done
bash "$repo/scripts/recovery_freeze.sh" "$work" af
# 동결 파일 해시를 기록한 뒤 다음 단계에서 실행
bash "$repo/scripts/recovery_score.sh" "$dev" "$score_python" af
bash "$repo/scripts/recovery_audit.sh" "$dev/reference" af "$w80_folder" "$PWD" 2
python -m pxrd.refit.bundle runs/afrq_gated runs/afrq.sha256 pxrd-RQ-dev.zip
```

`$w80_folder`에는 앞선 검증의 retry_w80-results.json이 있다. 원래 채점 패키지와 학습 자료의 경로는 [이전 검증 명령](refit.md#예측-동결과-채점-명령)을 따른다.

## 결정 대칭 보정의 자동 상 수 비교

방향별 격자 변화를 도입한 M의 합성 조정용 결과다. M은 Q의 상 수 판정 방식을 유지하며, 보정 후 특징을 계산한다. 참고로 같은 보정 후 P의 상 수 판정만 적용한 MP도 집계했다. 괄호는 Q에서 새로 얻고 잃은 수다.

| 합성 조정 | 원본 유지 / 1,200 | 원본 누락 / 1,200 | 원본 3배 + 누락 | 누락 상 수 일치 |
|---|---:|---:|---:|---:|
| Q | 1,181 | 292 | 3,835 | 1,116 |
| M | 1,181 (+0 / −0) | 307 (+17 / −2) | 3,850 | 1,109 |
| MP | 1,183 (+2 / −0) | 304 (+17 / −5) | 3,853 | 875 |

- [선행 계획](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/tree/4647502)에서 정한 M의 추가 비교 기준을 통과했다. 원래 상 수 가중치를 바꾼 MP는 참고 표에만 둔다. 대칭 보정 효과는 Q와 M, 이중선 보정을 포함한 RQ와 RM을 각각 비교한다. 보정 후에도 이탈도와 잔차가 작은 경우는 M을 적용하지 않는다.
- 적합 경로에서 원본이 누락된 동일한 합성 시료는 정답이 DB에 있는 401건을 모두 맞혀도 33.42%에 그친다. 307/1,200을 다른 환경에서의 정답률로 해석하지 않는다. 독립 합성의 점검과 개발용 채점은 별도로 기록한다.
- 기존 AFLOW 포함 DB의 보정 실험에서는 후보당 상 교체 방법, 정규화, 추가 계산 개수 및 상 수 가중치를 고정한다. 입력 패턴과 회절 모형으로 결정한 CIF를 먼저 동결한다. 더 큰 DB도 같은 조건으로 비교할 수 있다.

```bash
# 기본 실험 폴더에서, 아래 각 분할의 recovery_compare.sh 수행 후 실행한다.
bash "$repo/scripts/recovery_metric.sh" tune 2
bash "$repo/scripts/recovery_metric.sh" test 2
# AFLOW 추가 폴더에서, 역격자 벡터를 포함하는 최신 pxrd_cpu.so로 실행한다.
bash "$repo/scripts/recovery_direction.sh" "$work" af 2
```

이미 같은 옵션으로 생성한 `tune-metric-*.jsonl`과 확률 파일이 있다면 마지막 인자로 `reuse`를 주어 그 파일을 재사용한다. 조정 비교에 이 방식을 썼다.
