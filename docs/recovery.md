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
