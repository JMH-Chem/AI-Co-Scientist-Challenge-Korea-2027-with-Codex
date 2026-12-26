# J WINDOW에서 먼저 살펴볼 시료

[공식 점수와 오답](nomad.md#j-window-오답의-첫-실패-단계) · [사후 집계 코드](../pxrd/refit/review.py) · [재현 환경](replay.md#환경)

## 판정 원칙

추가 계산 또는 수동 검토에 쓸 시간이 제한되어 있을 때, 정답 없이도 오답 위험이 높은 관측을 구분할 수 있는지 본다. 공식 점수와 첫 실패 원인의 전체 집계를 이미 확인한 뒤에 설계한 분석이다. 한 번 채점한 제출물은 그대로 유지하고 이 결과로 특정 시료를 고치거나 기준을 재설정하지 않는다.

[공식 제출 구성의 동결 목록](replay.md#j-window-재현)에 포함된 세 파일만 분류에 사용한다. 공개 구조 적합 기록에서 처음 선택한 깊이의 적합도와 상별 제거 비용, FB 후보 선택, 실제 제출 파일 종류다. 아래에서 위쪽의 기준이 우선하며 한 시료는 한 집단에만 든다.

| 우선순위 | 정답 없이 관찰하는 조건 | 시료 수 |
|---|---|---:|
| 1 | WINDOW에서 구조를 생성한 경우 | 83 |
| 2 | 앞선 공개 후보에서 격자 보정을 썼거나 원소 누락 또는 이탈도/8,501이 1.25 초과 | 176 |
| 3 | 가장 약한 상을 제거한 적합 비용 증가량이 300 미만 | 127 |
| 4 | 같은 상 수에서 F와 FB가 서로 다른 공개 행 조합을 선택 | 139 |
| 5 | 나머지 | 1,475 |

공개 적합에서의 이탈도·상 제거 비용은 최종 구조의 잔차가 아니다. F와 FB의 행이 달라도 두 결과가 결정학적으로 동치일 수 있다. 분류에는 [기존 오류 특성 비교](weak-selection.md#fbca의-오답에서-빠진-상과-조성)에서 쓰던 상수를 그대로 썼다. 집단별 정답률을 새 시료의 교정된 정답 확률로 해석하지 않는다.

## 동결과 검증

개발용 J 경로에서 아래 첫 명령으로 시료별 분류를 메모리에서 계산하고 수와 해시만 출력한다. 두 번째 명령은 세 해시와 공식 총점, 상별 정답 수, 시료 집합이 일치할 때만 실행한다. 공식 점수 파일의 판정과 참조 목록의 **상 수**만 대조에 쓴다. 참조 구조 파일은 읽지 않는다. 각 집단의 오답 수와 실제 상 수별 예측 상 수 교차표만 집계한다.

```bash
manifest=2549012e95a37c4bd48d25882494bec80083986c2d9bcfd0a03914e0a2bec6eb
frozen=fee14ad0b1c12d5d14bfae93008ddebaabb107c484cca8168f6da7d7df0c74bf
official=590bfc469fcaadc4ace6434e62c669fec954438cb6d4ee3c7e57d0c1991f6f7c
python -m pxrd.refit.review j "$manifest"
python -m pxrd.refit.review j "$manifest" --frozen "$frozen" \
    --official "$official" --reference "$dev/reference" > review.json
```

## 관측과 예측만으로 정한 분류의 실제 오답

[집단별 결과 대조 전 고정](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/d9e6009)한 첫 세 집단은 **386건(19.30%)**이다. 전체 오답 250건 중 226건(90.40%)이 이곳에 있었다. 첫 두 집단으로 좁히면 259건(12.95%)에서 오답 189건(75.60%)을 볼 수 있다. 이는 후속 검토를 어디에 집중할지 판단하기 위한 수치다. 시료를 제외하거나 수정하지 않았고 공식 점수는 1,750/2,000건 그대로다.

| 분류 | 시료 | 오답 | 오답률 | 상 수 오판 |
|---|---:|---:|---:|---:|
| 생성 구조 사용 | 83 | 73 | 87.95% | 3 |
| 공개 구조 적합 불량·보정 | 176 | 116 | 65.91% | 33 |
| 약한 상 | 127 | 37 | 29.13% | 5 |
| F와 FB 후보 불일치 | 139 | 2 | 1.44% | 0 |
| 나머지 | 1,475 | 22 | 1.49% | 2 |
| 합계 | 2,000 | 250 | 12.50% | 43 |

생성 구조는 원래의 공개 후보로 설명하기 어려운 시료에서만 주로 사용한다. 이 집단의 높은 오답률을 구조 생성의 손해로 해석하면 선택 편향이 생긴다. 실제 같은 시료에서 J FB 대비 J WINDOW는 완전 정답을 8건 늘리고 0건을 잃었다.

## 상 수 교차표

| 실제 상 수 | 예측 1상 | 예측 2상 | 예측 3상 | 예측 4상 | 합계 |
|---|---:|---:|---:|---:|---:|
| 1 | 998 | 2 | 0 | 0 | 1,000 |
| 2 | 5 | 322 | 7 | 0 | 334 |
| 3 | 0 | 11 | 317 | 5 | 333 |
| 4 | 0 | 0 | 13 | 320 | 333 |
| 합계 | 1,003 | 335 | 337 | 325 | 2,000 |

상 수를 맞힌 경우는 1,957건(97.85%)으로, 이 중 207건은 결정구조를 모두 맞히지 못했다. 한 상 적게 고른 경우가 29건, 한 상 많게 고른 경우가 14건이다. 실제 정답 상 합계 3,999개와 제출한 3,984개의 차이도 15개다. [첫 실패 단계](nomad.md#j-window-오답의-첫-실패-단계)에서 상 수 선택으로 분류된 3건은 이 43건 중 정답 조합이 검색 후보로 남아 있던 시료만 센 것이다.

집계 JSON은 SHA-256 `db6b960afdcc5fe1503b4b6a389fa4532eace166c100ccf67b2ebe17ee0feb18`이다. [로컬 결과 비교](../pxrd/refit/report.py)에서 J WINDOW의 `--arm` 이름을 `J · WINDOW`로 정한 뒤 `--review 'J · WINDOW' jdb/review.json`을 추가하면 검토 범위에 따라 몇 건의 오답이 포함되는지 확인할 수 있다. 기기나 입력이 달라지면 비율도 달라질 수 있다.

## 같은 시료에서의 손익과 차이의 불확실성

[비교표](../pxrd/refit/report.py)에서는 두 방법이 모두 맞힌 경우, 새 정답, 기존 정답 손실, 두 방법이 모두 틀린 경우를 실제 상 수별로 구분한다. `--phase-index`는 **공식 채점 후에만** 추가한다. 공식 `target.json`의 항목별 목록 길이만 읽어 모든 방법의 상 수별 표본 수와 정답 수를 검증한다. 참조 CIF는 열지 않으며 HTML에는 시료별 정오, ID, 파일 경로를 싣지 않는다. 이 옵션 없이도 기존 비교표를 만들 수 있다.

```bash
# 새 출력 경로를 지정한다. 아래 두 방법에 --arm을 더 추가할 수 있다.
python -m pxrd.refit.report paired.html \
    --arm 'N · WINDOW' ndb/nwindow-results.json \
    --arm 'J · WINDOW' jdb/jwindow-results.json \
    --errors 'J · WINDOW' jdb/window-errors.json \
    --review 'J · WINDOW' jdb/review.json \
    --phase-index "$dev/reference/target.json"
```

[대응 재표집](../pxrd/refit/stability.py)은 1·2·3·4상 표본 크기를 1,000·334·333·333으로 유지한다. 각 집단 내에서 같은 시료에 대한 두 판정을 묶어 복원 추출한다. 한 번 추출할 때 정답 수 차이에 −1, 0, +1 중 하나가 더해진다. 관측한 비율을 확률로 두고 각 집단의 분포를 해당 표본 수만큼 합성곱한 다음 네 집단의 합을 구한다. 모든 경우의 확률을 계산할 때 0으로 채운 뒤 FFT를 사용해 난수 반복에 따른 변동을 없앴다. 이 분포의 2.5 및 97.5 백분위수를 %p로 표시한다. [작은 전수 비교](../tests/test_stability.py)와 양측 정확 McNemar 검정의 알려진 값으로 계산을 검증한다.

| 기준 → 비교 | 추가 정답 / 손실 | 순증 | 차이 | 재표집 95% 구간 | 양측 p |
|---|---:|---:|---:|---:|---:|
| A → B40 | 4 / 1 | 3 | +0.15%p | −0.05~+0.40%p | 0.375 |
| A → B80 | 4 / 0 | 4 | +0.20%p | +0.05~+0.40%p | 0.125 |
| A → D40 | 27 / 4 | 23 | +1.15%p | +0.65~+1.70%p | <0.001 |
| A → D80 | 27 / 2 | 25 | +1.25%p | +0.75~+1.80%p | <0.001 |
| A → W80 | 81 / 3 | 78 | +3.90%p | +3.05~+4.75%p | <0.001 |
| A → J WINDOW | 359 / 6 | 353 | +17.65%p | +16.05~+19.30%p | <0.001 |
| W80 → J WINDOW | 285 / 10 | 275 | +13.75%p | +12.25~+15.30%p | <0.001 |
| N WINDOW → J WINDOW | 4 / 1 | 3 | +0.15%p | −0.05~+0.40%p | 0.375 |
| J P → J WINDOW | 34 / 4 | 30 | +1.50%p | +0.90~+2.10%p | <0.001 |
| J FB → J WINDOW | 8 / 0 | 8 | +0.40%p | +0.15~+0.70%p | 0.0078 |
| J SUB → J WINDOW | 2 / 0 | 2 | +0.10%p | 0~+0.25%p | 0.5 |

| A → J WINDOW | 둘 다 정답 | 추가 정답 | 기존 정답 손실 | 둘 다 오답 |
|---|---:|---:|---:|---:|
| 1상 | 870 | 69 | 2 | 59 |
| 2상 | 224 | 77 | 3 | 30 |
| 3상 | 177 | 84 | 0 | 72 |
| 4상 | 120 | 129 | 1 | 83 |
| 전체 | 1,391 | 359 | 6 | 244 |

3·4상에서 순증 212건으로 전체 순증의 60.1%다. 대규모 검색과 정밀 적합, 상 수 판정, 생성까지 함께 바뀌었으므로 개별 기여와 분리해 해석해야 한다. 재표집은 관측하지 못한 손실을 만들어 내지 못한다. B80의 경우처럼 불일치가 4건에 그치고 모두 한 방향이면 95% 구간에 0이 없어도 양측 정확 검정은 0.125다. 이 표는 반복 비교와 방법 선택에 따른 낙관 편향을 보정하지 않는다. 비공개 본선의 예측 구간으로 사용할 수 없다.

## 가까운 후보 순서만 바꿀 때의 한계

이미 채점한 J 및 N WINDOW에서 추가로 확인하는 **사후 오답 분석**이다. [근접 후보](../pxrd/refit/choice.py)의 순서만 조절하는 TREND와 DISPERSION은 공개 구조 검색을 다시 하지 않고 상 수와 후보 수를 고정한다. 생성 구조를 쓴 시료에서도 제출물을 유지한다. 순서 변경만으로 얼마나 많은 순위 오류를 원리상 해결할 수 있는지 집계한다. 이 집계의 결과에 따라 후속 합성 비교의 기준을 바꾸거나 특정 시료를 고르지 않는다.

1. [피크와 구조의 입력 전용 특징](../scripts/nearby.sh)을 기존 원형 빈도 파일 및 F 출력으로 다시 만든다. 2,000건의 FB 선택이 하나라도 다르면 중단한다. 후보, 공개 적합, 원형 빈도 파일, FB와 WINDOW의 동결 목록을 묶어 기록한다. 모든 재정렬 방법이 공유할 수 있는 입력 전용 파일이다.
2. 재계산한 특징의 해시를 기록한 후에만 공식 점수 및 참조 CIF를 이용한 별도 진단을 수행한다. 기존 검색 후보에 정답 조합이 있고 공개 단계에서 상 수가 맞았는데도 WINDOW가 놓친 시료를 순위 오류로 센다. 기존 첫 실패 단계에서 J 34건 및 N 33건과 각각 일치해야 한다.
3. 순위 오류 중에서 생성 결정을 유지한 경우, 후보가 한 종류인 경우, 전부 서로 호환되어 다시 비교하지 않는 경우를 순서대로 제외한다. 나머지에서 FB가 마지막으로 남긴 근접 후보 중 정답이 있는 경우와 이보다 앞서 잘려 나간 경우를 구분한다. 동치 판정은 공인 조건으로 시료 안에서 일대일 대응을 검사한다. 새 답이나 실제 강도별 조정에는 이 정보를 쓰지 않는다.
4. 평가 프로세스는 집계만 출력한다. 맞는 후보를 항상 고르고 기존 정답을 하나도 잃지 않는다고 가정한 조건부 최대 개선량은 실제로 기대할 수 있는 개선량과 다르다.

```bash
# ndb 및 jdb에서 해당 태그로 실행한다.
bash "$repo/scripts/nearby.sh" j 1
```

[한계 분류 코드](../pxrd/refit/nearby_audit.py)는 미리 등록한 특징 목록과 두 공식 채점 JSON의 SHA-256을 받는다. 각 개별 제출물의 동결 파일을 먼저 확인한다. 시료별 후보 점수와 근접 후보의 지지, 제공된 정오와 상 수별 집계를 검증한 뒤 전체와 상 수별 수만 출력한다.

```bash
# ndb 또는 jdb에서 태그와 등록한 세 해시를 지정한다.
for stage in f fb window; do
    sha256sum --check --quiet "runs/$tag$stage.sha256"
done
python -W ignore -m pxrd.refit.nearby_audit "$tag" "$dev/reference" \
    --frozen "$features_sha" --fb "$fb_sha" --window "$window_sha" > nearby-audit.json
```

### J의 근접 후보 동결

기존 FB 선택을 2,000건 모두 재현했다. 한계 분류에 사용할 SHA-256을 다음과 같이 고정했다.

| 입력 | SHA-256 |
|---|---|
| 관측 특징 동결 목록 | `7103c4faa1c6bbde91640ba2e20e62588ec923e108c652dec6e6872795cb9240` |
| FB 공식 개발용 채점 | `28c2a47bf8d106868490858f4a169d56c4b8311169fec1047a30e51090da8c00` |
| WINDOW 공식 개발용 채점 | `590bfc469fcaadc4ace6434e62c669fec954438cb6d4ee3c7e57d0c1991f6f7c` |

### N의 근접 후보 동결

기존 FB 선택을 2,000건 모두 재현했다. 한계 분류에 사용할 SHA-256을 다음과 같이 고정했다.

| 입력 | SHA-256 |
|---|---|
| 관측 특징 동결 목록 | `b6bcb8cf54477afcb69b53b16fb3f9a3b344472e9385db2c0326385b972b9bf4` |
| FB 공식 개발용 채점 | `fcd9ec609f59f645a34ddb16d7104c8d3377e8d3753fbeb678769d493aca9a9a` |
| WINDOW 공식 개발용 채점 | `249fdb5ae19f956c05720b310e7455c474d9f17723d0622d88d12ddcf66a9e9b` |

### 근접 후보 재정렬만으로 해결 가능한 순위 오류

[동결 기록](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/b3f0c5c) 이후 J WINDOW의 순위 오류 34건과 N WINDOW의 순위 오류 33건이 재현됐다. 아래 표에서 재정렬 대상은 생성 구조를 쓰지 않고, 둘 이상의 근접 후보가 있으며 전부 서로 호환되지는 않는 경우다. 오른쪽 세 열은 재정렬 대상 여부를 확인하기 **전**의 순위 오류 전체를 분류한다.

| J WINDOW | 재정렬 대상 | 대상 중 오답 | 전체 순위 오류 | 후보 한 종류 | 근접 목록 밖 | 근접 목록 안에 정답 |
|---|---:|---:|---:|---:|---:|---:|
| 1상 | 23 | 8 | 10 | 3 | 0 | 7 |
| 2상 | 33 | 7 | 4 | 0 | 1 | 3 |
| 3상 | 46 | 19 | 12 | 2 | 0 | 10 |
| 4상 | 68 | 21 | 8 | 1 | 2 | 5 |
| 전체 | 170 | 55 | 34 | 6 | 3 | 25 |

J의 재정렬 대상 170건 중 기존 정답 115건도 영향을 받을 수 있다. 오답 55건 중 25건은 정답 조합이 남아 있었다. 25건을 모두 복원하고 기존 정답을 전부 지키는 경우의 한계는 1,775/2,000건(88.75%)이다. 나머지 오답 225건은 이 후보 목록과 변경 범위 안에서 순서만 바꿔서는 해결할 수 없다.

N의 재정렬 대상은 169건, 그중 오답은 54건이었다. 순위 오류 33건은 후보 한 종류 5건, 근접 목록 밖 3건, 근접 목록 안 25건이었다. 25건의 상 수별 분포는 J와 같았으며 같은 시료인지는 검사하지 않았다. 두 DB 모두 순위 오류 중 생성 결정 유지 또는 전부 상호 호환이어서 제외된 경우는 없었다. 실제 채점 결과와 조건부 한계를 구분해야 한다. 진단 JSON의 SHA-256은 J `a56356bcceb924cc5c42b2199189a453c6802fea9f3930e1dc03a50ec1cdfa11`, N `7db0890309883e85a41e5fae048990a32164ce3d9db74c60e840eba560aecf1f`다.

## J WINDOW에서 복원하지 못한 상 352개

[동결한 J의 공식 채점 후 집계](nomad.md#j-window의-개별-상-대응)에서 정답 3,999개와 제출 3,984개를 시료 안에서 일대일로 대응했다. 최대로 짝지었을 때 정답 상의 포함 여부가 모호한 경우는 없었다. **352개 중 207개(58.8%)는 J DB 부재, 145개는 J DB에 있는데도 복원하지 못한 상**이다. 오답 250건 중 195건에서 공개 구조가 부족했다는 시료 단위 첫 실패 통계와 분모가 다르다.

| 정답 상의 특성 | 정답 상 전체 | J에 부재 | 부재 중 생성으로 복원 | 부재 중 미복원 | J에 있으나 미복원 |
|---|---:|---:|---:|---:|---:|
| 원소 1~2개 | 1,377 | 77 | 8 | 69 | 63 |
| 원소 3개 | 1,865 | 131 | 0 | 131 | 67 |
| 원소 4개 | 555 | 3 | 0 | 3 | 13 |
| 원소 5개 이상 | 202 | 4 | 0 | 4 | 2 |
| 원자 1~8개 | 867 | 89 | 7 | 82 | 34 |
| 원자 9~24개 | 2,426 | 120 | 1 | 119 | 103 |
| 원자 25~48개 | 657 | 6 | 0 | 6 | 7 |
| 원자 49개 이상 | 49 | 0 | 0 | 0 | 1 |
| 입방 | 378 | 16 | 4 | 12 | 14 |
| 정방 | 451 | 46 | 2 | 44 | 10 |
| 삼방·육방 | 472 | 66 | 1 | 65 | 15 |
| 사방 | 1,055 | 40 | 1 | 39 | 39 |
| 삼사·단사 | 1,643 | 47 | 0 | 47 | 67 |
| 전체 | 3,999 | 215 | 8 | 207 | 145 |

원소 수·셀 원자 수·결정계는 각각 별도 집계다. 세 구분을 더하거나 개별 상의 조합을 추정할 수 없다. 원자 수는 정답 CIF를 읽었을 때의 값이며 대칭은 0.01 Å에서 판별했다. [계산 코드](../pxrd/refit/partial.py)가 내보낸 집계의 SHA-256은 `cd7291a13210cb1b7c1360a3ad96574fd0331fba12cb9f9bef269c21b0ac0961`이다.

부재 중 복원한 상 8개는 모두 1~2종 원소였다. 정방·삼방·육방의 복원하지 못한 부재 상은 합계 109개다. 이 관찰은 두 축 길이를 피크 위치에서 먼저 구하는 방법을 조사하는 동기가 됐다. 실제 관측에서 결정계나 상별 원소가 주어지지는 않는다. 개발용 집계를 참고했다는 한계를 남기고, 추가 탐색의 가설과 평가 기준은 별도 합성 시험 전에 고정한다.

## 개발용 반복 비교의 영향

기존 398만 DB의 처음 세 검색, A와 6개 재시도 조건, 정밀 회절선과 추가 DB 및 구조 생성 등 L 이전의 80개 공식 개발용 실행을 [해시 목록](official-scores.tsv)으로 모았다. 앞서 표에 생략한 중간 단계도 넣었다. 시료별 공식 판정이 같은 실행도 이름이 다르면 보존했다. 80개 목록은 첫 80행이며 해시는 `07cacb5c779e7b6abd6c0a8b05621a33b5203afe9ba2d35f19a4f3ecc0f8c9a6`이다.

[비교 코드](../pxrd/refit/stability.py)는 이들 사이의 순서 없는 3,160쌍을 한 집합으로 삼아 Holm 방법을 적용한다. 양측 정확 McNemar p값을 작은 순서로 정렬한 뒤 i번째 값에 3,160−i+1을 곱한다. 첫 값부터 해당 순위까지 최댓값을 구하고 1에서 자른다. 화면에서 두 방법을 뒤집어도 p값과 보정값은 같다. 빠른 검색으로 목록의 일부만 표시해도 이 집합이 바뀌지 않는다.

| J WINDOW와 비교한 방법 | 양측 p | 3,160쌍 Holm 보정 p |
|---|---:|---:|
| 기존 A | 8.53×10⁻⁹⁸ | 2.52×10⁻⁹⁴ |
| W80 | 3.84×10⁻⁷¹ | 9.93×10⁻⁶⁸ |
| N WINDOW | 0.375 | 1 |
| J SUB | 0.500 | 1 |
| K WINDOW | 1 | 1 |

A나 W80과의 격차에 비해 최근 방법 사이의 순위 차이는 불확실하다. 이 보정은 표시된 비교군 안에서만 적용된다. 반복해서 본 합성 자료와 개발용 집계가 이후 가설에 미친 영향, 평가에 포함하지 않은 실험들, 같은 공개 구조 계열을 공유하는 시료 간 의존성을 없앨 수 없다. 실험이 추가되면 화면에서 비교군 전체에 대해 보정값을 다시 계산한다. 처음 80개 실행으로 한 위 비교는 그대로 남긴다.

## 고정한 검토 기준을 다른 방법에도 적용한 결과

[검토 코드](../pxrd/refit/review.py)에 `--variant`를 더했다. 각 방법의 최종 예측과 F와 FB를 비교할 때 사용한 공개 적합 기록이 그 방법의 동결 목록에 포함되어 있는지 확인한다. 다른 예측의 동결 해시 또는 채점 결과를 대신 넣으면 집계를 거부한다. 옵션을 생략한 J WINDOW는 위 집계와 바이트 단위로 같았다.

처음 정한 다섯 집단 중 생성 구조, 공개 적합 불량·보정, 약한 상을 우선 검토 대상으로 뒀다. 채점 결과와 별도로 분류 목록을 먼저 계산한 뒤 같은 해시를 요구한다. 공식 점수를 이미 알고 시행한 사후 분석이다.

| 방법 | 우선 검토 | 포함된 오답 | 전체 오답 | 상 수 일치 | 집계 SHA-256 |
|---|---:|---:|---:|---:|---|
| J WINDOW | 386 | 226 | 250 | 1,957 | `db6b960afdcc5fe1503b4b6a389fa4532eace166c100ccf67b2ebe17ee0feb18` |
| K WINDOW | 387 | 226 | 250 | 1,953 | `12e836193c1637807684b76814f0ba6d60520700bb09847a7a43e8dcdddd0877` |
| L WINDOW | 384 | 226 | 250 | 1,957 | `79435749a2ce15b3810638aed47d0e5bc86ef21f835725966ac76165a452f04a` |
| N RECONSIDER | 392 | 226 | 251 | 1,952 | `69d566284191cede73ed6c1a1eb363f0eeaceb2fc7ef8e000277d7f9238a1dc4` |

네 경우 모두 전체 시료의 약 19~20%에서 오답 226건을 찾을 수 있었다. 각 방법이 이 집단으로 분류한 시료가 서로 같다는 뜻은 아니다. N RECONSIDER는 제출 상 수를 맞히지 못한 48건 중 20건에 생성 구조를 사용했다. J·K·L WINDOW에서는 각각 3·4·4건이다. N과 나머지는 DB 구성과 생성 절차가 모두 다르다.

```bash
# ndb에서 실행한다. manifest와 official은 공개한 예측 목록과 채점 파일의 해시를 쓴다.
python -m pxrd.refit.review n "$manifest" --variant reconsider > review-reconsider-groups.json
frozen=$(python -c 'import json; print(json.load(open("review-reconsider-groups.json"))["groups_sha256"])')
python -m pxrd.refit.review n "$manifest" --variant reconsider --frozen "$frozen" \
    --official "$official" --reference "$dev/reference" > review-reconsider.json
```

## N REINDEX의 사전 분류와 오답

[0ef3d1c](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/0ef3d1c)에서 [최종 채점](axial-index.md#n의-reindex-공식-개발용-채점) 전에 검토 집단을 정했다. 집단별 오답 수는 채점 후 집계했다. 이전 방법의 개발용 결과를 본 뒤 만든 기준이어서 완전히 새로운 입력에 대한 추정에는 한계가 있다.

| 관측 및 예측으로 정한 검토 집단 | 시료 | 오답 | 실제 상 수와 다른 예측 |
|---|---:|---:|---:|
| 생성 구조 사용 | 124 | 100 | 20 |
| 공개 후보 적합 불량·보정 | 142 | 82 | 21 |
| 약한 상 | 126 | 36 | 5 |
| 공개 후보 F와 FB 불일치 | 139 | 2 | 0 |
| 나머지 | 1,469 | 23 | 2 |
| 합계 | 2,000 | 243 | 48 |

처음 세 집단 392건(19.60%)에 오답 218건(89.71%)이 있었다. 상 수를 틀린 48건 중 46건도 이 범위에 있었다. 생성 후보를 바꾼 16건은 모두 첫 집단이다. 이 집단에서 N RECONSIDER의 108건이던 오답이 100건으로 줄었다. 분류 결과 SHA-256은 `8adaab2852b9272641a37d9cfc576387b20798abcd753e16b93c1f916b68edab`, 채점과 비교한 집계는 `9941066b23929b1cc8b950680ef01d5d1bffa19180f0d668511fc344fa03df07`이다.

| 실제 상 수 | 1상 예측 | 2상 예측 | 3상 예측 | 4상 예측 | 상 수 일치 중 구조 오답 |
|---|---:|---:|---:|---:|---:|
| 1 | 995 | 2 | 1 | 2 | 50 |
| 2 | 2 | 321 | 9 | 2 | 21 |
| 3 | 0 | 9 | 315 | 9 | 54 |
| 4 | 0 | 0 | 12 | 321 | 70 |

상 수는 1,952건(97.60%)에서 맞았다. 적게 예측한 23건, 많게 예측한 25건을 제외해도 195건에서 구조가 달랐다. 3상과 4상에서 이런 경우가 124건이다.

### 같은 시료에서 본 N REINDEX의 순증과 불확실성

위의 [대응 재표집](#같은-시료에서의-손익과-차이의-불확실성)과 동일한 방법으로 90개 동결 실행의 4,005쌍을 모두 비교했다. Holm 보정은 이 시점의 비교 수에 따른 값이다.

| 기준 | 새 정답 / 손실 | 차이 | 재표집 95% 구간 | 양측 p | Holm 보정 p |
|---|---:|---:|---:|---:|---:|
| A | 367 / 7 | +18.00%p | +16.35~+19.65%p | <0.001 | <0.001 |
| W80 | 293 / 11 | +14.10%p | +12.55~+15.65%p | <0.001 | <0.001 |
| J WINDOW | 13 / 6 | +0.35%p | −0.05~+0.80%p | 0.1671 | 1.000 |
| N WINDOW | 12 / 2 | +0.50%p | +0.15~+0.90%p | 0.0129 | 1.000 |
| N RECONSIDER | 8 / 0 | +0.40%p | +0.15~+0.70%p | 0.0078 | 1.000 |

이전 최고인 J WINDOW와 비교한 차이는 7건이고 구간은 0을 포함한다. N RECONSIDER 대비 8건 개선도 전체 비교를 고려하면 효과를 확정할 근거가 약하다. 같은 개발용 자료를 보고 연구 방법을 바꾼 영향은 보정 후에도 남는다. 표는 고정한 두 예측을 개발용 표본에서 비교한 결과다.

## X WINDOW의 검토 범위

[먼저 정한 분류](supplementary-search.md#x-개발용-채점-전-예측-동결)를 개발용 채점 결과와 대조했다. 앞선 방법과 같은 세 우선 집단의 384건(19.20%)에 오답 225건(90.00%)이 있었다. 공통 기준에도 불구하고 다른 DB에서 고른 검토 대상 시료와 구성은 달라질 수 있다.

| 분류 | 시료 | 오답 | 상 수 오류 |
|---|---:|---:|---:|
| 생성 구조 사용 | 82 | 74 | 3 |
| 공개 적합 불량·보정 | 176 | 115 | 29 |
| 약한 상 | 126 | 36 | 4 |
| F와 FB 불일치 | 153 | 2 | 0 |
| 나머지 | 1,463 | 23 | 2 |

X WINDOW는 상 수를 1,962건에서 맞혔고 실제 상 수보다 적게 예측한 29건, 많게 예측한 9건이 있었다. [N REINDEX](#n-reindex의-사전-분류와-오답)보다 상 수는 10건 더 맞혔지만 완전 정답은 7건 적었다. 집계 SHA-256은 `edd4eb56b1f76ece157c585dbfcd55f320f9c6ae9ecad775aa91e9265193ddef`이다.

## 101개 제출물의 내용과 정오 중복 검사

[J REINDEX를 채점하기 전](axial-index.md#j-reindex의-전체-이전-예측-대조)에 등록된 101개 제출물의 5,050쌍을 따로 검사했다. 해당 시점에는 시료별 정오가 78종이었다. 상 수가 같아도 시료에 제출한 CIF 바이트가 다르면 변경으로 센다. 반대로 여러 상의 순서만 다른 경우는 변경으로 세지 않는다. 이 검사는 동치 결정구조라도 바이트가 다를 수 있으므로 서로 다른 물질의 수를 나타내지 않는다.

- 완전히 같거나 한 건만 다른 예측 쌍은 0개였다. 가장 가까운 X FBV와 X SUB는 2건만 달랐다.
- [개별 등록](../pxrd/refit/lineup.py)의 이전 방법 목록에서는 일부 초기 실험이 빠져 있었다. 전체 파일을 독립 대조해도 두 건 차이 기준 미달 사례는 없었다. 이 사후 확인이 모든 초기 방법을 점수 확인 전에 미리 등록했다는 의미는 아니다.

```bash
head -n101 "$repo/docs/official-scores.tsv" > earlier.tsv
python - <<'PY'
from collections import Counter
from pathlib import Path
from pxrd.refit.prior import locations, signatures, compare

sha = "908275ec4c62c128f6c53235690cbfc833e7607782993d501a6a6221b07accef"
previous, histogram = [], Counter()
for folder in locations(Path.cwd(), Path("earlier.tsv"), sha):
    data = signatures(folder)
    assert len(data) == 2000
    histogram.update(compare(record, data)["changed"] for record in previous)
    previous.append(data)
print(len(previous), histogram.total(), histogram[0], histogram[1], histogram[2])
PY
```

## J REINDEX의 사전 분류와 오답

[예측과 분류 기준 동결](axial-index.md#j-reindex의-채점-전-예측과-검토-분류) 뒤에 [공식 개발용 결과](axial-index.md#j의-reindex-공식-개발용-채점)를 연결했다. 분류는 기존 방법에 적용한 것과 같고 각 시료는 한 번만 센다.

| 검토 집단 | 시료 | 완전 복원 실패 | 실제 상 수와 다른 예측 |
|---|---:|---:|---:|
| 생성 구조 사용 | 121 | 95 | 17 |
| 공개 후보 적합 불량·보정 | 139 | 82 | 20 |
| 약한 상 | 127 | 37 | 5 |
| 공개 후보 F와 FB 불일치 | 139 | 2 | 0 |
| 나머지 | 1,474 | 22 | 2 |
| 합계 | 2,000 | 238 | 44 |

처음 세 집단 387건(19.35%)에 오답 214건(89.92%)과 상 수 오류 42건이 있었다. 나머지 1,613건에서도 오답이 24건 있어 검토 대상만으로는 모든 실패를 찾기 어렵다. 이전 채점 결과가 분류 기준 설계에 영향을 줄 수 있으므로 새 데이터에서는 검토 범위를 다시 확인해야 한다.

| 실제 상 수 ∖ 예측 상 수 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|
| 1 | 995 | 2 | 1 | 2 |
| 2 | 2 | 322 | 8 | 2 |
| 3 | 0 | 9 | 318 | 6 |
| 4 | 0 | 0 | 12 | 321 |

동결한 분류 SHA-256은 `4d00bd5f6dae8457e2a15946aab0709b0661894d47804e329aef48bc0dc358e6`, 채점 후 분류별 집계는 `f3b57426afc2c824eeb7d667bfee11a1d7ebde9aa0a4a861506aa89484d05376`이다.

## 여러 예측을 한 번에 고정하는 절차

추가 [EDIT](pool.md)와 [VARIANTS](axial-index.md) 각각 N·J를 채점하기 전 네 예측을 한꺼번에 비교한다. 출발점은 [102개 공식 결과까지의 비교](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/10c9997)다. 이전 목록에서 결과명으로 각 예측의 경로만 찾는다. [비교 코드](../pxrd/refit/batch.py)는 정답과 채점 결과 파일을 열지 않는다. 한 시료에서 CIF가 여러 개이면 파일별 SHA-256을 정렬해 개수를 포함한 목록 전체를 비교한다. 이 방법으로 구조의 결정학적 동치를 보장하지는 않는다.

- 동결 목록과 그 안의 파일, 2,000건 전체 예측을 모두 검사한다. 비교 전후에 등록 목록과 새 예측을 다시 확인하고 검사를 통과한 경우에만 공통 채점 계획을 쓴다.
- **J EDIT, N EDIT, J VARIANTS, N VARIANTS** 순서로 검사한다. 먼저 등록한 102개 이외에, 이 순서에서 채점 대상으로 결정된 앞선 예측 모두와도 비교한다. 차이 0건이면 중복으로 생략하고 차이 1건이면 채점을 보류한다. 이 판정에는 새 방법의 점수가 들어가지 않는다.
- 공통 계획의 SHA-256과 판정을 먼저 기록한다. 이후 [등록된 부분만 채점하는 명령](../scripts/score_lineup.sh)에 같은 계획을 넘긴다. J·N에서 평가할 때는 해당 DB에 대응하는 방법만 지정한다.

[시험](../tests/test_prior.py)에서는 정답과 점수가 없는 임시 폴더에서 최초 예측과 후속 예측 간 한 시료 차이, 중복, 보류한 예측을 건너뛴 다음 항목 판정, 예측 파일의 변조를 확인했다. CPU 시험 385개가 통과했다.

### EDIT와 VARIANTS의 공동 채점 계획

[사전 순서](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/4618621)를 적용했다. 별도로 J EDIT의 2,000건을 102개 예측과 대조한 [단독 집계](../pxrd/refit/prior.py)의 최솟값도 9건이었다. 단독 집계 TSV의 SHA-256은 `ef85a04fddaf76e5f0263ac1c0cb548fb1860c971e7cbef2bac88e88ed52e18c`다. 입력과 예측에 따른 검토 집단은 [N](#n-reindex의-사전-분류와-오답)의 두 실험에서 같은 분류 해시, [J](#j-reindex의-사전-분류와-오답)의 두 실험에서 같은 분류 해시가 나왔다.

[등록 목록](official-scores.tsv)의 앞 102개 예측과 아래 순서에서 허용된 이전 예측을 [함께 대조](../pxrd/refit/batch.py)했다. 공통 계획 SHA-256은 `7995dd6b9bcdbeef967ff13505db248566dcce08a9c72c7f8f5219ba45527fd5`이다.

| 방법 | 가장 가까운 예측 | 변경한 시료 | 상 수 변경 | 처리 | 제출 동결 목록 SHA-256 |
|---|---|---:|---:|---|---|
| J EDIT | J · RECONSIDER | 9 | 0 | 채점 | `9ec0637cd8233db328d4bb3fab8dd1f211b322ff97230fd94adf5939bbed4bac` |
| N EDIT | N · RECONSIDER | 8 | 0 | 채점 | `b61da16fe17e72a8d8bb537a4d8adf9489ad6c5d547c9f032cc10a14d6e1e432` |
| J VARIANTS | J · REINDEX | 5 | 0 | 채점 | `3595c02c2928c30545bc8c8c747770179b4d321579d8821c0d4ef65029eed685` |
| N VARIANTS | N · REINDEX | 5 | 0 | 채점 | `8122b5d13f0945c9d242b342159f0f0d7bf4bf0c99059eb6c5d2e0f978dfbd9f` |

```bash
head -n102 "$repo/docs/official-scores.tsv" > edit-and-variants-earlier.tsv
python -m pxrd.refit.batch edit-and-variants-earlier.tsv \
    7f8784fead5871090ea0bc93fdd6a8b3aebc1d057fc6fa7d9fe7b3f1b0910536 \
    --candidate j EDIT 9ec0637cd8233db328d4bb3fab8dd1f211b322ff97230fd94adf5939bbed4bac \
    --candidate n EDIT b61da16fe17e72a8d8bb537a4d8adf9489ad6c5d547c9f032cc10a14d6e1e432 \
    --candidate j VARIANTS 3595c02c2928c30545bc8c8c747770179b4d321579d8821c0d4ef65029eed685 \
    --candidate n VARIANTS 8122b5d13f0945c9d242b342159f0f0d7bf4bf0c99059eb6c5d2e0f978dfbd9f > edit-and-variants-plan.json
sha256sum edit-and-variants-plan.json
```

### 네 방법의 검토 집단별 결과

[공동 계획](#edit와-variants의-공동-채점-계획)을 유지하고 검토 집단을 채점 결과와 연결했다. 같은 DB에서는 두 방법의 생성 구조 사용 여부와 상 수가 같고 이외의 공개 후보는 유지했다.

| 방법 | 생성 구조 오답 / 사용 | 공개 적합 불량·보정 오답 | 약한 상 오답 | F와 FB 불일치 오답 | 나머지 오답 | 전체 오답 | 상 수 오류 |
|---|---:|---:|---:|---:|---:|---:|---:|
| J EDIT | 103 / 121 | 82 | 37 | 2 | 22 | 246 | 44 |
| N EDIT | 106 / 124 | 82 | 36 | 2 | 23 | 249 | 48 |
| J VARIANTS | 92 / 121 | 82 | 37 | 2 | 22 | 235 | 44 |
| N VARIANTS | 97 / 124 | 82 | 36 | 2 | 23 | 240 | 48 |

J VARIANTS에서 [사전 검토 순서](#j-reindex의-사전-분류와-오답) 중 처음 세 집단 387건에 211개 오답(89.79%)이 있었다. 두 방법은 생성 구조를 쓴 시료만 바꾸므로 공개 적합 불량과 약한 상에서 남은 오답을 평가하는 데 한계가 있다.

| 분류별 사후 집계 | SHA-256 |
|---|---|
| J EDIT | `4b0dedbe3dd2789f93d4a9de17dd33148802c712c19078fffa3ff0a6a516d2a3` |
| N EDIT | `04796cb53e2c4885b9690c36becdf1126643647c91ce28348c49e5453888eac2` |
| J VARIANTS | `7a927788010988884ad60efedda96040ae065afb151c3b836a8b53659e759c45` |
| N VARIANTS | `842cd7c6696c27586872a7c7adb8798e81e71adf78b1a75a3cb4736ffaf56827` |

### X 후속 비교와 회절선별 불확실성의 검토 순서

[기존 비교 검사](../pxrd/refit/batch.py)에 106개 동결본을 고정한다. **X RECONSIDER → J MARGINAL → N MARGINAL**의 순서로 이전 전체와 먼저 채점 대상으로 지정된 새 예측을 대조한다. 각 예측의 시료별 CIF 다중집합이 최소 2건씩 달라야 한다. 중복과 1건 차이는 채점하지 않는다. [X](supplementary-search.md#x-reconsider의-추가-비교)는 X WINDOW에, [J·N](axial-index.md#marginal--회절선별-불확실성을-반영한-적합도)은 각 DB의 REINDEX에 비교한다. 각 방법의 채점 여부는 다른 방법에서 얻은 점수에 좌우되지 않는다.

### X RECONSIDER와 J·N MARGINAL의 공동 채점 계획

[사전에 정한 순서](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/0ea76de)를 적용했다. X에서 이전 WINDOW와 상 수가 달라진 시료는 14건, 상 수가 같고 CIF가 달라진 시료는 29건이다. 두 MARGINAL은 각자의 REINDEX와 모든 예측이 같아 채점하지 않는다.

[등록 목록](official-scores.tsv)의 앞 106개 예측과 아래 순서에서 허용된 이전 예측을 [함께 대조](../pxrd/refit/batch.py)했다. 공통 계획 SHA-256은 `5ba56f854addf36789c90c7ff134f0762d5794b842b2fc1e2a0735a3c7954e76`이다.

| 방법 | 가장 가까운 예측 | 변경한 시료 | 상 수 변경 | 처리 | 제출 동결 목록 SHA-256 |
|---|---|---:|---:|---|---|
| X RECONSIDER | X · WINDOW | 43 | 14 | 채점 | `ab502c1ebf827aeb180834ac437ef98e0c5dcefa4665cf6f9446c2a0799dc1c5` |
| J MARGINAL | J · REINDEX | 0 | 0 | 동일 | `a2fba6fedba2c5a0c1eec0034c49d5c0ca108048bf8d577938106cdd525b7749` |
| N MARGINAL | N · REINDEX | 0 | 0 | 동일 | `9199b5fcaa114851e18c7b8c1ad63da263dad56941e9819d571d2b2894f7fd7e` |

```bash
head -n106 "$repo/docs/official-scores.tsv" > omissions-earlier.tsv
python -m pxrd.refit.batch omissions-earlier.tsv \
    85cf4c76f5ac933ad42ec8faa94f5be4371ddec4a1c7cbfb9062d28e1b1f1d20 \
    --candidate x RECONSIDER ab502c1ebf827aeb180834ac437ef98e0c5dcefa4665cf6f9446c2a0799dc1c5 \
    --candidate j MARGINAL a2fba6fedba2c5a0c1eec0034c49d5c0ca108048bf8d577938106cdd525b7749 \
    --candidate n MARGINAL 9199b5fcaa114851e18c7b8c1ad63da263dad56941e9819d571d2b2894f7fd7e > omissions-plan.json
sha256sum omissions-plan.json
```

### ABLATION의 개발용 예측 대조

[공개 상 하나의 제거 검사](ablation.md)를 J와 N의 2,000건에 적용했다. 두 예측에서 기존 VARIANTS와 달라진 것은 각각 한 건씩이고 상 수 변경은 없었다. 사전 기준에 따라 두 방법 모두 별도 개발용 채점을 보류했다. 교체된 시료가 맞았는지 확인하지 않았으며 공식 점수 집계에는 추가하지 않는다.

[등록 목록](official-scores.tsv)의 앞 107개 예측과 아래 순서에서 허용된 이전 예측을 [함께 대조](../pxrd/refit/batch.py)했다. 공통 계획 SHA-256은 `ea3830c285ca717c3bfc94beb4e2f5d5b0eb42df324b4d2831a535c40d6dbbf3`이다.

| 방법 | 가장 가까운 예측 | 변경한 시료 | 상 수 변경 | 처리 | 제출 동결 목록 SHA-256 |
|---|---|---:|---:|---|---|
| J ABLATION | J · VARIANTS | 1 | 0 | 보류 | `5132e165d897cbec28dc6cb6d79ff360ca3c1096c6a2a0a739c1c810e33b2256` |
| N ABLATION | N · VARIANTS | 1 | 0 | 보류 | `ed8b2adcf18ab6cb9282e78f049cef2e8069eda34f5244ba2f2fe8e257f43763` |

```bash
head -n107 "$repo/docs/official-scores.tsv" > ablation-earlier.tsv
python -m pxrd.refit.batch ablation-earlier.tsv \
    428711d66947da6ace12ac944628b1b3c39df46af4ade1b7b4a9221d873905e0 \
    --candidate j ABLATION 5132e165d897cbec28dc6cb6d79ff360ca3c1096c6a2a0a739c1c810e33b2256 \
    --candidate n ABLATION ed8b2adcf18ab6cb9282e78f049cef2e8069eda34f5244ba2f2fe8e257f43763 > ablation-plan.json
sha256sum ablation-plan.json
```

### 대칭 원형·결합·두 구간 검사의 예정 순서

현재까지 개발용 채점을 마친 107개 동결 기록과 함께 [기존의 공동 대조](../pxrd/refit/batch.py)를 유지한다. 이번의 비교 순서를 사전에 **J WYCKOFF → N WYCKOFF → J COMBINED → N COMBINED → J BANDS → N BANDS**로 고정한다. [WYCKOFF](wyckoff.md), [COMBINED](combined.md), [BANDS](bands.md)에서 각각 합성 조정과 별도 점검을 모두 통과한 경우만 순서에 남긴다. 공동 대조 중에는 이전에 채점했거나 앞에서 채점 대상으로 지정된 모든 예측과 시료별 제출 CIF 다중집합이 각각 최소 두 건 달라야 한다. 한 건 차이 또는 같은 답은 보류한다.

현재 ABLATION이 두 합성 분할을 통과했지만 J와 N 모두 한 건만 달라 개발용 채점을 보류한 상태다. ABLATION은 공개 조합만 바꾸고 WYCKOFF는 생성물을 쓴 시료만 바꾼다. 따라서 두 방법만 결합했을 때, 같은 DB의 WYCKOFF가 먼저 채점 대상으로 지정된다면 해당 COMBINED는 한 건 차이로 보류될 수 있다. 이 경우에도 다른 방법의 결과를 보고 순서를 바꾸지 않는다. 이 순서를 정할 때 WYCKOFF는 출처 제외 별도 점검 중이었고 BANDS는 조정 중이었다.

### 대칭 원형·결합·두 구간 검사의 공동 채점 계획

세 방법 모두 기존 합성 분할의 조건을 만족했다. [WYCKOFF](wyckoff.md)와 [BANDS](bands.md)는 J, N에서 각각 별도로 채점한다. [COMBINED](combined.md)는 전부 같은 DB의 WYCKOFF와 하나만 달라 두 경우 모두 채점하지 않는다. 상 수 변경은 한 건도 없다. 이 순서는 채점 결과를 열기 전에 결정했다.

[등록 목록](official-scores.tsv)의 앞 107개 예측과 아래 순서에서 허용된 이전 예측을 [함께 대조](../pxrd/refit/batch.py)했다. 공통 계획 SHA-256은 `e4c33641997ec21c955b06a9a0d62c07c4ecefc7405b76992a0c894df8bbf676`이다.

| 방법 | 가장 가까운 예측 | 변경한 시료 | 상 수 변경 | 처리 | 제출 동결 목록 SHA-256 |
|---|---|---:|---:|---|---|
| J WYCKOFF | J · VARIANTS | 3 | 0 | 채점 | `6e6d3d7965b13988df2556a8e3cd73d712a8651f43fea8ecadb3b313d27a00d2` |
| N WYCKOFF | N · VARIANTS | 3 | 0 | 채점 | `93d2322395f231c2b10f2614acba3b6c4394031b40a5bcf88f1b2e2a052a79ed` |
| J COMBINED | j-WYCKOFF | 1 | 0 | 보류 | `77562d2556b058a1c5453dcf630fe283e97f0a48d76a0d1366e0198eb0ee34b2` |
| N COMBINED | n-WYCKOFF | 1 | 0 | 보류 | `2b1c51b8f246b99ca8dfe0c19195a73bd4d9fc780e4d3eed0ec70d81152304fc` |
| J BANDS | j-WYCKOFF | 7 | 0 | 채점 | `235d2882e57accd3963c4735550e1f60db8d96d94a64195232cad7568ed730dd` |
| N BANDS | n-WYCKOFF | 8 | 0 | 채점 | `f83b391358caa76b528d216e3d883583f19e0a09ca40bfae7f09c39275b515f7` |

```bash
head -n107 "$repo/docs/official-scores.tsv" > physicsnext-earlier.tsv
python -m pxrd.refit.batch physicsnext-earlier.tsv \
    428711d66947da6ace12ac944628b1b3c39df46af4ade1b7b4a9221d873905e0 \
    --candidate j WYCKOFF 6e6d3d7965b13988df2556a8e3cd73d712a8651f43fea8ecadb3b313d27a00d2 \
    --candidate n WYCKOFF 93d2322395f231c2b10f2614acba3b6c4394031b40a5bcf88f1b2e2a052a79ed \
    --candidate j COMBINED 77562d2556b058a1c5453dcf630fe283e97f0a48d76a0d1366e0198eb0ee34b2 \
    --candidate n COMBINED 2b1c51b8f246b99ca8dfe0c19195a73bd4d9fc780e4d3eed0ec70d81152304fc \
    --candidate j BANDS 235d2882e57accd3963c4735550e1f60db8d96d94a64195232cad7568ed730dd \
    --candidate n BANDS f83b391358caa76b528d216e3d883583f19e0a09ca40bfae7f09c39275b515f7 > physicsnext-plan.json
sha256sum physicsnext-plan.json
```

### 대칭 원형과 두 구간 검사 결과

[WYCKOFF](wyckoff.md)와 [BANDS](bands.md)의 각 열에서 분자는 시료 전체를 복원하지 못한 건수, 분모는 채점 전에 정한 집단의 시료 수다. J와 N에서 새로 맞힌 관측이 서로 겹친다. DB별로 집계하며 원인의 인과 분해로 사용하지 않는다.

| 집단 | J WYCKOFF | J BANDS | N WYCKOFF | N BANDS |
|---|---:|---:|---:|---:|
| 생성 상 사용 | 89/121 | 88/121 | 94/124 | 93/124 |
| 공개 적합 불량·보정 | 82/139 | 82/139 | 82/142 | 82/142 |
| 약한 상 | 37/127 | 37/127 | 36/126 | 36/126 |
| 선택 불일치 | 2/139 | 2/139 | 2/139 | 2/139 |
| 나머지 | 22/1,474 | 22/1,474 | 23/1,469 | 23/1,469 |
| 전체 오답 | 232/2,000 | 231/2,000 | 237/2,000 | 236/2,000 |

J BANDS의 경우 생성 상 사용과 공개 적합 불량·보정 두 집단을 먼저 검토하면 전체 260건(13.00%)에서 오답 170건(73.59%)을 확인한다. 상 수부터 다른 오답은 J에서 44건, N에서 48건이었다. 기존 생성물만 교체하므로 이 수는 바뀌지 않았다. [공식 개발용 표](development.md)는 COMBINED의 추정치를 포함하지 않는다.

### 추가 공개 상 교체와 적합 조건별 선택의 공동 채점 계획

[기존 BANDS의 한계](remaining.md)에서 출발한 실험이다. 각 방법의 기존 합성 조정·평가 분할에서 공개 상만 있는 조건, 한 상이 빠진 조건, 다른 출처의 상이 섞인 조건 등 여섯 기준을 모두 통과한 열 개 방법을 두 DB에 적용했다. [INCLINED](inclined.md)는 [TILT](tilt.md) 대비 기준도 따로 적용했다. 비교의 공통 기준은 같은 DB의 [BANDS](bands.md)이며 INCLINED는 TILT와도 직접 비교한다. [J ENSEMBLE과 J BANDS의 조성별 비교](chemistry-dependence.md)는 사전에 정한 대로 유지한다.

공식 개발용 정답이나 새 채점 결과를 열지 않고 최종 CIF를 기준으로 대조했다. N INCLINED에서 TILT와 다른 제안 10건 중 한 건은 보정 후 같은 CIF가 되어 변경 9건으로 집계된다. [CONTACT](contact.md)는 두 DB 모두 BANDS와 동일하여 추가 채점하지 않는다. 나머지 18개는 가장 가까운 예측과 최소 2건의 차이가 있다. 모두 상 수는 고정했다. 이 묶음의 공식 점수를 사용해 분기, 임계값 또는 조합을 다시 선택하지 않는다. J와 N은 동일한 개발용 관측을 사용하므로 두 반복을 독립적인 검증으로 해석하지 않는다.

[등록 목록](official-scores.tsv)의 앞 114개 예측과 아래 순서에서 허용된 이전 예측을 [함께 대조](../pxrd/refit/batch.py)했다. 공통 계획 SHA-256은 `1065def651ba47af6d1861f3dcb1244f8a7f988e523477529385d78a831cce28`이다.

| 방법 | 가장 가까운 예측 | 변경한 시료 | 상 수 변경 | 처리 | 제출 동결 목록 SHA-256 |
|---|---|---:|---:|---|---|
| J SYMPREC | J · BANDS | 4 | 0 | 채점 | `706ef10a2b7c6a3b86655e480e05b2c8f5847aea8f12718c39ef71acfdbaed0e` |
| N SYMPREC | N · BANDS | 4 | 0 | 채점 | `c92ee9eea9d2fc7499377061c6195fa82982020d859105dac35e1185ec9d8aa4` |
| J REPLACE | J · BANDS | 10 | 0 | 채점 | `8d9bfc27b43df3d85f282c88b3ebbbab17611e7a5ccc548feb6bfdbc5a6fe91c` |
| N REPLACE | N · BANDS | 10 | 0 | 채점 | `7d7d97c626a5609d9616d03c3dd28583272ad50ec04515ce396fb3b2602bec8c` |
| J TILT | J · BANDS | 15 | 0 | 채점 | `af76e3078a5cc5e6ec905544d81d8978ec76f804487c0693d88b5fce977126dd` |
| N TILT | N · BANDS | 13 | 0 | 채점 | `8944598af13131a43ecd3c1120d59808f9c888ac2578d59ee2971713fff8cfa5` |
| J ENSEMBLE | j-TILT | 9 | 0 | 채점 | `df0f7b373093950c396a393367d98e78d688a728196a961d9f29a6b06474fd1b` |
| N ENSEMBLE | n-TILT | 9 | 0 | 채점 | `e8186614aa50ae25d304d5ce06f69b99de653abaaeedb0aa4eb3c942a242342b` |
| J FINE | J · BANDS | 9 | 0 | 채점 | `086bda6435e7893e92bb33313f9b4b675dd345481c49af619428b8e94fe546a1` |
| N FINE | N · BANDS | 9 | 0 | 채점 | `be62bbb415839705811146648bffc8c9b66e307df3e431c63b4d021eefe34fb4` |
| J INCLINED | j-TILT | 10 | 0 | 채점 | `1bf6d76d4292b87736ca9e3baaba47585fc2645bb1c363c557ee1c7934e3409b` |
| N INCLINED | n-TILT | 9 | 0 | 채점 | `71b83ea1f0d830560503296d03ac324f1a2559ec97597c285c71ef02a2a3d78a` |
| J CONTACT | J · BANDS | 0 | 0 | 동일 | `f565ebc6693a29b5adb39d3ce1e0b9099258f0a32b3335281de1d4ac574d86d3` |
| N CONTACT | N · BANDS | 0 | 0 | 동일 | `d8259131309ff72791054796926e493ea5cc99bca7f8534b09fd1b1bc3cc2ba3` |
| J BRANCHES | j-ENSEMBLE | 9 | 0 | 채점 | `582eae370dcc5131855ac48ea3e7bfbc5db847556178f5d4d12a1bd7c92547a3` |
| N BRANCHES | n-ENSEMBLE | 9 | 0 | 채점 | `f501df06a74a9e293d8a5ef0a6a8c328ebb77e55ae223326dcec03714ba4cce5` |
| J EXCESS | J · BANDS | 2 | 0 | 채점 | `c9d59ef3d21776718c66ec4ff477e79efd9d4cde3ff84d73d180847ede0f5cc6` |
| N EXCESS | N · BANDS | 2 | 0 | 채점 | `baa5ec5ef37fffcd8c24847d81bc30ac14d232a59f4d3e0ddadad74ba01d996a` |
| J ROUTED | j-BRANCHES | 4 | 0 | 채점 | `6667b1a5820f7f25b51cbdf895d165a0de6694c694c129949def1104ccfc9567` |
| N ROUTED | n-BRANCHES | 4 | 0 | 채점 | `1f8861b61c7de332baf7f05b96bc6585fbe16bceb3ebcaa88038329d5d9d5d10` |

```bash
head -n114 "$repo/docs/official-scores.tsv" > physicalmore-earlier.tsv
python -m pxrd.refit.batch physicalmore-earlier.tsv \
    f71b68d6ec3563bdeb9d00e2b9f1f9de025b4f914d8a4299ce58214845cf3a18 \
    --candidate j SYMPREC 706ef10a2b7c6a3b86655e480e05b2c8f5847aea8f12718c39ef71acfdbaed0e \
    --candidate n SYMPREC c92ee9eea9d2fc7499377061c6195fa82982020d859105dac35e1185ec9d8aa4 \
    --candidate j REPLACE 8d9bfc27b43df3d85f282c88b3ebbbab17611e7a5ccc548feb6bfdbc5a6fe91c \
    --candidate n REPLACE 7d7d97c626a5609d9616d03c3dd28583272ad50ec04515ce396fb3b2602bec8c \
    --candidate j TILT af76e3078a5cc5e6ec905544d81d8978ec76f804487c0693d88b5fce977126dd \
    --candidate n TILT 8944598af13131a43ecd3c1120d59808f9c888ac2578d59ee2971713fff8cfa5 \
    --candidate j ENSEMBLE df0f7b373093950c396a393367d98e78d688a728196a961d9f29a6b06474fd1b \
    --candidate n ENSEMBLE e8186614aa50ae25d304d5ce06f69b99de653abaaeedb0aa4eb3c942a242342b \
    --candidate j FINE 086bda6435e7893e92bb33313f9b4b675dd345481c49af619428b8e94fe546a1 \
    --candidate n FINE be62bbb415839705811146648bffc8c9b66e307df3e431c63b4d021eefe34fb4 \
    --candidate j INCLINED 1bf6d76d4292b87736ca9e3baaba47585fc2645bb1c363c557ee1c7934e3409b \
    --candidate n INCLINED 71b83ea1f0d830560503296d03ac324f1a2559ec97597c285c71ef02a2a3d78a \
    --candidate j CONTACT f565ebc6693a29b5adb39d3ce1e0b9099258f0a32b3335281de1d4ac574d86d3 \
    --candidate n CONTACT d8259131309ff72791054796926e493ea5cc99bca7f8534b09fd1b1bc3cc2ba3 \
    --candidate j BRANCHES 582eae370dcc5131855ac48ea3e7bfbc5db847556178f5d4d12a1bd7c92547a3 \
    --candidate n BRANCHES f501df06a74a9e293d8a5ef0a6a8c328ebb77e55ae223326dcec03714ba4cce5 \
    --candidate j EXCESS c9d59ef3d21776718c66ec4ff477e79efd9d4cde3ff84d73d180847ede0f5cc6 \
    --candidate n EXCESS baa5ec5ef37fffcd8c24847d81bc30ac14d232a59f4d3e0ddadad74ba01d996a \
    --candidate j ROUTED 6667b1a5820f7f25b51cbdf895d165a0de6694c694c129949def1104ccfc9567 \
    --candidate n ROUTED 1f8861b61c7de332baf7f05b96bc6585fbe16bceb3ebcaa88038329d5d9d5d10 > physicalmore-plan.json
sha256sum physicalmore-plan.json
```
