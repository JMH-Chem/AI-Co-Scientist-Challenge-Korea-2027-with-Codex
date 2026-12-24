# NOMAD의 AFLOW와 새 공개 구조 DB

[4,294,225개 구조에서 진행한 후속 실험](extension.md) · [고정한 추가 순서](public-search.md#새-출처의-고정-범위) · [실험 재현](replay.md)

## 공개 격자의 검색

2026-12-25 KST. [NOMAD](https://nomad-lab.eu/)에서 `external_db=AFLOW`, 공개 자료, `entry_id` 오름차순으로 [메타데이터](../pxrd/expand/nomad.py)를 모두 읽었다. AFLOW의 한 계산 폴더에 여러 이완 단계와 전자 구조 계산이 포함될 수 있다. 계산 기록 수를 고유 결정 수로 해석하지 않는다.

| 구분 | 건수 |
|---|---:|
| 1,358페이지의 전체 계산 기록 | 6,788,692 |
| 2차 이완 이외의 기록 | 3,659,294 |
| 2차 이완 기록 | 3,129,398 |
| 격자 또는 원소 정보 미비 | 370 |
| 입력 원소 조건 불일치 | 1,446,082 |
| 격자만으로 선별한 후보 | 1,682,946 |
| 관측과 격자 비교 쌍 | 14,061,704 |

100페이지 단위로 나누고 마지막 묶음은 58페이지로 했다. 각 페이지의 키를 정렬해 orjson으로 직렬화하고 묶음별로 해시했다. 14개 해시의 32바이트 원값을 순서대로 결합한 SHA-256은 `9723851d2ef9a73e5c4e0ad31c22ce25e771a4e176c9a3231970a29929a89120`이다. 페이지 순서와 전체 행 수를 검증했다.

[앞서 고정한 규칙](refit.md#후속-공개-db-검색의-고정-조건)을 적용했다. 4,294,225개 DB의 P가 추정한 계수와 입력으로부터 483건에서 최대 160개, 나머지 1,517건에서 최대 10개를 유지했다. 시료별 한도 합은 92,450개다. 묶음 전체를 합친 뒤 선택한 공개 ID의 중복을 제거하면 77,198개였다. [공개 ID 집합](../pxrd/lattice/acquire.py)의 SHA-256은 `68f9ce452a2decbf039b6348593c97dd1dbb1526749f788416ce1a366ee23b7a`다. 미리 받은 52,907개를 대조하고 24,291개를 추가 요청했다. 검색 시료의 이름과 원소, 관측 신호, 개발용 참조는 원격 요청에 사용하지 않는다.

## 비교 순서

- N은 이 2차 이완 좌표와 Alexandria PBEsol·SCAN, Materials Project 2026-09-28의 BY-C 자료를 4,294,225개 DB 뒤에 순서대로 추가한다. H는 N에 과거 OQMD, JARVIS-DFT 2025, COD를 차례로 추가한다. 이전 단계의 ID를 유지한다.
- P를 고정하고 DB만 바꾼 비교를 먼저 한다. 상 수·격자에 대한 Q, RQ, M, RM을 분리한다. 약한 상 F와 입방정계 C, 결합 FC, 두 축을 더한 FCA를 비교한다. 생성한 익명 구조의 재확인 FCAT와 좌표 보정 FCAV는 보조 비교로 둔다. 완전히 같은 제출물은 한 번만 채점하고, 한 건만 달라지는 변형의 단독 채점은 생략한다.
- 후보 보존, 추가 자료별 동치 구조의 존재 및 공식 오답은 제출물을 동결한 뒤 평가한다. 데이터베이스에 존재한다는 사실과 입력에서 올바르게 찾아내는 비율을 구분한다. 사후 통계에서 확인한 정답 조합을 예측에 사용하지 않는다.

## 계산 단계별 점검

[계산 폴더 비교](../pxrd/lattice/stages.py)에서 메타데이터와 원소 조건이 맞는 1,587,851개 폴더를 찾았다. 이 중 1,587,834개에 2차 이완 기록이 있었다. 같은 폴더의 같은 단계가 여러 번 기록돼 있어도 수거 시점에는 서로 다른 공개 ID를 유지하고 최종 좌표로 중복을 확인한다.

| 계산 단계 | 원소와 격자 조건에 맞는 기록 | 같은 단계의 반복 기록 |
|---|---:|---:|
| 2차 이완 | 1,682,946 | 95,112 |
| 1차 이완 | 1,682,927 | 95,102 |
| 정적 계산 | 150,501 | 1,178 |
| 밴드 | 150,503 | 1,177 |

조건을 만족하는 2차 이완이 없는 폴더에서 정적 계산, 밴드, 1차 이완 순으로 한 개씩 따로 골랐다. 정적 계산 6개와 1차 이완 11개다. 목록의 SHA-256은 `e30e6ba297fb1170d68b1c3d4eee89795262b4f83f3a8c76c94f5f80e02912dc`다. 이 목록은 N과 H에서 제외한다.

## 공개 좌표를 더 찾기 위한 강도 추정

[원형과 조성 파싱](../pxrd/lattice/transfer.py)과 [좌표 전이](../pxrd/lattice/surrogate.py)는 공개 기록의 다운로드 우선순위 실험이다. 각 구조의 격자와 원소는 NOMAD 메타데이터를 사용한다. AFLOW 원형 이름, 자리 순열 및 알파벳순 원소별 원자 수가 같고 정규화 격자가 가까운 공개 구조에서 분율 좌표를 가져온다. 공간군이 같은 구조가 있다면 그중에서 찾는다. 추정 구조를 채점용 CIF 또는 정식 구조 DB에 넣지 않는다.

- 먼저 수집한 1,000페이지에서 선택한 공개 ID 46,910개를 대상으로 한다. SHA-256은 `3e3d6ed66c31ead0552d479e76dfb75abd08f01bbd66a158401260fede5c70f0`다. 원자 수, 종과 격자 계량이 기록과 일치하는 구조만 사용한다.
- 원소 조합을 SHA-256으로 5분할하고 2~4번을 좌표 제공용, 1번을 조정용, 0번을 점검용으로 정한다. 같은 원소 조합의 다른 계산 단계가 좌표 제공용과 평가용으로 나뉘지 않는다.
- 공개 원좌표와 추정 좌표에서 각각 폭 0.08도의 Cu 이중선 회절 곡선을 계산하고 코사인 유사도를 비교한다. 별도 점검 전체에서 80% 이상이 유사도 0.90에 도달하면 추가 좌표 검색에 사용한다. 선택된 공개 후보에서의 근사 성능이며 개발용 지표와 직접 비교할 수 없다.

```bash
python -m pxrd.lattice.stages nomad/meta nomad/alternatives.json
python -m pxrd.lattice.transfer nomad/meta nomad/transfer.npy nomad/p[01][0-9]00
for part in tune test; do
    python -m pxrd.lattice.surrogate nomad/transfer.npy nomad/coords \
        afdb/af1.jsonl afdb/af1-pred.jsonl "$part" nomad/p[01][0-9]00 \
        --expected 3e3d6ed66c31ead0552d479e76dfb75abd08f01bbd66a158401260fede5c70f0
done
```

### 첫 강도 추정의 결과

파일의 묶음 시작 번호 0900은 900~999페이지를 포함한다. 처음 900페이지만 지정한 실행은 보관된 ID와 맞지 않아 결과 계산 전에 중단했다. 1,000페이지로 바로잡고 위의 사전 고정 해시와 일치를 검사했다.

메타데이터 1,682,946건에서 16,006개의 원형 표기를 구분했다. 단원소 계열 3,006건, 이원 372,816건, 삼원 1,267,678건, 사원 39,446건이다. 첫 공개 ID 중 95건에 OPTIMADE 자료가 없어 제외했고 46,815건 중 좌표 제공용은 28,146건이다. 표의 분모는 원형 매칭 실패를 포함한다.

| 원소 조합 분할 | 전체 | 좌표 전이 가능 | 유사도 ≥0.90 | 유사도 ≥0.99 | 전이 가능 시 중앙값 |
|---|---:|---:|---:|---:|---:|
| 조정 | 8,851 | 8,437 | 6,634 | 4,691 | 0.99475 |
| 별도 점검 | 9,818 | 9,394 | 7,509 | 5,490 | 0.99643 |

점검에서 76.48%가 유사도 0.90에 도달해 [사전 기준](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/9dcefde) 80%에 미달했다. 이 단일 원형 강도 추정으로 추가 다운로드를 결정하지 않는다. 사원 계열은 25건 모두 통과했지만 표본이 작고 삼원 계열은 3,176건 중 2,303건만 통과했다. N의 77,198개 선정에는 영향이 없다.

## 기존 AFLOW와 공개 격자의 대조 조건

[공개 기록 연결](../pxrd/lattice/link.py)에서 CFID-AFLOW-1과 CFID-AFLOW-2의 대표 595,225개를 사용했다. 원소별 원자 수가 같을 때 원래 셀의 세 길이의 자연로그와 세 각도의 코사인 차이를 비교했다. 여섯 값의 최대 절댓값이 10⁻⁸ 미만이면 NOMAD 351,957건이 CFID의 312,377개 대표에 연결된다. 10⁻⁶에서는 361,143건이 312,402개 대표에 연결된다. 원자 배치를 판정하는 용도로 사용하지 않는다.

### 다음 강도 추정의 검증 조건

[첫 추정](#첫-강도-추정의-결과)이 기준에 미달해 좌표 제공 구조의 수와 전이 방법을 바꾼다. 위에서 정한 10⁻⁸의 엄격한 연결만 사용한다. 같은 공개 ID에 실제 NOMAD 원좌표가 있으면 이를 우선한다.

- [공개 기록의 좌표 정렬](../pxrd/lattice/analogs.py)에서 처음 46,910개 ID 중 두 자료가 모두 있는 경우에 코사인 유사도 0.99 이상 비율부터 확인한다. 99%에 미달하면 CFID 연결을 제공용 자료로 채택하지 않는다.
- 첫 조정용 8,851건으로 추정 방법을 비교한다. 공개 자료에서 같은 원소 조합의 좌표는 제공용에서 제외한다. 기존 정규화 격자, 공유 반지름과 절대 격자 크기도 반영한 거리의 두 경우에 최근접 한 개, 근접 3개 평균, 7개 평균 순으로 검토한다. 강도를 평균할 때 각 곡선을 먼저 단위 노름으로 정규화한다. 유사도 0.90 이상 건수가 가장 많은 방법을 한 가지 고른다. 동점이면 위의 거리 순서, 이어서 개수가 작은 순서로 정한다.
- 독립 점검 자료는 첫 46,815개 유효 공개 구조와 원소 조합이 전혀 겹치지 않는 N 후보로 교체한다. 77,198개 중 2,136개 ID, 1,659종 원소 집합이다. 원좌표를 확인할 수 있는 전체가 분모다. 제공용은 첫 유효 공개 구조 및 점검 원소 조합을 제외한 CFID 연결이다. 점검에서 유사도 0.90 이상이 80%에 도달해야만 이 방법을 추가 다운로드 순위에 사용한다. 이 실험에서도 대회 정답 및 시료별 채점 결과를 쓰지 않는다.

```bash
# 4,294,225개 AFLOW 확장 DB
python -m pxrd.lattice.link ../nomad/transfer.npy ../nomad/linked.npz
python -m pxrd.lattice.analogs ../nomad/transfer.npy ../nomad/linked.npz ../nomad/coords \
    af1.jsonl af1-pred.jsonl ../nomad/sitebank ../nomad/p[01][0-9]00 \
    --expected 3e3d6ed66c31ead0552d479e76dfb75abd08f01bbd66a158401260fede5c70f0
```

### 공개 구조 평균의 조정 결과

기존 CFID의 연결 좌표와 실제 NOMAD 좌표가 함께 있는 27,832쌍 모두에서 두 자료의 계산 회절 곡선 유사도가 0.9999 이상이었다. 격자와 조성을 엄격히 제한한 이 표본에서의 대조다. 원자 좌표나 결정구조의 완전한 동치를 증명하는 검사는 아니다.

[공개 자료 평균](../pxrd/lattice/ensemble.py)은 조정·점검 원소 조합을 뺀 224,058개 기록의 분율 좌표를 사용했다. 같은 원형과 조성 비율에서 공간군이 같은 좌표를 우선한다. 원소 공유 반지름을 사용한 경우에는 상대 격자 거리의 성분에 평균 로그 길이의 0.2배, 원소별 로그 반지름의 0.1배도 포함했다. 목표 8,851건 중 8,621건에서 전이 가능한 좌표가 있었다.

| 거리 | 최대 개수 | 유사도 ≥0.90 | 유사도 ≥0.99 |
|---|---:|---:|---:|
| 상대 격자 | 1 | 6,983 | 5,065 |
| 상대 격자 | 3 | 7,303 | 4,899 |
| 상대 격자 | 7 | 7,435 | 4,744 |
| 반지름 포함 | 1 | 7,497 | 5,694 |
| **반지름 포함** | **3** | **7,639** | **5,494** |
| 반지름 포함 | 7 | 7,628 | 5,225 |

[사전 조건](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/1cf6e96)에 따라 7,639/8,851인 `radii-3`을 선택한다. 같은 방법이 유사도 0.99로 평가해도 가장 우수한 것은 아니다. 조정 요약 SHA-256은 `5b2df308d10543d108490134ea60b776e16a9254be24c1acd4efb15ae78ab532`다.

```bash
python -m pxrd.lattice.ensemble nomad/transfer.npy nomad/sitebank tune nomad/sitebank/tune.json
# N 원좌표 수집이 끝난 후 실행한다.
python -m pxrd.lattice.ensemble nomad/transfer.npy nomad/sitebank test nomad/sitebank/test.json \
    --selection nomad/sitebank/tune.json --cache nomad/coords \
    --profiles afdb/af1.jsonl afdb/af1-pred.jsonl --folders nomad/p[01][0-9]00 \
    --expected 68f9ce452a2decbf039b6348593c97dd1dbb1526749f788416ce1a366ee23b7a
```

## 두 번째 수집의 사전 조건

첫 N에서 선택한 77,198개와 기존 공개 구조에 연결된 351,957개를 빼면 다시 검토할 수 있는 공개 격자 기록은 1,299,431개다. 두 제외 집합은 서로 겹친다. 새 검색의 최종 결정은 공개 N에서 추정한 회절 강도와 입력으로 한다. 정답이나 공식 채점 결과를 읽는 경로와 분리했다.

1. [별도 자료 두 종류](../pxrd/lattice/remainder.py)를 확인한다. 먼저 앞에서 고정한 17개 대체 단계에서 해당 계산 단계인지 검사한다. 또 N에서 OPTIMADE 좌표를 읽지 못한 공개 ID에 한해 같은 2차 이완의 `structure_original`을 조회한다. 후자의 단위는 SI로 읽고 원자 수와 격자 계량을 기존 메타데이터와 대조한다. N과 H에 소급해 더하지 않는다.
2. [두 번째 검색](../pxrd/lattice/second.py)은 N의 F에서 구한 피크 모양과 상별 세기를 사용한다. 관측 원본과 적합한 상들의 신호 97%를 뺀 잔차에 기존의 합성 학습 격자 점수 모형을 각각 적용한다. 두 순위에서 한 번씩 번갈아 중복 없이 선택한다. 검색 조건의 작동 확인은 약한 상 합성 조정 앞 80건에서 진행했다. 총 660개를 골랐으며 앞의 제외 집합에 속한 것은 없었다.
3. 공개 강도 추정의 별도 점검을 통과한 경우에만 [구조 좌표가 없는 별도 회절선 색인](../pxrd/lattice/proxies.py)을 만든다. 선택한 세 근접 좌표에서 계산한 정규화 곡선의 평균을 근사하기 위해 단위 노름 기준 세기를 각각 계산하고 0.02도 격자에 모아 다시 정규화한다. 적합한 전체 또는 약한 상 한 개씩을 뺀 뒤의 잔차와 원래 신호를 가중 투영한다. 주어진 원소 전체를 만족하는 후보 순위와 일반 순위에서 교대로 골라 격자 후보와 합친다.
4. N의 F에서 기존 약한 상 재탐색 조건에 들거나 재적합 이탈도가 8,501×1.09를 넘으면 넓게 탐색한다. 강도 검증을 통과하면 넓은 경우 격자 6개와 강도 26개, 좁은 경우 1개와 3개로 한정한다. 검증에 미달하면 격자만 각각 12개와 2개를 선택한다. 공개 ID 중복을 제거하고 전체 목록을 해시한 후에만 다운로드한다. 이 과정의 추정 회절선은 최종 적합이나 제출용 CIF에 사용하지 않는다.
5. 후속 DB는 H에 실제로 확보한 대체 단계, 원좌표 복구, 두 번째 검색 결과를 차례로 추가한다. 기존 공개 구조와 같은 중복 검사를 적용한다. H와 같은 모델의 P 및 최종 방법을 비교하고, 한 건만 바뀐 제출물의 개별 채점은 생략한다.

```bash
# N으로 처음 고른 확정 좌표를 staging/nomad_final.db에 보관한 위치
python -m pxrd.lattice.remainder stages nomad/stages
python -m pxrd.lattice.remainder original nomad/original --metadata nomad/transfer.npy \
    --profiles afdb/af1.jsonl afdb/af1-pred.jsonl --folders nomad/p[01][0-9]00 \
    --expected 68f9ce452a2decbf039b6348593c97dd1dbb1526749f788416ce1a366ee23b7a
python -m pxrd.expand.precompute --workers 1 nomad_stages
if test -s staging/nomad_original.db; then python -m pxrd.expand.precompute --workers 1 nomad_original; fi
# 강도 점검 통과 시에만 bank를 실행한다.
bash "$repo/scripts/nomad_second.sh" bank 2
# N의 F 예측을 동결한 뒤
bash "$repo/scripts/nomad_second.sh" rank 2
bash "$repo/scripts/nomad_second.sh" fetch 1 "$registered_sha256"
```

## N에 사용할 원좌표와 강도 추정의 별도 점검

[사전 수집 조건](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/13bbaec)에 해당한 77,198개 공개 ID의 2차 이완 자료를 모두 조회했다. 추가 24,291건에는 약 60분이 걸렸다. 77,047개에서 OPTIMADE 좌표를 읽어 정규화하고 151개를 제외했다. 공개 ID, 원자 번호, 분율 좌표, 셀의 순서로 결합한 좌표 SHA-256은 `e1699c2a83e251e9663e611e316d6bc63ad71309ecefe94b8ed13bfe9a82beae`다. 중복 대표를 합치기 전의 수다. 별도 수집한 대체 계산 단계 17개 전부에서도 좌표를 읽었고 SHA-256은 `7f2d50a0de42f94e09204267473bac2023f5636ef496b1dec442a429e8dcb02b`다.

원소 조합을 따로 둔 2,136개 모두에서 공개 좌표가 유효했다. 제공용 자료는 360,340건이다. 조정에서 선정한 `radii-3`은 2,101개에서 원형 전이가 가능했고 1,837개에서 회절 곡선 코사인 유사도 0.90 이상을 얻었다. 비율은 **86.00%**로 사전 요구 80%를 넘었다. 0.99 이상은 1,231개(57.63%)였다. 이원 51/60, 삼원 1,717/2,007, 사원 68/68, 단원소 1/1이 0.90을 통과했다. 이 수치는 공개 구조 사이의 회절 곡선 근사 성능이다. 실제 개발용 구조 복원율과 지표·분모가 모두 다르다.

별도 점검 결과의 SHA-256은 `29c5af0c6596220f577777eed7874a44f1b81e640767dfd8a16ae804cd17c0ef`다. [사전 조건](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/a4dea93)에 따라 두 번째 자료 선정에만 이 근사 회절선을 쓴다.

### 재현용 파일

기존 3,983,209개 구조의 보존 파일에 이어 [재현 명령](replay.md)의 `extended`와 `research` 조합으로 N 및 H의 공개 추가분과 합성 훈련 자료를 묶었다. `additions.sha256`은 허용한 파일 31개를 담는다. SHA-256은 `58d81cb77986e2b4cbadcb11f08c486a296cfcc7dff31d8938d3f4a02049548f`, `pxrd-db-extensions.tar.zst`의 SHA-256은 `742ac615b61c512ec4a2cef5b7553bf0ad774e2a330e3cc2a01d0cdf8144f2ee`다. 압축을 다시 읽어 모든 파일을 검증했다. 공개 자료의 인용 및 이용 조건은 각 출처를 따른다. 저장소에는 실행 자료를 올리지 않는다.

확장 실험용 CFID-AFLOW-1의 연속 색인은 변경 전 해시를 확인하고, 기존 DB의 앞 2,880,962,928바이트를 공유한 뒤 새 회절선 115,532,364바이트를 이어 읽도록 전환했다. 전체 SHA-256은 `67148fd47fdf3d6b494f9d5977de8476a2683cf980327431b66e10a2d7b9c21c`로 같았다. 연속 원본 색인과 기존 대표 행은 그대로 남는다.

## 공개 자료의 누락 필드와 원본 계산 파일

N에서 제외한 공개 ID 151개의 SHA-256은 `3034baefe33bdd0b0025f8bffce10438c891669505a49bc8eb46e1fabff0b0af`다. 단원소 LIB1 폴더가 142개이고 LIB2 폴더가 9개였다. NOMAD의 검색 색인에 격자가 있어도 보관 자료의 `structure_original`이 비어 있을 수 있다. 같은 공개 ID를 조회했으나 151개 모두 좌표가 없어 최초 복구를 중단했다. 해당 경로에서 읽은 구조는 0개다. 대체 후보나 추정 좌표를 그 자리에 채워 넣지 않는다.

한 건의 원본 `vasprun.xml.relax2`에서 원자 순서와 마지막 구조를 읽어 공개 격자 및 조성과의 일치를 확인했다. [추가 복구 방법](../pxrd/lattice/finalpos.py)은 위 151개 공개 ID로 제한한다. 2차 이완의 `finalpos`가 유일해야 한다. 모든 좌표, 원자별 원소 수와 격자 계량을 검사해 통과한 계산 구조만 J의 두 번째 추가분인 `nomad_xml`로 사용한다. N과 H에는 넣지 않는다.

```bash
python -m pxrd.lattice.finalpos nomad/original nomad/xml nomad/transfer.npy --fetch
python -m pxrd.lattice.finalpos nomad/original nomad/xml nomad/transfer.npy
python -m pxrd.expand.precompute --workers 1 nomad_xml
```

## N 병합 검증

기존 4,294,225개 대표에 303,607개를 추가해 구조 **4,597,832개**, 별칭 597,746개, 원소 집합 127,285개, 회절선 533,548,615개를 얻었다. 원소 조건을 통과한 레코드와 대표로 새로 등록한 구조를 구분했다.

| 추가 자료 | 입력에 사용 가능한 레코드 | 기존 서명과 중복 | 신규 대표 |
|---|---:|---:|---:|
| NOMAD AFLOW | 77,047 | 49,403 | 27,644 |
| Alexandria PBEsol | 240,029 | 32 | 239,997 |
| Alexandria SCAN | 240,029 | 239,409 | 620 |
| Materials Project 2026-09-28 BY-C | 104,259 | 68,913 | 35,346 |

DB SHA-256은 `3e845e62821879c7da178693f342b4c9b560cfa68284a9b56bbb6ec495c6282f`, 전체 회절선의 SHA-256은 `b7a92838848175919bae1b185d869a17f1418ac3cc7dbbe4f7c7a184e0e671b6`이다. [무결성 검사](../pxrd/expand/integrity.py)를 원래 3,983,209개와 AFLOW-1을 더한 4,294,225개 양쪽에 적용해 기존 대표 행 및 별칭, 회절선과 원소 순서를 확인했다.

후속 수집에서 남은 1,299,431개 중 1,283,362개에 대한 근사 회절선 52,912,342개를 계산했다. [별도 색인](../pxrd/lattice/proxies.py)의 SHA-256은 `57527f883b1db21fdf340ee979fa429aa21363dbee6ac8a824e23078175f0b11`이다. 이 숫자는 N의 구조 수나 회절선 수에 포함하지 않는다.

```bash
# 최초 작업 경로의 예시
bash "$repo/scripts/replay_bank.sh" . . ndb n share
python -m pxrd.expand.integrity ndb --base afdb
(
  cd ndb
  bash "$repo/scripts/replay_predict.sh" .. ../pxrd-challenge/inputs n fcav 3
  bash "$repo/scripts/balance_predict.sh" n ../precision/frequency.json 3
)
```

## 누락한 151개 원좌표의 복구 결과

[고정한 151개 ID](#공개-자료의-누락-필드와-원본-계산-파일)의 2차 이완 원본 XML에서 151개 모두 마지막 구조를 읽었다. 각 구조가 기존의 원소별 원자 수 및 격자 계량 조건을 통과했다. 다운로드와 파싱, 회절선 계산에 13분 14초가 걸렸다. 중복을 합치기 전 회절선은 2,319개다. 원본 파일은 공개 ID마다 그 ID와 파일 내용의 SHA-256 바이트를 차례로 연결해 검증한다.

| 확인 대상 | SHA-256 |
|---|---|
| 공개 ID와 원본 해시의 결합 | `3e0e1d58180b6d29376beda04a6a1481b7cb6d70d92a11a41fb8fb8d7a9836a1` |
| 공개 ID와 원자 번호·분율 좌표·격자의 결합 | `70b8a75eb231f605433e2c6cd935850a4779ff3baf6f6113acd4e2a2bbd7d436` |

J에만 후보로 추가한다. 151개가 모두 고유한 새 대표이거나 해당하는 개발용 정답이 존재한다고 가정하지 않는다.

## N의 관측 신호 적합도 점검

참조를 쓰기 전에 각 시료의 P 적합 네 깊이에서 가장 작은 이탈도를 확인했다. 11,000을 넘는 경우가 AFLOW-1 추가 시 258건에서 N의 218건으로 줄었다. 22,000을 넘는 경우는 151건에서 124건으로 감소했다. 실제 채택한 상 수와는 다를 수 있고, 과도한 상 추가로 신호 오차만 작아질 수도 있다. 정확도 비교에는 아래의 별도 동결 및 공식 채점을 사용한다.

## 두 번째 수집 목록 동결

[사전에 지정한 선택법](#두-번째-수집의-사전-조건)을 N의 F 예측에 적용했다. 입력 2,000건과 F의 적합·예측 목록이 대응하는지 확인하고 F 동결 목록 SHA-256 `015899cedf4b55d623c08d9617d81db4827cd9b41c9ce42c509fb3723e2d4c95`를 검증했다. 공식 채점 및 참조 대조 전에 검색 목록을 정했다.

| 항목 | 건수 |
|---|---:|
| 넓은 탐색 / 좁은 탐색 | 780 / 1,220 |
| 제외 후 후보가 하나 이상인 시료 | 1,979 |
| 격자에 의한 선택 | 5,852 |
| 강도 추정에 의한 추가 선택 | 23,553 |
| 모든 시료를 합쳐 중복 제거한 공개 ID | 21,384 |

공개 ID를 정렬해 줄바꿈으로 잇고 마지막 줄바꿈을 생략한 목록의 SHA-256은 `12ea435238c4df81c8ac3d15cd14ca96cd2f93ac6c55f348c37e3e1f70c50cbf`다. 새 요청에는 이 목록의 공개 ID만 쓴다. 재실행해도 해당 값이 달라지면 수집을 중단한다. 원좌표가 검증된 구조만 J에 추가한다.

```bash
bash "$repo/scripts/nomad_second.sh" rank 2
# 목록을 등록한 다음
bash "$repo/scripts/nomad_second.sh" fetch 1 12ea435238c4df81c8ac3d15cd14ca96cd2f93ac6c55f348c37e3e1f70c50cbf
```

## H 병합 검증

N의 4,597,832개 대표 행을 모두 유지하고 24,560개를 추가했다. [기존 순서 및 파일 검사](../pxrd/expand/integrity.py)가 통과했다. H의 대표 구조 수는 **4,622,392개**, 별칭은 654,081개, 원소 집합은 127,285개, 회절선은 535,310,454개다.

| 추가 자료 | 기록 | 중복 | 신규 대표 |
|---|---:|---:|---:|
| 과거 OQMD | 11,984 | 23 | 11,961 |
| JARVIS-DFT 2025 | 68,565 | 56,308 | 12,257 |
| COD | 346 | 4 | 342 |

구조 DB의 SHA-256은 `27ecdbda1ce6597c26aa01fe4b9e180b05529b2077f2c5f48be62ef3f3383323`이다. 회절선 세 파일을 차례로 연결한 SHA-256은 `0e1efdc96dde8f38b7ea73af58ede767a2b453a51382f0bae5793250d6a27f81`이다. 출처별 공개 기록 수와 신규 대표 수는 정답에 맞는 구조가 추가된 건수와 구분한다.

```bash
python -m pxrd.expand.append hdb oqmd21 jarvis25 cod_exp --base ndb --share-lines
python -m pxrd.expand.integrity hdb --base ndb
(
  cd hdb
  bash "$repo/scripts/replay_predict.sh" .. ../pxrd-challenge/inputs extended fcav 2
  bash "$repo/scripts/balance_predict.sh" extended ../precision/frequency.json 2
)
```

## N 개발용 채점 전 예측 동결

[비교 목록](../pxrd/refit/lineup.py)은 각 방법의 2,000건 전체에 대해 시료 내 CIF 바이트의 해시를 순서와 무관하게 비교했다. 이전에 채점한 결과와 이번에 먼저 등록한 비교 중 가장 가까운 방법을 표시했다. 완전히 같으면 재채점을 생략하고 한 건만 바뀌면 채점 자체를 보류한다. 구조적으로 동치여도 파일 표현이 다르면 차이가 있는 것으로 센다.

전체 목록 SHA-256은 `717f4566183539eae2b15af66d2871b3caa8edced533402175d5f42380a0760e`다. [채점 스크립트](../scripts/score_lineup.sh)는 이 값과 방법별 동결 파일 목록을 확인한다.

| 방법 | 가장 가까운 앞선 비교 | 변경 시료 | 처리 | 동결 목록 SHA-256 |
|---|---|---:|---|---|
| P | AFLOW-1 P | 102 | 채점 | `99ff4ea054b172344848e40bb792089a6e3db1bbd81c008a640ef6a0497a522f` |
| FBCA | AFLOW-1 FBCA | 95 | 채점 | `df5af161785cd7603b43cb88e937da4fabb96f93dfc3ce7c3bc6964dd2d8cef8` |
| RM | N FBCA | 67 | 채점 | `21e5f7c179321ba6e6075e3f85358cf397c3580a2d6ff571410d5582637a0fa5` |
| F | N FBCA | 91 | 채점 | `015899cedf4b55d623c08d9617d81db4827cd9b41c9ce42c509fb3723e2d4c95` |
| FCA | N F | 16 | 채점 | `a3e98bd8590486d9ce8c840e7a35b0ad4bfeadcb96bc4e47011be773134b0516` |
| FB | N FBCA | 16 | 채점 | `420cf96a974d9b7bdda133f1f69808e5ddf6561a56aa7961ab06f992c0f5eea0` |
| Q | AFLOW-1 Q | 88 | 채점 | `1c383a4462c1ffcfe5b51eaad3d580985e5d613bd5f00947037ab2f0e72dda52` |
| RQ | N RM | 53 | 채점 | `22b89963588507903894870631562b0f8ef651740b2cb76ff5cd1c15bd0855e7` |
| M | N Q | 52 | 채점 | `4e3bb9bb9839efd31e60403734335248a8d61a14b1750420fc9147910a145314` |
| C | N RM | 4 | 채점 | `4f7d0638476b7ab82d32f92331361a5993971990cdf10623b72f2cf11a0ac8a8` |
| FC | N F | 4 | 채점 | `429127436cf48a69a3d9efcc7d7e647c45ec2ab946b5fc29fc9a517a763082f8` |
| FCAT | N FCA | 14 | 채점 | `9ec4e7fc70953573b791183a3d8eb58d86ad63b27ca8e29b8104139c0cd820a3` |
| FCAV | N FCAT | 0 | 동일 | `44766d2869fbe2348b6af796a5def50946abb18b186b99af56dd5ada8d747eb9` |
