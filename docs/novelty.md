# 구조와 조성의 누락을 구분하는 새 합성 점검

[앞선 합성 600건](prospective.md) · [통합 자료 X](supplementary-search.md#nmp의-별도-점검과-x-추가-목록-확정) · [후보 재검토](pool.md) · [추출 및 집계 코드](../pxrd/refit/novelty.py)

## 예상 질문과 한계

공개 DB J의 일부 후보와 원소·원자 수 비율까지 같은 상을 찾아내는 문제와 기약 조성부터 새로 찾아야 하는 문제를 나눠 본다. 앞선 VAF와 NMP 등은 공개 자료의 서명과 출처로 분리했다. 그 조건에서는 가린 상과 허용차 안에서 동치인 구조가 비교 DB에 남을 수 있다. 이번에는 가린 상이 J의 실제 후보와 맞지 않는 경우를 모은다. 심하게 새로운 조성을 의도적으로 많이 넣으므로 대회에서의 빈도나 완전 복원율을 추정할 수 없다.

실제 개발용에서 여러 방법을 채점한 뒤에 실시하는 추가 점검이다. 아직 J의 PROTECTED와 RECONSIDER 및 X의 실제 개발용 채점은 진행하지 않았다. 과거 채점과 방법 개발의 관계를 없애지는 못한다. 이 점검의 원본 목록과 평가 조건은 첫 추출 전에 고정한다. 이 점검으로 원형이나 판정 문턱을 고르지 않는다.

## 사전 결정

- 합성 600건을 아래 세 묶음에 각각 200건씩 배정한다. 묶음마다 1~4상 50건씩이다. 1,500개의 원본 모두 서로 다른 기약 조성을 사용한다. [이전 합성 15개 목록](../pxrd/refit/novelty.py)의 훈련·조정·점검에 사용한 공개 행 44,700개에서 기약 조성 39,709개를 미리 제외한다. 15개 파일 이름과 해시를 결합한 SHA-256은 `e434c1cadc93e3cb44f7522bed6264faf6c6eb1808725f2aeefd7466b5258f30`이다. 이전 합성 전부와 익명 원형까지 분리했다는 의미는 아니다.
- [원자 자리와 공간군으로 근사한 유형](../pxrd/search/manifest.py)의 7개 분할 중 6번으로 제한한다. 유형당 세 모집단 각각에서 최대 24개다. 회절선이 있고 원자 80개와 원소 4종 이하이면서 모든 산란 계수가 제공되는 원본을 택한다. 추출 시드 20710227, [독립 회절 계산](../pxrd/refit/independent.py) 시드 20710228로 한다.
- 1,100개 공통 원본은 이전 N·J에 함께 추가한 Alexandria PBEsol·SCAN 및 Materials Project 2026 BY-C 영역에서 가져온다. X와 J의 해당 DB 행이 좌표를 포함해 일치해야 한다. 나머지 400개 원본은 L 이후에 X에 넣은 11종 자료의 신규 행에서 고른다.
- 두 특수 묶음 모두에서 새 원본은 한 시료에 정확히 한 개다. 원소의 합집합은 입력에 포함한다. 어느 원소가 새 원본인지, 어느 시료가 특수 묶음인지를 알려 주지 않는다. 점검 대상의 출처·세기·분류 표지·참조 위치는 예측기에서 분리한다.

| 묶음 | J·L에 대한 조건 | X에서의 조건 |
|---|---|---|
| 공통 | 모든 원본이 있다 | 모든 원본이 있다 |
| 조성만 존재 | 같은 기약 조성의 후보가 각 DB에 1~32개 있고 전부 구조 대조에 불일치하는 새 원본 한 개를 넣는다 | 모든 원본이 있다 |
| 조성도 부재 | 기약 조성부터 두 DB 모두에 없는 새 원본 한 개를 넣는다 | 모든 원본이 있다 |

J는 4,639,427행의 기록을 사용한다. L은 X의 첫 5,236,615행이다. 같은 조성의 후보를 전부 대조하는 비용을 제한하기 위해 후보가 32개를 넘을 때는 그 조성을 제외한다. CIF로 썼다가 읽은 두 구조를 `StructureMatcher(ltol=0.2, stol=0.3, angle_tol=5)`로 확인한다. 하나라도 맞거나 비교 도중 예외가 나면 제외한다. 이 조건 때문에 후보가 적은 조성이 더 자주 들어갈 수 있다. J의 공개 후보만 쓰는 P 또는 FB가 가린 상과 일치하면 집계를 중단한다.

## 채점 전에 정한 비교

1. 주 비교는 **J RECONSIDER와 J WINDOW**다. 두 누락 묶음을 합친 400건에서 완전 정답을 추가로 얻은 수와 잃은 수를 계산한다. 공통 200건의 결과는 따로 낸다. J P, J FB, J PROTECTED는 관측만으로 생성 전에 해결 가능한 범위와 생성 후보 추가 및 교체의 영향을 구분하는 대조다.
2. X의 P·FB·WINDOW는 모두 원본을 검색할 수 있는 양성 대조다. X에 RECONSIDER를 적용할지 정하는 이전 [VAF 합성 규칙](prospective.md#j의-생성-구조-재검토와-x의-추가-비교-조건)에는 이번 점검이 관여하지 않는다.
3. 두 DB의 여덟 예측을 전부 만들고 해시를 공개한 뒤 한 번에 대조한다. 각 정답 상과 제출 상은 일대일로 배정한다. 시료 전체 정답 수, 일치한 상 수, 가린 상 자체의 일치 수를 나눈다. 혼합 전 가장 높은 상의 10%에 못 미친 성분이 있거나 가린 상이 그 조건에 들었을 때의 결과도 집계한다. 각 묶음 안에서 나눈 수이므로 전체에 더하지 않는다.
4. 실험에는 실제 개발용의 원소 조건에 따라 만들었던 공개 DB를 재사용했다. 상의 구체적 출처가 같거나 원형 사전으로 표현할 수 있는 구조가 남을 수 있다. 점수는 소규모 합성 스트레스 시험의 결과로만 사용한다.

## 실행 방법

[이전 환경](replay.md)에서 X의 결합 순서와 무결성을 확인한 뒤 실행한다. 생성용 파일과 추론용 링크, 채점용 파일은 Git 저장소 밖에 둔다. 감사는 [일부 파이썬 파일 열기](../scripts/replay_observer.py)에 한정된다.

```bash
cd "$root"
(cd jdb && sha256sum --check --quiet union.sha256)
(cd xdb && sha256sum --check --quiet union.sha256)
(cd xdb && python -W ignore -m pxrd.refit.novelty ../novelty --generate ../jdb .. --workers 1)
(cd novelty && sha256sum --check --quiet draw.sha256)
# draw.sha256의 해시를 기록하고 draw_sha로 지정한다.
for tag in j x; do
    bash "$repo/scripts/novelty_inference.sh" "$root" "$tag" "$draw_sha" 1 \
        > "novelty/$tag.log" 2>&1 || exit 1
    grep -c PXRD_AUDIT_ACTIVE "novelty/$tag.log" || exit 1
    if grep -Eq 'PXRD_AUDIT_DENIED|PXRD_AUDIT_CONFIGURATION_ERROR' "novelty/$tag.log"; then exit 1; fi
done
python -m pxrd.refit.novelty novelty --freeze
# 이제 frozen.json의 해시도 등록하고 freeze_sha로 지정한다.
(cd xdb && python -W ignore -m pxrd.refit.novelty ../novelty \
    --score "$draw_sha" "$freeze_sha" --workers 1 > ../novelty/score.json)
```

## 새 합성 600건의 입력 동결

[코드와 비교 조건을 고정한 커밋](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/2c48b06) 이후 X에서 추출했다. J와 X의 DB 및 색인 파일 해시를 모두 확인했다. 후보 추출 중 spglib가 일부 구조의 정확한 대칭 위치를 정하지 못했다는 경고가 있었다. 익명 유형을 구하지 못한 행은 추출 코드에서 제외한다. 모든 사례를 생성한 뒤 1,500개 원본의 기약 조성이 서로 다르고, 이전 15개 목록의 39,709개 조성과 하나도 겹치지 않음을 다시 확인했다.

| 추출한 상 | 원본 수 | 익명 유형 수 | 유형당 최대 | 원본 출처별 수 |
|---|---:|---:|---:|---|
| 공통 | 1,100 | 336 | 24 | Alexandria PBEsol 943, MP26C 153, Alexandria SCAN 4 |
| 조성만 존재 | 200 | 50 | 24 | VNO 126, VCO 73, MC3D PBEsol 1판 1 |
| 조성도 부재 | 200 | 54 | 24 | VNO 126, VCO 71, NOQ 2, MC3D PBEsol 1판 1 |

세 묶음에서 상 수별 각 50건을 확인했다. 상대 높이가 0.1 미만인 상이 있는 시료는 공통 90건, 조성만 존재 82건, 조성도 부재 82건이다. 가린 상 자체가 그 조건에 든 경우는 뒤 두 묶음에서 25건과 35건이다.

| 확인한 대상 | SHA-256 |
|---|---|
| 원본·세기·시료·곡선 표지 5개 파일의 목록 `draw.sha256` | `b05c4416c8292b4bc1600481d7fb655a01ba8571b5133807aa358f1dd850ba61` |
| 600×8,501 회절 패턴 배열의 실제 바이트 | `3d7c38937ba03f21990fb3a602bfb4913ad957f2693e96eecd06ac5f247fae58` |

## 추가 검증 계획 · 기존 예측에서 생성 상을 다시 찾는 효과

[N의 개발용 REINDEX 결과](axial-index.md#n의-reindex-공식-개발용-채점)를 확인한 뒤, 이 600건의 합성 점수는 아직 하나도 열지 않은 시점에 정한 보조 분석이다. 여덟 방법의 예측과 주 비교는 그대로 유지한다. 결과를 보고 바꾸는 일을 막기 위해 **기존 여덟 예측을 먼저 동결한 다음, 채점 전 J REINDEX 한 가지를 별도로 동결**한다. 주 비교와 달리 J 내부에서 이전 생성물을 바꾼 효과를 본다. N의 개발용 성적과 같은 모집단에서의 재현으로 해석하지 않는다.

- 기존 개발용·합성에서 고정한 [REINDEX의 규칙](axial-index.md#reindex--생성-상을-입력에서-다시-지표화하기)을 모두 유지한다. 추가 원형 세 자료는 공개 자료이며 진단용 분류와 정답을 사용하지 않는다. 기존 조사에 사용한 원형이 합성 원본과 같은 구조군일 수 있다.
- J RECONSIDER 대비 J REINDEX에서 두 누락 묶음 400건의 완전 정답 손익과 가린 상 자체의 복원 손익을 구분한다. 200건씩 두 묶음으로도 나누고, 공통 200건을 대조로 둔다. 상 수별 및 약한 상 조건은 탐색용으로만 기록한다. 이 결과를 보고 조정·문턱 선택이나 개발용 적용 여부를 바꾸지 않는다.
- [새 추론 명령](../scripts/novelty_reindex.sh)은 주 비교의 동결 목록을 확인하고 주 채점 결과가 있으면 중단한다. [별도 검증](../pxrd/refit/novelty_index.py)은 원래 여덟 구성과 입력 및 추가 결과의 동결 해시를 확인한다. J WINDOW와 J RECONSIDER에 대한 모든 집단의 대조 결과가 주 분석에 기록한 수와 같아야 한다.

```bash
# novelty/frozen.json 해시를 등록한 뒤, 주 채점 명령을 실행하기 전에 수행한다.
bash "$repo/scripts/novelty_reindex.sh" "$root" "$draw_sha" "$freeze_sha" 1 \
    > novelty/reindex.log 2>&1
grep -c PXRD_AUDIT_ACTIVE novelty/reindex.log
if grep -Eq 'PXRD_AUDIT_(DENIED|CONFIGURATION_ERROR)' novelty/reindex.log; then exit 1; fi
python -m pxrd.refit.novelty_index novelty "$draw_sha" "$freeze_sha" --freeze
# novelty/reindex.json의 해시를 등록하고 extra_sha에 지정한 뒤 주 분석을 채점한다.
(cd xdb && python -W ignore -m pxrd.refit.novelty ../novelty \
    --score "$draw_sha" "$freeze_sha" --workers 1 > ../novelty/score.json)
score_sha=$(sha256sum novelty/score.json | cut -c1-64)
(cd xdb && python -W ignore -m pxrd.refit.novelty_index ../novelty "$draw_sha" "$freeze_sha" \
    --score "$extra_sha" "$score_sha" --workers 1 > ../novelty/reindex-score.json)
```

## 두 번째 보조 검증 계획 · 같은 유형 안의 원자 배치

[개발용에서 VARIANTS를 확인한 뒤](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/92c6070) 추가한 탐색이다. 이 600건은 J와 X의 예측을 만드는 중이며 합성 점수를 하나도 산출하지 않은 시점이다. 앞선 여덟 예측의 주 비교와 REINDEX 한 가지의 첫 보조 비교를 바꾸지 않는다. 두 동결을 순서대로 마치고, 채점 전에 열 번째 예측 **J VARIANTS만** 따로 등록한다. 이후 이 자료로 방법을 더 고르거나 바꾸지 않는다.

- [이미 정한 16,177개 원형과 선택 규칙](axial-index.md#variants--같은-결정-유형-안에서-원자-배치-더-찾기)을 J REINDEX의 예측에 적용한다. 익명 원형까지 분리한 시험은 아니다. 이 추가 분석을 기존 주 비교의 사전 예측력으로 소급하지 않는다.
- J REINDEX 대비 J VARIANTS에서 누락된 400건의 완전 정답과 가린 상의 복원을 따로 비교한다. 조성만 존재하는 200건과 조성도 없는 200건으로 나눈 결과 및 공통 200건도 공개한다. 같은 시료에서 얻은 손익을 세고, 작은 차이나 변화가 없는 결과도 남긴다.
- [별도 추론](../scripts/novelty_variants.sh)은 앞선 두 예측 목록과 입력을 확인하고 기존 채점 파일이 있으면 거부한다. [동결과 대조](../pxrd/refit/novelty_variants.py)는 첫 두 집계와 모든 선행 예측을 확인한다. 첫 보조 분석의 모든 집단별 집계가 일치해야 한다. 세 분석의 전체 예측 동결을 마치기 전에는 위 예시의 채점 명령도 실행하지 않는다.

```bash
# reindex.json을 등록한 뒤, 위 두 채점보다 먼저 실행한다.
bash "$repo/scripts/novelty_variants.sh" "$root" "$draw_sha" "$freeze_sha" "$extra_sha" 1 \
    > novelty/variants.log 2>&1
grep -c PXRD_AUDIT_ACTIVE novelty/variants.log
if grep -Eq 'PXRD_AUDIT_(DENIED|CONFIGURATION_ERROR)' novelty/variants.log; then exit 1; fi
python -m pxrd.refit.novelty_variants novelty "$draw_sha" "$freeze_sha" "$extra_sha" --freeze
# variants.json의 해시를 등록하고 variants_sha로 지정한 뒤 주 분석과 첫 보조 분석을 차례로 채점한다.
previous_sha=$(sha256sum novelty/reindex-score.json | cut -c1-64)
(cd xdb && python -W ignore -m pxrd.refit.novelty_variants ../novelty "$draw_sha" "$freeze_sha" \
    "$extra_sha" --score "$variants_sha" "$score_sha" "$previous_sha" --workers 1 \
    > ../novelty/variants-score.json)
```

## 주 분석의 채점 전 동결

[사전 계획](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/e996d58) 이후 여덟 예측을 모두 새로 계산했다. 입력 목록 해시 `b05c4416c8292b4bc1600481d7fb655a01ba8571b5133807aa358f1dd850ba61`를 다시 확인했다. CPython 접근 관측 초기화는 J에서 55회, X에서 44회였고 거부 및 설정 오류는 없었다. 정답을 읽는 대조 명령은 아직 실행하지 않은 시점이다.

| 방법 | J 예측 목록 SHA-256 | X 예측 목록 SHA-256 |
|---|---|---|
| P | `6e41ded10fc7a87a4f3ddfe258cbe23292c2989fa9b9cd17764256784ee0d248` | `4905396a2b8129acfab70693ccecb68aca6014b1ffc6cc269097dda7ada2b7ac` |
| FB | `2cf0b12dc8f6ae6f46ef11c91d98445189beb1d91a2f394f17a7ce5f1dab0c64` | `821c95ffaefb9d890d2ac3f92a21269e3365bacb40a2cd3cba7ec5c0336f91d9` |
| WINDOW | `71747133d2e58313126994f64d6371a80ba45a2178d6e1dad195cd5f7ad5bc04` | `e5e8be7f366a29a7ab1589a28fd9cd274ca4782e3c29c6929d94f68743c27d29` |
| PROTECTED | `57dca6fa2fb64c44ebd3e4a0306016eb949a93529d25225a18db10fb2fbfeb7a` | 범위 밖 |
| RECONSIDER | `24d5dbf8c49c7b775d50128392cac64dcf37e3160839727feec80b7086a192e5` | 범위 밖 |

`frozen.json`의 SHA-256은 `012a7363b8bb58997cf94017ece1879a29f70ab5b7539dc00701bef6471c094c`이다. J RECONSIDER의 제출 구성은 600건, 1,529개 상이고 생성 상을 포함한 시료는 204건이다. 두 보조 분석도 고정한 뒤에 주 분석부터 채점한다.

### 채점 전 통계 집계 방법

주 예측을 모두 고정하고 첫 보조 예측을 계산하는 동안 통계 요약 방법을 정했다. 일차 지표는 원래 등록한 J WINDOW에서 J RECONSIDER로 바꿀 때 누락 두 묶음 400건의 완전 정답 순변화다. 묶음 두 종류와 상 수 1~4로 나눈 여덟 층 안에서 각각 50개씩 대응 재표집한다. [기존 정오 비교 코드](../pxrd/refit/stability.py)로 경험 분포 전체의 중앙 95% 구간과 양측 정확 McNemar 검정의 p값을 계산한다. 시료별 재표집이 비슷한 구조 간 상관을 반영하지 못할 수 있다. 보조 분석의 변화량은 탐색적이며 새 주 지표를 선택하지 않는다.

기약 조성이 같은 다른 구조가 있는 경우, 기약 조성이 통째로 없는 경우, 원본이 모두 있는 경우를 나누어 정답 수와 일대일 상 대응 수를 낸다. 약한 성분이 포함된 하위 집단과 가린 상 자체가 약한 집단은 중첩되므로 합산하지 않는다. 기약 조성이 같은 후보가 없으면 J의 공개 행만 고른 방법으로 전체 구조를 맞힐 수 없으며 단일상 복원에서는 올바른 기약 조성의 복원이 필요하다. 이 가정은 점수 집계의 일관성 검사에도 사용한다.

[결과표 작성기](../pxrd/refit/novelty_report.py)는 주 분석과 두 보조 분석의 집계 파일만 받는다. 주 분석의 값이 나머지 집계에서도 유지됐고 50건씩의 층과 전체 합, 정답·일대일 대응·가린 상 수, 얻음과 손실이 일치해야 표를 만든다. 시료별 판정·입력 또는 정답 경로는 사용하지 않는다. 아래 명령의 세 인수는 집계별 SHA-256이다.

```bash
python -m pxrd.refit.novelty_report novelty "$score_sha" "$previous_sha" "$variants_score_sha" \
    > novelty-results.md
```

### 첫 보조 분석의 채점 전 고정

[REINDEX](metric-reach.md) 보조 분석의 입력은 위 주 예측 고정본이다. 같은 600건의 J REINDEX 예측 목록 SHA-256은 `67f713be05ffcc4aab622287ae1020b5985ff13014b7d17e2fbeb92ec645b539`, 이 목록과 추출·주 분석 해시를 담은 `reindex.json`은 `d7c46a4cfe66e8c71d89541ca12a0aa9ae5321155195706a2104312d83ec606b`이다. 추론 과정에서 Python 접근 감시 2회가 시작됐고 금지 경로 접근 보고는 없었다. 이 시점까지 주 분석과 보조 분석 모두 미채점이다.

### 둘째 보조 분석과 전체 채점 전 고정

J VARIANTS는 재검토 조건을 만족한 120건 중 재적합 뒤에도 115건에서 970개 후보를 비교했다. 최종 예측을 11건 바꿨다. 제출 1,529개 상 중 생성 상을 포함하는 시료는 204건이다. Python 접근 감시 2회가 시작됐고 금지 경로 접근 보고는 없었다. 예측 목록의 SHA-256은 `97945e5ec723205da0f441374d2a20fa8343bafaaa453953b465680ef5d1b2f8`, 앞의 고정 목록 두 개 및 추출 해시를 함께 담은 `variants.json`은 `8516514a05533494407efd821b137bf6a969df435eeef4ee43eb59a967b3d0ee`이다.

여기까지 열 가지 예측을 모두 고정했고 세 집계 파일이 생성되기 전임을 확인했다. [주 분석](../pxrd/refit/novelty.py), [첫 보조 분석](../pxrd/refit/novelty_index.py), [둘째 보조 분석](../pxrd/refit/novelty_variants.py) 순으로 평가한다.

## 600건의 결과와 한계

[열 가지 예측의 해시 고정](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/7bdb1c3) 이후 [세 집계와 상 수·약한 상별 전체 표](novelty-results.md)를 작성했다. 이 점검에서 원본의 존재 여부를 인위적으로 바꿨다. 조건별 성능만 해석하고 이 비율을 공식 개발용의 구성이나 정답률로 사용하지 않는다.

- **주 비교**에서 원본이 하나씩 빠진 400건의 완전 복원은 J WINDOW 19건에서 J RECONSIDER 35건으로 16건 늘었다. 잃은 정답은 없다. +4.00%p, 미리 정한 대응 재표집 구간 [+2.25, +6.00]%p다. 같은 조성의 다른 결정이 있는 집단에서 5건, 조성 자체가 없을 때 11건을 얻었다.
- **보조 비교**에서 J REINDEX는 43건, J VARIANTS는 45건(11.25%)을 복원했다. 순서대로 8건, 2건을 얻고 잃은 정답은 없었다. VARIANTS가 추가한 두 정답은 모두 같은 조성의 다른 결정이 있던 집단에서 나왔다. 원본이 모두 있었던 200건에서는 J FB부터 VARIANTS까지 193건(96.50%)으로 같았다.
- 가린 상이 약한 60건에서 그 상을 맞힌 수는 J VARIANTS 4건, X WINDOW 58건이다. 약한 상이 하나라도 있는 누락 사례 164건의 **완전 복원**은 각각 5건, 157건이다. 첫 집단은 두 번째 집단에 들어가며 지표도 다르다. 원본이 모두 있었던 조건에서 약한 성분을 포함한 90건의 J P와 J FB 완전 복원은 79건과 83건이다.
- X에는 비교 대상 원본이 모두 있다. J에서 빠진 400건을 X WINDOW에서는 390건(97.50%) 맞혔다. X에서 추가한 출처로 시험용 원본을 골랐으므로, X의 점수를 새 구조의 생성 능력으로 해석할 수 없다. [공식 개발용에서 X의 실제 이득](supplementary-search.md#x의-공식-개발용-결과)은 별개다.
- 열 가지 방법은 이 고정 집단에서만 비교했다. 추가 가설의 판정 문턱, 원형 선택이나 개별 제출에 이 600건을 사용하지 않는다. 기약 조성 분리로 기존 원형 및 공개 자료 사이의 유사성까지 제거한 것은 아니다.
