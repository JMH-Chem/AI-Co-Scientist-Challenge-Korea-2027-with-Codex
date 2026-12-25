# 추가 공개 구조로 만든 사전 고정 합성 점검

[초기 평가와 오답](substitution.md) · [공개 구조 K](supplementary-search.md) · [N과 J](nomad.md) · [합성 생성 및 평가](../pxrd/refit/transfer.py)

## 점검 목적

공식 개발용과 기존의 합성 조정 및 점검 자료를 여러 차례 비교했다. 개발용에 실제로 쓰인 결정을 바꾸지 않고, 별도로 생성하는 신호에 기존 추론 전 과정을 그대로 적용해 상 수와 후보 선택을 확인한다. 결과를 보고 이번 비교의 점수식이나 문턱을 재조정하지 않는다.

1. N, J, K에서 P, FB, FBCA, SUB, WINDOW 다섯 방법을 고정한다. N과 J는 신규 자료 VAF를 읽지 않는다. K는 공동 원본 및 VAF까지 모두 가진 양성 대조다. 다른 목표나 응용의 사용 조건은 [자료 출처](supplementary-search.md)를 확인해야 한다.
2. K의 공개 DB에서만 추출한다. 공통 후보는 N에서 합친 Alexandria PBEsol·SCAN 및 MP 2026 BY-C의 신규 행 275,963개 중에 고른다. 세 DB 모두 이 자료를 가지고 있다. 별도 후보는 N에 없는 VAF의 신규 서명 601,765개에서 고른다. 익명 구조 유형의 기존 [분할](../pxrd/search/manifest.py) 번호 6만 쓰며 유형별로 두 모집단에서 각각 24개까지만 뽑는다. 셀당 최대 80원자·4종 원소, 희소 회절선 존재 및 원소별 산란 계수 제공을 요구한다. 원래 합성 훈련과 익명 원형 표본의 행 범위와 겹치지 않는다.
3. 추출 시드는 20540325다. 시료 600건 중 300건은 공통 자료로만 구성한다. 다른 300건에는 VAF 신규 서명 한 개를 포함한다. 각 조건은 1·2·3·4상 75건씩이다. 원본 행 1,500개를 반복 사용하지 않는다. 혼합 순서와 시료 순서를 섞는다. 원소의 합집합을 관측 자료로 제공한다. 시료 ID에는 출처·상 수·노출 조건이 없다.
4. 시드 20540326과 섞은 뒤의 순서로 [pymatgen 독립 회절 계산](../pxrd/refit/independent.py)을 사용한다. Cu 이중선을 파장마다 직접 계산하고 기기 폭, 피크 모양과 일부 영점 차이, 배경, 약한 상과 계수 잡음을 모의한다. 실제 개발 관측은 생성 및 평가 코드에서 열지 않는다. 합성 원본 및 약한 상 표지는 추론 입력 경로 외부에 둔다.
5. [추론용 파일](../scripts/transfer_bank.sh)은 고정한 구조 DB와 색인의 파일만 링크한다. 대회 정답이나 예전 추론 출력을 복사하지 않는다. 세 DB가 같은 모의 입력과 같은 학습 자료로 추론한다. 15개 비교의 제출 파일 해시까지 고정한 뒤 시뮬레이션 목록을 이용해 평가한다. CIF를 직접 읽고 구조에 일대일 대응이 있을 때만 완전 정답으로 센다. DB별 행 번호를 서로 비교하지 않는다.
6. 공통 자료 300건과 추가 자료 300건, 각 상 수 및 약한 상 포함 조건을 분리한다. WINDOW와 같은 DB의 P·FB·SUB 및 N WINDOW 기준으로 추가 정답과 손실도 집계한다. 시료별 정답은 내보내지 않는다. 이 결과는 대회 공식 채점에 포함하지 않는다.

다른 출처에서 같은 물질·구조 유형이나 결정학적으로 동치인 셀을 찾을 수 있다. 처음부터 들어 있던 모든 유사 구조를 강제로 제외하지 않는다. 공개 구조의 원소 선별에는 기존 개발용 입력 원소 정보가 사용됐다. 이 점검은 새 원본 행과 잡음을 사용하지만 기존 합성 점검과 같은 익명 구조 분할 규칙 및 회절 모형 일부를 공유한다. 일반화 성능을 확정하는 독립적인 외부 자료는 아니다.

## 실행

[재현 환경](replay.md)을 먼저 준비한다. 원래 작업 폴더를 `root`로 둔다. `root` 아래에 N·J·K 세 자료 폴더와 추가분 검증 목록이 있어야 한다. `prospective`는 비어 있는 새 이름으로 정한다.

```bash
cd "$root"
(cd kdb && python -W ignore -m pxrd.refit.transfer ../prospective --generate --workers 1)
(cd prospective && sha256sum --quiet --check draw.sha256)
for tag in j n k; do
    bash "$repo/scripts/transfer_bank.sh" "${tag}db" prospective "$tag"
    (
        cd "prospective/$tag"
        PXRD_MAP_PARTS=1 bash "$repo/scripts/replay_window.sh" "$root" \
            ../inputs "$tag" "$root/precision/donor-mask.bin" 1
    )
done
python -m pxrd.refit.transfer prospective --freeze > prospective/frozen.json
sha256sum prospective/{draw.sha256,frozen.json}
# 채점 전 등록한 두 해시를 지정한 뒤 같은 K의 공개 구조와 대조한다.
(cd kdb && python -W ignore -m pxrd.refit.transfer ../prospective \
    --score "$draw_sha" "$freeze_sha" --workers 1 > ../prospective/check.json)
```

## 합성 입력 동결

[사전 계획과 코드](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/9e758af)를 보존한 뒤 600건을 만들었다. 공통 원본 1,200개는 익명 유형 347개, VAF 원본 300개는 익명 유형 44개에서 뽑혔다. 각 모집단에서 같은 유형으로 뽑힌 최대 수는 24개다. 혼합 전 상대 높이가 0.1보다 작은 성분을 포함한 시료가 248건이다. 이 표지는 합성 점검에만 사용한다.

| 고정 대상 | SHA-256 |
|---|---|
| 원본 목록·표지·시료 정보·회절 패턴 파일의 해시 목록 | `8957312856db118b988f525da8ce9912278b146ca70b4c30be3638f8c1d57fa8` |
| 600×8,501 회절 패턴 배열의 실제 바이트 | `cd394b411876d211af8d02a01e5a74144c2a845dea619c97580d075e0e029628` |

## 새 600건에 대한 예측 동결

N·J·K의 5개 방법에 같은 입력을 넣어 15개 제출 구성을 만들었다. [동결 검사](../pxrd/refit/transfer.py)는 추론 산출물과 제출한 혼합물 및 개별 CIF의 파일 목록을 확인한다. 각 파일의 SHA-256이 동결 당시 기록과 일치하는지 대조했다. 이 단계에서는 합성 원본 목록과 분류 표지, 개별 판정을 열지 않았다. 각 방법의 검증 목록 해시를 담은 `frozen.json`의 SHA-256은 `7f8e686f05fd5f655504bdae7eae0cc7eb0cf56bada005f06542dd5874076622`다. 이 목록과 처음 고정한 `draw.sha256`이 모두 일치할 때만 평가한다.

| DB | 방법 | 동결 목록 SHA-256 |
|---|---|---|
| N | P | `dcd30a479a6407e6fdea8c274cb52fa2adf69dab129e23044f3f42b58207deca` |
| N | FB | `76a006752a0c1d6bf1585daa6b616e9c5fbde3dc2b09718bd7ee5bb82dfab0c6` |
| N | FBCA | `c2833a6679e0f80c1ccd3b2c3f11ed8486f13785d887219ca404948c9a467d08` |
| N | SUB | `d11938305898cdb93de3dd347b7992ddb108b52a13483dfbde200390155f77c3` |
| N | WINDOW | `c388920b387954e3fd9da6c33ce96c4f43484e4622cf83ee16bb032dab45a2d5` |
| J | P | `8f94226a84e80f271cf1c9eed0292e503a722c6fe4483e440faf30c110c34611` |
| J | FB | `6bd1babcfc5347b69e8628ec1c558bfc7218358a2e9029bd23043428358536bb` |
| J | FBCA | `77183c2be21b8a346f418d1c4b98b4405e20c626d25b465c94b538562d926106` |
| J | SUB | `89e3904a192c5039ce39f2b0bae68e3da5ff4233df743cb44e98b47d44816e66` |
| J | WINDOW | `51901cd75b1dce829d44d0cf27052ea4091b9801991276d8352622961b6808cd` |
| K | P | `9fa141e9f59820c725b6064e223acf9d8b9befe625334236817d69db064f05e3` |
| K | FB | `86b37b068847a6030228c612e783c22a5e44788beb3612de504edca6f9ac29bd` |
| K | FBCA | `2859a15958262e94b244ca966bad5d017ea7f924437290aafb2d093d759a5436` |
| K | SUB | `94f022836ab79bf82c818250ce721a6e5b3364513bbf9c482d1f68072d022e84` |
| K | WINDOW | `e74994098bd976d3ff272f3c181bb56a315f745e8ffe88e2fc6534a4c2c1d51f` |

## 600건의 합성 점검 결과

[15개 예측을 등록한 커밋](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/22720d8) 후 고정한 두 해시를 확인했다. 1,500개 원본 구조를 개별 제출 CIF와 대조해 시료 안에서 모든 상이 일대일로 맞아야 정답으로 셌다. 집계 JSON의 SHA-256은 `b994f68a873c8662257247155943c53519a2cc4f9f5169d41b0557ee0ce59cca`이다. 이 표의 모든 수는 **합성 시료**를 대상으로 한다. 공식 개발용 2,000건의 정답 수와 합산하지 않는다.

각 묶음은 300건, 전체는 600건이다. 오른쪽 네 열은 행의 WINDOW가 같은 DB의 다른 방법 또는 N WINDOW에 비해 얻은 정답과 잃은 정답 수다.

| 합성 묶음 | DB | P | FB | FBCA | SUB | WINDOW | P 대비 | FB 대비 | SUB 대비 | N WINDOW 대비 |
|---|---|---:|---:|---:|---:|---:|---|---|---|---|
| 공통 | N | 293 | 295 | 295 | 295 | 295 | 2 / 0 | 0 / 0 | 0 / 0 | — |
| 공통 | J | 293 | 295 | 295 | 295 | 295 | 2 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 공통 | K | 291 | 294 | 294 | 294 | 294 | 3 / 0 | 0 / 0 | 0 / 0 | 0 / 1 |
| VAF 포함 | N | 116 | 127 | 133 | 144 | 148 | 36 / 4 | 22 / 1 | 5 / 1 | — |
| VAF 포함 | J | 117 | 129 | 135 | 146 | 150 | 37 / 4 | 22 / 1 | 5 / 1 | 2 / 0 |
| VAF 포함 | K | 285 | 287 | 287 | 287 | 287 | 4 / 2 | 0 / 0 | 0 / 0 | 139 / 0 |
| 전체 | N | 409 | 422 | 428 | 439 | 443 | 38 / 4 | 22 / 1 | 5 / 1 | — |
| 전체 | J | 410 | 424 | 430 | 441 | 445 | 39 / 4 | 22 / 1 | 5 / 1 | 2 / 0 |
| 전체 | K | 576 | 581 | 581 | 581 | 581 | 7 / 2 | 0 / 0 | 0 / 0 | 139 / 1 |

### WINDOW의 상 수별 결과

약한 상을 포함한 행은 2~4상의 일부를 별도로 모은 것이어서 위 행과 중복된다. 원본 구조의 합성 전 상대 높이가 0.1 미만인 성분을 포함한 경우다.

| 합성 묶음 | 조건 | 시료 | N | J | K | J의 N 대비 손익 | K의 N 대비 손익 |
|---|---|---:|---:|---:|---:|---|---|
| 공통 | 1상 | 75 | 75 | 75 | 75 | 0 / 0 | 0 / 0 |
| 공통 | 2상 | 75 | 72 | 72 | 71 | 0 / 0 | 0 / 1 |
| 공통 | 3상 | 75 | 74 | 74 | 74 | 0 / 0 | 0 / 0 |
| 공통 | 4상 | 75 | 74 | 74 | 74 | 0 / 0 | 0 / 0 |
| 공통 | 약한 상 포함 | 125 | 120 | 120 | 119 | 0 / 0 | 0 / 1 |
| VAF 포함 | 1상 | 75 | 46 | 46 | 75 | 0 / 0 | 29 / 0 |
| VAF 포함 | 2상 | 75 | 41 | 41 | 75 | 0 / 0 | 34 / 0 |
| VAF 포함 | 3상 | 75 | 34 | 35 | 70 | 1 / 0 | 36 / 0 |
| VAF 포함 | 4상 | 75 | 27 | 28 | 67 | 1 / 0 | 40 / 0 |
| VAF 포함 | 약한 상 포함 | 123 | 46 | 47 | 111 | 1 / 0 | 65 / 0 |

- 공통 원본만 포함하면 J와 N은 295/300건, K는 294/300건이다. K가 놓친 추가 한 건은 약한 상을 포함한 2상에서 나왔다. 검색할 구조가 늘면 경쟁 후보도 늘어난다.
- VAF 원본을 한 개 포함한 묶음에서는 J가 150/300건(50.00%), K가 287/300건(95.67%)이다. K에는 의도적으로 원본이 모두 있다. 전체 581/600건(96.83%)은 두 묶음을 절반씩 섞은 양성 대조 점수다. 공식 개발용 J와 K가 모두 1,750/2,000건(87.50%)인 점을 고려하면 이 합성 차이를 실제 평가로 옮길 근거가 없다.
- VAF를 읽지 않은 J에서도 P의 117건이 FB 129건, SUB 146건, WINDOW 150건으로 늘었다. 약한 상을 포함한 VAF 시료에서는 J의 FB에서 WINDOW로 1건만 늘었고, VAF 4상에서는 SUB가 맞혔던 1건을 WINDOW에서 잃었다. 초기 검색에 원본이 있을 때의 이점과 누락된 구조를 생성하는 방법의 한계를 함께 확인했다.
- 등록한 실험 조건은 이 결과를 보고 변경하지 않는다. 별도의 [실제 개발용 결과](nomad.md#j의-공식-개발용-결과)와 [합성 원형 예비실험](retry-pilot.md)은 분모와 정답 기준이 다르다.

## J의 생성 구조 재검토와 X의 추가 비교 조건

앞선 15개 예측 및 그 결과를 고정한다. 처음 600건은 기존 방법을 점검한 자료이므로 이어지는 실험은 방법을 설계할 때의 완전 미관측 시험으로 볼 수 없다. [원본 하나 또는 출처를 제외한 별도 점검](pool.md#reconsider의-별도-합성-점검)에서 재검토로 얻은 개선이 VAF의 공개 구조를 사용한 혼합물에서도 나타나는지 조사한다.

- 입력은 같은 600건이다. 기존 J의 WINDOW까지 동결된 예측에 11종 원시 제안을 사용하는 PROTECTED, 절대 편차도 제한한 ADEQUATE, 기존 생성 구조까지 다시 점검하는 RECONSIDER를 각각 적용한다. 공개 모구조와 익명 원형 사전은 앞서 사용한 그대로다. 신규 VAF 원본과 합성 출처 표지·정오 및 대회 정답은 추론에 사용하지 않는다.
- 세 방법의 모든 예측을 고정한 후 [추가 평가](../pxrd/refit/transfer_pool.py)를 K에서 시행한다. 같은 CIF 대조를 사용하고 기존 J WINDOW의 공통 295/300건, VAF 포함 150/300건과 약한 상이 있는 각 하위 집단의 120/125건 및 47/123건이 그대로 재현돼야 한다. 개별 정오를 내보내지 않는다.
- **RECONSIDER만 추가 비교의 대상**으로 지정한다. 공통 자료에서 295건 이상, VAF 포함 자료에서 150건 초과이며 약한 상 포함 두 조건에서 각각 120건과 47건 이상이어야 한다. 다른 두 방법은 어느 단계에서 변화가 있었는지 보기 위한 비교다. 주 방법이 기준을 통과하지 못하면 다른 두 방법으로 바꿔 시도하지 않는다.
- 통과하면 [X의 6개 기본 비교](supplementary-search.md#x의-3차원-공개-자료-통합-검색-계획)를 유지하면서 **별도의 후속 실험**으로 X RECONSIDER를 한 번 추가한다. X의 WINDOW와 같은 출발점에서 제안을 새로 계산한다. 개발용 N과 J의 추가 생성 비교가 아직 끝나지 않은 상태에서 이 기준을 결정했다. 이전 예측 및 X의 기본 비교와 최소 2건 차이가 있어야 공식 채점을 등록한다. 통합 DB의 선택, 기본 비교의 점수와 우선순위를 바꾸지 않는다.

```bash
# 기존 실험 폴더에 두 입력 파일만 준비하고 합성 J에서 실행한다.
mkdir prospective/precision
cp precision/{donor-mask.bin,anrl.json} prospective/precision/
(
    cd prospective/j
    for action in prepare protect adequate; do
        bash "$repo/scripts/pool_study.sh" predict j 1 "$action"
    done
    bash "$repo/scripts/reconsider_study.sh" predict j 1
)
python -m pxrd.refit.transfer_pool prospective --freeze
# pool-frozen.json의 해시 공개 후 K에서 실제 합성 원본과 대조
(cd kdb && python -W ignore -m pxrd.refit.transfer_pool ../prospective \
    --score "$pool_sha" --workers 1 > ../prospective/pool-check.json)
# 네 조건을 통과했을 때만 X의 추론 후 xdb에서 predict x로 prepare, protect와 reconsider를 시행한다.
```

## 새 원본에서의 별도 검증

VAF의 새 서명 중에도 이전 DB에 허용차 안에서 동치인 구조가 있을 수 있다. 이후 [조성만 있거나 조성부터 없는 자료의 점검](novelty.md)에서는 두 문제를 분리한다. 이 문서의 채점 기준과 결과는 유지한다.

## VAF 600건의 생성 방법 추가 비교 전 동결

[사전 계획](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/a8230e6)에 따라 J WINDOW와 추가 세 방법의 예측을 묶었다. 기존과 같은 600건을 사용했다. CPython 파일 접근 감시가 14회 활성화됐고 제한 위반이나 설정 오류는 기록되지 않았다. 이 감시는 네이티브 코드나 셸의 모든 접근을 추적할 수 없다.

| 방법 | 동결 목록 SHA-256 |
|---|---|
| WINDOW | `51901cd75b1dce829d44d0cf27052ea4091b9801991276d8352622961b6808cd` |
| PROTECTED | `9f113ae8fa39e4b984a625e2d8280dca0566df782a1c8a4de964e8581693b7da` |
| ADEQUATE | `d4d974bc94d80b23a3306f75ac4481bab609f70d103018038e83d23a279e7ff0` |
| RECONSIDER | `25f8c84ef784cba7e1b3748aa38a7678aea6a5bd8ab831c1efbd703e2ad0e228` |

`pool-frozen.json` SHA-256은 `94663c5ce88b6efe74a20118e26fda02d5ce32b705814960fb5b9f1788ba7a64`이다. 새 세 방법의 결과를 열기 전에 이 목록을 고정했다.

## VAF 600건의 생성 방법 추가 비교 결과

[네 예측 동결](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/2bea12c) 후 동일한 CIF 대조를 시행했다. [평가 코드](../pxrd/refit/transfer_pool.py)의 집계 SHA-256은 `7f4d41d92a99082f33594208df4a1a551c1214dbaf5cfab145ced9ff501b8171`이다.

| 합성 조건 | 시료 | WINDOW | PROTECTED | ADEQUATE | RECONSIDER | RECONSIDER의 WINDOW 대비 얻음 / 잃음 |
|---|---:|---:|---:|---:|---:|---:|
| 공통 | 300 | 295 | 295 | 295 | 295 | 0 / 0 |
| 공통 중 약한 상 포함 | 125 | 120 | 120 | 120 | 120 | 0 / 0 |
| VAF 포함 | 300 | 150 | 157 | 155 | 159 | 10 / 1 |
| VAF 포함 중 약한 상 포함 | 123 | 47 | 48 | 48 | 48 | 1 / 0 |
| VAF 포함 1상 | 75 | 46 | 47 | 46 | 48 | 2 / 0 |
| VAF 포함 2상 | 75 | 41 | 43 | 42 | 44 | 4 / 1 |
| VAF 포함 3상 | 75 | 35 | 39 | 39 | 39 | 4 / 0 |
| VAF 포함 4상 | 75 | 28 | 28 | 28 | 28 | 0 / 0 |

공통 자료는 1~4상별로 네 방법 모두 75·72·74·74건이었다. VAF 포함 300건에서는 RECONSIDER의 순증 9건 중 8건이 상대 높이 0.1 미만인 상이 없는 시료에서 나왔다. 약한 상 하위 집단에서 1건 차이만으로 개선을 확신하기 어렵다. 4상에서는 28/75건에 그쳤다. 기존 WINDOW와 같은 자료를 다시 썼으며 이 값은 공식 개발용 점수에 합산하지 않는다.

[사전 조건](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/a8230e6) 네 가지를 모두 만족해 X RECONSIDER 후속 실험을 진행한다. X의 원래 여섯 비교와 채점 순서는 유지한다.
