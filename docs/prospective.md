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
