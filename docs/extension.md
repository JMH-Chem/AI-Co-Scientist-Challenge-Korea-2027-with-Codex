# 추가 공개 구조와 새로운 격자 후보

[기준 실험과 85.60%](public-search.md) · [평가 원칙과 합성 분할](refit.md) · [최초 비교](retry-validation.md)

## 비교 계획

2026-12-25 KST. 기존 FC의 개발용 오답 288건 중 220건은 사용한 공개 구조로 조합이 불가능했다. 먼저 데이터베이스의 범위를 넓힌다. 한편 최종 순위에서 놓친 40건과 탐색에서 놓친 23건, 후보 보존 후 상 수가 틀린 5건에 대해서도 별도 가설을 검토한다. 오류의 단계별 총계만 연구 방향에 사용한다. 정답 파일과 시료별 채점값은 학습·검색·추론 경로에 두지 않는다. 공식 개발용으로 반복해서 실험하므로 결과를 독립 성능 추정치로 제시하지 않는다.

- N은 [앞서 지정한 4종](public-search.md#새-출처의-고정-범위)을 순서대로 추가한다. NOMAD의 AFLOW 자료는 6,788,692개 메타데이터에서 합성 조정으로 정한 기준을 적용한다.
- H는 N 뒤에 [과거 OQMD](public-search.md#다른-계산-시점의-oqmd), JARVIS-DFT 2025, COD를 이 순서로 더한다. 각각의 출처가 추가하는 대표 구조 수와 정답 조합 포함 수를 따로 집계한다. P로 DB 자체 효과를 비교한다. Q, RQ, M, RM, F, C, FC의 설정은 유지한다.
- 모든 시료에 같은 규칙을 사용한다. 추가 자료의 원소 필터와 격자 검색은 관측 입력에 의존한다. 새 평가 입력이 주어지면 원소 필터부터 다시 실행해야 한다. 검색용 구조와 관측값, 정답 파일, 시료별 출력은 Git에서 제외한다. 외부 요청은 공개 자료의 파일 주소, 행 번호, 공개 ID만 이용한다.

## JARVIS-DFT의 업데이트

[JARVIS-DFT](https://doi.org/10.6084/m9.figshare.6815699)의 [2025-09-24 구조 파일](https://ndownloader.figshare.com/files/64391379)을 사용했다. [관련 논문](https://doi.org/10.1016/j.commatsci.2025.114063). 기존에는 이전 배포본을 사용했다. 새 압축 파일은 48,447,610바이트이고 SHA-256은 `f9e0a3309f0000d5de1ec9e49c93963109ea45e63f451103f8f6595d2eabf7f5`다. Figshare API의 해당 자료에 라이선스 표시가 비어 있어 원본은 재배포하지 않는다.

| 항목 | 구조 수 |
|---|---:|
| 읽은 기록 | 93,902 |
| 원소 조건 통과 | 68,565 |
| 기존 4,294,225개 DB와 서명 일치 | 56,290 |
| 추가분 내 중복 | 18 |
| 단독 추가 시 새 대표 | 12,257 |

기약 조성 44,215종 중 271종이 새 조성이며 해당 대표는 272개였다. 같은 원천의 다른 판에서 격자 반올림만 달라져도 서명은 달라질 수 있다. 신규 정답 구조 수는 채점 뒤 별도로 확인한다.

## 실험 결정구조 데이터베이스

[Crystallography Open Database](https://www.crystallography.net/cod/)의 [2026-07-06 CC0 스냅숏](https://huggingface.co/datasets/LMucko/crystallography-open-database/tree/7d0b1c92860e8092ac469c6d3780f9666c305692)을 사용한다. Gražulis 외, *Nucleic Acids Research* 40, D420–D427 (2012), [DOI](https://doi.org/10.1093/nar/gkr900).

1. [메타데이터 수집](../pxrd/expand/cod.py)에서 30,397,863,592바이트 파일의 맨 끝 560,190바이트와 격자·화학식이 든 54개 범위 42,391,739바이트만 먼저 요청했다. 순서대로 이어 붙인 SHA-256은 `9ba575f4a22c7fded400f4129ad4439f82bef43e25f0f5dadc87f0705406e136`이다.
2. 533,486개 중 [정수로 판독할 수 없는 셀 조성](../pxrd/lattice/experimental.py) 106,831개, 원소 조건 불일치 297,480개, 원자 수·변 길이·부피·각도 조건 불일치 24,387개를 제외했다. 104,788개 격자와 768,501개 관측-후보 쌍을 비교했다.
3. CFID-AFLOW-1 추가 후 P에서 기존 [NOMAD와 같은 조건](refit.md#후속-공개-db-검색의-고정-조건)으로 관측과 잔차 중 큰 점수를 사용했다. 483건에서 최대 5개, 나머지 1,517건에서 최대 1개로 제한하고 점수가 양수인 후보를 합쳤다. [선택한 435개 공개 ID](../pxrd/lattice/cod_cells.py)의 SHA-256은 `c9df53225a2ea3d267abbb011a71328bf4bc23cc5cecb4c55c4ff408220fcb45`다. 나중에 서로의 후보를 사용할 수 있다.
4. 원문 170건을 받은 뒤 스냅숏의 행 조회 서비스가 일부 큰 행 그룹을 거절해 전체 자료의 SVN 판본 열도 읽었다. 끝부분과 해당 열을 이은 SHA-256은 `9d633ce3cf8b2aad1ac0143b3a5cf38f5e4731644a3789a73cbbca9e13784bea`다. 처음 받은 170건이 모두 해당 판본과 일치했다. 나머지는 [그라나다 대학의 COD 미러](https://qiserver.ugr.es/cod/)에서 같은 ID와 SVN 판본인 파일을 사용한다. 판본이 바뀌거나 CIF가 온전하지 않으면 제외한다.
5. [좌표 검증](../pxrd/expand/experimental.py)에서 무질서 점유, 선언한 셀 조성과 다른 원소 및 원자 수, 원자당 부피 2 Å³ 미만, 서로 다른 원자 사이 거리 0.55 Å 미만을 제외한다. COD의 실험 조건과 계산 구조의 차이가 크므로 검색에 넣은 효과는 별도로 기록한다.

기존 확장 DB 작업 폴더에서 아래 순서로 실행한다. 입력과 P 로그를 가진 afdb는 CFID-AFLOW-1까지의 작업 경로다. 임시 파일을 위한 희소 파일 지원과 이전 단계의 네이티브 모듈이 필요하다. 미러가 갱신되면 사용 가능한 판본 수가 바뀔 수 있다.

```bash
python -m pxrd.expand.import_db jarvis25
python -m pxrd.expand.precompute --workers 1 jarvis25
python -m pxrd.expand.survey afdb/expanded.db staging/jarvis25.db
python -m pxrd.expand.cod cod
(
  cd afdb
  python -m pxrd.lattice.experimental ../cod/metadata.parquet ../cod/public
  python -m pxrd.lattice.screen ../precision/lattice.txt af1.jsonl ../cod/public \
      --predictions af1-pred.jsonl --workers 2
  python -m pxrd.lattice.cod_cells ../cod/public af1.jsonl af1-pred.jsonl \
      ../cod/chosen --public-mirror ../cod
)
python -W ignore -m pxrd.expand.import_db cod_exp
python -m pxrd.expand.precompute --workers 1 cod_exp
python -m pxrd.expand.survey afdb/expanded.db staging/cod_exp.db
```
