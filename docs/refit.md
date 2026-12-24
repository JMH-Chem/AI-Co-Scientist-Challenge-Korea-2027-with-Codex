# PXRD 후속 검증 · 정밀 회절선과 상 수 판정

[앞선 개발용 검증](retry-validation.md) · [기존 공개 구조 자료](expanded-db.md) · [연구계획서](materials-proposal.md)

## 1차 기록 · 개발용 추가 채점 전

2026-12-25 KST. 추가 정확도 개선 요청에 따라 W80의 1,475/2,000(73.75%)을 비교 기준으로 삼는다. 525건의 첫 실패는 DB 부재 314건, 탐색 탈락 93건, 상 수 42건, 순위 오류 76건이었다. 공식 정답은 동결된 예측의 채점과 사후 집계에만 쓴다. 기초 연구 브랜치의 기존 구현과 DB, 공식 채점기는 보존한다.

- 공개 구조 추가분의 효과를 같은 탐색 조건으로 비교한다. 대회나 PXRDBench의 정답 구조 및 분할 목록을 검색용 자료로 사용하지 않는다.
- 좁은 피크에서 0.02° 격자의 반올림을 줄이고, Cu 이중선과 단일선, 공통 피크 폭, 각도별 배경, 계수 잡음을 반영한다. 후보를 추가할 때 약한 피크와 원소 설명력이 어떻게 바뀌는지 추적한다.
- 기존 상 수를 고정한 경우와 1~4상에서 독립적으로 구한 적합도로 상 수를 결정한 경우를 분리한다. 합성 학습·조정 후 설정을 고정해 별도 합성 점검과 개발용 공식 채점을 한다. 한 시료의 상 수와 모든 결정구조가 일대일로 맞을 때만 공식 정답으로 센다.
- 개발용 입력의 무표지 통계와 이미 공개한 집계에서 가설을 세웠다. 이 검증 자료에는 이미 반복 평가한 이력이 있다. 개발용 성적과 본선 일반화 가능성을 구분한다.

### 추가 구조의 출처와 확인

기존 [CFID-AFLOW-2](https://doi.org/10.6084/m9.figshare.13215308)에 이어 [JARVIS의 CFID-AFLOW-1 v2](https://doi.org/10.6084/m9.figshare.13215302.v2)를 별도로 확인했다. 원래의 AFLOW 전체 배포본을 뜻하지 않는다. 원자 좌표와 격자를 제공하며, 공개 파일 25453256의 크기 2,970,736,633바이트, MD5 `d4736d262c210cb668860512c385ec55`와 [SHA-256](../pxrd/expand/additions.json)을 대조했다. 400,000개 중 입력 원소 조건을 통과한 335,018개를 기존 방식으로 변환했다.

[추가 병합](../pxrd/expand/append.py)은 기존 DB를 새 폴더에 복사하고 같은 기약 조성의 장식 단위셀 서명을 다시 계산한다. 중복 구조 24,002개를 출처 별칭으로 연결하고 311,016개를 끝에 추가했다. 서명은 좌표 반올림 오차에 민감하며 StructureMatcher의 동치 판정과 다르다. 기존 이진 색인 두 개와 새 파일의 앞부분은 바이트 단위로 같았다. 원본 DB와 구조 번호를 유지했다.

| 점검 항목 | 기존 | 추가 후 |
|---|---:|---:|
| 대표 구조 | 3,983,209 | 4,294,225 |
| 중복 출처 | 215,987 | 239,989 |
| 원소 집합 | 127,219 | 127,219 |
| 저장한 회절선 | 480,160,488 | 499,415,882 |

SQLite quick_check, 연속 ID, 전체 회절선 오프셋과 크기, 원소 집합, 출처별 합계 및 기존 확장 DB 테스트 7개가 통과했다. 새 expanded.db와 sparse.bin의 SHA-256은 각각 `08cff8e04f7c1f809bbdf9a0ad2ff2700dd03aa81d4629b671dbea895436c872f`, `67148fd47fdf3d6b494f9d5977de8476a2683cf980327431b66e10a2d7b9c21c`이다.

### 합성 검증의 사전 분할

기존 DB의 구조를 비복원 추출했다. [분할 코드](../pxrd/refit/partition.py)는 새 자료의 학습·조정·점검에 동일 익명 구조군이 두 번 배정되지 않도록 한다. spglib 2.8.0, 허용 오차 0.1 Å로 정한 공간군과 각 대칭 궤도의 Wyckoff 문자 정렬값을 사용한다. 기존 D 실험과 동일하게 SHA-256의 첫 8바이트를 7로 나눈 나머지 0~4, 5, 6에 따라 나눈다. 이 근사 분할은 서로 다른 대칭 허용 오차에서의 동치나 과거 상 수 모델 및 개발용 구조와의 비중복을 보장하지 않는다. 검색 후보로는 전체 DB를 열어 둔다.

- 시드는 20261226이다. 구조당 원소 1~6종, 원자 1~120개로 제한했다. 흔한 삼원소 후보는 추출 확률을 0.36배로 줄이고, 한 익명 구조군은 각 분할의 총 상 수 중 1/60 이하로 제한했다. 공개 상 수 비율 3대1대1대1을 따른다.
- 읽는 것은 공개 DB와 색인이다. 이 DB 자체는 개발용 입력의 원소 조건으로 선별돼 있다. 개발용 정답은 물론 시료 ID, 상 수, 패턴도 구조군 분할에는 들어가지 않는다. 합성 구조 목록은 0부터 시작하는 색인 행 번호다.
- 아래 해시는 학습 신호 생성과 평가 전에 정한 목록을 나타낸다. 과거 합성 76.53%는 다른 템플릿과 지표를 사용했다.

| 구분 | 시료 | 서로 다른 구조 | 익명 구조군 | 목록 SHA-256 |
|---|---:|---:|---:|---|
| 학습 | 6,000 | 12,000 | 2,366 | `0f13008ba73a0c885d4fa4f99eff6b8094d7fac213ea4c77c0a134511fbb6b93` |
| 조정 | 1,200 | 2,400 | 456 | `273dfb749ca70c263a03a2d1d247ff8adb86936317898e98b76ecad3d7e3a80d` |
| 독립 점검 | 1,200 | 2,400 | 488 | `f9586af1130e845b14ac161841b7ca37811115d23a3d25e6805523df3d055f53` |

### 준비 명령

[이전 환경](retry-validation.md#실행)에서 repo를 저장소의 절대 경로로 두고 기존 DB를 푼 실행 폴더에서 시작한다. 새 모듈이 우선 로드되도록 작업 폴더에서 다시 컴파일한다. 자료와 로그는 Git 외부에 보관한다.

```bash
export PYTHONPATH="$repo:$PWD"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PATH="$PWD/work/bin:$PATH"
g++ -O3 -march=native -std=c++17 -fPIC -shared -fvisibility=hidden \
  $(python -m pybind11 --includes) "$repo/pxrd/expand/kernel.cpp" -o pxrd_cpu.so
mkdir -p raw
python -c 'import json, pathlib, pxrd.expand.download as d
extra = json.loads(pathlib.Path(d.__file__).with_name("additions.json").read_text())
d.download(("aflow1.zip", extra["aflow1.zip"]))'
python -m pxrd.expand.import_db aflow1
python -m pxrd.expand.precompute --workers 1 aflow1
python -m pxrd.expand.append afdb aflow1
(cd afdb && sha256sum -c union.sha256)
python -m pxrd.refit.partition split --workers 3
```

DB 확장 전후를 구분하기 위해 합성 목록은 반드시 기존 3,983,209개 색인으로 생성한다. 실제 작업에서는 같은 다섯 파일을 심볼릭 링크한 별도 폴더에서 새 커널의 합성·추론 실험을 진행했다.
