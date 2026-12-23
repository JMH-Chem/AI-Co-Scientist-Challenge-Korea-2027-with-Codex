# Linux CPU 환경에서 다시 실행하기

[결과](../README.md) · [모델과 자료 설명](methods.md)

## 준비

Linux x86-64, Bash, Git, curl, unzip, sha256sum, uv가 필요하다. 이번 실험은 CPU 4코어, 메모리 16 GiB 환경에서 수행했다. 원본 ZIP, 가상환경, 모델, 공개 DB, 중간 산출물과 캐시를 위한 별도 작업 폴더를 권장한다. 원저자 코드, BGMN 실행 파일과 데이터는 각 배포처의 이용 조건을 따른다. 원본 자료와 학습 및 실행 데이터는 Git에 포함하지 않았다.

저장소 루트에서 다음과 같이 실행한다. ZIP 경로는 보유한 파일 경로로 지정한다.

```bash
repo="$PWD"
mkdir -p ../pxrd-work
cd ../pxrd-work
bash "$repo/scripts/setup.sh" "/path/to/[소재분과] 데이터.zip"
PYTHONPATH="$repo" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  work/bin/python -m unittest discover -s "$repo/tests"
bash "$repo/scripts/run.sh"
```

[setup.sh](../scripts/setup.sh)는 대회 ZIP을 풀고 SHA256SUMS-val을 확인한다. 채점용 `venv`에는 동봉 requirements를 설치하고 추론용 `work`에는 [고정 버전 목록](../requirements-cpu.txt)을 설치한다. Python 3.12.14와 PyTorch 2.10.0 CPU를 사용한다. 공개 저장소 2개의 커밋과 외부 파일 3개의 SHA-256을 고정했다. 체크포인트 ZIP 안에 공백으로 시작하는 폴더와 `sepration`이라는 철자가 있어 그대로 읽는다.

[run.sh](../scripts/run.sh)는 신호 라이브러리 생성, 추론, CIF 변환, 공식 채점 및 별도 진단을 순서대로 실행한다. 대회 ZIP의 예제 제출 폴더는 사용하지 않는다. 실제 실험은 독립적인 연산을 일부 동시에 진행했다. BGMN 타임아웃과 부동소수점 연산은 CPU 및 동시 실행 조건에 따라 달라질 수 있다. 모든 실험을 처음부터 시작하려면 빈 작업 폴더를 사용한다. 같은 작업 폴더에서는 아래 파일을 재사용한다.

- `phase.pt`, `guided.pt`, `gate.pt`가 있으면 해당 축소 모델의 재학습을 생략한다. 이 세 파일은 이번 실험에서 훈련한 모델용이다.
- `refinements.jsonl`은 정련을 마친 시료의 기록이다. 같은 자료·후보·정련 설정의 중단된 실행을 이어 갈 때만 재사용한다.

## 기존 제출물만 다시 채점하기

실험 결과 묶음을 풀어 작업 폴더 아래에 `runs/<방법>/predictions.json`과 `runs/<방법>/cifs/`를 둔다. 원본 ZIP의 `pxrd-challenge`와 채점 전용 가상환경만 있으면 된다. 아래는 작업 폴더에서 시작하는 명령이다.

```bash
uv venv --allow-existing --python 3.12.14 venv
uv pip install --python venv/bin/python -r pxrd-challenge/requirements.txt
(cd pxrd-challenge && sha256sum -c --quiet SHA256SUMS-val)
for method in pursuit xdec xdec05 phase combined dara; do
  venv/bin/python pxrd-challenge/score_submission.py "$PWD/runs/$method" > "$method-results.json"
done
```

| 디렉터리 | 의미 |
|---|---|
| pursuit | MP500 직접 검색 |
| xdec | XDecomposer 0.8 |
| xdec05 | XDecomposer 0.5 |
| phase | PhaseDifformer 비유도 축소판 |
| combined | PhaseDifformer 유도·비유도 결합 축소판 |
| dara | 직접 검색 후 Dara/BGMN 제한 정련 |

## 산출물 해석

- `<방법>-results.json`은 표준 출력으로 받은 원본 공식 채점 결과다. `samples`는 시료별 완전 일치 여부다.
- `comparison.csv`에는 공식 정답과 별도 상 개수 정답이 함께 있다. `all`은 2,000건, `fit`과 `fallback`은 Dara에서 각각 유효 적합도가 있었던 시료와 직접 검색을 유지한 시료다. 부분 집합의 비율을 전체 성적으로 해석하지 않는다.
- `counts.csv`는 정답 상 수에 따른 예측 개수 분포다. `missing`은 미제출 수다.
- `coverage.json`은 MP500 기약 조성과 결정구조의 포함 여부를 집계한다. `partial.json`은 정답 상 수별로 맞힌 상 수, 정답 상 수 합계, 제출한 상 수, 한 상 이상 맞힌 시료 수를 담는다. 두 통계 모두 공식 점수에 가산되지 않는다.
