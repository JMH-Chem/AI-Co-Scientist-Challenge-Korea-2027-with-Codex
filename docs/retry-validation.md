# PXRD 재탐색의 개발용 검증 · 2026-12-25

[기준 코드 7e883d2](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/tree/7e883d2) · [이전 공식 결과](../README.md) · [합성 예비실험](retry-pilot.md) · [연구계획서](materials-proposal.md)

## 채점 전 기록

- 이전 개발용 기준은 1,397/2,000(69.85%), 목표는 1,450/2,000(72.50%)이다. 합성 551/720(76.53%)은 실제 상 수에서 단순 템플릿 ID를 비교한 값이다. 두 지표는 분모와 판정 방법이 다르다.
- 기존 실행 폴더가 없어 [고정 공개 자료](expanded-db.md)로 DB와 색인을 다시 만든다. 대회 서버는 참가 인증을 요구했다. 같은 계정의 별도 연구 저장소 커밋 `be4efb116f0defe3b0efe70cb7a7b7c4b9fa55a4`에서 개발용 패키지만 읽었다. 배포 목록의 SHA-256은 `fd340ff524320a5d2e6aad587dec7a0e18d43f39e3e71bb3224dfcee6e371d3f`로 setup.sh와 일치했다. 전체 목록 검사도 통과했다. 원본 채점기의 SHA-256은 `f4855f3620c4affeeea7aa50d830b9865b4d590cc012783ba61dfc876d906565`이다.
- DB 선별에는 입력 원소 목록만 사용한다. MP500 100,315개 중 66,667개가 통과했다. 개발용 신호·정답으로 모델을 학습하지 않는다. 입력에 맞춘 공개 구조군과 개발용 원천 DB가 겹치며, 개발용 자료는 이미 반복 평가했다. 이 비교로 본선 성능을 추정할 수 없다.

## 고정할 비교 조건

1. A는 16경로, 기존 합성 Extra Trees 상 수, 기존 210가지 물리 설정을 그대로 사용한다. 원래 DB의 구조 수, 직접 검색, 상 수 분포, A의 상별 채점 결과를 대조한다.
2. 모든 재탐색은 기존 확률 P(3)+P(4) ≥ 0.5에만 적용한다. 상 수와 비대상 시료의 A 예측은 바꾸지 않는다. B는 32경로, D는 기존 24경로와 LambdaRank 8경로다. D 학습에는 공개 DB에서 별도로 뽑은 합성 3·4상만 사용한다. 같은 학습 모델을 두 상한에 쓴다.
3. B40·B80, D40·D80은 각각 같은 탐색에서 두 순위표를 합친 후 앞 40개와 80개를 사용한다. 40개 목록이 80개 목록의 접두부인지 검사한다. 주 비교는 B80−B40, D80−D40, D80−B80, D40−B40이다.
4. 추가 가설은 A가 추정한 선 모형과 피크 폭으로 잔차를 다시 계산하고, 강한 피크 주변의 가중치를 낮추면 약한 상이 더 잘 남는다는 것이다. 새 탐색을 가중치 유무로 대조한다. 상 수와 최종 물리 판정은 유지한다. 약한 피크의 단순 개수로 상 수를 바꾸지 않는다.
5. 개발용 결과로 설정을 다시 선택하지 않도록 예측을 먼저 고정한다. 공식 채점은 동봉 requirements 전용 환경에서 원본 score_submission.py로 수행한다. 동일 시료의 새 정답·손실 및 1~4상별 완전 복원, DB 부재·탐색 탈락·상 수·최종 순위 오류를 구분한다. 성능 향상과 연구계획서의 독립 검증 통과는 구분한다.

## 채점 전 구현과 재현 절차

- 공개 자료는 MP500, 고정 URL 42개, 공식 PBE 3D 58개 모두 해시를 대조했다. 개발용 패키지는 SHA256SUMS-val의 4,008개 항목을 확인했다. 4 CPU, 메모리 16 GiB, Linux x86-64, Python 3.12.14 환경이다. 학습·추론과 채점 가상환경을 분리했다.
- [학습 목록 생성](../pxrd/search/manifest.py)은 개발용 정답과 무관하게 색인 행을 시드 20261225로 비복원 추출한다. spglib 2.8.0에서 허용 오차 0.1 Å로 찾은 공간군과 대칭 궤도별 Wyckoff 문자 정렬값을 익명 구조군으로 본다. SHA-256 첫 8바이트를 정수로 읽고 7로 나눈 나머지가 0~4인 군만 쓴다. 5·6은 향후 합성 조정·점검용으로 남긴다. 이 근사는 결정학적 동치나 개발용 정답과의 비중복을 보장하지 않는다.
- D는 계산 비용을 고려해 3상 600건, 4상 600건을 학습한다. 계획서의 6,000/1,200/1,200 검증은 이번 실험에 포함하지 않았다. 기존 [혼합물 생성법](../pxrd/search/count.py)과 [부분 조합 채점법](../pxrd/search/retry.py)을 유지했다. MP500에서 합성 36건을 사용한 점검에서 108개 그룹 중 27개에 양·음성이 공존했다. 직렬과 2개 프로세스에서 학습한 LightGBM 모델 문자열이 같았다.
- [U80과 W80](../pxrd/search/guided.py)은 첫 물리 판정에서 추정한 선 모형·폭·영점·격자 변화를 고정하고 32경로를 새로 탐색한다. 관측값과 계산 신호에 대응하는 필터를 적용한다. 전체 DB의 내적은 선형 보간과 합성곱의 전치 연산으로 계산한다. 선별 단계에는 저장된 정규화와 공통 배율을 쓰고, 후보 계수를 다시 맞출 때는 각 신호를 재정규화한다.
- U80은 각도별 가중치를 1로 둔다. W80은 전처리 신호를 추정 폭으로 평활화하고 최댓값으로 나눈 값 e에 대해 관측·계산 신호 모두에 1/√(1+10e)를 곱한다. 강한 피크 주변의 잔차 제곱 기여도는 최대 1/11로 줄어든다. 작은 피크와 잡음의 상대적 기여가 함께 커질 수 있다. 약한 신호의 효과는 W80−U80으로 평가한다.
- 두 조건은 자동 결정 깊이의 A 최종 선택과 각 깊이의 B80 앞 20개를 우선 보존한다. 다음으로 새 순위표를 추가하고 중복이 많으면 B80으로 80개까지 채운다. 최종 판단은 기존 물리 적합으로 통일한다. B80 대비 추가 탐색 비용이 발생한다.
- [비교 실행기](../pxrd/search/paired.py)는 재탐색 시 A의 기존 후보와 계수가 같은지 확인한다. [사후 진단](../pxrd/search/paired_audit.py)은 모든 제출물이 고정된 뒤에만 실행한다. 공식 정답을 제출 후보의 CIF 일대일 매칭으로 검산한다. 한 방식이라도 정답 조합을 보존했다면 DB 포함이 입증된다. 어떤 목록에도 없을 때는 같은 기약 조성의 DB 후보에서 일대일 배정 가능성을 다시 검사한다.

### 실행

개발용 패키지와 [DB 및 색인](expanded-db.md)을 같은 작업 폴더에 준비한다. 기존 결과가 있으면 새 폴더에서 시작한다. 이전 비교 모델의 체크포인트와 실행 결과는 필요하지 않다. 명령은 Linux에서 저장소 루트를 `repo`로 지정하고 **작업 폴더**에서 실행한다.

```bash
export PYTHONPATH="$repo:$PWD"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
uv venv --python 3.12.14 venv
uv venv --python 3.12.14 work
uv pip install --python venv/bin/python -r pxrd-challenge/requirements.txt
uv pip install --python work/bin/python -r pxrd-challenge/requirements.txt \
  scikit-learn==1.10.0 lightgbm==4.6.0 pybind11==3.1.0 \
  h5py==3.16.0 ijson==3.6.0 pyarrow==27.0.0
g++ -O3 -march=native -std=c++17 -fPIC -shared -fvisibility=hidden \
  $(work/bin/python -m pybind11 --includes) "$repo/pxrd/expand/kernel.cpp" -o pxrd_cpu.so
# DB가 없는 경우에만 scripts/setup.sh의 MP500.db 해시를 확인한 뒤 실행
work/bin/python -m pxrd.expand.download
work/bin/python -m pxrd.expand.import_db
work/bin/python -m pxrd.expand.precompute --workers 4
work/bin/python -m pxrd.expand.supplement 4
work/bin/python -m pxrd.expand.merge
# DB가 있는 경우에는 여기서부터 실행
JOBS=4 bash "$repo/scripts/paired.sh"
```

실제 구축에서는 파일별 다운로드·전처리·회절 계산을 겹쳐 실행하고, 병합은 `--wait`로 같은 순서를 지켰다. 개발용 입력을 찾기 전 시작한 무필터 임시 결과는 전부 제외했다. 실행기에서 `runs/frozen.sha256`을 채점 전후에 대조하며, 시료별 예측·후보·점수는 외부 작업 폴더에만 둔다.
