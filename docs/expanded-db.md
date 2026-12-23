# 확장 DB 구축 및 재실험 조건

[DB 확장 실험 결과](expanded-results.md) · [Beam Search 실험](../README.md) · [이전 실험의 모델 설정](methods.md) · [MP500 실험 재현](reproduce.md)

## 확보 범위

원본 출처와 공개 스냅샷이 구별되도록 기록했다. 모든 공개 DB의 모든 시점 자료를 망라한 것은 아니다. 같은 DB에서도 다른 계산 조건과 갱신 시점으로 얻은 구조가 있을 수 있다.

| 자료 | 이번에 읽은 공개 배포본 |
|---|---|
| MP500 | [XDecomposer 릴리스](https://github.com/Licht0812/XDecomposer/releases/tag/d_0.0.1)의 기존 원자 좌표와 격자 |
| Alexandria | [atom-int-team 스냅샷](https://huggingface.co/datasets/atom-int-team/alexandria) 전 30개 Parquet와 [공식 PBE 3D 2025.07.02](https://alexandria.icams.rub.de/data/pbe/2025.07.02/) 전 58개 압축 파일. 스냅샷과 같은 mat_id는 한 번 읽는다. |
| Materials Project | [Matbench Discovery](https://doi.org/10.6084/m9.figshare.22715158)의 2023-02-07 계산 구조 엔트리와 [atom-int-team 배포본](https://huggingface.co/datasets/atom-int-team/materials-project) 전 6개 Parquet. 서로 다른 형상도 보존하기 위해 MP ID만으로 합치지 않았다. |
| OQMD | [materials-toolkits](https://huggingface.co/datasets/materials-toolkits/oqmd)의 1.8 버전 all.hdf5와 all_index.parquet. 원본 SQL에서 엔트리별로 선정된 계산 구조를 사용한다. |
| AFLOW | [JARVIS 제공 CFID-AFLOW-2](https://doi.org/10.6084/m9.figshare.13215308)에서 atoms와 auid를 사용한다. 현재 AFLOW 전체를 실시간으로 조회한 결과와 범위가 다르다. |
| JARVIS-DFT | [2022-12-12 3D 자료](https://doi.org/10.6084/m9.figshare.6815699)의 원자 좌표와 격자 |
| WBM | [Matbench Discovery](https://doi.org/10.6084/m9.figshare.22715158)의 2022-10-19 WBM 계산 구조 엔트리 |

[고정한 URL과 파일 해시](../pxrd/expand/sources.json) 및 [Alexandria 원본 해시](../pxrd/expand/alexandria.sha256)를 참고한다. Hugging Face 세 배포 페이지에는 CC BY 4.0으로 표시되어 있다. 각 원 DB와 파일의 이용 조건 및 인용 요구사항은 출처별로 확인한다. 이 저장소에는 원자료와 구조 파일을 커밋하지 않는다.

## 필터와 중복의 정의

1. 검증 입력의 원소 목록을 비트 집합으로 바꾸고, 각 공개 구조의 원소가 모두 들어 있는 시료가 하나 이상 있을 때만 사용한다. 단일·다상 구분이나 정답 CIF를 참조하지 않는다. 성분이 일부 원소만 설명하는 경우도 후보가 된다. 이 DB를 다른 원소 목록에 사용하려면 원자료 단계부터 다시 필터링한다.
2. 원자 번호, 분율 좌표, 세 격자벡터로부터 [구조 서명](../pxrd/expand/kernel.cpp)을 만든다. 축 순열과 부호 조합 48개를 비교하고, 가장 드문 원소의 각 원자를 원점으로 옮겨 단위셀 내부로 감싼다. 원소와 좌표를 정렬해 사전순 최소 표현을 고른다. 길이는 0.0001 Å, 각도 코사인과 분율 좌표는 0.00001 간격으로 반올림한다. 이 표현의 BLAKE2b 128비트 요약값이 같은 경우에만 한 구조로 합친다.
3. [고정 순서](../pxrd/expand/merge.py)에서 먼저 들어온 좌표를 남기고 나머지 출처는 aliases에 기록한다. 같은 조성의 다른 결정형은 남길 수 있다. 일반 정수 기저 변경, 원시셀과 초격자 간 변환, 다른 DFT 이완 결과를 포괄하는 전역 결정학적 동치 판정까지 수행하지는 않았다. 같은 물질의 유사 구조가 여럿 남을 수 있으며 반올림 경계에도 영향을 받는다.
4. 각 구조에 대해 5–90° 구간의 반사 강도를 계산한다. 원래와 같은 0.02° 격자와 표준편차 0.10°의 가우시안, L2 정규화를 쓴다. 세기가 최댓값의 10⁻¹² 이하인 수치 잡음을 제외하고 정규화된 선 스펙트럼을 저장한다. 대칭 가우시안 합성곱을 관측 쪽에 적용하므로 후보별 4,251개 값을 전부 저장할 필요가 없다. 산란인자와 삼각함수는 보간표를 사용한다. 기존 MP500 4,096개 무작위 표본에서 기존 회절 계산과 최저 코사인 유사도 0.99999982, 최대 점별 절대 오차 4.48 × 10⁻⁸ 이하였다.
5. 검증 정답과 비교하는 [상한 진단](../pxrd/expand/audit.py)은 추론과 별도 프로세스에서 실행한다. 기약 원자비가 같은 구조의 CIF를 실제 제출 형식으로 변환했다가 읽고, 공식 StructureMatcher 조건을 적용한다. 부피는 탐색 순서만 정한다. 같은 조성의 정답이 m개면 각 정답에 매칭되는 후보를 m개 찾을 때까지만 검사해도 일대일 배정 가능 여부가 보존된다. 다른 정답이 차지할 수 있는 후보는 최대 m−1개이기 때문이다. 정답별 후보 목록은 남기지 않는다.

## 동일 조건 비교

이전 실험의 XDecomposer, PhaseDifformer 축소판 가중치, 전처리, 후보 선택 기준, 상 개수 결정, Dara 정련 설정은 고정했다. 후보 DB를 입력으로 받지 않는 XDecomposer와 비유도 PhaseDifformer의 분해 결과는 그대로 읽어 확장 DB에서 구조를 새로 선택한다. 결합 PhaseDifformer는 단계별 후보가 달라지므로 신뢰도 계산과 확산 추론부터 다시 실행한다. 직접 검색과 Dara 후보 조합도 모두 다시 산출한다.

이번 실행에서는 자료 수집과 독립적으로 일부 BGMN 적합도를 미리 계산했다. 최종 원소 후보군에서 다시 선택된 두 가설의 순서와 모든 구조 ID가 같고, DB의 원자·좌표·셀 등 전체 레코드와 관측 입력도 같은 경우에만 적합도를 재사용했다. 아래 스크립트는 완성한 DB에서 모두 계산한다. BGMN 시간제한과 CPU 부하에 따라 일부 실패·복귀 건수는 달라질 수 있다.

## 실행

먼저 [이전 실험](reproduce.md)을 수행한 작업 폴더를 준비한다. Linux x86-64, g++, uv와 별도 저장 공간을 사용한다. 기존 작업 폴더는 유지하고 새 폴더에서 시작한다. 원본 ZIP은 새 저장소에 올리지 않는다.

```bash
repo="$PWD"
mkdir -p ../pxrd-expanded
cd ../pxrd-expanded
bash "$repo/scripts/expand.sh" /path/to/previous-pxrd-work
```

[expand.sh](../scripts/expand.sh)는 이전 가상환경에 h5py와 ijson을 추가하고, 외부 파일 해시를 검증하고, C++ 확장을 컴파일하고, DB와 검색 인덱스를 만든 다음 [재평가](../scripts/evaluate_union.sh)한다. 대회 패키지의 공식 채점기는 전용 venv에서 실행한다. 다른 설정이나 데이터로 실험할 때는 기존 작업 폴더의 정련 기록과 섞이지 않도록 새 작업 폴더를 사용한다.

### SQLite 구조 조회

압축 DB를 풀면 일반 SQLite 파일이 된다. systems의 id와 제출 CIF 파일명의 숫자가 대응한다. source와 label은 대표 레코드의 출처와 원본 ID다. aliases는 중복으로 제외된 원본 ID를 같은 id에 연결한다. numbers는 little-endian int32, positions와 cell은 little-endian float64로 저장되며 좌표는 Å 단위의 직교좌표다. formula는 기약 원자비를 정렬된 원자 번호 바이트로 나타낸다.

```python
import sqlite3
from pxrd.library import get_structure

db = sqlite3.connect("file:expanded.db?mode=ro", uri=True)
key = 1
print(db.execute("select source, label from systems where id=?", (key,)).fetchone())
print(db.execute("select source, label from aliases where id=?", (key,)).fetchall())
get_structure(db, key).to(filename=f"union_{key}.cif")
```

DB만으로 구조를 읽을 수 있다. 고속 검색을 다시 하려면 sparse.bin, spans.bin, chemistry.json과 빌드된 pxrd_cpu.so도 필요하다. 재현 스크립트가 이 파일들을 생성한다.

## 단계별 상한과 오류 해석

[누적 실험](../pxrd/expand/progressive.py)은 최종 DB의 대표 좌표와 중복 연결을 고정한 채 MP500, 두 Materials Project 배포본, Alexandria, OQMD, AFLOW, JARVIS, WBM 순서로 출처를 추가한다. 같은 구조가 여러 출처에 있으면 이 순서에서 처음 등장한 단계부터 사용한다. 따라서 단계별 후보 수는 DB의 대표 ID가 속한 출처별 건수와 다를 수 있다. 각 단계에서 원자비를 먼저 확인하고 그 단계까지 사용할 수 있는 후보만으로 일대일 매칭을 검사한다. 각 추가분은 앞선 자료와의 중복 정도에 따라 바뀐다. 하나의 DB만 단독으로 썼을 때의 수치로 해석할 수 없다.

두 번의 상한 계산은 후보를 검사하는 순서가 다르다. [결과 검증](../pxrd/expand/compare.py)에서 두 계산의 최종 시료 및 개별 상 일치 수가 같은지, 맞힌 시료가 모두 최종 상한 집합 안에 있는지, 같은 검증 ID로 계산한 전후 증감이 정답 수 차이와 일치하는지 확인한다. [개별 상 진단](../pxrd/partial.py)은 제출한 CIF를 다시 읽어 일대일로 짝을 지은 뒤 시료별 완전 일치 여부가 모든 공식 판정과 같은지 검사한다.

| 산출물 | 기록 내용 |
|---|---|
| `delta.csv` | 기존·확장 정답 수와 비율, %p 차이, 상 수 일치 건수, 일치한 개별 상, 새 정답과 잃은 정답. ceiling은 상한이며 gains와 losses는 계산하지 않는다. |
| `databases.csv` | 배포본별 원본 수, 중복 ID, 읽은 구조, 원소 조건 통과, 구조 중복과 대표 수. Alexandria는 두 배포본의 공통 ID를 제외한 rows를 합산한다. |
| `progressive.csv` | 출처를 차례로 더했을 때 후보 수와 상 개수별 누적 상한 |
| `errors.csv` | 정답 조합이 없음, 조합은 있지만 상 수가 틀림, 상 수는 맞지만 구조가 틀림, 전부 맞음의 네 집단. 중복 없이 시료 전체를 나눈다. |
| `comparison.csv`, `counts.csv` | 방법별 공식 채점 집계, 상 수 추정의 혼동행렬과 정련 성공 여부별 통계 |
| `coverage.json`, `partial.json` | 구조 포함률과 상 단위 일치 수. 공식 점수는 시료별 완전 일치만 인정한다. |

### 결과 파일 재채점

[재채점 명령](reproduce.md#기존-제출물만-다시-채점하기)과 같은 경로를 사용한다. 대회 폴더가 이전 실험 경로로 연결되어 있을 때도 확장 실험의 예측을 읽도록 현재 작업 폴더에서 절대 경로로 `runs/<방법>`을 지정한다. 예측과 참조 CIF의 파일명을 연결하는 표가 없어도 재채점할 수 있다.

## 그림과 검색용 파일

`progressive.csv`, `coverage.json`, `pursuit-results.json`을 만든 뒤 Noto Sans CJK 글꼴이 있는 Linux 환경에서 `work/bin/python -m pxrd.expand.figure`로 비교 그림을 다시 그릴 수 있다. 글꼴 경로는 `--font-dir`로 지정한다.

이미 구축한 DB와 인덱스를 이용하려면 새 작업 폴더에 `expanded.db`, `spans.bin`, `sparse.bin`, `chemistry.json`, `source_stats.json`을 함께 둔다. DB와 인덱스는 같은 실행에서 생성된 것을 사용한다. 해시를 확인한 뒤 `expand.sh`를 실행하면 원본 DB 다운로드와 병합을 건너뛴다. 평가 결과만 보려면 압축 DB나 검색 인덱스를 준비할 필요가 없다.
