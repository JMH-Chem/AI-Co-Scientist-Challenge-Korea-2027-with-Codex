# 개발용 PXRD 실험 재현

공개 구조 DB와 합성 학습 중간 결과가 있는 경우의 실행 절차다. [원래 DB](expanded-db.md), [합성 생성과 모델 학습](refit.md), [공개 자료의 선별 조건](public-search.md), [원형 추출과 보정](extension.md)에서 과정을 확인할 수 있다. 본선 자료는 공개되지 않았다. 여기서 사용한 원소 필터와 격자 선별 결과는 개발용 2,000건에 맞춰 만들어졌다. 새 입력에서는 원소 조건과 격자 검색부터 다시 계산한다.

[고정 J의 새 관측 추론 및 순서 점검](forward.md) · [수록 자료가 다른 관측에 의존한 범위](acquisition.md)

## J BANDS 빠른 확인

[공식 개발용 1,769/2,000건(88.45%)](bands.md)과 [첫 실패 구분](bands.md#j-bands의-첫-실패와-개별-상-대응)을 확인할 때 쓴 ZIP은 `pxrd-JBANDS-dev.zip`이다. 대회 패키지와 채점용 Python은 [환경](#환경)에 맞춘다. 저장 경로는 기존 파일이나 폴더와 겹치지 않게 정한다. 한 개의 예측 ZIP만 다시 채점하려면 공개 검색 DB나 추론 환경은 필요 없다.

```bash
bash "$repo/scripts/grade_j_reindex.sh" "$archive_dir/pxrd-JBANDS-dev.zip" \
    "$dev" "$root/score/bin/python" "$root/grade-j-bands" bands
```

| DB·방법 | 예측 ZIP 크기 | 제출 상 / CIF | 예측 ZIP SHA-256 | 채점 인자 |
|---|---:|---:|---|---|
| J BANDS | 2,852,998 | 4,004 / 4,000 | `56e2ba775d350c06238bdd3674e4c4b9586485453f1a70fdd061fa18fd78c859` | `bands` |
| J WYCKOFF | 2,852,610 | 4,004 / 4,000 | `72abe11988f86d735ae3ff8091b4d3934f6b68390db69a109b700fb0af19829c` | `wyckoff` |
| N BANDS | 2,856,569 | 4,008 / 4,004 | `3a0b075cda9e747930476c2ad7d3d2569272f7b0adf3b10a930ad80b80561be4` | `n-bands` |
| N WYCKOFF | 2,856,132 | 4,008 / 4,004 | `fe6a1e2c295e757a6ce512f20aecc182fb67f61736dfedde1ad5047b9a3af137` | `n-wyckoff` |

[채점 스크립트](../scripts/grade_j_reindex.sh)로 위 네 ZIP을 각각 새 폴더에 풀어 독립적으로 재채점했다. J BANDS 1,769건, J WYCKOFF 1,768건, N BANDS 1,764건, N WYCKOFF 1,763건을 맞혔다. 네 실행에서 각각 원래 폴더를 채점한 결과와 2,000건의 개별 판정이 담긴 JSON 전체가 바이트까지 일치했다. pymatgen의 CIF 좌표 반올림 경고는 J에서 각 18회, N에서 각 17회 나왔다. 반올림을 막으려고 공식 코드를 수정하지 않았다. J BANDS의 결과 SHA-256은 `358ee5088ac9378e9f96e7d841fad03de05f6bf2db901bcf7f0a9bdecb4b53ed`이다.

### 여섯 보관본으로 J BANDS 재생성

[기존 네 보관본](j-reindex-archives.sha256)에 [추가 원형 두 보관본](wyckoff.md#로컬-연구용-원형-보관본)을 더한다. 이 환경에서 `check-bands`로 여섯 SHA-256을 검증했다. 재생성은 [추론 환경](#환경)에서 실행한다. `bands-compact`는 [임시 DB 정리 조건](#공간을-절약해-압축본부터-재현하기)을 사용한다. 공간이 충분하면 `bands`로 바꿔 병합 중간 파일을 유지한다. 같은 위치의 `wyckoff-compact`와 `wyckoff`는 별도 비교용이다. 두 방법은 VARIANTS에서 각각 출발한다. WYCKOFF의 최종 제출이 BANDS의 입력으로 쓰이지 않는다.

```bash
bash "$repo/scripts/replay_j_study.sh" check-bands "$archive_dir"
bash "$repo/scripts/replay_j_study.sh" bands-compact "$archive_dir" "$dev/inputs" "$root/isolated-j-bands" 2
# 추론과 해시 대조를 마친 후에 채점용 Python을 사용한다.
bash "$repo/scripts/grade_j_reindex.sh" "$root/isolated-j-bands/proof/bank/jbands.zip" \
    "$dev" "$root/score/bin/python" "$root/grade-replayed-j-bands" bands
```

이미 J 또는 N에서 VARIANTS까지 별도 추론을 마쳤다면, `proof`에 `precision`과 `bank`가 있는 상태에서 아래 부분만 실행해도 된다. [접근 관찰기 설정](#새-작업-경로에서-입력-접근을-확인하는-방법)은 앞선 재현과 같다. [재현 스크립트](../scripts/replay_motifs.sh)가 DB, 관측, 원형, 기존 예측 파일 및 최종 ZIP 해시를 대조한다. N에서는 마지막 두 줄의 `j`만 `n`으로 바꾼다.

```bash
echo "e3a79f3fb4dd39217236bd7c5e216e65641e35aa9bfc1a530d89dff15cec5224  $archive_dir/pxrd-wyckoff-templates.tar.zst" | sha256sum --check -
tar --zstd -xkf "$archive_dir/pxrd-wyckoff-templates.tar.zst" -C "$proof" precision/wyckoff.json
cd "$proof/bank"
bash "$repo/scripts/replay_motifs.sh" j bands 1
bash "$repo/scripts/replay_motifs.sh" j wyckoff 1
```

## J VARIANTS 빠른 확인

[추가 원형](#선택-실험용-보충분)으로 5건을 교체한 [J VARIANTS](axial-index.md#j의-variants-공식-개발용-채점)는 1,765/2,000건을 완전히 복원했다. 예측과 정답을 분리한 뒤 대회 채점용 가상환경과 ZIP만으로 재검증할 수 있다. 대회 패키지와 채점용 Python은 [환경 절](#환경)의 경로다. 다음 명령은 비어 있는 새 경로를 만들며 기존 결과는 덮어쓰지 않는다.

```bash
bash "$repo/scripts/grade_j_reindex.sh" "$archive_dir/pxrd-JVARIANTS-dev.zip" \
    "$dev" "$root/score/bin/python" "$root/grade-j-variants" variants
```

J VARIANTS의 ZIP을 별도 폴더에 풀어 채점했다. 전체 결과는 원래 폴더에서 채점한 결과와 바이트 단위로 일치했다. 상 4,004개에 대응하는 CIF가 4,000개다. 별도 비교인 N VARIANTS에는 상 4,008개와 CIF 4,004개가 있다.

| 검증 대상 | SHA-256 |
|---|---|
| J VARIANTS의 동결 목록 | `3595c02c2928c30545bc8c8c747770179b4d321579d8821c0d4ef65029eed685` |
| J VARIANTS의 ZIP 2,852,540바이트 | `18b8e6d6340b7d9f9284a2b89e2e31da2ce63b267a8d7e475432c2480a3ad50b` |
| J VARIANTS의 개발용 채점과 ZIP 독립 재채점 | `6e3f13cc95b7a6a8f929fc1214008a3fa4acbb624b7a2bbb17e9e2ca9fed327a` |
| N VARIANTS의 ZIP | `75b2a9aecee5aabeeaea3689df9ece41e6773ca4467783536900181608063a1c` |

위 명령으로도 1상 947건, 2상 302건, 3상 263건, 4상 253건을 재확인했다. pymatgen의 CIF 좌표 반올림 경고 18개가 있었고 판정은 2,000건 모두 같았다.

입력에서부터 예측하려면 아래 [J REINDEX의 환경과 네 보관본](#j-reindex-빠른-확인)에 [추가 원형 보관본](#선택-실험용-보충분) 하나를 더 준비한다. `check-variants`로 다섯 보관본의 SHA-256을 확인했다. `variants`는 `all`이 검증한 J REINDEX의 출력에서 [추가 원형 비교](../scripts/replay_variants.sh)까지 이어 간다. 이미 `all`을 완료했다면 별도 새 경로에서 전부 다시 시작할 필요 없이 같은 추론 환경으로 그 다음 단계만 실행할 수도 있다.

```bash
bash "$repo/scripts/replay_j_study.sh" check-variants "$archive_dir"
bash "$repo/scripts/replay_j_study.sh" variants "$archive_dir" "$dev/inputs" "$root/isolated-j-var" 2
# 추론을 마친 뒤 아래 명령으로 ZIP과 결과를 검증한다.
bash "$repo/scripts/grade_j_reindex.sh" "$root/isolated-j-var/proof/bank/jvariants.zip" \
    "$dev" "$root/score/bin/python" "$root/grade-replayed-j-var" variants
```

[REINDEX](#j-reindex-재현)까지 완료한 별도 N 또는 J 작업 경로에서는 다음 명령을 사용한다. 진단과 정답을 분리하고 아래 설명에 따라 환경 변수를 설정한 상태여야 한다. 이 단계는 기존 동결 목록과 CIF를 다시 검증한 후 두 추가 결과의 해시가 각각 등록된 목록과 ZIP에 맞아야 성공한다. 압축 해제와 DB 결합부터 시작한 별도의 전체 실행은 [디스크 사용량을 줄인 방식](#다섯-보관본에서-다시-병합한-결과)으로 완료했다.

```bash
# proof 폴더에 bank와 precision이 있다. bank로 들어가기 전에 추가 파일 하나만 푼다.
tar --zstd -xkf "$archive_dir/pxrd-variants-templates.tar.zst" -C "$proof" precision/variants.json
(cd "$proof/bank" && bash "$repo/scripts/replay_variants.sh" j 2)  # N이라면 j 대신 n
```

## J REINDEX 빠른 확인

[2,000건 중 1,762건을 복원한 제출물](axial-index.md#j의-reindex-공식-개발용-채점)의 점수만 다시 확인할 때는 ZIP과 대회 개발용 패키지 및 패키지에 맞춘 채점 환경만 필요하다. 예측 DB를 읽지 않는다. [채점 스크립트](../scripts/grade_j_reindex.sh)가 등록한 ZIP과 대회 해시 목록, 패키지 안의 개별 파일을 검증한다. 빈 경로를 새로 만들고 ZIP을 풀어 대회 채점기를 실행한 뒤 결과 JSON 전체의 해시가 같을 때만 점수를 출력한다. 이미 존재하는 출력 경로를 지정할 수 없다.

```bash
repo=$(git rev-parse --show-toplevel)
dev=/absolute/path/to/pxrd-challenge
archive_dir=/absolute/path/to/archives
root=/absolute/path/to/workspace
# 아래 환경 절의 score 가상환경과 등록한 ZIP을 사용한다.
bash "$repo/scripts/grade_j_reindex.sh" "$archive_dir/pxrd-JREINDEX-dev.zip" \
    "$dev" "$root/score/bin/python" "$root/grade-j"
```

새 경로에서 이 명령을 실행해 1상 946건, 2상 302건, 3상 262건, 4상 252건, 전체 1,762/2,000건을 재현했다. 결과 JSON의 SHA-256은 [첫 채점](#j-reindex-재현)과 같았다. 대회 패키지의 pymatgen이 CIF 분율 좌표를 유한 정밀도 때문에 이상적인 값으로 반올림한다는 경고 18개를 출력했다. 채점 코드는 수정하지 않았다.

처음부터 예측하려면 [환경](#환경)을 준비하고 [네 보관본의 목록](j-reindex-archives.sha256)에 표시한 파일을 같은 폴더에 놓는다. 압축 파일은 합계 4,534,036,744바이트다. 풀고 병합할 때 기본 DB와 N·H·J의 SQLite 사본 및 각 단계의 중간 파일도 저장할 공간이 필요하다. `archive_dir`와 `dev`는 실제 경로로 바꾼다. 공개 원자료별 라이선스는 [기본 DB](expanded-db.md), [공개 구조 보강](public-search.md), [NOMAD](nomad.md), [원형 출처](reindex-sources.md)를 따른다.

```bash
# 환경 절의 절대 경로 및 환경 변수를 먼저 지정한다.
bash "$repo/scripts/replay_j_study.sh" check "$archive_dir"
bash "$repo/scripts/replay_j_study.sh" all "$archive_dir" "$dev/inputs" "$root/isolated-j" 2
# 추론 완료 후 따로 채점한다.
bash "$repo/scripts/grade_j_reindex.sh" "$root/isolated-j/proof/bank/jreindex.zip" \
    "$dev" "$root/score/bin/python" "$root/grade-replayed-j"
```

[재현 스크립트](../scripts/replay_j_study.sh)의 `check`는 압축 파일 4개를 읽어 SHA-256을 확인한다. `all`은 같은 검증 후 두 입력을 복사하고 N, H, J를 원래 순서로 만든 뒤 아래 [J REINDEX 재현](#j-reindex-재현)의 WINDOW, RECONSIDER, REINDEX 명령을 차례로 수행한다. `all`을 `build`로 바꾸면 DB까지 만들고 멈춘다. 기존 경로에는 쓰지 않는다. 추론 단계는 CPython에서 관찰할 수 있는 일부 파일 접근을 [감시](#새-작업-경로에서-입력-접근을-확인하는-방법)하며 이를 운영체제 격리로 볼 수는 없다.

현재 환경에서 `check`로 네 압축본을 다시 검증했다. 병합된 J에서 시작한 별도 재현과 ZIP 재채점은 각각 아래에 기록한다. 새 경로에서 압축 해제부터 모두 실행하는 `all` 명령 전체는 이번 환경에서 재실행하지 않았다.

## 환경

Linux x86-64, GNU tar, zstd, g++, uv를 사용했다. 실험 폴더와 Git 저장소를 구분한다. 아래 예시는 Bash에서 실행하며 `dev`는 대회에서 제공하는 개발용 패키지의 절대 경로다. 예측 단계에는 `inputs`만 연결한다.

```bash
repo=$(git rev-parse --show-toplevel)
dev=/absolute/path/to/pxrd-challenge
mkdir ../pxrd-replay
cd ../pxrd-replay
root=$PWD
uv venv --python 3.12.14 work
uv venv --python 3.12.14 score
uv pip install --python work/bin/python -r "$repo/requirements-refit.txt"
uv pip install --python score/bin/python -r "$dev/requirements.txt"
export PATH="$root/work/bin:$PATH"
export PYTHONPATH="$root/native:$repo"
export PYTHONSAFEPATH=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
bash "$repo/scripts/build_refit.sh" "$root/native" "$root/work/bin/python"
```

[작업용 48개 패키지](../requirements-refit.txt)는 Python 3.12.14에서 호환성을 확인했다. [빌드](../scripts/build_refit.sh)는 새 폴더에 `pxrd_cpu`, `pxrd_response`, `pxrd_lattice`, `pxrd_rings`, `pxrd_centering`을 컴파일한다. CPU에 맞춰 최적화하므로 다른 장치에서는 다시 빌드한다. 채점용 인터프리터를 분리하고 공식 패키지의 코드는 수정하지 않는다.

## 자료 복원

기본 보관본은 [3,983,209개 DB와 색인](retry-validation.md#db-재구축-결과)이다. 추가 보관본의 `staging`에는 새 공개 구조의 처리 결과만 들어간다. `precision`에는 합성 학습 목록, 원본 포함·누락 훈련용 적합 기록, 격자 선별 모델과 익명 원형이 들어간다. [보관 스크립트](../scripts/package_additions.sh)는 지정된 파일만 묶고 압축을 다시 풀어 각 파일의 해시를 검증한다. 보관본은 Git에 업로드하지 않는다. 외부 사용 시에는 원자료별 라이선스와 인용 조건을 확인한다.

```bash
mkdir base additions
tar --zstd -xf /path/to/pxrd-db-3983209.tar.zst -C base
tar --zstd -xf /path/to/pxrd-db-extensions.tar.zst -C additions
(cd base && sha256sum --quiet --check union.sha256)
(cd additions && sha256sum --quiet --check additions.sha256)
# 최초 AFLOW-1 확장의 FCA를 재현하는 예시
tag=af
arm=fca
bash "$repo/scripts/replay_bank.sh" base additions "$tag" "$tag" share
(cd "$tag" && bash "$repo/scripts/check_refit.sh")
```

| DB 인자 | 3,983,209개 이후 추가 순서 |
|---|---|
| af | CFID-AFLOW-1 |
| n | af에 NOMAD 2차 이완, Alexandria PBEsol, SCAN, MP 2026-09-28 BY-C |
| extended | n에 OQMD 2021년판 차이, JARVIS-DFT 2025년판, COD 실험 구조 |

[복원 명령](../scripts/replay_bank.sh)의 `share`는 기본 보관본의 회절선을 링크한다. 이때 기본 DB 폴더는 이동하거나 수정하지 않는다. `full`은 전체 회절선을 복사해 독립된 폴더를 만든다. 병합 경로와 조각 수가 달라도 기존 ID와 구조는 그대로 유지해야 한다. `logical_lines_sha256`은 분할을 무시한 전체 회절선의 해시다. [검사 명령](../scripts/check_refit.sh)은 검색·DB·격자·원형 생성 시험을 수행한다. 과거 Dara·PhaseDifformer 파이프라인은 [별도 환경](reproduce.md)을 사용한다.

## 예측과 동결

```bash
cd "$root/$tag"
bash "$repo/scripts/replay_predict.sh" "$root/additions" "$dev/inputs" "$tag" "$arm" 3
sha256sum "runs/$tag$arm.sha256"
sha256sum --quiet --check "runs/$tag$arm.sha256"
python -m pxrd.refit.bundle "runs/$tag$arm" "runs/$tag$arm.sha256" "$root/$tag$arm.zip"
```

[예측 명령](../scripts/replay_predict.sh)은 새 작업 DB에서만 실행한다. 상 수 및 격자 보정, 약한 상 재검색, 입방·두 축 원형까지가 `fca`다. `fcat`은 별도 원형의 기기 오차 재확인까지, `fcav`는 내부 좌표 보정까지 계산한다. 여러 방법을 생성하더라도 사전 지정한 주 비교와 제한 조건에 따라 채점 대상을 정한다.

## 동결 후 채점

실험 기록에 예측 목록의 SHA-256을 먼저 남긴다. 같은 입력에 대해 다른 실험과 한 건만 바뀐 출력을 단독 채점하지 않는다. [변경 건수 검사](../pxrd/refit/changes.py)는 예측의 파일 내용만 비교한다.

```bash
env -u PYTHONPATH -u PYTHONSAFEPATH bash "$repo/scripts/score_frozen.sh" \
    "$dev" "$root/score/bin/python" "runs/$tag$arm.sha256" "$tag$arm"
```

이 명령은 하나의 동결된 방법만 채점한다. 전체 비교 및 사후 원인 분석을 진행할 때는 [검색별 채점](public-search.md), [CIF 생성 결과 비교](extension.md)의 명령을 사용한다. 지표는 상 수와 모든 결정구조가 정확히 대응되는 시료 수다. 개발용 점수와 합성 점검은 분모, 난이도와 입력이 다르다.

## 재현 환경 점검

연구용 Linux 환경에서 네 모듈을 비어 있던 경로에 다시 빌드했다. 각 모듈이 새 경로에서 로드됐고 학습·추론 경로에 사용한 네 파일과 `cmp`로 각각 비교한 결과가 같았다. 기본 3,983,209개 DB를 사용한 검색·복원 관련 단위 및 결합 시험 111개가 생략 없이 통과했다. 별도 예제로 압축본의 허용 파일 목록과 압축을 풀면서 확인하는 SHA-256 검사도 통과했다. 이 환경에 대한 검사 결과이며 다른 CPU나 다른 라이브러리에서 바이트 단위 동일성을 보장하지 않는다.

## 약한 상 빈도 보정까지 재현하기

[합성 점검을 통과한 FBCA](weak-selection.md)를 만들려면 위와 같이 FCA를 먼저 동결한다. 추가 보관본을 만드는 쪽에서 `bash "$repo/scripts/package_additions.sh" extended /path/to/pxrd-db-extensions.tar.zst research`를 사용하면 원본 DB에서 추출한 빈도표와 829개 추가 원형까지 각각 해시 확인 후 포함한다. 기본 옵션은 기존 보관 목록을 유지한다.

```bash
cd "$root/$tag"
bash "$repo/scripts/balance_predict.sh" "$tag" "$root/additions/precision/frequency.json" 2
sha256sum "runs/${tag}fb.sha256" "runs/${tag}fbca.sha256"
cat "balance-$tag-changes.json"
# 예측을 동결한 뒤 기존 F와 FCA 채점이 모두 끝난 상태에서 실행한다.
bash "$repo/scripts/balance_score.sh" "$dev" "$root/score/bin/python" "$tag" 2
python -m pxrd.refit.bundle "runs/${tag}fbca" "runs/${tag}fbca.sha256" "$root/${tag}fbca.zip"
```

## 별도 공개 보충분 J

[검색 범위와 원본 좌표 검사](nomad.md)에서 정한 후속 비교용 인자는 `j`다. `extended`의 여덟 가지 추가 자료 뒤에 NOMAD의 대체 계산 단계, XML 마지막 좌표와 두 번째 공개 검색의 실제 원좌표를 차례로 병합한다. 추가 3개 자료의 구조·회절선·통계 파일 9개만 별도 묶음으로 만든다. 이전 보관본이나 검증 파일을 덮어쓰지 않는다. 첫 보관본 안의 자료와 별도 보충분을 같은 추가 자료 폴더에 풀어 사용한다.

```bash
# 추가 자료를 모두 확보한 작업 폴더에서 보관할 때
bash "$repo/scripts/package_additions.sh" j /path/to/pxrd-db-j.tar.zst
# 앞서 extended 용도까지 준비한 additions 폴더에서 복원할 때
tar --zstd -xf /path/to/pxrd-db-j.tar.zst -C additions
(cd additions && sha256sum --quiet --check j-additions.sha256)
bash "$repo/scripts/replay_bank.sh" base additions j j share
```

중간 DB를 갖고 있으면 H 폴더를 보존한 채 `python -m pxrd.expand.append j nomad_stages nomad_xml nomad_second --base extended --share-lines`로도 같은 순서의 구조와 회절선을 만들 수 있다. 이때는 추가 자료 폴더에서 명령을 실행하거나 staging을 그 폴더로 연결한다. 예측을 시작하기 전에 `python -m pxrd.expand.integrity j --base extended`의 앞부분 검증을 통과해야 한다. 개발용 비교 대상으로 등록하지 않은 제출물과 변경이 한 건뿐인 제출물은 별도로 채점하지 않는다.

## 제출 차이 사전 확인과 채점 대상 지정

[비교 목록 생성](../pxrd/refit/lineup.py)은 공식 점수를 읽지 않고 동결 목록의 모든 파일을 검사한다. 제출 폴더에 미등록 파일이 있거나 관측 이름이 달라도 중단한다. 시료 안에서는 CIF의 SHA-256을 정렬하고 같은 구조 파일이 여러 번 등장한 횟수도 비교한다. 바이트가 다르더라도 결정학적으로 같은 구조일 수 있다.

- 기존에 채점한 제출물을 먼저 비교 대상으로 둔다. 새 제출물은 먼저 P와 FBCA를 비교하고 이어 RM, F, FCA, FB, Q, RQ, M, C, FC, FCAT, FCAV를 살핀다. J의 기본 범위는 P와 FBCA다. 실제 채점 순서는 달라도 비교 목록의 우선순위를 바꾸지 않는다.
- 이전 비교 대상 중 가장 유사한 제출물과 차이가 없으면 `same`, 한 시료만 바뀌면 `withhold`로 표시한다. 이 경우 새 제출물을 비교 기준에 보태거나 새 점수를 받지 않는다. 두 건 이상 차이가 나는 경우도 반복 실험에 따른 과적합 가능성은 남는다.
- 기존 AFLOW-1의 13개 제출물로 점검했다. FCAV와 FCAT의 차이가 0건, FCAT와 FCA의 차이가 15건으로 재현됐다. 재사용한 목록의 SHA-256은 `d931e929d215d25e016681db46787ab12d9a1eddf9ff7c180ae3657f2cf67924`다. 이전 발표한 개별 점수를 소급해 변경하지 않았다. [채점 스크립트](../scripts/score_lineup.sh)에서 대상 제외와 기존 점수 파일 보존을 점검했다.

```bash
# N의 모든 제출물을 만든 뒤 N 작업 폴더에서 실행
python -m pxrd.refit.lineup n --prior ../afdb af P,FBCA,RM,F,FCA,FB,Q,RQ,M,C,FC,FCAT >lineup.json
sha256sum lineup.json
# 목록의 해시와 개별 동결 해시, 제외 조건을 먼저 기록한다.
# 아래는 두 방법이 모두 score로 표시된 경우의 예시
bash "$repo/scripts/score_lineup.sh" "$dev" "$score_python" n lineup.json "$published" P FBCA
```

## 원소 치환까지 적용한 N의 개발용 결과 재현

AFLOW-1과 N에서 앞 절의 공개 및 생성 비교를 완료한 뒤 수행한다. [치환 마스크와 두 예측](substitution.md)을 준비한다. 채점 단계 이전까지는 대회 정답 경로를 입력으로 받지 않는다. N과 AFLOW-1의 기존 예측 파일은 동결 시점 그대로 보존한다.

```bash
# 기존 N 작업 경로에서 시작한다. 두 예측은 이미 있으면 다시 만들지 않는다.
bash "$repo/scripts/substitute_predict.sh" n fbv 1
bash "$repo/scripts/substitute_predict.sh" n substitution 2
prior=P,FBCA,RM,F,FCA,FB,Q,RQ,M,C,FC,FCAT
python -m pxrd.refit.lineup n --arms FBV SUB \
    --prior ../afdb af "$prior" --prior . n "$prior" >sub-plan.json
sha256sum sub-plan.json
# 최초 동결은 아래 해시를 사용했다. 다른 환경에서는 변경 내역을 검토하고 재등록한 후 별도로 채점한다.
bash "$repo/scripts/score_lineup.sh" ../pxrd-challenge ../venv/bin/python n sub-plan.json \
    0e388e95788093535a82c233b4f80cc039066a269add6745653e09b083310e94 FBV SUB
python -m pxrd.refit.bundle runs/nsubstitution runs/nsubstitution.sha256 ../NSUB-dev.zip
bash "$repo/scripts/hybrid_audit.sh" ../pxrd-challenge/reference n substitution 1
python -W ignore -m pxrd.refit.partial ../pxrd-challenge/reference nsubstitution --workers 1
```

[부분 일치 진단](../pxrd/refit/partial.py)은 동결한 파일과 공식 결과가 있을 때만 실행한다. 전체 구조의 순서와 무관하게 일대일로 대응하며 상 수가 다를 때도 가능한 최대 대응 개수를 집계한다. 각 시료의 완전 일치 판정은 공식 결과와 일치해야 한다. 최대 대응이 여러 가지면 특정 상의 복원 여부가 유일하게 결정되는지 따로 표시한다. 부분 일치는 공식 성적에 가산되지 않는다.

## N WINDOW 재현

기본 DB, 추가분 `extended`의 `research` 보존본 및 합성 원본 제외 마스크를 사용한다. 위의 환경과 자료 복원 절차로 `root`, `repo`, `dev`, `base`, `additions`가 준비된 상태에서, 예측을 생성한 적이 없는 새 작업 폴더를 이용한다. N WINDOW에 추가 J 보존본, 저차원 자료, GNoME, MC3D가 필요하지 않다.

[합성 원본 제외 마스크](substitution.md#후보와-회절-계산)는 해당 목록들을 가지고 있으면 같은 명령으로 다시 만들 수 있다. 따로 보존한 `pxrd-donor-mask.bin`은 497,902바이트의 비트 배열이다. 합성 훈련 및 검증 시 사용한 공개 행을 제외해 개발용 치환도 동일한 범위에서 실행한다. 개발용 정답이나 예측은 들어 있지 않다.

```bash
cd "$root"
mask=/absolute/path/to/pxrd-donor-mask.bin
bash "$repo/scripts/replay_bank.sh" base additions n-window n share
cd n-window
bash "$repo/scripts/replay_window.sh" "$root/additions" "$dev/inputs" n "$mask" 2
sha256sum nwindow.zip runs/nwindow.sha256
# 재현 여부를 비교한 뒤 동결 목록을 사용해 공식 패키지만 실행한다.
env -u PYTHONPATH -u PYTHONSAFEPATH bash "$repo/scripts/score_frozen.sh" \
    "$dev" "$root/score/bin/python" runs/nwindow.sha256 nwindow
```

[예측을 묶은 명령](../scripts/replay_window.sh)은 입력 경로와 공개·합성 자료를 받아 FCAV, FB, FBV, SUB, WINDOW 순으로 필요한 단계를 실행한다. 채점용 정답 경로를 받지 않는다. [첫 제출 구성](substitution.md#window의-공식-개발용-결과)에서 검증한 값은 다음과 같다.

| 검증 대상 | SHA-256 |
|---|---|
| 합성 구조 제외 비트 배열 | `2cd16b543e0bdc9778b5a1aad92c5b22a6c098cb11db9b67bc67d94893003718` |
| 제출 구성 동결 목록 | `9e0df93919fd7fe8cfe38e9bda7104ef7a97581e95683852d6165d693423fefc` |
| 제출 ZIP | `ab683cecd1904223f909b9a17267a39ad4565229de1e37711e0a146dbcb0399a` |
| 공식 결과 및 ZIP 독립 재채점 JSON | `249fdb5ae19f956c05720b310e7455c474d9f17723d0622d88d12ddcf66a9e9b` |

다른 CPU, 수치 라이브러리, 소프트웨어 버전에서 동결 목록이나 ZIP이 달라지면 원 제출물과의 차이를 확인하고 새 실험으로 구분한다. 새 입력에서는 DB 원소 조건 및 신호에 따른 좌표 수집부터 다시 수행한다.

## 새 작업 경로에서 입력 접근을 확인하는 방법

[선택적 접근 검사](../scripts/replay_observer.py)는 추론용 Python에서 파일과 SQLite를 여는 동작을 점검한다. 참조 폴더, `target.json`, 합성 조정·점검의 목록, 이전 채점 결과 이름을 거부한다. 지정 범위 안에서는 명시한 경로만 허용하며 실제 경로를 확인한다. [시험](../tests/test_replay_observer.py)은 상위 폴더 접근, 심볼릭 링크, URL 인코딩된 SQLite 경로 등도 점검한다. 이 검사는 CPython이 내보내는 일부 이벤트를 관찰하므로 셸이나 네이티브 코드에서 직접 수행한 접근을 검사하지 못한다. 자료 선정과 같은 검증 표본의 반복 사용에 따른 편향도 검출하지 못한다.

기본 작업 경로와 다른 폴더를 `proof`로 만들고 아래 자료만 준비한다. 저장 공간을 줄이려면 같은 파일시스템에 있는 검증된 원자료를 하드 링크해 읽기만 할 수 있다. 이때 기존 작업의 `runs`, 각종 예측 로그, 채점 자료, 원자료 전체 디렉터리는 연결하지 않는다.

| 새 경로 | 사용 자료 |
|---|---|
| `bank/` | N 병합을 마친 `union.sha256` 및 그 안의 6개 파일 |
| `view/` | 추가분 보관본의 `additions.sha256` 및 그 안의 자료 31개 |
| `inputs/` | `samples.json`과 `profiles.npz` 두 파일 |
| `donor-mask.bin` | 원래 구조 3,983,209개에 대한 고정 제외 마스크 |

```bash
# scope는 새 작업 및 원래 검증 자료의 공통 상위 경로다.
# repo, native, work는 각각 소스, 컴파일한 네이티브 모듈 및 작업 가상환경의 절대 경로다.
mkdir -p "$proof/guard" "$proof/cache"
cp "$repo/scripts/replay_observer.py" "$proof/guard/sitecustomize.py"
(
  cd "$proof/bank" || exit 2
  export PATH="$work/bin:$PATH" PYTHONDONTWRITEBYTECODE=1 PYTHONSAFEPATH=1
  export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
  export XDG_CACHE_HOME="$proof/cache" MPLCONFIGDIR="$proof/cache"
  export PYTHONPATH="$proof/guard:$native:$repo"
  export PXRD_AUDIT_SCOPE="$scope" PXRD_AUDIT_ALLOW="$proof:$native:$repo:$work"
  bash "$repo/scripts/replay_window.sh" "$proof/view" "$proof/inputs" n "$proof/donor-mask.bin" 1
) >"$proof/replay.log" 2>&1
grep -c PXRD_AUDIT_ACTIVE "$proof/replay.log"
grep -cE 'PXRD_AUDIT_(DENIED|CONFIGURATION_ERROR)' "$proof/replay.log" || true
sha256sum "$proof/bank/nwindow.zip" "$proof/bank/runs/nwindow.sha256"
```

실행 성공과 접근 검사가 활성화된 것을 확인하고 거부 기록이 없을 때 제출 동결 목록과 ZIP을 기존 해시에 대조한다. 채점과 오답 분석은 이 환경 변수를 해제하고 별도 작업에서 진행한다.

## 개발용 결과를 나란히 비교하기

[비교 보고서](../pxrd/refit/report.py)는 이미 동결 및 채점한 방법의 공식 결과 JSON만 읽는다. 이름이 다른 방법을 두 가지 이상 지정한다. 전체 2,000건의 시료 집합, 시료별 정오의 합, 상 수별 분모 및 분자를 검사한 뒤 HTML에 이름과 집계만 넣는다. 동봉한 화면에서 기준과 비교 방법을 각각 고를 수 있다. 시료 식별자나 정오 목록을 화면에 포함하지 않으며 네트워크 연결도 필요 없다.

```bash
# 이전 실행 결과를 각 폴더에 보관해 둔 경우
python -m pxrd.refit.report comparison.html \
    --arm A physics-results.json \
    --arm W80 retry_w80-results.json \
    --arm 'N · SUB' ndb/nsubstitution-results.json \
    --arm 'N · WINDOW' ndb/nwindow-results.json \
    --errors 'N · WINDOW' ndb/window-errors.json
```

첫 실패 단계의 집계는 선택 사항이다. 채점 결과와 오답 총수를 확인하지만 총점이 같아도 시료별 정오가 다를 수 있으므로 각 방법에 맞는 사후 진단 파일을 지정한다. 이 보고서는 채점을 마친 뒤의 비교에만 사용한다.

기존 A에서 N WINDOW로 변경하면 356건을 더 맞히고 6건을 잃어 350건이 순증했다. 1·2·3·4상 순증은 67·72·84·127건이다. 이 중 4상은 121/333건에서 248/333건으로 늘었다. 이 비교에는 DB 확장, 상 수 결정, 정밀 회절선과 새로운 후보 생성의 효과가 모두 포함된다.

### 분할 회절선 읽기 검증

기존 N의 입력을 순서대로 48건 골라 새 [분할 읽기](../pxrd/expand/segments.py)를 적용했다. 내부 후보 목록, 물리 적합도와 정밀 회절선 수를 포함한 원래 P의 JSONL 앞 48행과 바이트로 일치했다. 두 기록의 SHA-256은 `62255a3cae87ba1a416ddd3515b9e376a3d12dc8089d36e8a9509fb265359bf6`이다. 기존 방식의 전체 재현과는 별도의 시험이다.

```bash
# 이미 P를 생성한 N DB에서 실행한다.
PXRD_MAP_PARTS=1 python -m pxrd.refit.run pxrd-challenge/inputs mapped-48.jsonl \
  --retain --limit 48 --workers 1
head -n48 n.jsonl | cmp - mapped-48.jsonl
```

## J WINDOW 재현

[환경과 기본 자료](#환경)를 준비하고 `extended` 범위의 추가분과 [별도 J 보충분](#별도-공개-보충분-j)을 같은 추가분 폴더에 푼다. [N에서 사용한 마스크](#n-window-재현)도 그대로 사용한다. J WINDOW는 N 이후의 H 자료와 J의 세 추가분을 포함한다. K의 VAF 자료, 새 합성 점검의 공개 원본이나 시뮬레이션 파일은 사용하지 않는다.

```bash
cd "$root"
mask=/absolute/path/to/pxrd-donor-mask.bin
bash "$repo/scripts/replay_bank.sh" base additions j-window j share
cd j-window
bash "$repo/scripts/replay_window.sh" "$root/additions" "$dev/inputs" j "$mask" 2
sha256sum jwindow.zip runs/jwindow.sha256
# 예측을 마친 뒤 별도 환경의 공식 패키지로 채점한다.
env -u PYTHONPATH -u PYTHONSAFEPATH bash "$repo/scripts/score_frozen.sh" \
    "$dev" "$root/score/bin/python" runs/jwindow.sha256 jwindow
```

[동결 기록](substitution.md#j의-fbfbvsubwindow-예측-동결) 및 [공식 결과](nomad.md#j의-공식-개발용-결과)를 확인한다. 최초 실험은 N, H, J 순서의 단계별 DB를 썼다. DB 병합 단계 수가 달라지면 내부 파일의 해시는 바뀔 수 있다. 예측 ZIP과 공식 결과를 우선 대조한다.

| 검증 대상 | SHA-256 |
|---|---|
| J의 실험용 DB 목록 | `4f350586963510db6e193d163f7a2b0385efcc895fa3033d972e5fc2991f6efb` |
| J WINDOW의 제출 구성 동결 목록 | `2549012e95a37c4bd48d25882494bec80083986c2d9bcfd0a03914e0a2bec6eb` |
| 제출 ZIP | `15da23af1cafb945444fb4ae7511c38cad2e1515004f3cbe08d882b817b56801` |
| 공식 결과 JSON | `590bfc469fcaadc4ace6434e62c669fec954438cb6d4ee3c7e57d0c1991f6f7c` |

## 여러 색인 파일의 동시 사용과 분리 재현

[정밀 검색](../pxrd/expand/sparse.py)의 여러 파일로 된 회절선 색인은 파일별로 읽기 전용 매핑하는 방식을 기본으로 한다. 하나의 구조에 대응하는 회절선 묶음은 파일 경계를 넘지 않아야 한다. 한 파일만 있으면 종전과 같이 그 파일을 직접 매핑한다. 기존 연속 버퍼 방식을 재현하려면 실행 전에 `export PXRD_MAP_PARTS=0`을 사용한다. 이 설정은 공개 DB의 내용, 후보 순서, 점수와 문턱을 바꾸지 않는다.

N의 선 색인 파일은 2,880,962,928바이트 및 320,328,762바이트다. 여러 실행이 같은 파일을 읽을 때 파일 매핑을 이용하면 이 둘을 연결하기 위한 별도 3,201,291,690바이트의 배열 할당을 피할 수 있다. 이는 실제 전체 상주 메모리의 감소량이나 소요 시간이 같은 비율로 줄어든다는 의미는 아니다. [구현 검사](../tests/test_mapped_parts.py)에서 기본 옵션과 명시적 선택, 반복 행, 빈 행, 순서 복원, 경계 검증 및 세 네이티브 계산 결과의 일치를 확인한다.

N의 [분리 재현](../scripts/replay_observer.py)을 시작할 때에는 기존의 연속 버퍼를 사용했다. P부터 첫 번째 대칭 보정 M까지의 프로세스가 이 방식으로 시작했다. M 실행 도중 기본 설정을 바꿔 그다음 새로 시작하는 정밀 검색 프로세스부터 분할 매핑을 사용한다. J 분리 재현, K 및 새로 뽑은 600건에는 처음부터 매핑을 지정했다. 파이썬 파일 열기 감시로 정답과 이전 예측 경로를 차단한 별도 작업 폴더에서 출력을 생성하고, 각각의 단계가 끝나면 예측 프로세스 밖에서 기존 출력과 바이트로 대조한다.

| N의 출력 | 비교한 시료 수 | 기존 기록과 비교 | SHA-256 |
|---|---:|---|---|
| P | 2,000 | 동일 | `c5fd272cc8c87955f93f78d9e5a7d828795231d2f9011214c22a0c2074942627` |
| P 후 등방 보정 | 2,000 | 동일 | `6454cfecca3d8fb09cdbe92a50551970f716584583d92b6891a45d84cbc1ffb2` |
| 이중선 보정 | 2,000 | 동일 | `614d8878f7fb928ac13f66ae31edb860897f551e8a486b32dca5d8c801ad65fe` |
| 이중선 후 등방 보정 | 2,000 | 동일 | `25b11251f409b66637d0bc401eabefd3835aeefed331c4eebb55174f02aae119` |
| M | 2,000 | 동일 | `d3a7a01d28f0ac95fb73cd16d95e865b491409bcaf18d89fa996dc5438694551` |
| 이중선 후 대칭 보정 RM | 2,000 | 동일 | `799365f94b8bcd42e1fe74855826d24f73aeafe5cb16e57c9d3759ad65507432` |
| RM의 상 수 선택 | 2,000 | 동일 | `24aa9024b2587486362895710d73379db5ffbf1f92d0482865791856fe6f4018` |
| F 후보 재검색 | 2,000 | 동일 | `25c618ea1e70da1b168f7c2e42cafa312902e69a126cddf9681d4cd77712baaa` |
| F 조합 선택 | 2,000 | 동일 | `3954f3646e43c25c154b3abf54eb4d87e52cfd9071a70fc6bab4081403848f4b` |

J의 첫 P 검색도 분리 실행에서 2,000건의 출력이 모두 기존 `j.jsonl`과 일치했다. SHA-256은 `334d5c68c501a601027d975b925611f20c5ffc93fc7a161e1170310ba9259f45`이다. 아래의 단계별 비교는 점수 계산과 독립적으로 수행한다.

| 구분 | 단계 | 비교한 시료 수 | 기존 기록과 비교 | SHA-256 |
|---|---|---:|---|---|
| J | P 후 등방 보정 | 2,000 | 동일 | `84fee7bae45f133a68589549d194d3610ab3c6f06f6662c886baffcb0d4f8fad` |
| J | 이중선 보정 | 2,000 | 동일 | `6c5b57a0b4d067a962a6ba0cd2f9fd8dcf09ef09fdf5a2d2ea93886b24202a0d` |
| N | 입방 원형 검색 | 2,000 | 동일 | `d264b06dbbdb354fa4bd28100b279a99a6ed21f4431dc85e971e4b9462583b6e` |
| N | 두 축 원형 검색 | 2,000 | 동일 | `bbc70680f232e24d9c6c19af6500bc4202d1314024066d55a0e5cf8fe68616a7` |
| J | 이중선 후 등방 보정 | 2,000 | 동일 | `fd99b0adae3268590c1a681cb3e34f17c2b3f09e316d1eacc24e5489362ebbd0` |
| J | P의 상 수 선택 | 2,000 | 동일 | `cb1bb025b5cb269e4e1384760e562fff85be65a398478fc6fefd06880d2f45a9` |
| J | 등방 보정의 상 수 선택 | 2,000 | 동일 | `f99b7ec9c63911347760f55a6dc6ab83459d977de68c4aecb52779574ee22112` |
| J | 이중선 보정의 상 수 선택 | 2,000 | 동일 | `6c178f3cc7100df0076bbefb0cdd0b12bebe12aed1268b6c3ffe341c35f69705` |
| J | 이중선 후 등방 보정의 상 수 선택 | 2,000 | 동일 | `2642b2a771a0e033e25f3b6b6d36697ba5986ab5f204d8a97ae76d8cca9492db` |
| J | Q 선택 | 2,000 | 동일 | `416e0492ad024e693dab0286d94edabf811d4386942e7e4074f9728aa2281c42` |
| J | RQ 선택 | 2,000 | 동일 | `33b0bffb8cf85aa5bc514f25b336d0a045d970522d65759b27a22c16fdeedd79` |

## 중간 AFLOW DB의 공간 절약 검증

원래 3,983,209개 DB와 색인은 유지했다. 별도 출처 제외 합성에서 정답 대조에 쓰는 4,294,225개 AFLOW 중간 DB는 [L과 같은 방식](../pxrd/expand/layer.py)으로 공통 앞부분을 공유할 수 있다. 기존 평면 SQLite 파일 2,035,302,400바이트를 읽어 동일한 4,096바이트 페이지를 원본에 대한 참조로 보관하고 나머지 페이지를 압축했다. 이 차분 81,795,127바이트에서 전체를 순서대로 재구성한 SHA-256이 기존 `8cff8e04f7c1f809bbdf9a0ad2ff2700dd03aa81d4629b671dbea895436c872f`와 일치했다.

작업 중 조회에는 차분 압축본과 별도로 기존 3,983,209개 구조에 AFLOW의 뒷부분만 담은 SQLite 파일 112,517,120바이트를 연결했다. 이전과 새 연결에서 읽은 `systems` 4,294,225행과 `aliases` 239,989행의 전체 필드가 순서까지 동일함을 확인했다. 새 DB와 앞부분, 회절선 색인, 원소 목록, 출처 통계의 해시 검사 및 논리적 행 수 검사를 통과했다. 이 변경으로 늘어난 후보나 채점 결과는 없다. 기존 전체 DB를 사용하는 재현 명령은 그대로 유효하다.

## N 및 J의 분리 재현 중간 대조

[앞의 접근 기록과 대조 조건](#여러-색인-파일의-동시-사용과-분리-재현)을 유지하고, 추론을 마친 아래 산출물 각각 2,000행을 기존 파일과 직접 대조했다.

| 자료 | 파일 | 바이트 비교 | SHA-256 |
|---|---|---|---|
| N | `public-n.jsonl` | 동일 | `fffafc9dc3df35fe07a18b26a964d7c03c3757cbfab8599dd9327083d91a7226` |
| N | `trust-n.jsonl` | 동일 | `2a9c738f69b48b9d31348f92ef38247fcc8726212a07089373ec1c87e85f796b` |
| N | `sites-n.jsonl` | 동일 | `2a9c738f69b48b9d31348f92ef38247fcc8726212a07089373ec1c87e85f796b` |
| J | `m-j.jsonl` | 동일 | `26404a9ad0c0166bf50b8d3f6e4da83ab783df18b53a8d486b1f6a270e4b4fb2` |
| J | `m-j-pred.jsonl` | 동일 | `64a5f4ccaaa7a9dad04691874eb449cafd2a989ce9eb7dada7aa200de65518ca` |

N에서 이 단계의 좌표 조정 전후 파일은 서로도 같다. 최종 제출물 재현은 ZIP 및 전체 동결 목록을 대조한 뒤에만 판단한다.

## 여러 실험의 공식 채점 파일 확인

[공식 결과 목록](official-scores.tsv)은 파일별 SHA-256, 실험 폴더 안의 상대 경로, 표시 이름을 탭으로 구분한다. 예측, 원자료, 시료 ID, 시료별 정오는 포함하지 않았다. [비교 보고서](../pxrd/refit/report.py)는 파일 누락, 해시 불일치, 실행 이름·경로 중복과 실험 폴더를 벗어나는 경로가 있으면 중단한다. 처음 80개 실행에 대한 [다중 비교](review.md#개발용-반복-비교의-영향)는 다음 명령으로 확인할 수 있다. 모든 처리는 공식 채점이 끝난 뒤에 수행한다.

```bash
cd "$root"
head -n80 "$repo/docs/official-scores.tsv" > scores-80.tsv
echo '07cacb5c779e7b6abd6c0a8b05621a33b5203afe9ba2d35f19a4f3ecc0f8c9a6  scores-80.tsv' | sha256sum -c -
python -m pxrd.refit.report comparison-80.html --registry scores-80.tsv \
    --phase-index "$dev/reference/target.json" \
    --errors 'N · WINDOW' ndb/window-errors.json \
    --errors 'H · WINDOW' hdb/window-errors.json \
    --errors 'J · WINDOW' jdb/window-errors.json \
    --errors 'K · WINDOW' kdb/window-errors.json \
    --review 'J · WINDOW' jdb/review.json
```

전체 실험은 `--registry "$repo/docs/official-scores.tsv"`와 새 출력 파일명을 지정한다. 일부만 가지고 있으면 위의 개별 `--arm` 방식으로 비교한다. `--phase-index`를 생략하면 상별 손익 및 재표집 구간, p값을 계산하지 않는다. 오답 분석 경로도 선택 사항이다.

### N 및 J 재현의 추가 대조

| 경로 | 시료 | 기존 실행과 비교 | SHA-256 |
|---|---:|---|---|
| N의 `balance-n.jsonl` | 2,000 | 동일 | `62b5d1f8306060b1b2fe4aa817233f6e89ea6715e24628649cba05ae67e2d2d8` |
| J의 `rm-j.jsonl` | 2,000 | 동일 | `f70e27bdadf4bca431dbbac145d59eca2cbffe6a4bb2e0351275ce391d88fcd7` |
| J의 `rm-j-pred.jsonl` | 2,000 | 동일 | `2f57002a875fa4d19af766353e3087968acd63a38c639fa013897d3cb155deb9` |

각 단계가 끝난 뒤 추론 프로세스 밖에서 대조했다. 세 파일은 기존 실행과 각각 같은 바이트를 가졌다.

## N WINDOW 전체 분리 재현 완료

공식 개발용 정답과 기존 추론 경로를 차단한 별도 작업 폴더에서 N의 새 검색부터 ZIP 작성까지 실행했다. 파이썬 감사 활성화 기록 44회, 차단·설정 오류 0회였다. 셸과 네이티브 프로그램의 파일 접근은 이 감사의 범위 밖이다. 위의 버퍼 선택 변경을 포함해 계산을 다시 진행하는 데 병행 실험 중 경과 시간 699분 19초, 사용자 CPU 시간 121분 57초가 걸렸다.

| 대조 대상 | SHA-256 |
|---|---|
| `substitution-n/final.jsonl` | `7afac882d82d2f950dac2d17db1c807c4506aec88ba4259103c968850b91dde3` |
| `window-n/final.jsonl` | `e83bb66ac774aadeb4e2b34e35c25284a95a12c56c8a2a0023241b9d8e9a2382` |
| `runs/nwindow.sha256` | `9e0df93919fd7fe8cfe38e9bda7104ef7a97581e95683852d6165d693423fefc` |
| `nwindow.zip` | `ab683cecd1904223f909b9a17267a39ad4565229de1e37711e0a146dbcb0399a` |

두 JSONL, 동결 목록, ZIP은 기존 실행과 각각 바이트 단위로 같다. 목록의 3,985개 항목에 대해 새 파일들의 해시도 전부 확인했다. 개발용 2,000건에 대한 기존 1,747건 복원 결과를 내는 제출물을 재생성한 것이므로 독립 평가 횟수나 실험 수에 더하지 않는다.

J의 F 단계도 두 출력이 기존 실행과 각각 일치했다. `f-j.jsonl`은 `833c0ff618144befd35cdedcd681baa9aef1ccd99bae1ce799ac280a8b3806f1`, `f-j-pred.jsonl`은 `9c9919e476b3358c389cec1c66578bc957896158e4e8e5e20ae897ce06fbb985`다.

### J 재현의 입방·두 축 중간 결과

각 2,000건에 대한 입방 및 두 축 원형의 계산 결과가 기존 실행과 바이트 단위로 일치했다. `cubic-j.jsonl` SHA-256은 `f59af472b8e0b031a7969708bd904c9092b5367fb2c0ecaa6199cd54d1b0e0f8`, `axial-j.jsonl`은 `6924dc446a1a853b7260daaf6c234e049aa1467125b9eac49559c9d103d92d4a`다.

### J WINDOW의 분리 재현 완료

기록한 J DB에서 시작한 별도 추론 경로의 결과가 2,000건 전부 같았다. P, 마지막 격자 보정, F, FB의 선택 기록, 원자 위치 보정, SUB와 WINDOW의 최종 조합, 동결 목록과 제출 ZIP을 원래 파일과 바이트 대조했다. [J WINDOW의 제출 ZIP과 동결 목록](#j-window-재현)의 해시가 같았고 동결 목록 안의 모든 파일도 검증했다. 실행 시간은 다른 실험과 병행해 약 14시간 17분이었다. CPython 접근 로그는 초기화 44회, 거부 및 설정 오류 0회다. 이로부터 외부 명령과 네이티브 코드의 모든 파일 접근까지 알 수는 없다.

| 대조한 중간 파일 | SHA-256 |
|---|---|
| `balance-j.jsonl` | `29f9b4ed5f7fcf02684669ab3872f363217bb71b00a6eb44be039d123b9b2f4a` |
| `sites-j.jsonl` | `9c1121dfce357c66f02c47771910d6da3be836587700d8f6707282d739414282` |
| `substitution-j/final.jsonl` | `47594fe88d50b2a05291de56e6fb4458ad0a263a526873093da9f941c070d874` |
| `window-j/final.jsonl` | `77831cfc86da4a46de1c7012be18297948962d87ad019f40a11313698cc57d06` |

J WINDOW부터 그 이후의 RECONSIDER와 REINDEX까지 같은 DB 목록으로 재현하는 경우에는 [자료 복원](#자료-복원) 뒤 아래 명령으로 초기에 사용한 병합 순서와 회절선 파일 분할을 유지한다. `base`와 `additions`는 앞에서 푼 기본 및 연구용 자료이고 J 보충분도 `additions`에 푼 상태다. 중간 폴더와 연결한 색인 파일은 보존한다.

```bash
cd "$root"
proof="$root/j-proof"
mkdir "$proof"
bash "$repo/scripts/replay_bank.sh" base additions "$proof/ndb" n share
(
    cd additions || exit 2
    sha256sum --check --quiet j-additions.sha256
    python -m pxrd.expand.append "$proof/hdb" oqmd21 jarvis25 cod_exp --base "$proof/ndb" --share-lines
    python -m pxrd.expand.integrity "$proof/hdb" --base "$proof/ndb"
    python -m pxrd.expand.append "$proof/bank" nomad_stages nomad_xml nomad_second --base "$proof/hdb" --share-lines
    python -m pxrd.expand.integrity "$proof/bank" --base "$proof/hdb"
)
sha256sum "$proof"/{ndb,hdb,bank}/union.sha256
# N, H, J의 DB 목록 해시를 확인한 후 proof/bank에서 J WINDOW 예측을 실행한다.
```

중간 H의 목록 SHA-256은 `91a8263ccee7c78b1fd6ee21ac8c99ed079bb5cf5495d32453088e4eaf2f0609`이다. 이번 추론 대조는 이전에 병합·검증한 DB 파일로 시작했다. 위 명령으로 세 DB를 처음부터 다시 만들었을 때의 수치와 구분한다.

## 마친 합성 실험의 중간 파일 보관

이번 작업 폴더에서는 X와 [새 합성 실험](novelty.md)의 저장 공간을 확보하기 위해 `precision/faint`, `precision/cohort`, `precision/simplex`의 생성 회절 곡선과 P·R·F 적합 JSONL 총 28개를 압축했다. 파일별 해시와 압축을 풀어서 읽은 각 바이트를 두 차례 비교한 후 압축본으로 보관했다. 원본 합계 850,212,991바이트, 보관본 245,124,499바이트다. 이 파일들은 앞서 발표한 점수 재검사나 새 예측에 필요하지 않다. 해당 약한 상 실험의 중간 계산을 이어갈 때만 실험 경로에서 복원한다. 상대 경로에 원래 파일이 있으면 덮어쓰지 않는다.

```bash
cd "$root"
echo '3b7dc03e9a42f01c6071767fa88bb7266f8d5c7a2cdf91675f928813d206be35  weak-simulations.tar.zst' | sha256sum -c -
echo '0d704a22cf292035de8172960dc41f4842510c06308df1d1b5e55010675b3e03  weak-simulations.sha256' | sha256sum -c -
tar --zstd --keep-old-files -xf weak-simulations.tar.zst
sha256sum --check --quiet weak-simulations.sha256
```

## RECONSIDER의 독립 재실행

[생성 후보 추가와 재검사](pool.md)는 WINDOW를 재현한 새 작업 폴더에서 이어서 실행할 수 있다. [재실행 스크립트](../scripts/replay_reconsider.sh)는 이 연구에 사용한 개발용 입력 2개와 각 DB의 병합 목록, WINDOW 목록, 원형 및 제외 마스크의 해시를 확인한다. 이전의 7개 추가 후보 폴더, 생성 결과나 채점용 참조가 있으면 시작 전에 종료한다. 새 입력 또는 합성 연구에는 같은 입력 해시를 요구하지 않는 [일반 실험 스크립트](../scripts/pool_study.sh)를 사용한다.

- [N 또는 J 재현](#j-window-재현)을 먼저 마친다. 아래에서 `proof/bank`에는 WINDOW까지의 출력이 있다. 원래 작업 폴더와 네이티브 빌드는 별개다. 빌드 때 생성한 `pxrd_rings`에는 [부분 구조 인자 계산](encyclopedia.md#재현-명령)이 필요하다.
- 추가로 [AFLOW Prototype Encyclopedia에서 얻은 원형 1,483개](encyclopedia.md#원자료와-선정)의 `anrl.json`과 기존 마스크가 필요하다. 원형 자료와 원자료의 출처 및 라이선스를 확인한다. `proof/precision`에는 두 파일만 둔다. 추가 자료 보관본의 `proof/view/precision`과 구분한다.
- `bank`는 `n` 또는 `j`다. X의 별도 검증에는 `x`와 그에 대응하는 합친 DB·WINDOW 동결 목록을 쓴다. `window_sha`는 [동결 기록](nomad.md)에서 가져온다. N은 `9e0df93919fd7fe8cfe38e9bda7104ef7a97581e95683852d6165d693423fefc`, J는 `2549012e95a37c4bd48d25882494bec80083986c2d9bcfd0a03914e0a2bec6eb`이다.

```bash
# 별도 작업 폴더의 WINDOW 재실행에서 사용한 guard와 환경을 그대로 두고 실행한다.
mkdir "$proof/precision"
cp "$proof/donor-mask.bin" "$source/precision/anrl.json" "$proof/precision/"
(
    cd "$proof/bank" || exit 2
    export PXRD_AUDIT_SCOPE="$scope" PXRD_AUDIT_ALLOW="$proof:$native:$repo:$work"
    export PYTHONPATH="$proof/guard:$native:$repo" PYTHONSAFEPATH=1
    export PXRD_MAP_PARTS=1 PYTHONDONTWRITEBYTECODE=1
    export XDG_CACHE_HOME="$proof/cache" MPLCONFIGDIR="$proof/cache"
    export PATH="$work/bin:$PATH" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    bash "$repo/scripts/replay_reconsider.sh" "$bank" "$window_sha" 1
) >"$proof/reconsider.log" 2>&1
grep -c PXRD_AUDIT_ACTIVE "$proof/reconsider.log"
grep -cE 'PXRD_AUDIT_(DENIED|CONFIGURATION_ERROR)' "$proof/reconsider.log" || true
```

예측 단계는 결과 파일이나 이전 조합의 정오를 받지 않는다. PROTECTED에서 추가한 7개 제안의 동결 목록, 기존 공개·생성 조합과의 비교, 최종 제출 ZIP까지 확인하고 `reconsider-<bank>/replay.sha256`에 남긴다. 사후 대조할 때는 별도 실험에서 만든 `runs/<bank>reconsider.sha256`과 제출 ZIP을 직접 비교한다. 최초 실행과 재실행 사이에 같은 내용을 가리키는 경로 문자열이 다른 경우, 경로를 해시 입력으로 쓰는 중간 목록은 달라질 수 있다.

## N REINDEX 재현

개발용 공식 채점기의 **1,757/2,000**은 [N REINDEX](axial-index.md#n의-reindex-공식-개발용-채점) 제출물로 확인했다. [환경](#환경)을 만들고 [자료 복원](#자료-복원)의 두 보관본을 `base`와 `additions`에 푼 뒤 아래 순서대로 진행한다. 이 예시는 기존 예측 파일도 정답도 없는 경로에서 시작한다. 세 예측 단계와 채점을 분리했다. 같은 경로에서 WINDOW와 RECONSIDER를 이미 재현했으면 해당 단계는 반복하지 않는다.

세 번째 보관본 `pxrd-reindex-templates.tar.zst`는 [출처와 변경 내역](reindex-sources.md), 고정 마스크, [원형 4종](reindex-inputs.sha256)을 포함한다. 원형 추출 과정을 완료한 실험 경로에서는 [보관 스크립트](../scripts/package_reindex.sh)로 다시 만들 수 있다. GNU tar와 zstd의 버전에 따라 압축 파일 해시가 달라질 수 있어, 사용 시에는 압축을 푼 파일마다 저장소에 고정한 해시도 점검한다. 이 자료에는 채점 결과나 시료별 관측이 없다.

```bash
# root, repo, dev는 환경 단락에서 정한 절대 경로다. 빈 proof를 사용한다.
set -euo pipefail
cd "$root"
proof="$root/n-proof"
templates=/absolute/path/to/pxrd-reindex-templates.tar.zst
mkdir "$proof"
tar --zstd -xf "$templates" -C "$proof"
(cd "$proof" && sha256sum --quiet --check "$repo/docs/reindex-inputs.sha256")
bash "$repo/scripts/replay_bank.sh" base additions "$proof/bank" n share
cd "$proof/bank"
bash "$repo/scripts/replay_window.sh" "$root/additions" "$dev/inputs" n "$proof/precision/donor-mask.bin" 2
bash "$repo/scripts/replay_reconsider.sh" n 9e0df93919fd7fe8cfe38e9bda7104ef7a97581e95683852d6165d693423fefc 2
bash "$repo/scripts/replay_reindex.sh" n ef8ca576f4f1816f7e5e460bffd17a2104a109fa4c7ad45be225b7d90c3d2379 2
sha256sum --quiet --check reindex-n/replay.sha256
sha256sum runs/nreindex.sha256 nreindex.zip
```

[마지막 단계](../scripts/replay_reindex.sh)는 두 입력 파일, 병합 DB, 다섯 자료, RECONSIDER 목록과 실제로 읽는 예측 파일을 확인한다. 채점용 참조, 기존 산출물이나 끊어진 출력 링크가 있으면 시작하지 않는다. [격자와 배치 계산](../scripts/joint_study.sh)에서 사방정계 기능까지 빌드한 모듈이 필요하다. J를 사용하는 경우 회절선 파일이 네 조각이어야 이 재현 스크립트의 DB 검증을 통과한다. [N, H, J 순서의 병합](nomad.md)을 사용한다.

```bash
# 위와 같은 폴더에서 예측을 동결한 뒤 실행한다.
env -u PYTHONPATH -u PYTHONSAFEPATH bash "$repo/scripts/score_frozen.sh" \
    "$dev" "$root/score/bin/python" runs/nreindex.sha256 nreindex
# 제출 ZIP에서 독립적으로 재채점한다. 기존 파일을 덮어쓰지 않는다.
mkdir submitted
"$root/score/bin/python" -m zipfile -e nreindex.zip submitted
env -u PYTHONPATH -u PYTHONSAFEPATH "$root/score/bin/python" "$dev/score_submission.py" \
    "$PWD/submitted" > nreindex-unpacked.json
cmp nreindex-results.json nreindex-unpacked.json
```

| 검증 대상 | SHA-256 |
|---|---|
| 원형·제외 마스크 보관본 | `f4dd695c6104b1c640cdc57b3bd5a6d458e8825eeb23fc087a8acbff916eb5e1` |
| N의 DB 목록 | `b8034e8e37ee3221475c4b14d78bf1ad620bf6c191d3c89ba5cde037234a7fb4` |
| REINDEX의 제출 동결 목록 | `1fa4bda16237e5976339a1231826cc5737200877bd00214c758a755f2c15b488` |
| 제출 ZIP | `b3b1940dadb717908ccf378efac388b74d4a5295fb94f1e04b0cbf7da4ea8481` |
| 공식 결과 JSON 및 ZIP 독립 재채점 JSON | `1bdb7b78e5b88ac95c05a7149fc669bef92dcc90ed367a58c247b9c964067c3c` |

최초 출력에서 4,008개 상을 제출했고 고유한 CIF 파일은 4,004개였다. ZIP을 새 경로에서 풀어 패키지 해시를 다시 확인하고 채점한 결과 전체 JSON이 같았다. 초기 검색부터 다시 예측해 출력이 같은지 확인하는 검증은 ZIP 재채점과 별도로 기록한다.

## 전체 공식 결과의 공개용 표 만들기

[공개용 비교표](development.md)는 [등록 목록](official-scores.tsv) 순서대로 해시를 검증하고 결과를 읽어 생성한다. 파일명은 최초 실험의 작업 폴더 기준이다. 사용한 결과를 모두 보유했을 때 아래처럼 새 파일로 만든다. 실제 상 수는 정답 파일마다 목록 길이만 사용한다. 추론이 모두 끝난 뒤에만 실행한다.

```bash
# 전체 결과 JSON이 있는 실험 폴더
python -m pxrd.refit.ledger "$repo/docs/official-scores.tsv" "$dev/reference/target.json" comparison.md
cmp comparison.md "$repo/docs/development.md"
```

[코드](../pxrd/refit/ledger.py)는 같은 시료에 대한 방법별 손익과 [기존 통계 검증](review.md#같은-시료에서의-손익과-차이의-불확실성)을 사용한다. 모든 정오가 같은 방법은 한쪽이 맞히고 다른 쪽이 틀린 시료가 양방향 모두 0건이다. 총점만 같아도 정오가 다른 경우는 별개로 표시한다. 각 방법의 해시가 달라졌거나 시료가 누락된 경우 공개용 표를 만들지 않는다.

## J REINDEX 재현

[자료 복원](#자료-복원)에서 기본 DB, 연구용 보충분과 J 보충분을 준비한다. [J WINDOW의 분리 재현](#j-window의-분리-재현-완료)에서 N, H, J 순으로 DB를 병합해 `$proof/bank`를 만든 직후 아래 명령을 실행한다. [N REINDEX와 같은 원형 보관본](#n-reindex-재현)의 SHA-256은 `f4dd695c6104b1c640cdc57b3bd5a6d458e8825eeb23fc087a8acbff916eb5e1`이다. 코드와 네이티브 모듈, 개발용 입력 및 별도 채점 환경은 앞 절을 따른다.

```bash
set -euo pipefail
templates=/absolute/path/to/pxrd-reindex-templates.tar.zst
tar --zstd -xf "$templates" -C "$proof"
(cd "$proof" && sha256sum --quiet --check "$repo/docs/reindex-inputs.sha256")
cd "$proof/bank"
bash "$repo/scripts/replay_window.sh" "$root/additions" "$dev/inputs" j "$proof/precision/donor-mask.bin" 2
bash "$repo/scripts/replay_reconsider.sh" j 2549012e95a37c4bd48d25882494bec80083986c2d9bcfd0a03914e0a2bec6eb 2
bash "$repo/scripts/replay_reindex.sh" j 2b0f06a98b0bca1d4ef8ecad96bde7b9ae69cf4f1e25d69f82e810fb23442a80 2
sha256sum --quiet --check reconsider-j/replay.sha256 reindex-j/replay.sha256
sha256sum runs/jreindex.sha256 jreindex.zip
# 예측 동결 후 채점 환경에서만 정답을 읽는다.
env -u PYTHONPATH -u PYTHONSAFEPATH bash "$repo/scripts/score_frozen.sh" \
    "$dev" "$root/score/bin/python" runs/jreindex.sha256 jreindex
mkdir submitted
"$root/score/bin/python" -m zipfile -e jreindex.zip submitted
env -u PYTHONPATH -u PYTHONSAFEPATH "$root/score/bin/python" "$dev/score_submission.py" \
    "$PWD/submitted" > jreindex-unpacked.json
cmp jreindex-results.json jreindex-unpacked.json
```

| 검증 대상 | SHA-256 |
|---|---|
| J의 DB 목록 | `4f350586963510db6e193d163f7a2b0385efcc895fa3033d972e5fc2991f6efb` |
| J REINDEX의 제출 동결 목록 | `a3c374c48baf4214f71d746aaf42191d1574871af94f1e234e6edc1d4903a1ef` |
| 제출 ZIP | `3387e388546b33eb9d51a4c12096a38c1f6bc298589e10068e1609155b0858c3` |
| 공식 결과 JSON과 ZIP 독립 재채점 JSON | `9b167ca76d7ac67de16397a2a4408eca3a2018f76b49e373e802c9aad9619821` |

최초 예측으로 만든 ZIP에는 상 4,004개에 대응하는 고유 CIF 4,000개가 있다. 이를 새 폴더에 풀어 채점한 결과 1,762/2,000건과 전체 결과 JSON이 원래 제출 폴더에서 채점한 것과 일치했다. 처음부터 모든 후보를 다시 계산하는 검증은 이 ZIP 재채점과 구분한다.

## 선택 실험용 보충분

[VARIANTS](axial-index.md#variants--같은-결정-유형-안에서-원자-배치-더-찾기)를 검증하기 위한 보관본 `pxrd-variants-templates.tar.zst`에는 `precision/variants.json`과 [Alexandria 출처 및 가공 내역](variants-sources.md)만 있다. REINDEX까지는 필요하지 않다. 보관본은 3,256,224바이트이고 SHA-256은 `d8cf0c89fc0072f0830e8e68f2f3728a0e1b960b03a768105c46ee93b6e1d38e`다. 풀어서 원래 두 파일과 바이트 대조했다. 합성 점검의 [사전 조건](axial-index.md#사전-판정-기준)과 개발용 채점 전 예측 차이 검사를 지킨다.

```bash
# N이나 J의 REINDEX까지 마친 뒤 해당 proof 폴더를 지정한다.
cd "$proof"
echo "d8cf0c89fc0072f0830e8e68f2f3728a0e1b960b03a768105c46ee93b6e1d38e  $archive_dir/pxrd-variants-templates.tar.zst" | sha256sum --check -
tar --zstd -xkf "$archive_dir/pxrd-variants-templates.tar.zst"
cd bank
bash "$repo/scripts/joint_study.sh" predict j 1 variants
# 별도 비교인 EDIT는 RECONSIDER의 결과만 사용한다.
bash "$repo/scripts/color_study.sh" predict j 1 edit
```

N 경로에서 실행할 때는 두 명령 모두 `predict j` 자리에 `predict n`을 쓴다. [선택 실험 등록](../pxrd/refit/lineup.py)에서 이 두 방법과 REINDEX를 이용하는 RESIDUAL, MARGINAL은 별도로 지정해야 한다. 등록 기능 추가만으로 채점이 허용되지는 않는다.

## J 생성 단계의 분리 재현 결과

[WINDOW를 다시 계산한 경로](#j-window의-분리-재현-완료)에서 7개 추가 제안 파일을 모두 새로 계산했다. 매 단계별로 저장한 입력과 출력의 해시를 검사하고 원래 실행과 예측 기록·제출 목록·ZIP을 직접 대조했다. J의 병합 목록은 `4f350586963510db6e193d163f7a2b0385efcc895fa3033d972e5fc2991f6efb`였다. 아래 세 단계의 제출 ZIP이 모두 최초 실행과 바이트 단위로 같았다.

| 단계 | 경과 시간 | CPython 관측 초기화 | 재현 확인 목록 SHA-256 |
|---|---:|---:|---|
| RECONSIDER | 145분 54초 | 12 | `bb6679dc88928ffc8073cf17670b5e43080db85ed4ad71e17f6701e2ebeacc05` |
| REINDEX | 7분 59초 | 3 | `9189b1c767eb44cc49452b10097d2d34382de6764b055f78d5d9010f60e4e611` |
| VARIANTS | 6분 33초 | 3 | `3380f9af77a9240465cae1a5e8adcf61f0d14282393717c8e50403fa28215275` |

WINDOW까지 포함해 초기화 62회에서 거부 또는 설정 오류는 없었다. 이 수는 프로세스 시작 시 관측이 활성화된 횟수다. 네이티브 코드와 별도 셸 명령의 모든 접근을 증명하지는 않는다. 여러 실험을 동시에 수행해 경과 시간에서 다른 계산의 영향을 분리할 수 없다. 압축본 해시 확인과 이미 병합된 공개 DB를 이용한 분리 추론을 각각 실행했다. 이 결과는 압축 해제부터 `variants` 단일 명령 전체를 다시 돌린 검증으로 세지 않았다.

분리 재현에서 새로 만든 `jvariants.zip`을 [채점 전용 명령](../scripts/grade_j_reindex.sh)으로 새 경로에 풀어 개발용 공식 판정을 다시 얻었다. 1,765/2,000건(상 수별 947·302·263·253건), CIF 좌표 반올림 경고 18건이었다. 원래 결과 파일과 시료별 판정을 포함해 모든 바이트가 일치했다. 결과 JSON의 SHA-256은 `6e3f13cc95b7a6a8f929fc1214008a3fa4acbb624b7a2bbb17e9e2ca9fed327a`다. 같은 제출의 재현 확인이므로 [공식 결과 목록](development.md)의 실험 수는 늘리지 않는다.

## 공간을 절약해 압축본부터 재현하기

압축 파일에서 어떤 예측도 불러오지 않고 전체 단계를 한 번에 확인하는 추가 실행을 준비했다. `variants-compact`는 `variants`와 같은 다섯 압축본, 같은 개발용 두 입력과 같은 전체 색인을 사용한다. 기존 목적지를 거부하고 새 경로의 권한을 제한한다. N → H → J 각 DB를 만들고 직전 단계와 일치하는지 구조·색인·출처·해시를 확인한다. 그 뒤 이번 실행의 직전 단계에 임시로 만든 SQLite 파일만 다시 해시를 확인하고 해제한다. 이전 DB, 압축본, 최종 J 및 모든 회절선 분할 파일은 그대로 둔다. 기본 DB와 N·H를 독립적으로 다시 쓸 계획이면 원래의 `variants`를 사용한다.

```bash
# 환경 절에서 지정한 별도 CPU 실행 환경을 사용한다. 임시 작업 공간은 압축본과 별도다.
bash "$repo/scripts/replay_j_study.sh" variants-compact "$archive_dir" "$dev/inputs" "$root/compact-j" 2
bash "$repo/scripts/grade_j_reindex.sh" "$root/compact-j/proof/bank/jvariants.zip" \
    "$dev" "$root/score/bin/python" "$root/grade-compact-j" variants
```

`variants-compact`의 검증 대상은 입력과 대조 파일 전체, 공개 DB와 중간 단계별 동결 목록, 마지막 ZIP 및 별도 채점이다. 공간 절약 여부는 검색 조건에 영향을 주지 않아야 한다. 동일 결과를 재확인해도 공식 비교표의 독립 실행 수를 추가하지 않는다.

### 다섯 보관본에서 다시 병합한 결과

[코드 a295518](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/commit/a295518)을 별도 경로로 꺼내 Python 3.12.14와 위 네이티브 모듈로 `variants-compact`를 시작했다. 임시 작업 경로는 메모리 파일 시스템에 만들었다. 보관본 다섯 개와 개발용 입력 두 개의 SHA-256이 일치했다. 복원한 기본 DB 3,983,209개에서 시작해 원본과 대조하고 SQLite 자체 검사 및 출처·행·인덱스 오프셋·회절선 연속성을 검사했다. N·H·J의 전체 파일 목록 해시가 모두 등록한 값과 일치했다.

| 재구축 단계 | 대표 구조 | 별칭 | 회절선 | 연결한 회절선의 SHA-256 |
|---|---:|---:|---:|---|
| N | 4,597,832 | 597,746 | 533,548,615 | `b7a92838848175919bae1b185d869a17f1418ac3cc7dbbe4f7c7a184e0e671b6` |
| H | 4,622,392 | 654,081 | 535,310,454 | `0e1efdc96dde8f38b7ea73af58ede767a2b453a51382f0bae5793250d6a27f81` |
| J | 4,639,427 | 658,474 | 535,991,718 | `8955614bebcab805ac58804046e0bd32cd3953850f5851ee12e2d7d9b0d90b62` |

같은 `variants-compact` 실행에서 이어서 보관한 합성 자료를 이용해 J WINDOW부터 VARIANTS까지 다시 계산했다. 경과 시간은 182분 53초, 사용자 CPU 시간은 203분 18초였다. CPython 관찰기는 WINDOW까지 44회, RECONSIDER까지 12회, REINDEX와 VARIANTS에 각 3회 더 초기화됐고 거부나 설정 오류 기록이 없었다. 병합 목록과 세 생성 단계의 재현 확인 목록, 최종 예측 기록, 동결 목록, ZIP을 [이미 병합한 J에서 시작한 별도 재현](#j-생성-단계의-분리-재현-결과)과 대조해 모두 일치했다.

그 ZIP을 다시 풀고 별도 채점 환경에서 1,765/2,000건을 확인했다. 반올림 경고 18회와 결과 파일 전체의 SHA-256 `6e3f13cc95b7a6a8f929fc1214008a3fa4acbb624b7a2bbb17e9e2ca9fed327a`가 최초 채점과 같았다. 이 검증의 시작점은 압축한 공개 DB와 색인, 합성 훈련 자료와 원형이다. 외부 원자료 다운로드와 모든 합성 훈련 자료 생성을 다시 수행한 것으로 해석하지 않는다.

## N 생성 단계의 분리 재현

위의 J와 별도인 [N WINDOW 재현](#n-window-전체-분리-재현-완료) 경로에서 공개 DB 입력만 유지하고 7개 생성 경로와 PROTECTED, RECONSIDER를 다시 실행했다. 입력·출력의 모든 등록 해시를 확인한 뒤 원본과 각 제안 파일 및 최종 두 단계의 예측, 제출 목록과 마지막 ZIP의 바이트를 대조했다. 모두 동일했다. CPython 관찰기 초기화는 이 구간에서 12회, 앞선 N WINDOW까지 포함해 56회였고 거부 기록이 없었다. 여러 실험이 같이 실행된 환경에서 이 구간의 경과 시간은 448분 11초, 사용자 CPU 시간은 85분 50초였다.

| 검증 대상 | SHA-256 |
|---|---|
| RECONSIDER 재현 확인 목록 | `029ccf59c3b92f5b3607dbcb81ac92f9c0771b07e3e1a37b1aaf9585ae91b676` |
| N RECONSIDER 제출 목록 | `ef8ca576f4f1816f7e5e460bffd17a2104a109fa4c7ad45be225b7d90c3d2379` |
| N RECONSIDER ZIP | `33e02b22dc0f222be8e93aafa67429357a34876bd0501cabb120e7d9e650f74e` |

### N REINDEX와 N VARIANTS 대조

같은 N 경로에서 두 축·사방정계 격자 재탐색과 보충 배치 비교까지 마쳤다. 각 단계의 예측 파일·제출 목록·ZIP이 최초 실행과 모두 같았다. 각 단계에서 CPython 관찰기를 3회씩 추가로 초기화했다. N의 WINDOW부터 VARIANTS까지 총 62회이며 접근 거부 기록은 없었다.

| 단계 | 경과 시간 | 재현 확인 목록 SHA-256 | ZIP SHA-256 |
|---|---:|---|---|
| N REINDEX | 5분 32초 | `b9a482896345b18d460c98bb5a0244a8972c67f2641de94ca17ff9af6168f6e4` | `b3b1940dadb717908ccf378efac388b74d4a5295fb94f1e04b0cbf7da4ea8481` |
| N VARIANTS | 6분 6초 | `ad3d8a1dc4fbd3b6295e4e74de0d82927d2ca3bc613cd2d2022f086877af81d9` | `75b2a9aecee5aabeeaea3689df9ece41e6773ca4467783536900181608063a1c` |

[독립 ZIP 채점](../scripts/grade_j_reindex.sh)에 N의 두 등록값도 추가했다. 네 가지 선택지 모두 [개발용 공식 목록](official-scores.tsv)의 결과 해시와 일치해야 한다. N을 재현한 `proof`에서 실행할 때의 예다.

```bash
for method in reindex variants; do
    bash "$repo/scripts/grade_j_reindex.sh" "$proof/bank/n$method.zip" \
        "$dev" "$root/score/bin/python" "$root/replay-score-n-$method" "n-$method" || exit 1
done
```

두 개의 재현 ZIP을 별도 폴더에 풀고 개발용 패키지의 전체 해시를 다시 확인해 로컬 공식 채점을 진행했다. N REINDEX는 1,757건(87.85%, 945·300·261·251건), N VARIANTS는 1,760건(88.00%, 946·300·262·252건)이었다. 두 경우 모두 pymatgen의 좌표 반올림 경고 17개가 있었다. 각 결과는 기존 점수 파일과 시료별 정오를 포함한 모든 바이트가 일치했다.

| N의 재채점 | 결과 파일 SHA-256 |
|---|---|
| REINDEX | `1bdb7b78e5b88ac95c05a7149fc669bef92dcc90ed367a58c247b9c964067c3c` |
| VARIANTS | `d2ab0a6ba53d6589c1a5fca7a53bc19ed3e862a938f3afdf491003084aa0dec7` |

## J와 N의 대칭 원형 단계 재현

이전 단계에서 추론한 VARIANTS로부터 [두 방법을 각각 시작](#여섯-보관본으로-j-bands-재생성)했다. J BANDS는 경과 11분 56초, J WYCKOFF는 7분 20초였다. CPython 관찰기는 각 3회와 4회 초기화됐고 거부·설정 오류가 없었다. 두 방법 모두 최초 예측 기록과 제출 목록·ZIP의 바이트가 일치했다.

| 재현 단계 | 재현 확인 목록 SHA-256 |
|---|---|
| J BANDS | `9c4448736228e5bb6921c538c353c79155516f3b764af5aac4437a5094a9d9cf` |
| J WYCKOFF | `37f0f83d92d54477f12d6d9284e1e4c1c34073e0fed0c302ec34cb02b2f7dce1` |

### N의 경로 차이와 검증 방식

첫 N BANDS 실행은 예측과 제출 목록까지 맞았고 ZIP 생성 직전의 중간 목록 검사에서 중단됐다. [PROTECTED와 RECONSIDER](#n-생성-단계의-분리-재현)에서 `exchange-n/raw.jsonl`, `orbit-n/raw.jsonl`, `anrl-n/raw.jsonl`의 이름이 재현용 폴더에서는 각각 `pool-raw-n/<이름>.jsonl`이다. 각 실제 파일은 같았다. 경로 문자열이 달라진 목록의 해시가 뒤 단계의 입력으로 이어졌다. 두 경로에서 PROTECTED→RECONSIDER→REINDEX→VARIANTS→BANDS 순서로, 앞 단계의 목록 자체를 제외하고 16·17·9·8·11개 항목의 바이트와 해시를 대조해 모두 일치했다. 단계 사이에 같은 파일을 다시 검사한 경우가 있다.

[재현 스크립트](../scripts/replay_motifs.sh)는 N VARIANTS의 분리 실행 목록 해시 `2e6ead1cc4ba88688ef0079132ee3fbce1578f22c32329373e2dc72dd4ddef5a`를 먼저 확인한다. 그다음 재현 경로의 목록 해시와 실제 파일을 검사한다. 이 목록에서 앞 단계 해시가 들어간 정확히 한 줄만 최초 VARIANTS의 `36b0f84ffeb0cfc1051b3c1dfc5323b2c5075079b1bba7a3ab53373de6e92bd3`로 바꿔 메모리에서 계산한 해시가 원래 등록값과 같아야 한다. 실제 파일은 쓰지 않는다. 이중 검증에서 대상 줄의 누락·중복·오류, 다른 줄의 변경을 거부하는지 [시험](../tests/test_replay_j_study.py)했다. 최초 예측, 제출 목록·ZIP과 채점 해시는 변경하지 않는다.

### N의 재실행 확인

앞선 중단 출력을 별도 보존하고 N VARIANTS에서 다시 추론했다. N BANDS의 중단 시점과 재실행에서 의사결정 파일·경로가 포함된 목록과 최종 제출 목록이 바이트 단위로 같았다. N BANDS와 N WYCKOFF 모두 이중 해시 검사를 통과했으며 원래 채점한 예측의 의사결정 파일 및 제출 목록과 ZIP도 각각 바이트 단위로 일치했다. 재실행 때 CPython 관찰기를 각 3회와 4회 초기화했으며 거부·설정 오류가 없었다.

| 단계 | 경과 | 분리 경로의 중간 목록 SHA-256 | 재현 확인 목록 SHA-256 |
|---|---:|---|---|
| N BANDS | 9분 8초 | `2190d969df3f16afe30038429e06392104f8738c8833c32795e05eae3313cec3` | `466b7a46c64768af2e8f25e2c38dd4cea89e2b2e12151478ad6fb7d4de1a15a7` |
| N WYCKOFF | 7분 0초 | `e2d14403758b71b1c8a297706df5964717a2d5c41385645f8d66c9a070371b27` | `449ca3de878c10b1694de2cc41c54dd90bd165d98c37f10a380610509f7a5c56` |

이 결과는 처음 채점한 네 예측의 재현 점검이다. [네 ZIP의 공식 판정 대조](#j-bands-빠른-확인)는 분리 경로에서 동일하게 재생성한 ZIP에도 적용된다. 중간 목록에서 경로 차이를 허용하는 다른 항목은 없다.

## 보조 실험의 중간 자료를 보관한 위치

기본 검색과 N·J에 필요한 자료는 유지했다. 로컬 작업 공간을 위해 이미 계산이 끝난 보조 적합 JSONL과 병합 전 보조 DB를 파일별로 압축하고, 해제한 내용의 바이트와 해시를 원래 파일과 대조했다. 새 압축본 합계는 547,725,856바이트다. 이 작업의 임시 파일이며 Git에는 올리지 않는다. 대회 ZIP을 채점하거나 [J BANDS](#j-bands-빠른-확인)를 재현할 때는 이 압축본이 필요 없다.

| 로컬 해시 목록 | 파일 | 용도 | 목록 SHA-256 |
|---|---:|---|---|
| refit-intermediate-inputs.sha256 | 23 | 초기 별도 적합의 중간 JSONL | `c13335606ce8777ca2efdc0b2c5602f627afb16265c2c070a4218e22102eb5f0` |
| pair-intermediate-inputs.sha256 | 10 | FI 및 두 상 교체 탐색 JSONL | `55738e257796aed2ecb15a045e358d7588384f6a9a36e9f65f6efb96e387daa4` |
| staging-intermediate-inputs.sha256 | 13 | 보조 출처의 병합 전 DB | `2c200b020f11f44821c0d679c7ae58a500d305131d65f1764074259609cfd18a` |

해당 실험을 계속해야 할 때만 필요한 목록을 골라 복원한다. 예를 들어 보조 DB 13개는 압축본을 유지한 채 풀면 약 916MB의 추가 공간이 필요하다.

```bash
(
    set -euo pipefail
    cd "$root"
    list=staging-intermediate-inputs.sha256
    echo "2c200b020f11f44821c0d679c7ae58a500d305131d65f1764074259609cfd18a  $list" | sha256sum -c -
    while read -r sha path; do
        if [[ ! -e "$path" && ! -L "$path" ]]; then
            zstd -dkq "$path.zst" -o "$path"
        fi
        printf '%s  %s\n' "$sha" "$path" | sha256sum --check --quiet -
    done < "$list"
)
```

## 자식 프로세스와 네이티브 파일 열기 점검

CPython 관찰기의 범위를 보완하려고 새 재현에는 Linux에서 [파일 열기 감사](../scripts/observe_replay.py)도 적용한다. 이 검사는 예측에 입력으로 주어지는 정보를 점검한다. 이미 여러 번 본 결과가 개발자의 가설에 영향을 주는 문제까지 해소할 수 없다.

1. 추론 가상환경의 Python과 별도로 준비한 소스, 네이티브 모듈 경로, 입력 경로를 지정한다. 지정한 압축 파일만 있는 경우와 달리 이 작업 공간에는 다른 실험과 정답도 있으므로, 작업 공간 안에서 읽은 파일의 허용 범위를 확인한다. 기존 [재현](../scripts/replay_j_study.sh)과 [초기 재실행](../scripts/replay_retry.sh)의 해시 대조도 그대로 수행한다.
2. `strace -f -y -z`로 본인이 시작한 추론 및 자식 프로세스가 성공한 `open`, `openat`, `openat2`, `creat`를 기록한다. 경로 판정에는 반환된 파일 설명자가 가리키는 경로를 사용한다. 입력은 두 파일, 자료는 등록된 압축본, 소스는 패키지·스크립트 및 필요한 해시 목록만 허용한다. 추론 가상환경과 런타임, 빌드한 모듈, 새 계산 폴더·임시 폴더 및 운영체제 라이브러리·장치·글꼴 캐시도 구분한다. 무관한 실험의 파일, 정답 경로와 이름, 알 수 없는 경로 또는 해석하지 못한 행이 있으면 통과시키지 않는다.
3. 원본 두 입력과 각 필요 압축본, 네이티브 모듈 실제 파일, 새 `expanded.db`가 열린 기록도 요구한다. 이 점검은 사후 검사다. 예측 명령의 접근을 사전에 차단하지 않는다. 상속한 파일 설명자, 네트워크, 메타데이터 조회와 모든 커널 입출력을 포괄하지 않는다. 보고서에는 경로별 원시 행 대신 종류별 횟수와 원시 기록의 SHA-256을 쓴다. 불명확한 열기 기록이 있는 경우에만 진단을 위해 로컬에 압축 기록을 남긴다.
4. [시험](../tests/test_observe_replay.py) 외에 임시 모의 실행으로 SQLite와 네이티브 모듈을 불러왔다. 첫 5,450회 중 30회가 시스템 글꼴 캐시여서 해당 폴더를 명시했다. 수정 후 정상 대조의 10개 프로세스에서 5,450회가 모두 분류됐다. 모의 `reference` 폴더 안의 시험 파일에 별도 이름으로 심볼릭 링크를 걸고 하위 명령이 한 번 읽게 하자 5,468회 중 금지 경로 한 건으로 검출해 탈락했다. 실험 자료의 정답을 대조 시험에 쓰지 않았다. 모의 실행에선 소스·두 입력·SQLite를 시험용으로 만들고 기본 공개 압축본의 첫 바이트만 읽었다.

```bash
# archives는 등록한 압축본을 둔 작업 공간의 루트다.
# checkout, inputs, native, 가상환경은 각각 그 아래 서로 분리된 디렉터리다.
# 새 작업 경로 하나와 보고서 하나를 지정한다. 두 경로 모두 미리 만들지 않는다.
python scripts/observe_replay.py retry "$checkout" "$archives" "$inputs" "$native" \
    "$new_directory" "$report" --workers 2
# J BANDS까지는 첫 인수를 bands로 바꾸고 새 경로를 따로 쓴다.
```

## 기존 선택 모듈과 신경망의 회귀 시험

[CPU 회귀 시험](../scripts/check_refit.sh)에 들어 있지 않은 두 묶음도 따로 확인했다. 기본 연구 환경에 추가 설치하지 않고 [기존 버전 목록](../requirements-cpu.txt)의 해당 의존성을 별도 경로에 두었다. Dara-XRD 1.3.0과 Ray 2.61.0을 포함한 환경에서 [기본 모듈](../tests/test_core.py)의 직접 회절, 원소 조회, 구조 대응, 검색과 정련 후보 선택 5개가 통과했다. 마지막 시험은 BGMN 실행 파일로 새 정련을 수행하는 시험은 아니다.

PyTorch 2.10.0+cpu, PyTorch Lightning 2.6.6, torch-geometric 2.6.1과 [PhaseDifformer의 고정 코드](https://github.com/quantumbeam/PhaseDifformer/tree/8bfeb7cac5eb3149b020ea30b1eecb13457bd12e)에서 Model·Config·Loss를 사용했다. [유도 및 비유도 추론의 캐시](../tests/test_phase.py) 한 시험에서 두 경로 모두 원래 계산과 허용오차 0으로 일치했다. 새 학습이나 정답에 대한 추가 채점은 없었다. [원래 전체 환경](reproduce.md)에서 같은 두 시험을 실행하는 명령은 다음과 같다.

```bash
# 지정 커밋의 PhaseDifformer가 있는 전용 작업 경로에서 실행한다.
for name in core phase; do
    PYTHONPATH="$repo" work/bin/python -m unittest discover -s "$repo/tests" -p "test_$name.py" -v
done
```

## 여섯 압축본부터 J BANDS까지 전체 재실행

[빠른 확인](#j-bands-빠른-확인)의 `bands-compact`를 별도 작업 경로에서 처음부터 실행했다. 추론에 사용한 `pxrd`와 `scripts`의 358개 파일은 [8fee9fc](https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex/tree/8fee9fc)와 전부 일치했다. 기존에 병합한 J나 저장해 둔 예측 폴더에서 시작하지 않았다. 등록한 압축본 여섯 개를 검증하고 공식 입력 두 파일을 복사했다. 기본 공개 DB와 검색 색인에서 N, H, J를 차례로 만들었다. 압축본에는 공개 원형, 마스크와 합성 학습 자료도 포함된다.

작업자 두 개로 경과 254분 53초, 사용자 CPU 224분 20초, 시스템 CPU 6분 43초였다. 다른 계산이 동시에 실행된 시간이다. WINDOW·RECONSIDER·REINDEX·VARIANTS·BANDS에서 CPython 관찰기를 44·12·3·3·3회 시작했다. 거부와 설정 오류 기록은 없었다. 이 실행은 [시스템 호출 검사](#자식-프로세스와-네이티브-파일-열기-점검)를 포함하지 않았다.

| 검증한 파일 | SHA-256 |
|---|---|
| J 병합 목록 | `4f350586963510db6e193d163f7a2b0385efcc895fa3033d972e5fc2991f6efb` |
| RECONSIDER 재현 기록 | `bb6679dc88928ffc8073cf17670b5e43080db85ed4ad71e17f6701e2ebeacc05` |
| REINDEX 재현 기록 | `9189b1c767eb44cc49452b10097d2d34382de6764b055f78d5d9010f60e4e611` |
| VARIANTS 재현 기록 | `3380f9af77a9240465cae1a5e8adcf61f0d14282393717c8e50403fa28215275` |
| BANDS 재현 기록 | `9c4448736228e5bb6921c538c353c79155516f3b764af5aac4437a5094a9d9cf` |
| 최종 결정 | `3bbcf737d0d3516b5a0fd8ee568a8482da1a0373c15a29752d68de55e82bfbdd` |
| 동결 목록 | `1a119c70a2cdb668e701e6efaab5cdd9651753acbf821fbd1e8017fbb321656a` |
| 제출 목록 | `235d2882e57accd3963c4735550e1f60db8d96d94a64195232cad7568ed730dd` |
| 제출 ZIP | `56e2ba775d350c06238bdd3674e4c4b9586485453f1a70fdd061fa18fd78c859` |
| 공식 채점 JSON | `358ee5088ac9378e9f96e7d841fad03de05f6bf2db901bcf7f0a9bdecb4b53ed` |

네 재현 기록은 앞서 병합된 J에서 시작한 재실행과 바이트 단위로 일치했다. 병합 목록·최종 결정·동결 목록·제출 목록·2,852,998바이트의 ZIP은 최초 예측과 같았다. 재생성한 ZIP을 별도로 풀고 공식 환경과 채점 자료를 확인한 뒤 **1,769/2,000건(88.45%)**을 얻었다. 1~4상별 950·302·264·253건, 시료별 정오를 포함한 결과 전체가 최초와 일치했다. CIF 좌표 반올림 경고는 18회였고 재채점에 2분 57초가 걸렸다. 같은 2,000건의 재현이므로 별도 성능 표본으로 세지 않는다.

### 후속 예측의 공간 확보

새 합성 점검의 예측 전후로 완료된 초기 시험 두 파일과 합성 배열 세 파일도 같은 방식으로 압축했다. `initial-intermediate-inputs.sha256`의 SHA-256은 `27d1910942f18b5c30e4ac08afc0fd1905932589774288adb5f2e441179af56c`이다. 이 목록에는 `smoke`의 시험용 DB와 색인 및 `precision/separate/{tune,test}`, `precision/split/train`의 `profiles.npz`가 있다. 466,490,434바이트를 248,358,693바이트로 보관했다. 다섯 파일 모두 해제 전후 원본 바이트와 SHA-256을 두 번 확인했다. 앞의 복원 명령에서 목록 이름과 해시를 교체하면 된다. J 예측에 필요한 학습 적합과 분할 목록, 기존 DB·색인, 예측 ZIP은 그대로다.

추가 조성 시험 전에 K·L·X의 기존 개발용 적합 JSONL 21개와 NOMAD의 다운로드 대상 목록 및 색인 배열 4개를 같은 방식으로 압축했다. 로컬 목록은 `auxiliary-intermediate-inputs.sha256`이며 SHA-256은 `f05bb5b77208441eb5eeca7e375a96808fc521136d60a5e920de6b6fe481cbac`이다. 원본 554,966,351바이트와 압축본 156,984,600바이트를 두 번 해제 대조해 원본 바이트 및 해시가 같은지 확인했다. 복원할 때는 [보조 실험 자료 복원 명령](#보조-실험의-중간-자료를-보관한-위치)에서 목록 이름과 해시를 바꾼다. DB와 회절선 색인, J·N의 원래 적합, 모든 개발용 제출과 채점 결과는 대상에서 제외했다.
