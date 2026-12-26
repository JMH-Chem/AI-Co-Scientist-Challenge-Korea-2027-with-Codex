# 관측만 받는 J 추론과 순서 독립성 점검

[등록된 개발용 결과를 그대로 재현하는 절차](replay.md) · [두 구간 검사](bands.md) · [세 경로의 사전 결정](routed.md) · [실험별 공식 결과](development.md)

## 실행 전 계획

개발용의 고정된 두 관측 파일을 그대로 다시 계산하면 재현성을 확인할 수 있다. 순서나 표본 이름에 영향을 받는지, 같은 관측을 더 작은 묶음으로 주어도 같은 구조가 나오는지는 따로 확인해야 한다. 공식 채점 114개를 보고 J ROUTED를 동결한 시점에 정했다. 후속 구조 생성 방법의 공동 채점은 아직 하지 않았다.

- 개발용 파일을 받지 않고도 공개 보관본 8개에서 J 색인과 사전을 준비하도록 한다. 기존 재현 경로의 입력 및 결과 해시 검사는 유지한다. 새 경로는 지정한 관측 두 파일만 복사하고, 새 작업 폴더 안에서 단계별로 해시를 계산한다. 고정된 공개 구조와 학습 파일을 사용한다. 정답·이전 예측을 주는 인자나 채점 과정은 두지 않는다.
- 대조용 관측은 원래 배포본 해시를 확인한 뒤 시드 20780515, PCG64로 2,000행 전체를 한 번 섞는다. 섞인 순서의 0부터 시작하는 새 번호에 `blind-`를 붙여 ID를 바꾼다. 500행씩 네 묶음으로 나눈다. 회절각, 세기, 원소 목록과 파장은 그대로다. 각 묶음마다 공개 DB 검색부터 별도로 실행한다. 새 폴더에는 원래 ID와의 대응표를 남기지 않는다.
- **J BANDS와 J ROUTED를 모두 확인한다.** 묶음별 제출 ZIP과 입력을 동결한 뒤 원래 순서를 복원한다. 공식 정답을 열지 않고 각 관측의 상 수와 제출 CIF 바이트의 SHA-256 다중집합을 대조한다. 파일명, 상의 순서나 ZIP 컨테이너 차이는 무시한다. 원래 제출 ZIP의 SHA-256은 아래와 같다.
- 관측 2,000개 각각이 두 경로 모두에서 일치하면 이 설정에서의 불변성을 확인한다. 불일치가 있다면 건수를 밝히고 원인을 조사한다. 재채점하거나 더 나은 쪽을 골라 합치지 않는다. 새 시료에 대한 검증이나 독립적인 정확도 표본으로 합산하지 않는다. 이 검사를 통과해도 개발용 반복 비교의 영향을 배제할 수 없다.

| 방법 | 원래 ZIP SHA-256 |
|---|---|
| J BANDS | `56e2ba775d350c06238bdd3674e4c4b9586485453f1a70fdd061fa18fd78c859` |
| J ROUTED | `63c17165e8b587cbca85b9861a2f422df9bab22c9eb71509d438ab376021c7f1` |

## 개발용 관측을 요구하지 않는 실행

**이 명령은 기존 J의 수록 범위를 고정한다.** 보관본의 공개 좌표는 처음 수집할 때 [당시 관측의 원소와 일부 회절 신호로 선별했다](acquisition.md). 보관본으로 DB를 병합할 때는 원래 관측 파일을 요구하지 않는다. 새 입력의 관측으로 수록 범위까지 갱신하려면 [기존 공개 자료 선별](public-search.md)과 [격자별 좌표 검색](nomad.md)부터 별도로 수행하고 새 DB 및 모델 파일을 검증해야 한다. 고정 DB에 대한 아래 검사는 이 수집 과정을 반복하지 않는다.

[재현 환경](replay.md#환경)에서 네이티브 모듈과 저장소를 절대 경로로 설정한다. 공개 구조·추가 DB·J·재지표화 원형은 [기본 네 압축본](j-reindex-archives.sha256), 추가 사전은 [VARIANTS](variants-sources.md), [WYCKOFF](wyckoff-sources.md), [단사정계](monoclinic-sources.md)와 [SYMPREC](symprec-sources.md)를 사용한다. 입력이나 정답 없이 보관본을 한 번 풀고 DB를 병합한다. 이미 사용한 작업 경로에는 덮어쓰지 않는다.

```bash
# repo, archives, bank_root, observations, result는 절대 경로로 둔다.
# bank_root 및 result는 아직 없는 새 경로다.
bash "$repo/scripts/replay_j_study.sh" public "$archives" "$bank_root"
bash "$repo/scripts/predict_j.sh" "$bank_root/proof/bank" "$bank_root/additions" \
    "$observations" "$result" 2 routed
(cd "$result" && sha256sum --check --strict export.sha256)
```

[추론 스크립트](../scripts/predict_j.sh)는 처음 두 인자의 읽기 전용 공개 파일을 새 폴더에 하드링크로 연결한다. 이들 경로는 같은 파일시스템에 두고 이후 직접 수정하지 않는다. 마지막 두 인자는 CPU 작업자 수와 방법이다. `bands`면 `j/jbands.zip`까지, `routed`면 같은 BANDS를 거쳐 `j/jrouted.zip`까지 생성한다. 관측을 바꿀 때마다 새 출력 경로를 지정한다. 후보를 못 찾거나 입력·동결 검증이 실패하면 중단하며 이전 예측을 끼워 넣지 않는다.

[입력 검사](../pxrd/refit/forward.py)에는 아래 두 파일만 사용한다. 제출용 CIF 생성 및 내보내기 방법은 등록된 재현 실험과 같다. 결합은 이번 입력과 그 입력에서 얻은 각 부모의 동결 목록을 대조한다. 개발용·별도 합성 패널의 등록된 결합은 종전 해시를 계속 요구한다.

| 파일 | 내용 |
|---|---|
| `samples.json` | 비어 있지 않은 배열. 행마다 서로 다른 문자열 `sample_id`, 중복 없는 원소 기호 목록 `elements`, `wavelength_angstrom` 1.54184 |
| `profiles.npz` | 동일한 순서의 문자열 `sample_ids`, 5~90° 간격 0.01°인 `two_theta_deg`, 음수나 결측이 없고 행 최댓값이 1인 실수 배열 `profiles` (시료 수 × 8,501) |

[여섯 입력 시험](../tests/test_forward.py)과 공개 출처·기존 재현·결합·Python 접근 기록 시험 17개를 통과했다. 기존 결과 폴더와 입력 파일의 심볼릭 링크, ID 중복이나 순서 오류, 정답 배열 또는 추가 필드 혼입 등을 검사했다. 실행 중 파일 접근 기록의 범위와 한계는 [감사 코드](../scripts/replay_observer.py)와 같다.

## 순서 점검용 관측 동결

[순서 점검 프로그램](../pxrd/refit/blind.py)으로 위 네 묶음을 생성했다. 시료 ID는 `blind-000000`부터 `blind-001999`까지다. 추론 전에 8개 파일을 검사했다. `draw.sha256`의 SHA-256은 `a09cbdfcd8a3d5154e348d4c4c361030e534a172f0b4ed0801a1ca3ebc75735a`이다. [여섯 검사](../tests/test_blind.py)에서 관측 배열 보존, 상을 내보낸 순서와 중복, 예측 파일 추가·변경, 접근 기록 누락 등을 확인했다.

```bash
python -m pxrd.refit.blind draw "$dev/inputs" blind
pin=a09cbdfcd8a3d5154e348d4c4c361030e534a172f0b4ed0801a1ca3ebc75735a
for i in 0 1 2 3; do
    python -m pxrd.refit.blind predict blind "$pin" "$i" "$bank" "$public" 2 || exit 1
done
```

기존에 검증한 공개 DB와 공개 자료의 경로를 각각 `bank`, `public`에 지정한다. 각 묶음에서 입력과 공개 자료만 받아 새 임시 경로에 추론하고, 동결한 입력과 출력, 로그와 ZIP의 복사본을 대조한 뒤 임시 중간 산출물을 해제한다. 기존 제출과의 비교는 별도 단계에서만 한다. 개발용 배포본 해시를 확인하는 단계는 추론과 분리된다.
