# 공개 결정 원형에서 빠르게 원소를 배치하는 실험

[SUB](substitution.md)에서 채택한 구조를 유지하고 다른 관측에서만 새 구조를 찾는다. 검색 공간과 검증 조건은 개발용에서 이 실험의 결과를 보기 전에 고정한다. 기존 개발용에서 공개 DB만으로 모든 상을 구성할 수 없는 경우가 많았다는 집계는 연구 방향에 영향을 줬다. 개발용 정답, 정답의 구조·식별자·조성은 원형 수집, 검색 및 후보 선택에 사용하지 않는다.

## 원자료와 선정

[AFLOW Prototype Encyclopedia](https://github.com/aflow-org/aflow_prototype_encyclopedia/tree/fb7421bb2522888b6a0a4ff91e124c6c65191096)를 썼다. 자료 저작권은 2026 M.J. Mehl, H. Eckert, S. Curtarolo에 있다. 배포 조건은 [Apache License 2.0](https://www.apache.org/licenses/LICENSE-2.0)이다. 다섯 권의 논문은 [1](https://doi.org/10.1016/j.commatsci.2017.01.017), [2](https://doi.org/10.1016/j.commatsci.2018.10.043), [3](https://doi.org/10.1016/j.commatsci.2021.110450), [4](https://doi.org/10.1016/j.commatsci.2024.112988), [5](https://doi.org/10.1016/j.commatsci.2026.115022)에서 볼 수 있다. 원본 CIF 및 가공된 원형 자료는 이 저장소에 싣지 않는다.

[추출기](../pxrd/prototypes/encyclopedia.py)가 모든 info.json과 aflow.cif 경로와 바이트를 검증한다. 총 2,124개 중 1,483개를 사용했다. 원소 종류 수 또는 공간군 범위 밖 153개, 관용 셀 기준 48원자 초과 446개, 부분 점유 26개, 대칭 불일치 5개, 원자 수 불일치 4개, 거리·부피 조건 미충족 4개, 원소 수 불일치 2개, CIF 읽기 실패 1개를 제외했다. hR 표기는 능면정계 기본 셀의 원자 수를 세 배로 해 관용 셀과 대조했다.

| 자유도 | 구조군 | 1원소 | 2원소 | 3원소 | 4원소 |
|---:|---|---:|---:|---:|---:|
| 1 | 입방정계 | 12 | 60 | 40 | 8 |
| 2 | 정방·삼방·육방정계 | 30 | 284 | 277 | 78 |
| 3 | 사방정계 | 8 | 192 | 182 | 54 |
| 3 | 단사정계 | 13 | 116 | 98 | 31 |

spglib의 0.01 Å 기준으로 관용 셀을 구하고 원소 이름을 제거한 뒤 부피를 1로 바꿨다. 같은 원소였던 자리끼리 하나의 집합으로 묶었다. 외부 자료에 같은 유형의 구조가 있을 수 있어 완전히 새로운 결정 유형을 찾아냈는지 평가하는 시험으로 해석할 수 없다.

## 예비 검색과 검증

1. [부분 구조 인자](../pxrd/prototypes/screen.py)를 원자당 36 Å³ 기준으로 계산한다. 각 자리 집합의 복소 진폭을 구한 뒤, 역격자 계수 제곱이 같은 반사에서 실수 내적을 합친다. 오프대각 성분에는 2를 곱한다. 원소를 배치할 때 원자 산란 인자를 곱해 총 강도를 얻는다.
2. [예비 검색](../pxrd/prototypes/screen.hpp)은 관측에서 추정한 원소 집합의 모든 순열을 시험한다. 강한 회절선 최대 32개로 점수를 계산한다. 자유도 3인 경우 예상 피크 5개와 관측 피크 7개에서 무관한 세 방향을 찾고, 나머지는 7개와 8개에서 시작한다. 가중치 유무와 자유도별로 각각 최대 12개 배치를 남긴다.
3. 선택된 배치의 초기 셀 부피를 원소별 반지름으로 다시 추정한다. [기존 계산](../pxrd/prototypes/decorate.py)으로 모든 원자에서 직접 회절선을 만들고 최대 44개 선을 사용해 격자와 배경을 맞춘다. [공통 확인](../pxrd/prototypes/confirm.py)과 [좌표 조정](../pxrd/prototypes/relax.py)은 앞선 실험과 같다. 생성 후보를 받아들이려면 초과 편차의 90%와 120을 모두 넘게 줄여야 한다.
4. 합성 조정에서 SUB 대비 원본 포함 1,181/1,200 이상, 한 원본 제외 518/1,200 초과를 요구한다. 별도 점검에서도 각각 1,190 이상과 490 초과를 모두 만족한 경우에만 N에서 평가한다. 다른 생성법을 조합하지 않고 SUB와 직접 비교한다. 앞선 시료별 제출물과 최소 두 건 이상 달라질 때만 별도 공식 채점한다.

[단위 시험](../tests/test_screen.py)에서 네 구조군의 회절 강도를 원자별 계산과 대조하고, 같은 자리 배치에서 예비 검색과 개별 계산의 최상위 점수를 비교했다. 별도 입방정계 사례에서 최종 격자도 다시 찾았다. 계산 구현을 점검한 것으로 실험 정확도와 구분한다.

## 재현 명령

[기존 합성 자료와 SUB](substitution.md)가 있는 경로에서 실행한다. 네이티브 모듈을 다시 빌드해야 한다.

```bash
git clone https://github.com/aflow-org/aflow_prototype_encyclopedia.git anrl-source
git -C anrl-source checkout --detach fb7421bb2522888b6a0a4ff91e124c6c65191096
bash "$repo/scripts/build_refit.sh" native-screen
export PYTHONPATH="$PWD/native-screen:$repo" PYTHONSAFEPATH=1
python -W ignore -m pxrd.prototypes.encyclopedia anrl-source anrl.json
sha256sum anrl.json
bash "$repo/scripts/substitute_study.sh" tune full 1 anrl
bash "$repo/scripts/substitute_study.sh" tune miss 1 anrl
```

입력 두 파일씩 2,124쌍을 합친 해시는 `223d57d15e6b41247e736aef040abb7e95facd6beb3426f6177afc0ee253bc3e`이고 추출한 익명 원형 파일의 SHA-256은 `57111dd924f608fe0498efadf4bf7fa1b87301d66ddf64bc6dff2953c7254015`다.

## 격자로부터 직접 만든 질서 구조

공개 원형 사전에 특정 원소 배열이 없더라도, 같은 종류의 자리들을 여러 종류의 원소로 질서 있게 채워 후보를 만들 수 있다. [ORDERED](../pxrd/prototypes/ordering.py)는 회절 관측, 공개 결정구조, 대회 자료를 사용하지 않고 아래 다섯 격자에서 시작한다. 원형을 만들 때의 원자 수 기준은 원소를 배치한 기본 셀에 적용한다.

| 바탕 격자 | 최대 원자 수 | 대칭이 다른 초격자 | 이원계 | 삼원계 | 제외한 삼사정계 |
|---|---:|---:|---:|---:|---:|
| 면심입방 | 6 | 27 | 81 | 169 | 0 |
| 체심입방 | 6 | 27 | 76 | 156 | 18 |
| 단순입방 | 6 | 33 | 100 | 213 | 0 |
| 육방조밀 | 8 | 20 | 191 | 910 | 124 |
| 다이아몬드형 | 8 | 13 | 130 | 643 | 11 |
| 합계 | | 120 | 578 | 2,091 | 153 |

1. 행 벡터 기준으로 Hermite 표준형 정수 행렬을 만들어 초격자를 열거한다. 바탕 격자의 점군 회전과 정수 기저 변환으로 겹치는 경우를 한 번만 사용한다. 육방조밀의 축비는 이상적인 √(8/3)이다.
2. 기본 셀의 원소 종류는 두 개 또는 세 개다. 번호의 이름만 다른 배치, 공간군 연산과 평행 이동으로 겹치는 배치를 합친다. 원소 이름을 그대로 유지하는 더 짧은 평행 이동이 있으면 이를 제외한다. 예를 들어 네 자리가 반복되는 ABAB는 AB에 포함되지만 AB를 한 자리 A로 줄일 수는 없다.
3. spglib로 관용 셀을 만들고 부피를 1로 정규화한다. 현재 회절선 검색 범위를 벗어나는 삼사정계를 제외해 2,669개 원형을 얻었다. 서로 다른 바탕 격자나 실제 원소에 대한 안정성은 판별하지 않는다. 파일 SHA-256은 `ebe205539e7ef27860d20ef75af3ed7a163662d3698958918f83412078297e32`이다.
4. [단위 시험](../tests/test_ordering.py)에서 초격자 수, 병진 주기, 원소 배치의 동치, CuAu·CuPt형과 섬아연석형의 공간군을 확인했다. 이후 회절선 비교는 ANRL과 동일한 부분 구조 인자 계산과 정밀 격자 보정을 사용한다.
5. 엄격한 SUB를 대조로 둔다. 합성 조정에서 원본 포함 1,181건 이상, 한 개 제외 518건 초과, 별도 점검에서 각각 1,190건 이상과 490건 초과를 요구한다. 통과해야 N의 SUB에 독립적으로 적용하며, 앞선 개발용 제출물과 차이가 2건 이상인 경우에만 채점한다. 이미 고정한 [공동 비교](pool.md)의 후보에는 더하지 않는다.

```bash
# 부분 구조 인자 모듈을 포함한 환경에서 실행한다.
python -W ignore -m pxrd.prototypes.ordering ordered.json
for bank in full miss; do
    bash "$repo/scripts/substitute_study.sh" tune "$bank" 1 ordered
done
# 통과 후 tune을 test로 바꿔 별도 점검한다.
# 별도 점검도 통과했을 때만 ndb에서 실행한다.
bash "$repo/scripts/substitute_predict.sh" n ordered 1
```
