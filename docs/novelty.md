# 구조와 조성의 누락을 구분하는 새 합성 점검

[앞선 합성 600건](prospective.md) · [통합 자료 X](supplementary-search.md#nmp의-별도-점검과-x-추가-목록-확정) · [후보 재검토](pool.md) · [추출 및 집계 코드](../pxrd/refit/novelty.py)

## 예상 질문과 한계

공개 DB J의 일부 후보와 원소·원자 수 비율까지 같은 상을 찾아내는 문제와 기약 조성부터 새로 찾아야 하는 문제를 나눠 본다. 앞선 VAF와 NMP 등은 공개 자료의 서명과 출처로 분리했다. 그 조건에서는 가린 상과 허용차 안에서 동치인 구조가 비교 DB에 남을 수 있다. 이번에는 가린 상이 J의 실제 후보와 맞지 않는 경우를 모은다. 심하게 새로운 조성을 의도적으로 많이 넣으므로 대회에서의 빈도나 완전 복원율을 추정할 수 없다.

실제 개발용에서 여러 방법을 채점한 뒤에 실시하는 추가 점검이다. 아직 J의 PROTECTED와 RECONSIDER 및 X의 실제 개발용 채점은 진행하지 않았다. 과거 채점과 방법 개발의 관계를 없애지는 못한다. 이 점검의 원본 목록과 평가 조건은 첫 추출 전에 고정한다. 이 점검으로 원형이나 판정 문턱을 고르지 않는다.

## 사전 결정

- 합성 600건을 아래 세 묶음에 각각 200건씩 배정한다. 묶음마다 1~4상 50건씩이다. 1,500개의 원본 모두 서로 다른 기약 조성을 사용한다. [이전 합성 15개 목록](../pxrd/refit/novelty.py)의 훈련·조정·점검에 사용한 공개 행 44,700개에서 기약 조성 39,709개를 미리 제외한다. 15개 파일 이름과 해시를 결합한 SHA-256은 `e434c1cadc93e3cb44f7522bed6264faf6c6eb1808725f2aeefd7466b5258f30`이다. 이전 합성 전부와 익명 원형까지 분리했다는 의미는 아니다.
- [원자 자리와 공간군으로 근사한 유형](../pxrd/search/manifest.py)의 7개 분할 중 6번으로 제한한다. 유형당 세 모집단 각각에서 최대 24개다. 회절선이 있고 원자 80개와 원소 4종 이하이면서 모든 산란 계수가 제공되는 원본을 택한다. 추출 시드 20710227, [독립 회절 계산](../pxrd/refit/independent.py) 시드 20710228로 한다.
- 1,100개 공통 원본은 이전 N·J에 함께 추가한 Alexandria PBEsol·SCAN 및 Materials Project 2026 BY-C 영역에서 가져온다. X와 J의 해당 DB 행이 좌표를 포함해 일치해야 한다. 나머지 400개 원본은 L 이후에 X에 넣은 11종 자료의 신규 행에서 고른다.
- 두 특수 묶음 모두에서 새 원본은 한 시료에 정확히 한 개다. 원소의 합집합은 입력에 포함한다. 어느 원소가 새 원본인지, 어느 시료가 특수 묶음인지를 알려 주지 않는다. 점검 대상의 출처·세기·분류 표지·참조 위치는 예측기에서 분리한다.

| 묶음 | J·L에 대한 조건 | X에서의 조건 |
|---|---|---|
| 공통 | 모든 원본이 있다 | 모든 원본이 있다 |
| 조성만 존재 | 같은 기약 조성의 후보가 각 DB에 1~32개 있고 전부 구조 대조에 불일치하는 새 원본 한 개를 넣는다 | 모든 원본이 있다 |
| 조성도 부재 | 기약 조성부터 두 DB 모두에 없는 새 원본 한 개를 넣는다 | 모든 원본이 있다 |

J는 4,639,427행의 기록을 사용한다. L은 X의 첫 5,236,615행이다. 같은 조성의 후보를 전부 대조하는 비용을 제한하기 위해 후보가 32개를 넘을 때는 그 조성을 제외한다. CIF로 썼다가 읽은 두 구조를 `StructureMatcher(ltol=0.2, stol=0.3, angle_tol=5)`로 확인한다. 하나라도 맞거나 비교 도중 예외가 나면 제외한다. 이 조건 때문에 후보가 적은 조성이 더 자주 들어갈 수 있다. J의 공개 후보만 쓰는 P 또는 FB가 가린 상과 일치하면 집계를 중단한다.

## 채점 전에 정한 비교

1. 주 비교는 **J RECONSIDER와 J WINDOW**다. 두 누락 묶음을 합친 400건에서 완전 정답을 추가로 얻은 수와 잃은 수를 계산한다. 공통 200건의 결과는 따로 낸다. J P, J FB, J PROTECTED는 관측만으로 생성 전에 해결 가능한 범위와 생성 후보 추가 및 교체의 영향을 구분하는 대조다.
2. X의 P·FB·WINDOW는 모두 원본을 검색할 수 있는 양성 대조다. X에 RECONSIDER를 적용할지 정하는 이전 [VAF 합성 규칙](prospective.md#j의-생성-구조-재검토와-x의-추가-비교-조건)에는 이번 점검이 관여하지 않는다.
3. 두 DB의 여덟 예측을 전부 만들고 해시를 공개한 뒤 한 번에 대조한다. 각 정답 상과 제출 상은 일대일로 배정한다. 시료 전체 정답 수, 일치한 상 수, 가린 상 자체의 일치 수를 나눈다. 혼합 전 가장 높은 상의 10%에 못 미친 성분이 있거나 가린 상이 그 조건에 들었을 때의 결과도 집계한다. 각 묶음 안에서 나눈 수이므로 전체에 더하지 않는다.
4. 실험에는 실제 개발용의 원소 조건에 따라 만들었던 공개 DB를 재사용했다. 상의 구체적 출처가 같거나 원형 사전으로 표현할 수 있는 구조가 남을 수 있다. 점수는 소규모 합성 스트레스 시험의 결과로만 사용한다.

## 실행 방법

[이전 환경](replay.md)에서 X의 결합 순서와 무결성을 확인한 뒤 실행한다. 생성용 파일과 추론용 링크, 채점용 파일은 Git 저장소 밖에 둔다. 감사는 [일부 파이썬 파일 열기](../scripts/replay_observer.py)에 한정된다.

```bash
cd "$root"
(cd jdb && sha256sum --check --quiet union.sha256)
(cd xdb && sha256sum --check --quiet union.sha256)
(cd xdb && python -W ignore -m pxrd.refit.novelty ../novelty --generate ../jdb .. --workers 1)
(cd novelty && sha256sum --check --quiet draw.sha256)
# draw.sha256의 해시를 기록하고 draw_sha로 지정한다.
for tag in j x; do
    bash "$repo/scripts/novelty_inference.sh" "$root" "$tag" "$draw_sha" 1 \
        > "novelty/$tag.log" 2>&1 || exit 1
    grep -c PXRD_AUDIT_ACTIVE "novelty/$tag.log" || exit 1
    if grep -Eq 'PXRD_AUDIT_DENIED|PXRD_AUDIT_CONFIGURATION_ERROR' "novelty/$tag.log"; then exit 1; fi
done
python -m pxrd.refit.novelty novelty --freeze
# 이제 frozen.json의 해시도 등록하고 freeze_sha로 지정한다.
(cd xdb && python -W ignore -m pxrd.refit.novelty ../novelty \
    --score "$draw_sha" "$freeze_sha" --workers 1 > ../novelty/score.json)
```
