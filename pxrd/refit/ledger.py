"""Publish a GitHub-readable comparison from the verified official score list.

Only aggregate counts leave the working directory. The phase index is used
after inference to check strata, never as a prediction input.
"""

import argparse
import hashlib
import re
from pathlib import Path

from pxrd.refit import report

TARGET = 1450
BENCHMARKS = (
    "A",
    "W80",
    "P · 혼합 상 수",
    "AF · P",
    "N · WINDOW",
    "J · WINDOW",
    "N · RECONSIDER",
    "J · RECONSIDER",
    "N · REINDEX",
    "J · REINDEX",
    "X · WINDOW",
    "X · RECONSIDER",
)


def comparison(table, i, j):
    """A paired comparison from i to j, retaining signs if we reverse it."""
    if i == j:
        raise ValueError("a comparison needs two methods")
    gains, losses, bounds, p, q = table[max(i, j)][min(i, j)]
    if i > j:
        gains, losses, bounds = losses, gains, [-bounds[1], -bounds[0]]
    return sum(gains), sum(losses), bounds, p, q


def probability(p):
    return "<0.001" if p < 0.001 else f"{p:.4f}"


def render(model, digest):
    names, rows = model["labels"], model["results"]
    if names[0] != "A" or not all(
        re.fullmatch(r"[0-9a-zA-Z가-힣]+(?:[ ·-]+[0-9a-zA-Z가-힣]+)*", s) for s in names
    ):
        raise ValueError("unexpected method or baseline")
    if not re.fullmatch(r"[0-9a-f]{64}", digest):
        raise ValueError("invalid registry digest")
    gained = model["gained"]
    total = list(map(sum, rows))
    n = len(total)
    order = sorted(range(n), key=lambda k: -total[k])
    best = order[0]
    winners = [k for k in order if total[k] == total[best]]
    others = [k for k in order if k not in winners]
    distinctive = {tuple(g) for g in gained}
    lines = [
        "# 개발용 공식 채점 전체 비교",
        "",
        f"**최고 {total[best]:,}/{report.TOTAL:,}건({total[best] / 20:.2f}%)**을 기록한 방법은 "
        + ", ".join(names[k] for k in winners)
        + f"이다. 기준 A와의 차이는 {total[best] - total[0]:+,}건, 목표 72.50%와의 차이는 "
        + f"{total[best] - TARGET:+,}건이다.",
        "",
        f"같은 개발용 자료를 로컬 대회 채점기로 평가한 {n}개 결과다. "
        f"시료별 정오가 서로 다른 경우는 {len(distinctive)}가지다. "
        "반복해서 본 시료에 대한 비교이므로 본선 성능을 추정하기 어렵다. "
        "합성 템플릿 식별률과 합성 검증 결과는 제외했다.",
        "",
        "[최초 7개 방법](retry-validation.md) · [격자 재탐색](axial-index.md) · "
        "[오답과 불확실성](review.md) · [재현 명령](replay.md) · [결과 해시](official-scores.tsv)",
        "",
        f"## {names[best]} 선택 시 같은 시료에서의 변화",
        "",
        "각 행은 기준 방법에서 표제의 방법으로 바꿨을 때의 변화다. "
        "최고점이 같으면 결과 목록에서 먼저 나온 방법을 비교 대상으로 썼다. "
        "주요 단계와 동점 방법, 바로 아래 점수의 방법을 표시했다.",
        "",
        "| 기준 | 얻음 | 잃음 | 차이 | 재표집 95% 구간 | 양측 p | Holm 보정 p |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    selected = [names.index(k) for k in BENCHMARKS if k in names]
    selected += winners + [i for i in others if total[i] == total[others[0]]]
    for i in dict.fromkeys(selected):
        if i == best:
            continue
        up, down, (lo, hi), p, q = comparison(model["stability"], i, best)
        if (up, down) != (gained[i][best], gained[best][i]):
            raise ValueError("transition mismatch")
        lines.append(
            f"| {names[i]} | {up:,} | {down:,} | {(up - down) / 20:+.2f}%p | "
            f"{lo / 20:+.2f}~{hi / 20:+.2f}%p | {probability(p)} | {probability(q)} |"
        )
    lines.extend(
        [
            "",
            "실제 상 수로 층화한 대응 재표집 구간과 양측 정확 McNemar 검정을 썼다. "
            f"Holm 보정에는 등록한 비교 {n * (n - 1) // 2:,}쌍을 모두 포함했다. "
            "자료를 보고 새 방법을 제안한 영향이나 최고점 선택의 편향은 남는다.",
            "",
            "## 전체 방법의 상 수별 정답",
            "",
            "정답 수 내림차순이며 동점이면 등록 목록 순이다. 번호는 목록의 행과 같다. "
            "마지막 열에 번호가 있으면 해당 행과 2,000건의 정오가 전부 같다. "
            "제출 구조가 같다는 뜻은 아니다. P에서 고정한 상 수는 W80의 예측이다.",
            "",
            "| 번호 | 방법 | 1상 / 1,000 | 2상 / 334 | 3상 / 333 | 4상 / 333 | "
            "정답 | 완전 복원율 | A 대비 얻음 / 잃음 | 같은 정오 |",
            "|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for i in order:
        prev = next((j + 1 for j in range(i) if gained[i][j] == gained[j][i] == 0), "–")
        hits = " | ".join(f"{v:,}" for v in rows[i])
        lines.append(
            f"| {i + 1} | {names[i]} | {hits} | {total[i]:,} | {total[i] / 20:.2f}% | "
            f"{gained[0][i]:,} / {gained[i][0]:,} | {prev} |"
        )
    lines.extend(
        [
            "",
            f"결과 목록 SHA-256은 `{digest}`이다. "
            "[집계 코드](../pxrd/refit/ledger.py)가 각 결과의 해시, 전체 판정, 실제 상 수별 합계와 "
            "같은 시료 여부를 확인한 뒤 이 표를 만든다. 개별 시료의 이름과 판정은 공개하지 않는다.",
            "",
        ]
    )
    return "\n".join(lines)


def build(registry, index):
    arms = report.registry(registry)
    data = report.summary(arms, [], phase_index=index)
    return render(data, hashlib.sha256(registry.read_bytes()).hexdigest())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("registry", type=Path)
    p.add_argument("phase_index", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    document = build(args.registry, args.phase_index)
    with args.output.open("x", encoding="utf-8") as dest:
        dest.write(document)
