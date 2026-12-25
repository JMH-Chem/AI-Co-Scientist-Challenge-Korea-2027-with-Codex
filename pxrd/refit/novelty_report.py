"""Reconcile three frozen aggregate reports. No per-sample files required."""

import argparse
import hashlib
import json
from pathlib import Path

from pxrd.refit import stability

LABELS = {"common": "모두 보유", "related": "조성만 보유", "unseen": "조성도 없음"}
ARMS = (
    "j-P",
    "j-FB",
    "j-WINDOW",
    "j-PROTECTED",
    "j-RECONSIDER",
    "j-REINDEX",
    "j-VARIANTS",
    "x-P",
    "x-FB",
    "x-WINDOW",
)
TRANSITIONS = (
    ("j-WINDOW", "j-RECONSIDER", "j-RECONSIDER"),
    ("j-RECONSIDER", "j-REINDEX", "exact"),
    ("j-REINDEX", "j-VARIANTS", "variants-exact"),
)
FILES = ("score.json", "reindex-score.json", "variants-score.json")


def combined(*rows):
    keys = set.union(*(set(r) for r in rows))
    result = {}
    for key in keys:
        terms = [r[key] for r in rows if key in r]
        if any(type(x) is not int or x < 0 for x in terms) or len(set(terms)) != 1:
            raise ValueError("incompatible prior reports")
        result[key] = terms[0]
    return result


def check_pair(row, a, b, key):
    n = row["n"]
    left, right = row[a], row[b]
    g, lost = row[key + "-gain"], row[key + "-loss"]
    if (
        right - left != g - lost
        or not 0 <= g <= min(right, n - left)
        or not 0 <= lost <= min(left, n - right)
    ):
        raise ValueError("inconsistent paired gains and losses")


def check(row, *, hidden):
    n, total = row["n"], row["phases"]
    if not 0 < n <= total <= 4 * n:
        raise ValueError("invalid group size")
    for method in ARMS:
        ok, correct = row[method], row[method + "-matches"]
        if not 0 <= ok <= n or not ok <= correct <= total:
            raise ValueError("inconsistent matches")
        if hidden:
            found = row[method + "-missing"]
            if not ok <= found <= min(n, correct) or correct - found > total - n:
                raise ValueError("inconsistent hidden phase")
            if method in ("j-P", "j-FB") and found:
                raise ValueError("a public-only baseline matched an absent structure")
        check_pair(row, "j-WINDOW", method, method)
    for a, b, key in TRANSITIONS[1:]:
        check_pair(row, a, b, key)
        if hidden:
            check_pair(row, a + "-missing", b + "-missing", key.replace("exact", "hidden"))


def reconcile(main, index, final):
    if not main.keys() == index.keys() == final.keys():
        raise ValueError("different groups")
    stats = {}
    for k, r in main.items():
        if not index[k].items() <= final[k].items():
            raise ValueError("earlier totals missing")
        row = combined(r, index[k], final[k])
        check(row, hidden=k == "missing" or k.startswith(("unseen", "related")))
        stats[k] = row

    def add_up(key, parts):
        for field, count in stats[key].items():
            if count != sum(stats[k].get(field, 0) for k in parts):
                raise ValueError(f"inconsistent strata in {key}")

    for label in LABELS:
        strata = []
        for i in range(1, 5):
            key = f"{label}-{i}"
            strata.append(key)
            if stats[key]["n"] != 50 or stats[key]["phases"] != i * 50:
                raise ValueError("incorrect design counts")
        add_up(label, strata)
        prev = label
        for extra in ("-weak", "-missing-weak"):
            k = label + extra
            if k in stats:
                if any(val > stats[prev].get(field, 0) for field, val in stats[k].items()):
                    raise ValueError("overlapping subgroups are not nested")
                prev = k
    add_up("missing", ["related", "unseen"])
    add_up("all", list(LABELS))
    return stats


def effect(stats, key):
    group = stats["missing"]
    gain, loss = group[key + "-gain"], group[key + "-loss"]
    trials = tuple(
        (r["n"], r[key + "-gain"], r[key + "-loss"])
        for g in ("related", "unseen")
        for i in range(1, 5)
        for r in (stats[f"{g}-{i}"],)
    )
    if tuple(map(sum, zip(*trials))) != (400, gain, loss):
        raise ValueError("inconsistent paired strata")
    bounds = stability.interval(trials)
    return gain, loss, bounds, stability.exact(gain, loss)


def display(method):
    tag, arm = method.split("-")
    return tag.upper() + " " + arm


def summary(stats, pins):
    missing = stats["missing"]
    gain, loss, (lo, hi), p = effect(stats, "j-RECONSIDER")
    lines = [
        "# 조성 분리 합성 점검 결과",
        "",
        "[사전에 고정한 방법과 한계](novelty.md) · [주 분석과 보조 분석의 집계 코드](../pxrd/refit/novelty_report.py) · [공식 개발용 결과](development.md)",
        "",
        "## 원본이 하나씩 빠진 400건",
        "",
        f"**주 비교에서 J WINDOW {missing['j-WINDOW']}건, J RECONSIDER {missing['j-RECONSIDER']}건**이다. "
        f"새 정답 {gain}건과 손실 {loss}건으로 순변화는 {gain - loss:+d}건({(gain - loss) / 4:+.2f}%p)이다. "
        f"누락 유형과 상 수를 고정한 대응 재표집의 중앙 95% 구간은 [{lo / 4:+.2f}, {hi / 4:+.2f}]%p, "
        f"양측 정확 McNemar 검정의 p값은 {p:.4g}이다.",
        "",
        "같은 조성의 다른 결정이 있는 200건과 조성 자체가 없는 200건을 합쳤다. 두 경우 모두 J에는 가린 원본과 대조 조건에서 일치하는 구조가 없다. "
        "X에는 그 원본이 모두 있다. 이 결과는 새 합성 점검에만 해당한다. 실제 개발용 점수나 본선 성능 추정에 합산하지 않는다.",
        "",
        "| 비교 | 완전 정답 얻음 / 잃음 | 순변화 | 가린 상 얻음 / 잃음 |",
        "|---|---:|---:|---:|",
    ]
    for a, b, key in TRANSITIONS:
        g, lost = missing[key + "-gain"], missing[key + "-loss"]
        hidden = key.replace("exact", "hidden")
        pair = (
            "미집계"
            if key == "j-RECONSIDER"
            else f"{missing[hidden + '-gain']} / {missing[hidden + '-loss']}"
        )
        lines.append(f"| {display(a)} → {display(b)} | {g} / {lost} | {g - lost:+d} | {pair} |")
    lines.extend(
        [
            "",
            "첫 줄이 주 비교다. 다음 두 줄은 사전에 추가한 탐색 분석이다. 가린 상의 일치와 시료의 완전 정답은 서로 다른 지표다. "
            "주 비교에서 가린 상의 개별 전환 수는 저장하지 않았다. 아래에는 방법별 일치 수를 표시한다.",
            "",
            "## 방법과 원본 보유 여부",
            "",
            "시료별로 제출 상 수가 맞고 모든 구조가 일대일로 대응하면 완전 정답으로 센다. 집단마다 200건, 500개 상이다. 보유 여부의 기준은 J다.",
            "",
            "| 방법 | 모두 보유 | 조성만 보유 | 조성도 없음 | 누락 두 묶음 / 400 | 누락 중 일치한 상 / 1,000 | 가린 상 일치 / 400 |",
            "|---|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for method in ARMS:
        values = [stats[k][method] for k in LABELS] + [
            missing[method + s] for s in ("", "-matches", "-missing")
        ]
        lines.append("| " + display(method) + " | " + " | ".join(map(str, values)) + " |")
    for label, name in LABELS.items():
        row = stats[label]
        weak = stats.get(label + "-weak")
        target = stats.get(label + "-missing-weak")
        lines.extend(
            [
                "",
                "## " + name,
                "",
                f"실제 1~4상 시료가 각각 50건이다. 어떤 상이든 상대 높이가 10% 미만인 시료는 {weak['n'] if weak else 0}건이다."
                + (
                    f" 이 중 가린 상이 그 기준에 해당하는 시료는 {target['n'] if target else 0}건이다."
                    if label != "common"
                    else ""
                ),
                "",
                "| 방법 | 1상 | 2상 | 3상 | 4상 | 약한 상 포함 시 완전 정답 | 일치한 상 / 500 | 가린 상 일치 / 200 | 약한 가린 상 일치 |",
                "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
            ]
        )
        for method in ARMS:
            values = [str(stats[f"{label}-{i}"][method]) for i in range(1, 5)]
            values.extend(
                [
                    f"{weak[method]} / {weak['n']}" if weak else "–",
                    str(row[method + "-matches"]),
                    str(row[method + "-missing"]) if label != "common" else "–",
                    f"{target[method + '-missing']} / {target['n']}" if target else "–",
                ]
            )
            lines.append("| " + display(method) + " | " + " | ".join(values) + " |")
    lines.extend(
        [
            "",
            "## 검증 범위",
            "",
            "서로 다른 기약 조성 1,500개로 구성한 인위적 표본이다. 사용한 공개 DB의 원소 필터, 같은 원형의 다른 물질이나 유사 구조, "
            "점검용 조성의 제한으로 일반화를 보장하지 않는다. 약한 상 관련 두 열은 중첩된 하위 집단이다. "
            "대응 구간에서는 같은 원형을 공유하는 시료 사이의 상관까지 반영하지 않았다.",
            "",
            "| 집계 | SHA-256 |",
            "|---|---|",
        ]
    )
    lines.extend(f"| `{f}` | `{pin}` |" for f, pin in zip(FILES, pins, strict=True))
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("pins", nargs=3)
    args = parser.parse_args()
    reports = []
    for file, pin in zip(FILES, args.pins, strict=True):
        data = (args.folder / file).read_bytes()
        if hashlib.sha256(data).hexdigest() != pin:
            raise ValueError(f"changed aggregate {file}")
        reports.append(json.loads(data))
    print(summary(reconcile(*reports), args.pins), end="")
