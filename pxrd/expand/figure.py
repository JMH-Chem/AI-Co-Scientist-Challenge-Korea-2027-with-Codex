"""Render the fixed-catalogue ceiling and official direct search scores for the report."""

import argparse
import csv
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Rectangle

from pxrd.report import read


def render(font_dir, dest):
    regular, bold = [
        FontProperties(fname=font_dir / f"NotoSansCJK-{weight}.ttc")
        for weight in ["Regular", "Bold"]
    ]
    ink, muted, blue, green, pale, gray = (
        "#102f44",
        "#506675",
        "#1754A4",
        "#037968",
        "#c1e9e0",
        "#e6edf0",
    )
    fig = plt.figure(figsize=(13.6, 8.15), facecolor="#F7FAFA")
    canvas = fig.add_axes([0, 0, 1, 1])
    canvas.set_xlim(0, 1360)
    canvas.set_ylim(815, 0)
    canvas.axis("off")

    def label(x, y, txt, size, color=ink, strong=False, align="left"):
        canvas.text(
            x,
            y,
            txt,
            fontsize=size,
            fontproperties=bold if strong else regular,
            color=color,
            ha=align,
            va="center",
        )

    def box(x, y, w, h, color):
        canvas.add_patch(Rectangle((x, y), w, h, facecolor=color, edgecolor="none"))

    with open("progressive.csv", newline="") as f:
        stages = {r["added_source"]: r for r in csv.DictReader(f) if r["phases"] == "all"}
    coverage = read("coverage.json")
    search = read("pursuit-results.json")
    ceiling = sum(r["structure"] for r in coverage.values()) / 20
    score = search["correct"] / 20
    label(
        50,
        40,
        "AI CO-SCIENTIST CHALLENGE KOREA 2027    /    소재 분과     •     검증 시료 2,000개",
        11,
        green,
        True,
    )
    label(
        50, 98, f"구조 검색 상한은 {ceiling:.2f}%,  직접 검색 정답률은 {score:.2f}%", 25, ink, True
    )
    label(
        50,
        150,
        "상 개수와 모든 결정구조가 일치해야 정답이다. 상한은 DB 안에서 정답 구조를 완벽히 선택했을 때의 비율이다.",
        13,
        muted,
    )
    box(50, 188, 1260, 1, "#c9d8dc")
    label(50, 231, "공개 DB를 추가할 때의 누적 상한", 16, ink, True)
    label(50, 272, "앞 단계의 구조를 유지한 채 표기한 출처를 더했다.", 11, muted)
    names = [
        "MP500",
        "+ Materials Project",
        "+ Alexandria",
        "+ OQMD",
        "+ AFLOW",
        "+ JARVIS-DFT",
        "+ WBM",
    ]
    for i, (name, step) in enumerate(
        zip(names, ["mp500", "mp", "alex", "oqmd", "aflow", "jarvis", "wbm"])
    ):
        y = 326 + 53 * i
        pct = float(stages[step]["pct"])
        label(50, y, name, 12, ink, i == 2)
        box(227, y - 11, 323, 22, gray)
        box(227, y - 11, 3.23 * pct, 22, green)
        label(636, y, f"{pct:.2f}%", 12, ink, True, "right")
    box(674, 229, 1, 445, "#d5e1e5")
    label(715, 231, "상 개수가 늘어날수록 커지는 격차", 16, ink, True)
    box(715, 265, 17, 13, pale)
    label(741, 271, "확장 DB 상한", 11, muted)
    box(878, 265, 17, 13, blue)
    label(904, 271, "직접 검색 정답률", 11, muted)
    for i, k in enumerate("1234"):
        y = 305 + 96 * i
        total = coverage[k]["total"]
        label(715, y + 15, k + "상", 13, ink, True)
        label(715, y + 45, f"{total:,}개", 10, muted)
        for j, v in enumerate((coverage[k]["structure"], search["by_phase_count"][k]["correct"])):
            yy = y + 14 + 32 * j
            pct = 100 * v / total
            box(794, yy - 12, 411, 24, gray)
            box(794, yy - 12, 4.11 * pct, 24, [pale, blue][j])
            label(1306, yy, f"{pct:.2f}%", 12, [green, blue][j], True, "right")
    box(50, 709, 1260, 1, "#c9d8dc")
    label(
        50,
        747,
        "후보는 원소 조건을 만족하는 중복 제거 후 구조 3,983,209개다. 출처별 추가 효과는 DB를 더하는 순서에 따라 달라진다.",
        11,
        muted,
    )
    label(
        50,
        782,
        "공식 검증 채점기 기준   ·   AFLOW는 CFID-AFLOW-2 배포본 사용   ·   본선 결과와는 별도",
        10,
        muted,
    )
    fig.savefig(dest, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--font-dir", type=Path, default=Path("/usr/share/fonts/opentype/noto"))
    p.add_argument("--dest", type=Path, default=Path("comparison.png"))
    args = p.parse_args()
    render(args.font_dir, args.dest)
