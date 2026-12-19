"""Generate InSimulo Supplementary Figure S2 from published Supplement CSV tables.

Inputs (read-only from --supplement):
  - Table-S1-development.csv

Outputs (written to --out):
  - InSimulo-Figure-S2.{png,pdf,svg}
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.patches as patches
import matplotlib.pyplot as plt

REPO_ROOT = Path(__file__).resolve().parents[2]
NAVY, TEAL, GRAY = "#16354c", "#006f6b", "#526879"


def configure_style() -> None:
    mpl.rcParams.update(
        {
            "font.family": ["Arial", "DejaVu Sans"],
            "font.size": 8.5,
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "axes.unicode_minus": True,
            "text.color": "#17354c",
            "axes.edgecolor": "#b2c7d0",
            "xtick.color": "#324e60",
            "ytick.color": "#324e60",
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"Missing required supplement CSV: {path}")
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def build_figure(supplement_dir: Path, out_dir: Path, formats: tuple[str, ...]) -> list[Path]:
    configure_style()
    rows = read_csv(supplement_dir / "Table-S1-development.csv")
    scored = [r for r in rows if r.get("numerical_rule", "").strip() in ("Met", "Missed")]
    if not scored:
        raise ValueError("No scored rows found in Table-S1-development.csv.")

    def rule_met(row: dict[str, str]) -> bool:
        return row["numerical_rule"].strip() == "Met"

    def equiv_met(row: dict[str, str]) -> bool:
        return row["TOST_met"].strip().lower() == "true"

    n_matched = sum(1 for r in scored if r["design"].strip() == "Matched")
    n_approx = sum(1 for r in scored if r["design"].strip() == "Approximated")

    fig = plt.figure(figsize=(7.06, 2.84))

    def label(x: float, y: float, text: str, sz: float = 8.4, bold: bool = False, col: str = NAVY, align: str = "left"):
        return fig.text(x, y, text, ha=align, va="center", weight="bold" if bold else "normal", fontsize=sz, color=col)

    def band(x: float, y: float, w: float, h: float, fill: str) -> None:
        fig.add_artist(patches.Rectangle((x, y), w, h, transform=fig.transFigure, fc=fill, ec="none", zorder=-2))

    label(0.015, 0.923, "Development outcomes", 11, True)
    for x, name, hue in [(0.51, "Matched", TEAL), (0.72, "Approximated", NAVY)]:
        label(x, 0.92, "\u25cf", 11, False, hue)
        label(x + 0.026, 0.92, name, 8.5)

    categories = [
        (True, True, "Both criteria"),
        (True, False, "Numerical rule only"),
        (False, True, "Equivalence only"),
        (False, False, "Neither"),
    ]
    for i, (want_rule, want_equiv, title) in enumerate(categories):
        group = sorted(
            [r for r in scored if rule_met(r) == want_rule and equiv_met(r) == want_equiv],
            key=lambda r: r["design"].strip(),
            reverse=True,
        )
        y = 0.74 - 0.18 * i
        band(0.005, y - 0.075, 0.99, 0.15, "#f1f6f7" if i % 2 == 0 else "#ffffff")
        label(0.02, y, title, 9, True)
        for j, row in enumerate(group):
            dot_col = TEAL if row["design"].strip() == "Matched" else NAVY
            label(0.342 + j * 0.0375, y, "\u25cf", 14, False, dot_col, "center")
        label(0.97, y, str(len(group)), 10, True, NAVY, "right")

    footer = (
        f"One dot per scored study. The {len(scored)} outcomes include "
        f"{n_matched} matched and {n_approx} approximated protocols."
    )
    label(0.019, 0.046, footer, 8.3, False, GRAY)

    out_dir.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []
    stem = out_dir / "InSimulo-Figure-S2"
    for ext in formats:
        dest = stem.with_suffix("." + ext)
        fig.savefig(dest, dpi=420, facecolor="white")
        written.append(dest)
    plt.close(fig)
    return written


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Render InSimulo Supplementary Figure S2 from Supplement CSVs.")
    parser.add_argument("--supplement", type=Path, default=REPO_ROOT / "Supplement", help="Path to Supplement CSV directory.")
    parser.add_argument("--out", type=Path, default=REPO_ROOT / "figures", help="Output directory for rendered figures.")
    parser.add_argument("--formats", default="png,pdf,svg", help="Comma-separated output formats (default: png,pdf,svg).")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    formats = tuple(ext.strip().lstrip(".") for ext in args.formats.split(",") if ext.strip())
    paths = build_figure(args.supplement, args.out, formats)
    for path in paths:
        print(path)


if __name__ == "__main__":
    main()
