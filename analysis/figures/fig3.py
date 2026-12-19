"""Generate InSimulo Figure 3 from published Supplement CSV tables.

Inputs (read-only from --supplement):
  - Table-S5-outcomes.csv

Outputs (written to --out):
  - InSimulo-Figure-3.{png,pdf,svg}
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
NAVY, TEAL, GRAY, PALE = "#16354c", "#006f6b", "#526879", "#edf6f5"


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


def fmt(value: float, decimals: int = 1, signed: bool = False) -> str:
    text = f"{float(value):+.{decimals}f}" if signed else f"{float(value):.{decimals}f}"
    return text.replace("-", "\u2212")


def build_figure(supplement_dir: Path, out_dir: Path, formats: tuple[str, ...]) -> list[Path]:
    configure_style()
    rows = read_csv(supplement_dir / "Table-S5-outcomes.csv")
    if not rows:
        raise ValueError("Table-S5-outcomes.csv contains no data rows.")

    fig = plt.figure(figsize=(7.06, 5.96))

    def label(x: float, y: float, text: str, sz: float = 8.4, bold: bool = False, col: str = NAVY, align: str = "left"):
        return fig.text(x, y, text, ha=align, va="center", weight="bold" if bold else "normal", fontsize=sz, color=col)

    def band(x: float, y: float, w: float, h: float, fill: str) -> None:
        fig.add_artist(patches.Rectangle((x, y), w, h, transform=fig.transFigure, fc=fill, ec="none", zorder=-2))

    label(0.01, 0.969, "Outcome", 9, True)
    label(0.69, 0.969, "Error in magnitude (%)", 9, True, NAVY, "center")
    label(0.99, 0.969, "Error", 9, True, NAVY, "right")

    y = 0.918
    prev_study: str | None = None
    for row in rows:
        study = row["study"].strip()
        is_dev = row["evidence"].strip().lower().startswith("development")
        col = TEAL if is_dev else NAVY
        if study != prev_study:
            band(0.005, y - 0.020, 0.99, 0.04, PALE if is_dev else "#e7eef6")
            label(0.016, y, study, 8.8, True, col)
            label(0.981, y, "Development study" if is_dev else "Separate tablet study", 8.1, False, GRAY, "right")
            y -= 0.042
            prev_study = study

        err = float(row["signed_magnitude_error_pct"])
        outcome_label = row["label"].strip()
        is_derived = "(derived)" in outcome_label.lower()
        label(0.015, y, outcome_label, 8.25)
        for tick in (-50, -25, 0, 25, 50):
            band(0.69 + 0.0039 * tick, y - 0.017, 0.0016, 0.034, "#879eaa" if tick == 0 else "#e1e8ea")
        band(min(0.69, 0.69 + 0.0039 * err), y - 0.0017, abs(err * 0.0039), 0.0034, col)
        fig.add_artist(
            plt.Line2D(
                [0.69 + 0.0039 * err],
                [y],
                ls="",
                marker="o" if is_dev else "D",
                ms=4.7,
                markeredgecolor=col,
                markerfacecolor="white" if is_derived else col,
                transform=fig.transFigure,
            )
        )
        label(0.99, y, fmt(err, 1, True), 8.35, True, col, "right")
        y -= 0.0345

    for tick in (-50, -25, 0, 25, 50):
        label(0.69 + 0.0039 * tick, y - 0.004, str(tick).replace("-", "\u2212"), 8, False, GRAY, "center")

    out_dir.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []
    stem = out_dir / "InSimulo-Figure-3"
    for ext in formats:
        dest = stem.with_suffix("." + ext)
        fig.savefig(dest, dpi=420, facecolor="white")
        written.append(dest)
    plt.close(fig)
    return written


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Render InSimulo Figure 3 from Supplement CSVs.")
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
