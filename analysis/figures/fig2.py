"""Generate InSimulo Figure 2 from published Supplement CSV tables.

Inputs (read-only from --supplement):
  - S4-blood-loss.csv
  - S4-chronic.csv
  - S4-interactions.csv

Outputs (written to --out):
  - InSimulo-Figure-2.{png,pdf,svg}
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.patches as patches
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
NAVY, TEAL, GRAY, RED, PALE = "#16354c", "#006f6b", "#526879", "#ab4f26", "#edf6f5"
BODIES = ("female_ref", "male_ref")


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


def fmt(value: float, decimals: int = 2, signed: bool = False) -> str:
    text = f"{float(value):+.{decimals}f}" if signed else f"{float(value):.{decimals}f}"
    return text.replace("-", "\u2212")


def build_figure(supplement_dir: Path, out_dir: Path, formats: tuple[str, ...]) -> list[Path]:
    configure_style()
    blood_loss = read_csv(supplement_dir / "S4-blood-loss.csv")
    chronic = read_csv(supplement_dir / "S4-chronic.csv")
    interactions = read_csv(supplement_dir / "S4-interactions.csv")

    fig = plt.figure(figsize=(7.06, 6.15))

    def label(x: float, y: float, text: str, sz: float = 8.4, bold: bool = False, col: str = NAVY, align: str = "left"):
        return fig.text(x, y, text, ha=align, va="center", weight="bold" if bold else "normal", fontsize=sz, color=col)

    def band(x: float, y: float, w: float, h: float, fill: str) -> None:
        fig.add_artist(patches.Rectangle((x, y), w, h, transform=fig.transFigure, fc=fill, ec="none", zorder=-2))

    # Panel A: Blood loss trajectories (mean and range across the two reference bodies)
    label(0.01, 0.973, "A    Blood loss", 10, True)
    label(0.237, 0.971, "\u25cf   Compensation enabled", 8.5, True, TEAL)
    label(0.555, 0.971, "\u25a0   Disabled", 8.5, True, RED)
    label(0.98, 0.971, "Withdrawal 0\u201310 min", 8, False, GRAY, "right")

    by_arm_body: dict[tuple[str, str], list[dict[str, str]]] = {}
    for row in blood_loss:
        by_arm_body.setdefault((row["arm"], row["body"]), []).append(row)
    for series in by_arm_body.values():
        series.sort(key=lambda r: float(r["t"]))

    for yy, key, title in [(0.805, "map", "Mean pressure\n(mmHg)"), (0.632, "gfr", "Filtration\n(mL/min)")]:
        ax = fig.add_axes([0.196, yy, 0.77, 0.135])
        ax.axvspan(0, 10, color="#d4dfe4")
        for tag, col, mark in [("shockFrozen", RED, "s"), ("shock", TEAL, "o")]:
            arms = [by_arm_body[(tag, body)] for body in BODIES]
            times = np.array([float(r["t"]) for r in arms[0]])
            values = np.array([[float(r[key]) for r in arm] for arm in arms])
            ax.fill_between(times, values.min(0), values.max(0), color=col, alpha=0.14, linewidth=0)
            ax.plot(
                times,
                values.mean(0),
                marker=mark,
                markersize=3.8,
                color=col,
                mfc="white" if mark == "s" else col,
                linewidth=1.35,
                ls="--" if mark == "s" else "-",
            )
        ax.set_xlim(-2, 242)
        ax.set_ylim(-6, 116)
        ax.set_yticks([0, 50, 100])
        ax.set_xticks([0, 30, 60, 120, 180, 240])
        ax.tick_params(length=2, pad=2, labelsize=8)
        ax.grid(axis="y", color="#d8e2e7", lw=0.5)
        ax.set_axisbelow(True)
        if key == "map":
            ax.set_xticklabels([])
        else:
            ax.set_xlabel("Time from start of withdrawal (min)", fontsize=8.3, color=GRAY, labelpad=2)
        label(0.013, yy + 0.066, title, 8.3)

    # Panel B: Ten-year exposure relative to control
    label(0.01, 0.528, "B    Ten-year exposure relative to control", 9.7, True)
    label(0.655, 0.528, "Female", 8.5, True, TEAL)
    label(0.854, 0.528, "Male", 8.5, True, NAVY)

    chronic_map = {(r["body"], r["metric"]): float(r["ratio"]) for r in chronic}
    chronic_metrics = [
        ("hostGfr", "Filtration"),
        ("epo", "Erythropoietin"),
        ("hb", "Haemoglobin"),
        ("pth", "Parathyroid hormone"),
        ("metformin", "Metformin"),
        ("digoxin", "Digoxin"),
        ("atorvastatin", "Atorvastatin"),
    ]
    for i, (metric, title) in enumerate(chronic_metrics):
        y = 0.483 - 0.033 * i - (0.015 if i >= 4 else 0.0)
        if i in (0, 4):
            band(0.01, y - 0.016, 0.97, 0.032, PALE)
            label(0.015, y, "185 mmHg  \u00b7  Physiology" if i == 0 else "195 mmHg  \u00b7  Drug AUC", 8.3, True, TEAL)
        label(0.35, y, title, 8.3)
        for j, body in enumerate(BODIES):
            ratio = chronic_map[(body, metric)]
            label([0.70, 0.88][j], y, fmt(ratio) + "\u00d7", 8.6, True, [TEAL, NAVY][j], "center")

    # Panel C: First-hour urine interaction decomposition
    label(0.01, 0.219, "C    First-hour urine relative to the additive estimate (mL)", 9.7, True)
    urine_rows = {r["body"]: r for r in interactions if r["outcome"] == "urine"}
    contrast_specs = [
        ("meal_water", "Meal \u00d7 water"),
        ("meal_tilt", "Meal \u00d7 tilt"),
        ("water_tilt", "Water \u00d7 tilt"),
        ("three_way", "Three-way"),
        ("minus_additive", "Total"),
    ]
    for i, (col_key, title) in enumerate(contrast_specs):
        y = 0.174 - i * 0.035
        if i == 4:
            band(0.01, y - 0.017, 0.97, 0.034, PALE)
        label(0.015, y, title, 8.4, i == 4)
        for j, body in enumerate(BODIES):
            x = float(urine_rows[body][col_key])
            color = [TEAL, NAVY][j]
            band(0.55 + min(0.0, x * 0.007), y + 0.002 - j * 0.015, abs(x) * 0.007, 0.012, color)
            label([0.70, 0.88][j], y, fmt(x, 2, True), 8.5, i == 4, color, "center")
    band(0.549, 0.017, 0.0018, 0.174, GRAY)

    out_dir.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []
    stem = out_dir / "InSimulo-Figure-2"
    for ext in formats:
        dest = stem.with_suffix("." + ext)
        fig.savefig(dest, dpi=420, facecolor="white")
        written.append(dest)
    plt.close(fig)
    return written


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Render InSimulo Figure 2 from Supplement CSVs.")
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
