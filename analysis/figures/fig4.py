"""Generate InSimulo Figure 4 from published Supplement CSV tables.

Inputs (read-only from --supplement):
  - Table-S2-paired-errors.csv

Outputs (written to --out):
  - InSimulo-Figure-4.{png,pdf,svg}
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
NAVY, TEAL, PALE = "#16354c", "#006f6b", "#edf6f5"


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
    rows = read_csv(supplement_dir / "Table-S2-paired-errors.csv")
    reported = [r for r in rows if r.get("use", "").strip() == "Reported comparator"]
    if not reported:
        raise ValueError("No rows with use == 'Reported comparator' found in Table-S2-paired-errors.csv.")

    def select(task_prefix: str, measure: str, refs: list[str], group_label: str) -> list[tuple[str, dict[str, str]]]:
        selected: list[tuple[str, dict[str, str]]] = []
        for idx, ref_name in enumerate(refs):
            hits = [
                r
                for r in reported
                if r["task"].startswith(task_prefix) and r["measure"] == measure and r["reference"] == ref_name
            ]
            if len(hits) != 1:
                raise ValueError(
                    f"Expected 1 row for ({task_prefix!r}, {measure!r}, {ref_name!r}), found {len(hits)}."
                )
            selected.append((group_label if idx == 0 else "", hits[0]))
        return selected

    null_ref = ["No change"]
    cycling_refs = ["Steady state", "Time varying", "No change"]
    glucose_refs = ["Dalla Man", "No change"]

    items: list[str | tuple[str, dict[str, str]]] = [
        "A    Cycling     /     Heart rate change (beats/min)",
        *select("Cycling to", "delta_hr_bpm", cycling_refs, "Up to 240 W"),
        *select("Cycling full", "delta_hr_bpm", cycling_refs, "Up to 400 W"),
        "B    Cycling     /     Oxygen uptake change (L/min)",
        *select("Cycling to", "delta_vo2_l_min", cycling_refs, "Up to 240 W"),
        *select("Cycling full", "delta_vo2_l_min", cycling_refs, "Up to 400 W"),
        "C    Oral glucose     /     Glucose change (mmol/L)",
        *select("NHANES 322", "delta_glucose_mmol_l", glucose_refs, "322 adults"),
        *select("NHANES 1691", "delta_glucose_mmol_l", glucose_refs, "1,691 adults"),
        "D    Rapid tilt     /     Mean arterial pressure change (mmHg)",
        *select("fast_tilt_primary_early", "delta_map_mmhg", null_ref, "15\u201345 s"),
        *select("fast_tilt_primary_steady", "delta_map_mmhg", null_ref, "60\u2013180 s"),
    ]

    fig = plt.figure(figsize=(7.06, 5.90))

    def label(x: float, y: float, text: str, sz: float = 8.4, bold: bool = False, col: str = NAVY, align: str = "left"):
        return fig.text(x, y, text, ha=align, va="center", weight="bold" if bold else "normal", fontsize=sz, color=col)

    def band(x: float, y: float, w: float, h: float, fill: str) -> None:
        fig.add_artist(patches.Rectangle((x, y), w, h, transform=fig.transFigure, fc=fill, ec="none", zorder=-2))

    cols = [0.016, 0.254, 0.572, 0.706, 0.985]
    band(0.001, 0.915, 0.998, 0.08, NAVY)
    headers = ["Condition", "Method", "InSimulo", "Reference", "Difference (95% interval)"]
    for i, header in enumerate(headers):
        label(cols[i], 0.956, header, 8.1 if i != 4 else 7.8, True, "white", "left" if i < 2 else "right")

    y = 0.883
    for item in items:
        if isinstance(item, str):
            band(0.0, y - 0.023, 1.0, 0.046, PALE)
            label(0.016, y, item, 9, True, TEAL)
            y -= 0.045
        else:
            group_label, row = item
            decimals = 3 if "vo2" in row["measure"] else 2
            if group_label:
                band(0.015, y + 0.018, 0.969, 0.0013, "#cad7de")
            diff_str = (
                f"{fmt(float(row['v1_minus_reference']), decimals, True)}  "
                f"({fmt(float(row['lower95']), decimals)}, {fmt(float(row['upper95']), decimals)})"
            )
            values = [
                group_label,
                row["reference"],
                fmt(float(row["v1_mae"]), decimals),
                fmt(float(row["reference_mae"]), decimals),
                diff_str,
            ]
            for i, text in enumerate(values):
                label(
                    cols[i],
                    y,
                    text,
                    8.25 if i < 4 else 7.9,
                    i == 2,
                    TEAL if i == 2 else NAVY,
                    "left" if i < 2 else "right",
                )
            y -= 0.037

    if not (-0.02 < y < 0.05):
        raise RuntimeError(f"Unexpected layout bottom coordinate y={y:.4f}")

    out_dir.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []
    stem = out_dir / "InSimulo-Figure-4"
    for ext in formats:
        dest = stem.with_suffix("." + ext)
        fig.savefig(dest, dpi=420, facecolor="white")
        written.append(dest)
    plt.close(fig)
    return written


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Render InSimulo Figure 4 from Supplement CSVs.")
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
