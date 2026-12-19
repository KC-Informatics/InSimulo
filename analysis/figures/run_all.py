"""Render all four data-driven InSimulo v1.0 manuscript figures (2, 3, 4, and S2)."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.dont_write_bytecode = True

import fig2
import fig3
import fig4
import figS2

REPO_ROOT = Path(__file__).resolve().parents[2]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Render InSimulo Figures 2, 3, 4, and S2 from Supplement CSVs.")
    parser.add_argument("--supplement", type=Path, default=REPO_ROOT / "Supplement", help="Path to Supplement CSV directory.")
    parser.add_argument("--out", type=Path, default=REPO_ROOT / "figures", help="Output directory for rendered figures.")
    parser.add_argument("--formats", default="png,pdf,svg", help="Comma-separated output formats (default: png,pdf,svg).")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    formats = tuple(ext.strip().lstrip(".") for ext in args.formats.split(",") if ext.strip())
    for module in (fig2, fig3, fig4, figS2):
        for path in module.build_figure(args.supplement, args.out, formats):
            print(path)


if __name__ == "__main__":
    main()
