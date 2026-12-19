# InSimulo v1.0 Figure Generators (Figures 2, 3, 4, and S2)

Portable, read-only plotting scripts that reproduce Figures 2, 3, 4, and Supplementary Figure S2 directly from the published `Supplement/*.csv` tables.

## Expected Repository Layout

```text
<repo-root>/
├── Supplement/
│   ├── S4-blood-loss.csv
│   ├── S4-chronic.csv
│   ├── S4-interactions.csv
│   ├── Table-S1-development.csv
│   ├── Table-S2-paired-errors.csv
│   └── Table-S5-outcomes.csv
└── analysis/
    └── figures/
        ├── fig2.py
        ├── fig3.py
        ├── fig4.py
        ├── figS2.py
        ├── run_all.py
        ├── requirements.txt
        └── README.md
```

Figures 1 (3D anatomical plate) and S1 (development history) are outside this script set.

## Requirements

- Python 3.10+ (tested on Python 3.12)
- Dependencies listed in `requirements.txt` (`matplotlib>=3.8`, `numpy>=1.26`)

```bash
python -m pip install -r analysis/figures/requirements.txt
```

## Portable Commands

From the repository root (reads `Supplement/` and writes `figures/`):

```bash
python analysis/figures/run_all.py
```

Or run individual figure generators to any custom output directory:

```bash
python analysis/figures/fig2.py  --supplement Supplement --out rendered
python analysis/figures/fig3.py  --supplement Supplement --out rendered
python analysis/figures/fig4.py  --supplement Supplement --out rendered
python analysis/figures/figS2.py --supplement Supplement --out rendered
```

Optional `--formats` flag accepts any comma-separated subset of `png,pdf,svg` (default: `png,pdf,svg`).
