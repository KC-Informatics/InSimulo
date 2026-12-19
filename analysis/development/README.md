# InSimulo v1.0 — Development Catalogue & Figure S2 Reproducibility

This directory (`analysis/development/`) contains a portable, Python standard-library-only verification and reproduction script for **Figure S2** of the InSimulo v1.0 manuscript, operating directly on the supplied study-level aggregate table `Supplement/Table-S1-development.csv`.

## Scope

- **Input:** `Supplement/Table-S1-development.csv` (43 catalogue entries; 40 scored, 3 unscored). The script treats this file as read-only and never modifies any table or adjudicated result.
- **What is verified:**
  1. **Catalogue & domain denominators:** 43 entries across 11 domains; 40 scored (21 `Matched`, 19 `Approximated`), 3 unscored (`B_W02`, `B_W03`, `W2_E_04`, all `AWAITING_BUILD`).
  2. **Adjudicated classifications & Figure S2 overlap (`43 / 40 / 15 / 14`):** Independent recomputation of sign agreement, error smaller than zero (`beats_zero`), 95% confidence-interval containment (`inside_95`), TOST equivalence at $\alpha = 0.05$ (90% error interval within `[-margin, +margin]` and `TOST_p_max < 0.05`), Spearman rank ordering (`rho >= 0.99` on the 10 rank-checked studies), `numerical_rule`, and `overall` (`PASS`, `PROXY_PASS`, `MISS`).
  3. **Margins & error magnitudes:** Checks positive margins, reports margin-to-`|observed|` ratios (`8.7%` to `102.6%`, median `41.3%`), verifies `absolute_relative_error_pct`, and reports median absolute relative error by design (`32.8%` Matched, `19.8%` Approximated).
  4. **Uncertainty intervals:** Verifies `interval_source` counts (24 `t_interval_from_sd_over_sqrt_n`, 15 `t_interval_from_se`, 1 `paper_reported_95_ci`), symmetry of 95% and 90% intervals, implied critical values ($t_{95} > t_{90}$), and identifies the 4 matched passes whose observed 95% CI spans zero.
  5. **Sensitivity analysis:** Recomputes all Figure S2 categories and error medians after omitting rows with `sensitivity_excluded == Yes` (`B_W04`, `W2_E_03`), confirming `38` scored (`29` numerical rule, `14` equivalence, `13` both).
  6. **Literature trace:** Confirms 43 unique, valid PubMed Central (`PMC`) article URLs (one per catalogue row) and writes a structured trace table plus a pure-SVG reproduction of Figure S2.
- **Outside scope:** This script does not re-run the physiological simulation engine, re-extract raw participant-level or published paper tables, or re-derive sample sizes and degrees of freedom from the 43 source articles.

## Requirements & Usage

Requires **Python 3.9+** with standard library only (no third-party packages, no network access).

From the release root (where `Supplement/Table-S1-development.csv` lives):

```bash
python analysis/development/reproduce_figure_s2.py
```

To write machine-readable summaries, the literature trace CSV, and a standalone SVG reproduction of Figure S2:

```bash
python analysis/development/reproduce_figure_s2.py --out-dir output/figure_s2
```

To point at a table in another location:

```bash
python analysis/development/reproduce_figure_s2.py --input path/to/Table-S1-development.csv --out-dir output/figure_s2
```

Generated files when `--out-dir` is supplied:

| File | Description |
|---|---|
| `figure_s2_summary.json` | Complete verification report, headline counts, domain breakdown, sensitivity summary, and audit notes |
| `figure_s2_counts.csv` | Primary (`n = 40`) and sensitivity (`n = 38`) Figure S2 category counts split by `Matched` vs `Approximated` |
| `literature_trace.csv` | Row-level trace linking all 43 study IDs to their PMC URLs, domains, interval sources, margins, rank checks, and Figure S2 category |
| `figure_s2_reproduced.svg` | Portable standard-library SVG dot plot reproducing Figure S2 |

Exit status is `0` when all mathematical and classification checks pass, and `1` if any mismatch is detected.

## Verified Summary Counts

### Primary catalogue (`n = 43` total, `n = 40` scored)

| Figure S2 category | Matched (`n = 21`) | Approximated (`n = 19`) | Total (`n = 40`) |
|---|---:|---:|---:|
| **Both criteria** (`numerical_rule = Met` and `TOST_met = True`) | 7 | 7 | **14** |
| **Numerical rule only** (95% CI only; `TOST_met = False`) | 11 | 5 | **16** |
| **Equivalence only** (`TOST_met = True`, missed rank check: `B_W01`, `rho = 0.80`) | 0 | 1 | **1** |
| **Neither** | 3 | 6 | **9** |
| **Total meeting numerical rule** | **18** | **12** | **30** |
| **Total meeting TOST equivalence** | **7** | **8** | **15** |

### Sensitivity analysis (`n = 38`, excluding `B_W04` and `W2_E_03`)

| Metric | Primary (`n = 40`) | Sensitivity (`n = 38`) |
|---|---:|---:|
| Scored (`Matched` / `Approximated`) | 40 (21 / 19) | 38 (21 / 17) |
| Numerical rule met (`Matched` / `Approximated`) | 30 (18 / 12) | 29 (18 / 11) |
| TOST equivalence met (`Matched` / `Approximated`) | 15 (7 / 8) | 14 (7 / 7) |
| Both criteria (`Matched` / `Approximated`) | 14 (7 / 7) | 13 (7 / 6) |
| Equivalence only (`B_W01`) | 1 | 1 |
| Neither | 9 | 8 |
| Median absolute relative error (`Matched` / `Approximated`) | 32.8% / 19.8% | 32.8% / 19.8% |

### Domain coverage (11 domains)

Nine domains include at least one `Matched` protocol (`D1` Gut transit and meals, `D2` Fat and fibre, `D3` Energy balance, `D4` Fluids and heat, `D6` Exercise, `D7` Posture and cerebral flow, `D8` Sleep and daily rhythms, `D9` Blood and immunity, `D11` Combined challenges). Two domains contain only `Approximated` or `Unscored` entries: `D5` Minerals (`B_W01` approximated miss, `B_W04` static baseline sensitivity-excluded pass, `B_W02` and `B_W03` unscored) and `D10` Drug interactions (`D10_W3_01` approximated pass).

## Input Trace to Literature

Every row in `Supplement/Table-S1-development.csv` maps 1:1 to a distinct open-access PubMed Central article (`43/43` unique `https://pmc.ncbi.nlm.nih.gov/articles/PMC.../` links), recorded alongside its coded outcome, units, active and control observations, reconstructed standard error, interval source, equivalence margin, and qualitative protocol notes. Running the script with `--out-dir` exports `literature_trace.csv`, which joins each study ID and PMC URL to its verified rule components and Figure S2 category.

## Limitations & Audit Notes

1. **Development catalogue, not independent validation:** Table S1 records internal development benchmarks, not a prospective or blinded validation set.
2. **Wide 95% confidence intervals admit large errors:** Sixteen of the 30 numerical-rule passes succeeded via `inside_95` alone while failing TOST equivalence. Four of those matched successes (`A_W01`, `A_W02`, `W2_F_03`, `W2_G_04`) have observed 95% confidence intervals spanning zero, admitting absolute relative errors of `44.0%–96.3%`.
3. **Project-assigned equivalence margins & borderline p-values:** Equivalence margins were assigned per study in endpoint units (`8.7%–102.6%` of `|observed|`) and have no common clinical standard. Four studies sit within `0.04 <= TOST_p_max <= 0.06` (`A_W04` at `0.0498` just inside; `C_W04` `0.0521`, `D11_W3_03` `0.0530`, `D6_W3_03` `0.0550` just outside).
4. **Reconstructed uncertainties:** Thirty-nine intervals are reconstructed $t$-intervals (`24` from $\text{SD}/\sqrt{n}$, `15` from reported SE) and one (`W2_E_01`) uses a paper-reported 95% CI where SE is inferred via $z = 1.96$ while the 90% error interval uses a finite-df $t$ multiplier (`1.761`). Original sample sizes, dispersion conventions, and within-person covariance (notably for `D_W01`) are not stored in the CSV and cannot be independently re-derived from this aggregate alone.
5. **Observed contrast vs marginal difference in `C_W03`:** In `C_W03` (`post_donation_2d_hb_drop`), `active_observed - control_observed` equals `13.7 - 15.6 = -1.9 g/dL`, whereas the scored `observed` field is `-1.7 g/dL` (a `0.2 g/dL` difference, consistent with a reported paired/summary contrast differing from the difference of marginal means). The script flags this in `audit_notes` without altering the archived value.
6. **Sensitivity-flagged rows:** `B_W04` compares a static (`horizon_days = 0`) healthy resting ionized calcium level against an older hospitalised cohort median without a perturbation arm, and `W2_E_03` proxies systemic serum butyrate fold-change with colonic luminal production (`30,599%` relative error). Both remain visible in Table S1 and are excluded in the `n = 38` sensitivity check.
7. **Unscored catalogue entries:** `B_W02` and `B_W03` report categorical incidence/survival outcomes rather than continuous means and SDs, and `W2_E_04` lacks compatible units between colonic luminal mmol and systemic serum iAUC. All three remain outside the `n = 40` denominator.
