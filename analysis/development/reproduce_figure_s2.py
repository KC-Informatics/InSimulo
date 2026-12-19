#!/usr/bin/env python3
"""Reproduce and audit InSimulo v1.0 Figure S2 from Supplement/Table-S1-development.csv.

Uses only the Python standard library. Does not modify the input table or any
adjudicated result.

Default release layout:
    <release_root>/Supplement/Table-S1-development.csv
    <release_root>/analysis/development/reproduce_figure_s2.py

Usage:
    python analysis/development/reproduce_figure_s2.py
    python analysis/development/reproduce_figure_s2.py --out-dir out_s2
    python analysis/development/reproduce_figure_s2.py --input path/to/Table-S1-development.csv --out-dir out_s2
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any
from xml.sax.saxutils import escape

REQUIRED_COLUMNS = [
    "study",
    "source",
    "domain",
    "area",
    "design",
    "outcome",
    "unit",
    "active_observed",
    "control_observed",
    "observed",
    "predicted",
    "lower95",
    "upper95",
    "interval_source",
    "standard_error",
    "ci90_error_low",
    "ci90_error_high",
    "inside_95",
    "margin",
    "TOST_p_max",
    "TOST_met",
    "beats_zero",
    "rho",
    "overall",
    "note",
    "numerical_rule",
    "sensitivity_excluded",
    "absolute_relative_error_pct",
]

RANK_THRESHOLD = 0.99
TOST_ALPHA = 0.05
EXPECTED_COUNTS = {
    "catalogue_total": 43,
    "scored_total": 40,
    "unscored_total": 3,
    "matched_scored": 21,
    "approximated_scored": 19,
    "numerical_rule_met": 30,
    "matched_rule_met": 18,
    "approximated_rule_met": 12,
    "tost_met_total": 15,
    "both_criteria": 14,
    "numerical_rule_only": 16,
    "equivalence_only": 1,
    "neither": 9,
    "ci95_spans_zero_among_passes": 4,
    "sensitivity_scored": 38,
    "sensitivity_excluded": 2,
    "sensitivity_rule_met": 29,
    "sensitivity_tost_met": 14,
    "sensitivity_both": 13,
    "sensitivity_equivalence_only": 1,
    "sensitivity_neither": 8,
}


def default_input_path() -> Path:
    """Resolve Supplement/Table-S1-development.csv relative to release layout."""
    script_dir = Path(__file__).resolve().parent
    candidates = [
        script_dir.parent.parent / "Supplement" / "Table-S1-development.csv",
        Path.cwd() / "Supplement" / "Table-S1-development.csv",
    ]
    for candidate in candidates:
        if candidate.is_file():
            return candidate
    return candidates[0]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_bool(value: str, field: str, study: str) -> bool:
    if value == "True":
        return True
    if value == "False":
        return False
    raise ValueError(f"{study}: unexpected boolean value {value!r} in {field}")


def parse_float(value: str, field: str, study: str) -> float:
    try:
        out = float(value)
    except ValueError as exc:
        raise ValueError(f"{study}: invalid float {value!r} in {field}") from exc
    if not math.isfinite(out):
        raise ValueError(f"{study}: non-finite float {value!r} in {field}")
    return out


def figure_s2_category(rule_met: bool, tost_met: bool) -> str:
    if rule_met and tost_met:
        return "Both criteria"
    if rule_met and not tost_met:
        return "Numerical rule only"
    if (not rule_met) and tost_met:
        return "Equivalence only"
    return "Neither"


def audit_table(csv_path: Path) -> dict[str, Any]:
    if not csv_path.is_file():
        raise FileNotFoundError(f"Input CSV not found: {csv_path}")

    with csv_path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        header = reader.fieldnames or []
        missing_cols = [c for c in REQUIRED_COLUMNS if c not in header]
        if missing_cols:
            raise ValueError(f"Missing required columns: {missing_cols}")
        rows = list(reader)

    hard_failures: list[str] = []
    audit_notes: list[dict[str, Any]] = []
    study_ids: list[str] = []
    source_urls: list[str] = []

    scored_records: list[dict[str, Any]] = []
    unscored_records: list[dict[str, Any]] = []
    interval_sources: Counter[str] = Counter()
    domain_stats: dict[str, dict[str, Any]] = defaultdict(
        lambda: {
            "area": "",
            "total": 0,
            "scored": 0,
            "unscored": 0,
            "matched": 0,
            "approximated": 0,
            "rule_met": 0,
            "tost_met": 0,
            "both": 0,
        }
    )

    for idx, row in enumerate(rows, start=2):
        study = row["study"].strip()
        source = row["source"].strip()
        domain = row["domain"].strip()
        area = row["area"].strip()
        design = row["design"].strip()

        study_ids.append(study)
        source_urls.append(source)
        domain_stats[domain]["total"] += 1
        if area and not domain_stats[domain]["area"]:
            domain_stats[domain]["area"] = area

        if not source.startswith("https://pmc.ncbi.nlm.nih.gov/articles/PMC"):
            hard_failures.append(f"Row {idx} ({study}): source URL is not a PMC article link ({source})")

        if design == "Unscored":
            domain_stats[domain]["unscored"] += 1
            if row["overall"].strip() != "AWAITING_BUILD" or row["numerical_rule"].strip() != "Unscored":
                hard_failures.append(
                    f"Row {idx} ({study}): unscored row has unexpected overall/numerical_rule "
                    f"({row['overall']!r}, {row['numerical_rule']!r})"
                )
            unscored_records.append(
                {
                    "study": study,
                    "source": source,
                    "domain": domain,
                    "design": design,
                    "overall": row["overall"].strip(),
                    "note": row["note"].strip(),
                }
            )
            continue

        if design not in ("Matched", "Approximated"):
            hard_failures.append(f"Row {idx} ({study}): unexpected design {design!r}")
            continue

        domain_stats[domain]["scored"] += 1
        if design == "Matched":
            domain_stats[domain]["matched"] += 1
        else:
            domain_stats[domain]["approximated"] += 1

        active_obs = parse_float(row["active_observed"], "active_observed", study)
        control_obs = parse_float(row["control_observed"], "control_observed", study)
        observed = parse_float(row["observed"], "observed", study)
        predicted = parse_float(row["predicted"], "predicted", study)
        lower95 = parse_float(row["lower95"], "lower95", study)
        upper95 = parse_float(row["upper95"], "upper95", study)
        se = parse_float(row["standard_error"], "standard_error", study)
        ci90_lo = parse_float(row["ci90_error_low"], "ci90_error_low", study)
        ci90_hi = parse_float(row["ci90_error_high"], "ci90_error_high", study)
        margin = parse_float(row["margin"], "margin", study)
        tost_p = parse_float(row["TOST_p_max"], "TOST_p_max", study)
        are_csv = parse_float(row["absolute_relative_error_pct"], "absolute_relative_error_pct", study)

        inside_95_csv = parse_bool(row["inside_95"], "inside_95", study)
        tost_met_csv = parse_bool(row["TOST_met"], "TOST_met", study)
        beats_zero_csv = parse_bool(row["beats_zero"], "beats_zero", study)

        rho_str = row["rho"].strip()
        rho = parse_float(rho_str, "rho", study) if rho_str else None
        interval_source = row["interval_source"].strip()
        interval_sources[interval_source] += 1

        overall_csv = row["overall"].strip()
        rule_csv = row["numerical_rule"].strip()
        sens_excl = row["sensitivity_excluded"].strip()
        if sens_excl not in ("Yes", "No"):
            hard_failures.append(f"{study}: unexpected sensitivity_excluded {sens_excl!r}")

        # 1. Observed vs active - control arithmetic audit (flag as note, do not mutate)
        act_minus_ctrl = active_obs - control_obs
        if abs(act_minus_ctrl - observed) > 1e-3:
            audit_notes.append(
                {
                    "type": "observed_differs_from_active_minus_control",
                    "study": study,
                    "domain": domain,
                    "design": design,
                    "active_observed": active_obs,
                    "control_observed": control_obs,
                    "active_minus_control": round(act_minus_ctrl, 6),
                    "observed": observed,
                    "difference": round(observed - act_minus_ctrl, 6),
                    "detail": (
                        "Scored observed contrast differs from active_observed - control_observed "
                        "(e.g. reported paired change vs difference of marginal group summaries)."
                    ),
                }
            )

        # 2. Uncertainty interval symmetry and multiplier checks
        if not (lower95 < upper95):
            hard_failures.append(f"{study}: lower95 ({lower95}) >= upper95 ({upper95})")
        if not (ci90_lo < ci90_hi):
            hard_failures.append(f"{study}: ci90_error_low ({ci90_lo}) >= ci90_error_high ({ci90_hi})")
        if se <= 0:
            hard_failures.append(f"{study}: non-positive standard_error ({se})")
        if margin <= 0:
            hard_failures.append(f"{study}: non-positive margin ({margin})")

        mid95 = 0.5 * (lower95 + upper95)
        half95 = 0.5 * (upper95 - lower95)
        if abs(mid95 - observed) > 2e-4:
            hard_failures.append(f"{study}: 95% CI midpoint {mid95:.6f} != observed {observed:.6f}")

        error = predicted - observed
        mid90 = 0.5 * (ci90_lo + ci90_hi)
        half90 = 0.5 * (ci90_hi - ci90_lo)
        if abs(mid90 - error) > 2e-4:
            hard_failures.append(f"{study}: 90% error CI midpoint {mid90:.6f} != predicted-observed {error:.6f}")

        t95 = half95 / se
        t90 = half90 / se
        if t95 <= t90:
            hard_failures.append(f"{study}: implied t95 ({t95:.4f}) <= t90 ({t90:.4f})")
        if t90 < 1.63:
            hard_failures.append(f"{study}: implied t90 ({t90:.4f}) below asymptotic 90% normal critical value")

        if interval_source == "paper_reported_95_ci":
            audit_notes.append(
                {
                    "type": "reported_ci_se_approximation",
                    "study": study,
                    "implied_t95": round(t95, 4),
                    "implied_t90": round(t90, 4),
                    "detail": (
                        "Standard error inferred from published 95% CI using z=1.96 while the 90% error "
                        "interval uses a finite-df t multiplier."
                    ),
                }
            )

        # 3. Recompute statistical rules independently
        inside_95_calc = lower95 <= predicted <= upper95
        if inside_95_calc != inside_95_csv:
            hard_failures.append(f"{study}: inside_95 mismatch (csv={inside_95_csv}, calc={inside_95_calc})")

        tost_ci_calc = (ci90_lo >= -margin) and (ci90_hi <= margin)
        tost_p_calc = tost_p < TOST_ALPHA
        if tost_ci_calc != tost_met_csv or tost_p_calc != tost_met_csv:
            hard_failures.append(
                f"{study}: TOST mismatch (csv={tost_met_csv}, ci90_ok={tost_ci_calc}, p_ok={tost_p_calc}, "
                f"ci90=[{ci90_lo},{ci90_hi}], margin={margin}, p={tost_p})"
            )

        if 0.04 <= tost_p <= 0.06:
            audit_notes.append(
                {
                    "type": "borderline_tost_p",
                    "study": study,
                    "design": design,
                    "TOST_p_max": tost_p,
                    "TOST_met": tost_met_csv,
                    "ci90_error_low": ci90_lo,
                    "ci90_error_high": ci90_hi,
                    "margin": margin,
                    "detail": (
                        f"TOST_p_max={tost_p:.4f} (TOST_met={tost_met_csv}); "
                        f"90% error CI [{ci90_lo}, {ci90_hi}] vs margin +/-{margin}."
                    ),
                }
            )

        if observed == 0.0:
            hard_failures.append(f"{study}: unexpected zero observed target")
            same_sign = True
            beats_zero_calc = True
            are_calc = float("nan")
        else:
            same_sign = (observed > 0 and predicted > 0) or (observed < 0 and predicted < 0)
            beats_zero_calc = abs(predicted - observed) < abs(observed)
            are_calc = abs(predicted - observed) / abs(observed) * 100.0

        if beats_zero_calc != beats_zero_csv:
            hard_failures.append(f"{study}: beats_zero mismatch (csv={beats_zero_csv}, calc={beats_zero_calc})")

        if abs(are_calc - are_csv) > 0.002:
            hard_failures.append(f"{study}: ARE mismatch (csv={are_csv:.3f}, calc={are_calc:.3f})")

        rank_ok = True if rho is None else (rho >= RANK_THRESHOLD)
        rule_met_calc = same_sign and beats_zero_calc and (inside_95_calc or tost_ci_calc) and rank_ok
        rule_met_csv = rule_csv == "Met"
        if rule_csv not in ("Met", "Missed"):
            hard_failures.append(f"{study}: unexpected numerical_rule {rule_csv!r}")
        if rule_met_calc != rule_met_csv:
            hard_failures.append(
                f"{study}: numerical_rule mismatch (csv={rule_csv}, calc={rule_met_calc}, "
                f"sign={same_sign}, bz={beats_zero_calc}, in95={inside_95_calc}, tost={tost_ci_calc}, rank={rank_ok})"
            )

        expected_overall = ("PASS" if design == "Matched" else "PROXY_PASS") if rule_met_calc else "MISS"
        if overall_csv != expected_overall:
            hard_failures.append(f"{study}: overall label mismatch (csv={overall_csv}, expected={expected_overall})")

        ci95_spans_zero = lower95 <= 0.0 <= upper95
        margin_pct_obs = (margin / abs(observed)) * 100.0 if observed != 0 else float("nan")
        category = figure_s2_category(rule_met_calc, tost_met_csv)

        if rule_met_calc:
            domain_stats[domain]["rule_met"] += 1
        if tost_met_csv:
            domain_stats[domain]["tost_met"] += 1
        if rule_met_calc and tost_met_csv:
            domain_stats[domain]["both"] += 1

        scored_records.append(
            {
                "study": study,
                "source": source,
                "domain": domain,
                "area": area,
                "design": design,
                "outcome": row["outcome"].strip(),
                "unit": row["unit"].strip(),
                "observed": observed,
                "predicted": predicted,
                "lower95": lower95,
                "upper95": upper95,
                "standard_error": se,
                "interval_source": interval_source,
                "implied_t95": round(t95, 4),
                "implied_t90": round(t90, 4),
                "margin": margin,
                "margin_pct_of_observed": round(margin_pct_obs, 2),
                "TOST_p_max": tost_p,
                "inside_95": inside_95_calc,
                "TOST_met": tost_met_csv,
                "beats_zero": beats_zero_calc,
                "same_sign": same_sign,
                "rho": rho,
                "rank_ok": rank_ok,
                "numerical_rule_met": rule_met_calc,
                "overall": overall_csv,
                "figure_s2_category": category,
                "ci95_spans_zero": ci95_spans_zero,
                "sensitivity_excluded": sens_excl == "Yes",
                "absolute_relative_error_pct": round(are_calc, 3),
                "note": row["note"].strip(),
            }
        )

    if len(set(study_ids)) != len(study_ids):
        hard_failures.append("Duplicate study identifiers detected.")
    if len(set(source_urls)) != len(source_urls):
        hard_failures.append("Duplicate PMC source URLs detected.")

    # Aggregate counts (all scored and sensitivity-retained)
    def summarize(records: list[dict[str, Any]]) -> dict[str, Any]:
        cat_counts: dict[str, dict[str, int]] = {
            c: {"total": 0, "Matched": 0, "Approximated": 0}
            for c in ("Both criteria", "Numerical rule only", "Equivalence only", "Neither")
        }
        for rec in records:
            cat = rec["figure_s2_category"]
            cat_counts[cat]["total"] += 1
            cat_counts[cat][rec["design"]] += 1

        matched = [r for r in records if r["design"] == "Matched"]
        approx = [r for r in records if r["design"] == "Approximated"]
        ci_only_passes = [r for r in records if r["figure_s2_category"] == "Numerical rule only"]
        spans_zero_passes = [r for r in records if r["numerical_rule_met"] and r["ci95_spans_zero"]]
        rank_checked = [r for r in records if r["rho"] is not None]
        rank_failed = [r for r in rank_checked if not r["rank_ok"]]

        return {
            "scored_total": len(records),
            "matched_total": len(matched),
            "approximated_total": len(approx),
            "numerical_rule_met": sum(1 for r in records if r["numerical_rule_met"]),
            "matched_rule_met": sum(1 for r in matched if r["numerical_rule_met"]),
            "approximated_rule_met": sum(1 for r in approx if r["numerical_rule_met"]),
            "tost_met_total": sum(1 for r in records if r["TOST_met"]),
            "matched_tost_met": sum(1 for r in matched if r["TOST_met"]),
            "approximated_tost_met": sum(1 for r in approx if r["TOST_met"]),
            "categories": cat_counts,
            "ci95_only_passes": len(ci_only_passes),
            "ci95_spans_zero_among_passes": len(spans_zero_passes),
            "ci95_spans_zero_pass_studies": [r["study"] for r in spans_zero_passes],
            "rank_checked_count": len(rank_checked),
            "rank_failed_studies": [r["study"] for r in rank_failed],
            "median_are_pct_matched": round(
                statistics.median(r["absolute_relative_error_pct"] for r in matched), 3
            ),
            "median_are_pct_approximated": round(
                statistics.median(r["absolute_relative_error_pct"] for r in approx), 3
            ),
            "margin_pct_of_observed_min": round(min(r["margin_pct_of_observed"] for r in records), 2),
            "margin_pct_of_observed_median": round(
                statistics.median(r["margin_pct_of_observed"] for r in records), 2
            ),
            "margin_pct_of_observed_max": round(max(r["margin_pct_of_observed"] for r in records), 2),
        }

    primary_summary = summarize(scored_records)
    sensitivity_records = [r for r in scored_records if not r["sensitivity_excluded"]]
    excluded_records = [r for r in scored_records if r["sensitivity_excluded"]]
    sensitivity_summary = summarize(sensitivity_records)

    # Check manuscript headline counts (43 / 40 / 15 / 14 and sensitivity)
    observed_counts = {
        "catalogue_total": len(rows),
        "scored_total": primary_summary["scored_total"],
        "unscored_total": len(unscored_records),
        "matched_scored": primary_summary["matched_total"],
        "approximated_scored": primary_summary["approximated_total"],
        "numerical_rule_met": primary_summary["numerical_rule_met"],
        "matched_rule_met": primary_summary["matched_rule_met"],
        "approximated_rule_met": primary_summary["approximated_rule_met"],
        "tost_met_total": primary_summary["tost_met_total"],
        "both_criteria": primary_summary["categories"]["Both criteria"]["total"],
        "numerical_rule_only": primary_summary["categories"]["Numerical rule only"]["total"],
        "equivalence_only": primary_summary["categories"]["Equivalence only"]["total"],
        "neither": primary_summary["categories"]["Neither"]["total"],
        "ci95_spans_zero_among_passes": primary_summary["ci95_spans_zero_among_passes"],
        "sensitivity_scored": sensitivity_summary["scored_total"],
        "sensitivity_excluded": len(excluded_records),
        "sensitivity_rule_met": sensitivity_summary["numerical_rule_met"],
        "sensitivity_tost_met": sensitivity_summary["tost_met_total"],
        "sensitivity_both": sensitivity_summary["categories"]["Both criteria"]["total"],
        "sensitivity_equivalence_only": sensitivity_summary["categories"]["Equivalence only"]["total"],
        "sensitivity_neither": sensitivity_summary["categories"]["Neither"]["total"],
    }
    for key, expected in EXPECTED_COUNTS.items():
        if observed_counts[key] != expected:
            hard_failures.append(f"Headline count mismatch for {key}: got {observed_counts[key]}, expected {expected}")

    domains_with_matched = sorted(d for d, st in domain_stats.items() if st["matched"] > 0)
    domains_without_matched = sorted(d for d, st in domain_stats.items() if st["matched"] == 0)

    return {
        "input_file": csv_path.name,
        "input_sha256": sha256_file(csv_path),
        "rules": {
            "tost_alpha": TOST_ALPHA,
            "tost_ci_level_pct": 90,
            "rank_spearman_threshold": RANK_THRESHOLD,
            "overall_rule": (
                "same_sign AND beats_zero AND (inside_95 OR TOST_met) AND (rho >= 0.99 if rho present)"
            ),
        },
        "headline_counts": observed_counts,
        "primary": primary_summary,
        "sensitivity": {
            **sensitivity_summary,
            "excluded_studies": [
                {
                    "study": r["study"],
                    "design": r["design"],
                    "outcome": r["outcome"],
                    "overall": r["overall"],
                    "TOST_met": r["TOST_met"],
                    "absolute_relative_error_pct": r["absolute_relative_error_pct"],
                    "note": r["note"],
                }
                for r in excluded_records
            ],
        },
        "unscored": unscored_records,
        "interval_sources": dict(sorted(interval_sources.items())),
        "domains": {
            "total_domains": len(domain_stats),
            "domains_with_matched": domains_with_matched,
            "domains_without_matched": domains_without_matched,
            "by_domain": {k: domain_stats[k] for k in sorted(domain_stats)},
        },
        "literature_trace": {
            "total_entries": len(rows),
            "unique_pmc_urls": len(set(source_urls)),
            "all_pmc_links_valid": all(
                u.startswith("https://pmc.ncbi.nlm.nih.gov/articles/PMC") for u in source_urls
            ),
        },
        "audit_notes": audit_notes,
        "hard_failures": hard_failures,
        "verification_passed": len(hard_failures) == 0,
        "scored_rows": scored_records,
    }


def render_figure_s2_svg(result: dict[str, Any]) -> str:
    """Render a clean, portable SVG reproduction of Figure S2 using stdlib only."""
    categories = [
        ("Both criteria", result["primary"]["categories"]["Both criteria"]),
        ("Numerical rule only", result["primary"]["categories"]["Numerical rule only"]),
        ("Equivalence only", result["primary"]["categories"]["Equivalence only"]),
        ("Neither", result["primary"]["categories"]["Neither"]),
    ]

    width, height = 760, 290
    row_h = 46
    top_y = 66
    dot_x0 = 250
    dot_step = 26
    teal = "#00746B"
    navy = "#13293D"
    stripe = "#F3F6F8"
    text_color = "#13293D"
    muted = "#4A5A6A"

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" role="img" aria-label="Figure S2 reproduction">',
        "  <style>",
        "    text { font-family: Arial, Helvetica, sans-serif; }",
        "    .title { font-size: 16px; font-weight: 700; fill: #13293D; }",
        "    .legend { font-size: 12px; fill: #13293D; }",
        "    .label { font-size: 13px; font-weight: 600; fill: #13293D; }",
        "    .count { font-size: 14px; font-weight: 700; fill: #13293D; }",
        "    .foot { font-size: 11px; fill: #4A5A6A; }",
        "  </style>",
        f'  <rect x="0" y="0" width="{width}" height="{height}" fill="#FFFFFF"/>',
        '  <text x="20" y="34" class="title">Development outcomes</text>',
        f'  <circle cx="385" cy="29" r="5" fill="{teal}"/>',
        '  <text x="398" y="34" class="legend">Matched</text>',
        f'  <circle cx="520" cy="29" r="5" fill="{navy}"/>',
        '  <text x="533" y="34" class="legend">Approximated</text>',
    ]

    for idx, (label, counts) in enumerate(categories):
        y = top_y + idx * row_h
        cy = y + row_h / 2
        lines.append(
            f'  <rect x="14" y="{y + 4}" width="{width - 28}" height="{row_h - 8}" rx="3" fill="{stripe}"/>'
        )
        lines.append(f'  <text x="24" y="{cy + 4:.1f}" class="label">{escape(label)}</text>')

        dot_idx = 0
        for _ in range(counts["Matched"]):
            cx = dot_x0 + dot_idx * dot_step
            lines.append(f'  <circle cx="{cx}" cy="{cy:.1f}" r="5.5" fill="{teal}"/>')
            dot_idx += 1
        for _ in range(counts["Approximated"]):
            cx = dot_x0 + dot_idx * dot_step
            lines.append(f'  <circle cx="{cx}" cy="{cy:.1f}" r="5.5" fill="{navy}"/>')
            dot_idx += 1

        lines.append(
            f'  <text x="{width - 26}" y="{cy + 5:.1f}" text-anchor="end" class="count">{counts["total"]}</text>'
        )

    foot = (
        f"One dot per scored study. The {result['primary']['scored_total']} outcomes include "
        f"{result['primary']['matched_total']} matched and {result['primary']['approximated_total']} "
        f"approximated protocols ({result['headline_counts']['catalogue_total']} catalogue entries total; "
        f"{result['headline_counts']['unscored_total']} unscored)."
    )
    lines.append(f'  <text x="20" y="{height - 18}" class="foot">{escape(foot)}</text>')
    lines.append("</svg>")
    return "\n".join(lines) + "\n"


def write_outputs(result: dict[str, Any], out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Machine-readable verification summary (without duplicating full scored_rows)
    summary_payload = {k: v for k, v in result.items() if k != "scored_rows"}
    (out_dir / "figure_s2_summary.json").write_text(
        json.dumps(summary_payload, indent=2, sort_keys=False) + "\n",
        encoding="utf-8",
    )

    # 2. Category counts table (primary + sensitivity)
    with (out_dir / "figure_s2_counts.csv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["analysis", "category", "matched", "approximated", "total"])
        for label, block in (("primary_40", result["primary"]), ("sensitivity_38", result["sensitivity"])):
            for cat in ("Both criteria", "Numerical rule only", "Equivalence only", "Neither"):
                c = block["categories"][cat]
                writer.writerow([label, cat, c["Matched"], c["Approximated"], c["total"]])

    # 3. Literature and rule-trace table (43 rows)
    trace_fields = [
        "study",
        "source",
        "domain",
        "area",
        "design",
        "outcome",
        "unit",
        "observed",
        "predicted",
        "interval_source",
        "implied_t95",
        "implied_t90",
        "margin",
        "margin_pct_of_observed",
        "TOST_p_max",
        "inside_95",
        "TOST_met",
        "beats_zero",
        "rho",
        "rank_ok",
        "overall",
        "figure_s2_category",
        "ci95_spans_zero",
        "sensitivity_excluded",
        "absolute_relative_error_pct",
    ]
    with (out_dir / "literature_trace.csv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=trace_fields)
        writer.writeheader()
        for rec in result["scored_rows"]:
            writer.writerow({k: rec[k] for k in trace_fields})
        for urec in result["unscored"]:
            writer.writerow(
                {
                    "study": urec["study"],
                    "source": urec["source"],
                    "domain": urec["domain"],
                    "area": "",
                    "design": "Unscored",
                    "outcome": "",
                    "unit": "",
                    "observed": "",
                    "predicted": "",
                    "interval_source": "",
                    "implied_t95": "",
                    "implied_t90": "",
                    "margin": "",
                    "margin_pct_of_observed": "",
                    "TOST_p_max": "",
                    "inside_95": "",
                    "TOST_met": "",
                    "beats_zero": "",
                    "rho": "",
                    "rank_ok": "",
                    "overall": urec["overall"],
                    "figure_s2_category": "Unscored",
                    "ci95_spans_zero": "",
                    "sensitivity_excluded": "",
                    "absolute_relative_error_pct": "",
                }
            )

    # 4. Portable SVG reproduction of Figure S2
    (out_dir / "figure_s2_reproduced.svg").write_text(
        render_figure_s2_svg(result),
        encoding="utf-8",
    )


def print_report(result: dict[str, Any]) -> None:
    hc = result["headline_counts"]
    pr = result["primary"]
    se = result["sensitivity"]

    print("InSimulo v1.0 -- Figure S2 Independent Verification")
    print(f"Input: {result['input_file']} (SHA-256: {result['input_sha256']})")
    print(
        f"Catalogue: {hc['catalogue_total']} total | {hc['scored_total']} scored "
        f"({hc['matched_scored']} Matched, {hc['approximated_scored']} Approximated) | "
        f"{hc['unscored_total']} unscored"
    )
    print(
        f"Headline counts (43 / 40 / 15 / 14): "
        f"catalogue={hc['catalogue_total']}, scored={hc['scored_total']}, "
        f"TOST={hc['tost_met_total']}, both={hc['both_criteria']}"
    )
    print(
        f"Numerical rule met: {hc['numerical_rule_met']}/{hc['scored_total']} "
        f"({hc['matched_rule_met']}/{hc['matched_scored']} Matched, "
        f"{hc['approximated_rule_met']}/{hc['approximated_scored']} Approximated)"
    )
    print("\nFigure S2 overlap (primary, n=40):")
    for cat in ("Both criteria", "Numerical rule only", "Equivalence only", "Neither"):
        c = pr["categories"][cat]
        print(f"  {cat:22s}: {c['total']:2d} (Matched={c['Matched']:2d}, Approximated={c['Approximated']:2d})")

    print("\nUncertainty, rank and margin checks:")
    print(f"  Interval sources      : {result['interval_sources']}")
    print(
        f"  CI95 spans zero (pass): {pr['ci95_spans_zero_among_passes']} "
        f"({', '.join(pr['ci95_spans_zero_pass_studies'])})"
    )
    print(
        f"  Rank checks (rho>=.99): {pr['rank_checked_count']} checked, "
        f"{len(pr['rank_failed_studies'])} failed ({', '.join(pr['rank_failed_studies'])})"
    )
    print(
        f"  Margin / |observed|   : min={pr['margin_pct_of_observed_min']:.1f}%, "
        f"median={pr['margin_pct_of_observed_median']:.1f}%, "
        f"max={pr['margin_pct_of_observed_max']:.1f}%"
    )
    print(
        f"  Median abs rel error  : Matched={pr['median_are_pct_matched']:.1f}%, "
        f"Approximated={pr['median_are_pct_approximated']:.1f}%"
    )

    print("\nSensitivity analysis (excluding sensitivity_excluded=Yes, n=38):")
    print(
        f"  Excluded ({hc['sensitivity_excluded']}): "
        + ", ".join(r["study"] for r in se["excluded_studies"])
    )
    print(
        f"  Rule met={se['numerical_rule_met']}/38, TOST={se['tost_met_total']}/38, "
        f"Both={se['categories']['Both criteria']['total']}/38, "
        f"Eq-only={se['categories']['Equivalence only']['total']}/38, "
        f"Neither={se['categories']['Neither']['total']}/38"
    )
    print(
        f"  Median abs rel error  : Matched={se['median_are_pct_matched']:.1f}%, "
        f"Approximated={se['median_are_pct_approximated']:.1f}%"
    )

    dom = result["domains"]
    print(
        f"\nDomains: {dom['total_domains']} total | "
        f"{len(dom['domains_with_matched'])} with Matched | "
        f"approximated/unscored only: {', '.join(dom['domains_without_matched'])}"
    )
    lit = result["literature_trace"]
    print(
        f"Literature trace: {lit['unique_pmc_urls']}/{lit['total_entries']} unique PMC URLs "
        f"(all valid={lit['all_pmc_links_valid']})"
    )

    if result["audit_notes"]:
        print(f"\nAudit notes ({len(result['audit_notes'])}):")
        for note in result["audit_notes"]:
            print(f"  - [{note['type']}] {note['study']}: {note.get('detail', note)}")

    if result["hard_failures"]:
        print(f"\nFAILURES ({len(result['hard_failures'])}):", file=sys.stderr)
        for msg in result["hard_failures"]:
            print(f"  ! {msg}", file=sys.stderr)
    else:
        print("\nSTATUS: ALL CHECKS PASSED")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Reproduce and audit InSimulo v1.0 Figure S2 from Supplement/Table-S1-development.csv."
    )
    parser.add_argument(
        "--input",
        type=Path,
        default=None,
        help="Path to Table-S1-development.csv (default: ../../Supplement/Table-S1-development.csv).",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=None,
        help="Optional directory to write figure_s2_summary.json, figure_s2_counts.csv, literature_trace.csv, and figure_s2_reproduced.svg.",
    )
    args = parser.parse_args(argv)

    csv_path = args.input if args.input is not None else default_input_path()
    result = audit_table(csv_path)
    if args.out_dir is not None:
        write_outputs(result, args.out_dir)
    print_report(result)
    return 0 if result["verification_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
