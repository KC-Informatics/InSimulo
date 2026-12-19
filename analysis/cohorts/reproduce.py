"""Reconstruct Table S2, Figure 4 numbers and section 3.4 from aggregate inputs only."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
S2 = "Table-S2-paired-errors.csv"
FIELDS = ("task measure comparator people rows_used rows_total v1_mae reference_mae "
          "v1_minus_reference lower95 upper95 method replicates reference use v1_bias "
          "bias_lower95 bias_upper95 absolute_bias_limit mae_limit study_rule_met").split()
HR, VO2, GLU, MAP = "delta_hr_bpm", "delta_vo2_l_min", "delta_glucose_mmol_l", "delta_map_mmhg"
LOW, HIGH = "Cycling to 240 W", "Cycling full eligible work"
SMALL, LARGE = "NHANES 322", "NHANES 1691"
EARLY, LATE = "fast_tilt_primary_early_15_45s", "fast_tilt_primary_steady_60_180s"
TASK = {"stratum_a_combined": SMALL, "stratum_b_combined": LARGE,
        "submax_le_240w_completed": LOW, "all_completed_work_stages": HIGH}
NULL, STEADY, TRANSIENT = "null_baseline", "acsm_swain", "wasserman_whipp"
HYDRO, DALLA = "hydrostatic_baroreflex", "dalla_man_2007"
LABEL = {NULL: "No change", STEADY: "Steady state", TRANSIENT: "Time varying",
         HYDRO: "Hydrostatic estimate", DALLA: "Dalla Man",
         "heldt_2002_ingroup_reference": "Excluded tilt approximation",
         "one_compartment_linear": "Linear estimate"}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def close(a, b):
    check(math.isclose(a, b, rel_tol=0, abs_tol=1e-11), f"Inconsistent estimates {a} and {b}")


def bounds(ci, center, n, survey):
    if survey:
        close(ci["mean"], center)
        check([ci[k] for k in ("n_domain", "n_design", "n_strata", "n_psus", "df")] ==
              [n, 1691, 15, 30, 15], "Survey design or denominator mismatch")
        width = ci["t_crit_95"] * ci["se"]
        lo, hi = center - width, center + width
        close(lo, ci["ci95_low"])
        close(hi, ci["ci95_high"])
        return lo, hi
    close(ci["estimate"], center)
    check((ci["n_clusters"], ci["replicates"], ci["seed"]) == (n, 2000, 20261217),
          "Bootstrap settings or denominator mismatch")
    return ci["ci95_low"], ci["ci95_high"]


def comparisons(data):
    check(data["weights"] == ["wtsog2yr"], "Unexpected weight variable")
    for e in data["endpoints"]:
        task = TASK.get(e["group"], e["group"])
        measure, counts, stats = e["measure"], e["counts"], e["estimates"]
        survey = measure == GLU
        if survey:
            n = used = counts["n"]
            total = counts["n_total"]
            check(n == e["observed_n"] == total, task)
        else:
            n, used, total = (counts[k] for k in ("n_participants", "n_valid_rows", "n_total_rows"))
            check(e["expected"] == total, task)
        check(used + counts["n_missing_obs"] + counts["n_missing_pred"] == total, task)
        bias = stats["mean_pred"] - stats["mean_obs"]
        close(bias, stats["signed_bias"])
        blo, bhi = bounds(e["bias_ci"], bias, n, survey)
        blim, mlim = e["limits"]["bias_band"], e["limits"]["mae_band"]
        passed = abs(bias) <= blim and (mlim is None or stats["mae"] <= mlim)
        check(e["status"] == ("PASS" if passed else "FAIL"), task)
        for ref, p in e["comparisons"].items():
            if survey:
                check(p["comparator_n"] == n, task)
                model = stats["mae"]
            else:
                check((p["n_participants"], p["n_matched_rows"], p["n_total_rows"]) ==
                      (n, used, total), f"Pair mismatch for {task} {ref}")
                model = p["model_mae"]
                close(model, stats["mae"])
            reference = p["comparator_mae"]
            delta = model - reference
            if not survey:
                close(delta, p["delta_mae_model_minus_comp"])
            lo, hi = bounds(p["interval"], delta, n, survey)
            use = "Reported comparator"
            if ref in (HYDRO, "one_compartment_linear"):
                use = "Additional comparison"
            if ref == "heldt_2002_ingroup_reference":
                use = "Excluded from inference. Early pressure constant unverified."
            yield dict(zip(FIELDS, [
                task, measure, ref, n, used, total, model, reference, delta, lo, hi,
                "Survey design" if survey else "Participant bootstrap",
                "" if survey else p["interval"]["replicates"], LABEL[ref], use,
                bias, blo, bhi, blim, "" if mlim is None else mlim, passed]))


def index(rows):
    result = {}
    for row in rows:
        key = tuple(row[k] for k in FIELDS[:3])
        check(key not in result, f"Duplicate comparison {key}")
        result[key] = row
    check(len(result) == 42, f"Expected 42 comparisons, found {len(result)}")
    return result


def verify_table(rows, path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        check(reader.fieldnames == FIELDS, "Unexpected Table S2 header")
        other = index(reader)
    check(rows.keys() == other.keys(), "Table S2 comparison keys differ")
    errors = []
    for key, row in rows.items():
        check(len(other[key]) == len(FIELDS), f"Extra column {key}")
        for col, value in row.items():
            given = other[key][col]
            if col in FIELDS[6:11]:
                ok = round(value, 5) == float(given)
            elif col in FIELDS[15:18]:
                ok = math.isclose(value, float(given), rel_tol=0, abs_tol=1e-11)
            else:
                ok = str(value) == given
            if not ok:
                errors.append(f"{key} {col} expected {value}, got {given}")
    check(not errors, "\n".join(errors))


def figure(rows):
    panels = [
        ("A", HR, "beats/min", [(LOW, "Up to 240 W"), (HIGH, "Up to 400 W")], [STEADY, TRANSIENT, NULL]),
        ("B", VO2, "L/min", [(LOW, "Up to 240 W"), (HIGH, "Up to 400 W")], [STEADY, TRANSIENT, NULL]),
        ("C", GLU, "mmol/L", [(SMALL, "322 adults"), (LARGE, "1,691 adults")], [DALLA, NULL]),
        ("D", MAP, "mmHg", [(EARLY, "15-45 s"), (LATE, "60-180 s")], [NULL])]
    for panel, measure, unit, groups, refs in panels:
        for task, condition in groups:
            for ref in refs:
                r = rows[task, measure, ref]
                dp = 3 if panel == "B" else 2
                line = dict(panel=panel, condition=condition, unit=unit, method=r["reference"],
                            people=r["people"], rows_used=r["rows_used"], rows_total=r["rows_total"])
                for field in FIELDS[6:11]:
                    sign = "+" if field == "v1_minus_reference" else ""
                    line[field] = format(r[field], f"{sign}.{dp}f")
                yield line


def section(rows):
    low, high = (rows[t, HR, NULL] for t in (LOW, HIGH))
    a, b = (rows[t, GLU, NULL] for t in (SMALL, LARGE))
    late, early = rows[LATE, HR, NULL], rows[EARLY, MAP, NULL]
    for task in (LOW, HIGH):
        for ref in (STEADY, TRANSIENT):
            check(rows[task, HR, ref]["v1_minus_reference"] < 0 < rows[task, VO2, ref]["v1_minus_reference"], task)
    for task in (SMALL, LARGE):
        check(rows[task, GLU, DALLA]["v1_minus_reference"] < 0 < rows[task, GLU, NULL]["v1_minus_reference"], task)
    return [
        f"Cycling HR MAE through 240 W (beats/min)  {low['v1_mae']:.1f} vs {rows[LOW, HR, STEADY]['reference_mae']:.1f} steady and {rows[LOW, HR, TRANSIENT]['reference_mae']:.1f} time varying",
        f"HR bias through 240 and 400 W (beats/min)  {low['v1_bias']:+.2f}, {high['v1_bias']:+.2f}  limit {high['absolute_bias_limit']}",
        f"Glucose bias (mmol/L)  {a['people']} adults {a['v1_bias']:+.2f}, {b['people']:,} adults {b['v1_bias']:+.2f}  limit {a['absolute_bias_limit']}",
        f"Rapid tilt in {late['people']} adults, 60-180 s HR MAE (beats/min)  {late['v1_mae']:.2f} vs {late['reference_mae']:.2f} no change",
        f"15-45 s pressure MAE (mmHg)  {early['v1_mae']:.2f} vs {early['reference_mae']:.2f} no change and {rows[EARLY, MAP, HYDRO]['reference_mae']:.2f} hydrostatic",
        f"Pressure MAE difference vs no change (mmHg)  {early['v1_minus_reference']:+.2f}  95% interval {early['lower95']:+.2f} to {early['upper95']:+.2f}"
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path, default=HERE.parents[1] / "Supplement" / S2)
    parser.add_argument("--out", type=Path, help="Optional directory for reconstructed tables and text")
    args = parser.parse_args()
    raw = (HERE / "inputs/aggregates.json").read_bytes().replace(b"\r\n", b"\n")
    check(hashlib.sha256(raw).hexdigest() == "dced73bac0394f5ea58ba837711ff05c49c88dbefc5ccba2d0536852861be613", "Aggregate input digest mismatch")
    data = json.loads(raw)
    rows = index(comparisons(data))
    verify_table(rows, args.table)
    fig = list(figure(rows))
    lines = section(rows)
    check(len(fig) == 18, "Figure row count")
    expected = (HERE / "inputs/manuscript-values.txt").read_text(encoding="utf-8").splitlines()
    displayed = [" ".join([r["panel"], *(r[k] for k in FIELDS[6:11])]) for r in fig]
    check(displayed == expected[:18], "Figure 4 numeric mismatch")
    check(lines == expected[18:], "Section 3.4 mismatch")
    check([(r["people"], r["rows_used"]) for r in fig[:12:3]] ==
          [(157, 758), (157, 1164), (156, 753), (156, 1158)], "Figure 4 caption mismatch")
    print("Table S2 verified across 42 rows and 21 columns")
    print("Figure 4 verified across 18 rows including both interval limits, plus caption counts and section 3.4")
    for r in fig:
        print(r["panel"], r["condition"], r["method"], *(r[k] for k in FIELDS[6:11]))
    print(*lines, sep="\n")
    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)
        for file, records in [("Figure-4.csv", fig), ("Table-S2-reconstructed.csv", list(rows.values()))]:
            with (args.out / file).open("w", encoding="utf-8", newline="") as f:
                writer = csv.DictWriter(f, fieldnames=records[0].keys())
                writer.writeheader()
                writer.writerows(records)
        (args.out / "Section-3.4.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()

