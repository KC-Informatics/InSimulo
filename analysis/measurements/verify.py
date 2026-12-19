"""Check published InSimulo measurements using only aggregate data and Python 3.9+."""
import argparse
import csv
import hashlib
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
INPUT = ROOT / "inputs"
S5 = ROOT.parents[1] / "Supplement" / "Table-S5-outcomes.csv"
SEXES = ("female", "male")
METRICS = ("cardiac_output", "heart_rate", "stroke_volume")


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def compare(a, b, key):
    a, b = float(a), float(b)
    require(math.isfinite(a) and math.isfinite(b) and
            math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-10),
            f"{key} mismatch ({a} versus {b})")


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as file:
        return list(csv.DictReader(file))


def indexed(rows, *keys):
    result = {tuple(row[k] for k in keys): row for row in rows}
    require(len(result) == len(rows), f"Duplicate keys in {keys}")
    return result


def check_inputs():
    for line in (INPUT / "SHA256SUMS.txt").read_text(encoding="ascii").splitlines():
        digest, name = line.split("  ")
        require(hashlib.sha256((INPUT / name).read_bytes()).hexdigest() == digest,
                "Input integrity error in " + name)


def cycling():
    levels = indexed(read(INPUT / "cycling_levels.csv"), "window", "metric")
    contrasts = indexed(read(INPUT / "cycling_contrasts.csv"), "start", "end", "metric")
    require(len(levels) == 12 and len(contrasts) == 6, "Unexpected cycling dimensions")
    weighted, absolute, changes = {}, [], []
    for key, row in levels.items():
        value = (float(row["female"]) + 9 * float(row["male"])) / 10
        error = value - float(row["observed_mean"])
        compare(value, row["archived_weighted"], key)
        compare(error, row["archived_error"], key)
        weighted[key] = value
        absolute.append(dict(window=key[0], metric=key[1], unit=row["unit"],
                             observed=row["observed_mean"], predicted=value, error=error,
                             source_key=row["prediction_key"]))
    for start, end in (("A0", "A1"), ("B1", "B2")):
        for metric in METRICS:
            key = start, end, metric
            row = contrasts[key]
            lo, hi = levels[start, metric], levels[end, metric]
            obs = float(hi["observed_mean"]) - float(lo["observed_mean"])
            pred = weighted[end, metric] - weighted[start, metric]
            compare(obs, row["archived_observed_change"], key)
            compare(pred, row["archived_predicted_change"], key)
            compare(pred - obs, row["archived_error"], key)
            co = metric == "cardiac_output"
            obs_text = format(obs, "+.1f" if co else "+.0f")
            pred_text = format(pred, "+.2f" if co else "+.1f")
            require((obs_text, pred_text) == (row["printed_observed"], row["printed_predicted"]),
                    f"Table 2B display mismatch for {key}")
            changes.append(dict(start=start, end=end, metric=metric, unit=lo["unit"],
                                observed_change=obs, predicted_change=pred, error=pred-obs,
                                observed_display=obs_text, predicted_display=pred_text,
                                source="cycling_levels.csv", check="matched"))
    return absolute, changes


def metformin():
    rows = indexed(read(INPUT / "metformin.csv"), "body", "dose_mg")
    require(len(rows) == 4, "Expected two metformin doses per reference")
    result = {}
    for field in ("auc", "peak", "tmax", "half"):
        for body in SEXES:
            compare(rows[body, "850"][field], rows[body, "1000"][field], (body, field))
        result[field] = sum(n * float(rows[body, "850"][field])
                            for n, body in zip((85, 91), SEXES)) / 176
    return result


def furosemide():
    rows = indexed(read(INPUT / "furosemide.csv"), "body", "arm", "relative_min")
    require(len(rows) == 20, "Expected two paired five-sample series per reference")
    result = {}
    for body in SEXES:
        for field in ("ecw", "urine", "fena", "gfr"):
            diffs = []
            for time in (0, 30, 60, 90, 120):
                active, placebo = (rows[body, arm, str(time)] for arm in ("furosemide", "placebo"))
                for row in (active, placebo):
                    compare(row["archive_min"], time + 180, "collection clock")
                diffs.append(float(active[field]) - float(placebo[field]))
            compare(diffs[0], 0, (body, field, "baseline"))
            result[body, field] = {
                "ecw": diffs[-1] - diffs[0],
                "urine": diffs[-1] - diffs[0],
                "fena": max(diffs[1:]),
                "gfr": sum(diffs[1:]) / 4,
            }[field]
    return result


def error_pct(prediction, target):
    require(target != 0, "Zero denominator")
    return 100 * (abs(prediction) - abs(target)) / abs(target)


def figure3(supplement):
    rows = read(INPUT / "figure3.csv")
    keys = ("study", "endpoint")
    local = indexed(rows, *keys)
    require(len(local) == 19, "Expected 19 Figure 3 endpoints")
    if supplement is not None:
        other = indexed(read(supplement), *keys)
        require(local.keys() == other.keys(), "Table S5 endpoint set mismatch")
        for key, row in local.items():
            for field in ("target", "v1", "signed_magnitude_error_pct"):
                compare(row[field], other[key][field], (key, field))
            for field in ("unit", "citation", "label"):
                require(row[field] == other[key][field], f"Table S5 {field} mismatch for {key}")
    met, fur = metformin(), furosemide()
    dex = {r["endpoint"]: r for r in rows if r["study"] == "Dexamethasone"}
    diagnostics, derived = [], {}
    for side in ("target", "archived_prediction"):
        cl = 8000 / float(dex["auc_0_inf_ng_h_ml"][side])
        volume = cl * float(dex["t_half_h"][side]) / math.log(2)
        for ep, calculated in (("cl_f_l_h", cl), ("vd_f_l", volume)):
            reported = float(dex[ep][side])
            if side == "archived_prediction":
                compare(calculated, reported, ep)
            derived[side, ep] = calculated
            diagnostics.append(dict(side=side, endpoint=ep, unit=dex[ep]["unit"],
                                    archived=reported, from_formula=calculated,
                                    difference=calculated-reported,
                                    agreement_at_6_decimals=round(calculated, 6) == round(reported, 6)))
    result = []
    for row in rows:
        study, ep, field = row["study"], row["endpoint"], row["field"]
        target = float(row["target"])
        method = row["method"]
        if method == "weighted_metformin":
            prediction = met[field]
        elif method == "paired_furosemide":
            for body in SEXES:
                compare(fur[body, field], row[body+"_delta"], (body, ep))
            prediction = sum(fur[body, field] for body in SEXES) / 2
        elif method == "derived_pk":
            prediction = derived["archived_prediction", ep]
            compare(prediction, row["archived_prediction"], ep)
        elif method in ("male_matched", "reported_pk"):
            prediction = float(row["archived_prediction"])
        else:
            raise ValueError("Unknown method " + method)
        compare(prediction, row["v1"], ep)
        error = error_pct(prediction, target)
        compare(error, row["signed_magnitude_error_pct"], ep)
        require(f"{error:+.1f}" == row["printed_pct"], f"Figure 3 display mismatch for {ep}")
        alternative = derived.get(("target", ep))
        result.append(dict(study=study, endpoint=ep, unit=row["unit"], target=target,
                           prediction=prediction, method=method, prediction_key=row["prediction_key"],
                           error_pct=error, displayed_pct=f"{error:+.1f}", figure_check="matched",
                           formula_target=alternative if alternative is not None else "",
                           error_pct_using_formula_target=error_pct(prediction, alternative)
                           if alternative is not None else ""))
    return result, diagnostics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--s5", type=Path, help="Override release Supplement/Table-S5-outcomes.csv")
    parser.add_argument("--standalone", action="store_true", help="Use bundled extracts only")
    parser.add_argument("--out", type=Path, help="Write computed CSVs to this directory")
    args = parser.parse_args()
    require(not (args.standalone and args.s5), "Choose either --standalone or --s5")
    check_inputs()
    s5 = None if args.standalone else (args.s5 or S5)
    if s5 is not None:
        require(s5.is_file(), "Supply --s5 PATH or choose --standalone for bundled values only")
    levels, table = cycling()
    fig, diagnostics = figure3(s5)
    if args.out:
        args.out.mkdir(exist_ok=True, parents=True)
        for name, rows in (("cycling_levels", levels), ("table2b", table),
                           ("figure3", fig), ("derived_pk", diagnostics)):
            with (args.out / (name+".csv")).open("w", newline="", encoding="utf-8") as f:
                writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
    print("Table 2B matched 12 weighted levels and 6 contrasts, including both display columns.")
    print("Figure 3 matched 19 magnitude errors and printed labels.")
    print("Table S5 cross-check matched 19 rows." if s5 else "Standalone mode skipped the separate Table S5 file.")
    for row in diagnostics:
        if not row["agreement_at_6_decimals"]:
            print("CAUTION", row["side"], row["endpoint"], "reported", row["archived"],
                  "calculated", row["from_formula"])
    for row in fig:
        if row["formula_target"] != "":
            print(row["endpoint"], "archived target gives", row["displayed_pct"],
                  "versus formula target", format(row["error_pct_using_formula_target"], "+.1f"))


if __name__ == "__main__":
    main()