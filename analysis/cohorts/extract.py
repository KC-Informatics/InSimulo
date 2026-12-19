"""Optional projection of the exact completed scoring summary onto public aggregates."""
import hashlib
import json
import sys
from pathlib import Path

SOURCE = "41de34e907f8c7b5ce1c0b9d6df6bbccc40416cbc53808493b686a9498acc6bd"
HR, MAP, VO2, GLU = "delta_hr_bpm", "delta_map_mmhg", "delta_vo2_l_min", "delta_glucose_mmol_l"
NULL = "null_baseline"


def select(obj, names):
    return {name: obj[name] for name in names.split()}


def interval(x, survey):
    if survey:
        if x["status"] != "OK":
            raise ValueError("Survey estimate unavailable")
        return select(x, "mean se t_crit_95 df n_design n_domain n_strata n_psus ci95_low ci95_high")
    return select(x, "estimate n_clusters replicates seed ci95_low ci95_high")


def extract(raw):
    if hashlib.sha256(raw).hexdigest() != SOURCE:
        raise ValueError("Expected the original completed aggregate summary")
    d = json.loads(raw)
    model = d["primary_model"]
    posture = d["confirmatory"]["prcp"]["subsets"]
    glucose = d["confirmatory"]["nhanes"]
    domains = glucose["clocks"]["at_empirical_draw_min"]["domains"]
    cycling = d["exploratory"]["trinity"]
    audit = cycling["denominator_audit"]
    out = dict(source_sha256=SOURCE, weights=glucose["survey_weight_keys_detected"],
               incomplete=audit["excluded_incomplete_terminal_stages"],
               non_ok=audit["out_of_domain_gt_400w_stages_b" + model.split("build")[-1]],
               endpoints=[])
    groups = [(task, src, [HR, MAP], [NULL, "hydrostatic_baroreflex", "heldt_2002_ingroup_reference"])
              for task, src in posture.items()]
    for name in ("stratum_b_combined", "stratum_a_combined"):
        groups.append((name, domains[name], [GLU], [NULL, "one_compartment_linear", "dalla_man_2007"]))
    for name, src in cycling["subsets"].items():
        groups.append((name, src, [HR, VO2], [NULL, "acsm_swain", "wasserman_whipp"]))
    for name, src, measures, refs in groups:
        for measure in measures:
            survey = measure == GLU
            e = src["models"][model]["endpoints"][measure]
            stats = e["metrics" if survey else "primary_equal_participant"]
            rec = dict(group=name, measure=measure, status=e["status"],
                       limits=select(e["bands"], "bias_band mae_band"),
                       estimates=select(stats, "mean_pred mean_obs signed_bias mae"),
                       bias_ci=interval(e["survey_signed_bias"] if survey else stats["ci95_signed_bias"], survey),
                       comparisons={})
            if survey:
                rec["counts"] = select(stats, "n n_total n_missing_obs n_missing_pred")
                rec["observed_n"] = src["observed"][measure]["n_domain"]
            else:
                rec["counts"] = select(e, "n_participants n_total_participants n_total_rows n_valid_rows n_missing_obs n_missing_pred")
                rec["expected"] = src["n_expected_stages" if VO2 in measures else "n_expected_maneuvers"]
            for ref in refs:
                pair = src["paired_comparisons"][model + "_vs_" + ref][measure]
                r = src["models"][ref]["endpoints"][measure]
                if survey:
                    ci = pair["survey_delta_mae_model_minus_comp"]
                    comp = dict(comparator_mae=r["survey_mae"]["mean"], comparator_n=r["survey_mae"]["n_domain"])
                else:
                    if pair["status"] != "OK":
                        raise ValueError("Unavailable pair")
                    metrics = pair["primary_equal_participant"]
                    ci = metrics["bootstrap_delta_mae"]
                    comp = select(pair, "n_participants n_matched_rows n_total_rows")
                    comp.update(select(metrics, "model_mae comparator_mae delta_mae_model_minus_comp"))
                comp["interval"] = interval(ci, survey)
                rec["comparisons"][ref] = comp
            out["endpoints"].append(rec)
    return out


if __name__ == "__main__":
    print(json.dumps(extract(Path(sys.argv[1]).read_bytes()), indent=2, sort_keys=True))

