//! Parity of the pure-Rust homeostasis models against the Python reference (`sim/homeostasis`), plus the 15
//! benchmark invariants of `sim/homeostasis/test_homeostasis.py` re-asserted on the Rust output.
//! `homeostasis_golden.json` is written by `tools/gen_homeostasis_golden.py`.
use body_core::homeostasis::{Genes, Homeostasis};
use body_core::molecular::Molecular;
use serde_json::{json, Value};
use std::path::PathBuf;

fn repo() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../..")
}
fn read(p: &str) -> String {
    std::fs::read_to_string(repo().join(p)).unwrap_or_else(|e| panic!("{p}: {e}"))
}
fn homeo() -> Homeostasis {
    Homeostasis::from_json(&read("data/routes/homeostasis/turnover_kinetics.json")).unwrap()
}
fn mol() -> Molecular {
    Molecular::from_json(
        &read("data/routes/molecular/human1_core.json"),
        &read("data/routes/molecular/gene_bridge.json"),
        &read("data/routes/molecular/cascades_static.json"),
    )
    .unwrap()
}
fn golden() -> Value {
    serde_json::from_str(&std::fs::read_to_string(PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/homeostasis_golden.json")).unwrap()).unwrap()
}

#[derive(Default)]
struct Stat {
    max_abs: f64,
    max_rel: f64,
    worst: String,
    numbers: usize,
    fails: Vec<String>,
}

fn cmp(rust: &Value, py: &Value, path: &str, tol: f64, rel: f64, st: &mut Stat) {
    match (rust, py) {
        (Value::Object(a), Value::Object(b)) => {
            for k in b.keys() {
                match a.get(k) {
                    Some(av) => cmp(av, &b[k], &format!("{path}.{k}"), tol, rel, st),
                    None => st.fails.push(format!("{path}.{k}: missing in Rust")),
                }
            }
            for k in a.keys() {
                if !b.contains_key(k) {
                    st.fails.push(format!("{path}.{k}: extra in Rust"));
                }
            }
        }
        (Value::Array(a), Value::Array(b)) => {
            if a.len() != b.len() {
                st.fails.push(format!("{path}: length {} vs {}", a.len(), b.len()));
                return;
            }
            for (i, (x, y)) in a.iter().zip(b).enumerate() {
                cmp(x, y, &format!("{path}[{i}]"), tol, rel, st);
            }
        }
        (Value::Number(a), Value::Number(b)) => {
            let (a, b) = (a.as_f64().unwrap(), b.as_f64().unwrap());
            let d = (a - b).abs();
            st.numbers += 1;
            if d > st.max_abs {
                st.max_abs = d;
                st.worst = format!("{path}: rust {a} python {b}");
            }
            st.max_rel = st.max_rel.max(d / b.abs().max(1e-300));
            if d > tol + rel * b.abs() {
                st.fails.push(format!("{path}: rust {a} python {b} (diff {d:e})"));
            }
        }
        (a, b) => {
            if a != b {
                st.fails.push(format!("{path}: rust {a} python {b}"));
            }
        }
    }
}

fn f(v: &Value, k: &str, d: f64) -> f64 {
    v.get(k).and_then(Value::as_f64).unwrap_or(d)
}
fn genes(v: &Value) -> Option<Genes> {
    v.get("genes").and_then(Value::as_object).map(|m| m.iter().map(|(k, x)| (k.to_uppercase(), x.as_f64().unwrap())).collect())
}

fn run_case(h: &Homeostasis, m: &Molecular, c: &Value) -> Value {
    let a = &c["args"];
    let g = genes(a);
    let s = |k: &str, d: &str| a.get(k).and_then(Value::as_str).unwrap_or(d).to_string();
    match c["fn"].as_str().unwrap() {
        "epidermis" => h.simulate_epidermis(f(a, "days", 60.0), f(a, "barrier_loss", 0.0), f(a, "basal_loss", 0.0), g.as_ref(), f(a, "dt_days", 0.1)).unwrap(),
        "hair" => h.simulate_hair(f(a, "days", 180.0), &s("region", "scalp"), f(a, "telogen_shift", 0.0), 121).unwrap(),
        "nail" => h.simulate_nail(f(a, "days", 180.0), &s("region", "fingernail"), f(a, "age_years", 30.0), 121).unwrap(),
        "appendages" => h.simulate_appendages(f(a, "days", 180.0), &s("region", "scalp"), f(a, "age_years", 30.0), f(a, "telogen_shift", 0.0)).unwrap(),
        "wound" => h
            .simulate_wound_repair(f(a, "wound_mm", 5.0), f(a, "age_years", 30.0), f(a, "inflammation_factor", 1.0), f(a, "days", 60.0), f(a, "uv_barrier_loss", 0.0), g.as_ref(), f(a, "dt_days", 0.05))
            .unwrap(),
        "census" => h.compute_turnover_census(&s("subject", "male_ref"), f(a, "days", 1.0), g.as_ref(), m.blood_life_days, Some(m)).unwrap(),
        "dispatch" => h.dispatch(a["action"].as_str().unwrap(), &a["payload"], m.blood_life_days, Some(m)).unwrap(),
        "catalog" => h.catalog().unwrap(),
        other => panic!("unknown golden fn {other}"),
    }
}

#[test]
fn every_python_case_matches_to_1e_6() {
    let (h, m, g) = (homeo(), mol(), golden());
    let mut per_fn: std::collections::BTreeMap<String, Stat> = Default::default();
    let mut overall = Stat::default();
    for (i, c) in g["cases"].as_array().unwrap().iter().enumerate() {
        let out = run_case(&h, &m, c);
        let st = per_fn.entry(c["fn"].as_str().unwrap().to_string()).or_default();
        cmp(&out, &c["out"], &format!("case[{i}] {} {}", c["fn"], c["args"]), 1e-6, 1e-12, st);
    }
    for (name, st) in &per_fn {
        println!("PARITY homeostasis {name}: {} numbers, max |diff| {:e}, max rel {:e}, worst: {}", st.numbers, st.max_abs, st.max_rel, st.worst);
        overall.numbers += st.numbers;
        overall.max_abs = overall.max_abs.max(st.max_abs);
        overall.fails.extend(st.fails.iter().cloned());
    }
    println!("PARITY homeostasis ALL: {} numbers compared, max |diff| {:e}", overall.numbers, overall.max_abs);
    assert!(overall.fails.is_empty(), "{} mismatches, first: {:?}", overall.fails.len(), &overall.fails[..overall.fails.len().min(8)]);
}

#[test]
fn guard_messages_match_python_exactly() {
    let (h, m, g) = (homeo(), mol(), golden());
    for c in g["errors"].as_array().unwrap() {
        let err = h.dispatch(c["action"].as_str().unwrap(), &c["payload"], m.blood_life_days, Some(&m)).unwrap_err();
        assert_eq!(err, c["error"].as_str().unwrap(), "{} {}", c["action"], c["payload"]);
    }
}

// ---- the 15 invariants of sim/homeostasis/test_homeostasis.py, asserted on the Rust output -------------------------

fn n(v: &Value, path: &[&str]) -> f64 {
    let mut c = v;
    for p in path {
        c = &c[*p];
    }
    c.as_f64().unwrap_or_else(|| panic!("{path:?} is {c}"))
}
fn near(a: f64, b: f64, places: i32) {
    assert!((a - b).abs() < 0.5 * 10f64.powi(-places), "{a} vs {b} (places {places})");
}

#[test]
fn inv01_kinetics_schema_and_provenance() {
    let k: Value = serde_json::from_str(&read("data/routes/homeostasis/turnover_kinetics.json")).unwrap();
    let refs = k["meta"]["references"].as_object().unwrap();
    for r in ["PMID_33432173", "PMID_14675195", "PMID_19744178", "PMID_27180275"] {
        assert!(refs.contains_key(r), "{r}");
    }
    for lin in k["whole_body_census"]["lineages"].as_array().unwrap() {
        for fld in ["pool_cells_male_ref", "lifespan_days", "cell_mass_pg"] {
            assert!(["sourced", "derived", "assumed"].contains(&lin[fld]["role"].as_str().unwrap()));
            assert!(refs.contains_key(lin[fld]["source"].as_str().unwrap()));
        }
    }
}

#[test]
fn inv02_epidermis_zero_drift_365_days_and_conservation() {
    let h = homeo();
    let r = h.simulate_epidermis(365.0, 0.0, 0.0, None, 0.1).unwrap();
    let s = &r["summary"];
    let reff = &r["steady_state_reference"];
    near(n(s, &["final_basal_cells_mm2"]), n(reff, &["basal_cells_mm2"]), 1);
    near(n(s, &["final_corneum_cells_mm2"]), n(reff, &["corneum_cells_mm2"]), 1);
    near(n(s, &["barrier_integrity_fraction"]), 1.0, 4);
    near(n(s, &["peak_mitotic_fold"]), 1.0, 4);
    assert!(n(s, &["conservation_residual_cells_mm2"]).abs() < 1e-7);
    near(n(reff, &["stratum_corneum_transit_days"]), 14.0, 2);
    near(n(reff, &["post_mitotic_transit_days"]), 28.0, 2);
    let total = n(reff, &["total_turnover_days"]);
    assert!((40.0..=56.0).contains(&total), "{total}");
    assert_eq!(r["depth_vs_age"].as_array().unwrap().len(), 5);
    assert_eq!(r["depth_vs_age"][4]["depth_from_surface_um"].as_f64().unwrap(), 0.0);
}

#[test]
fn inv03_barrier_stripping_hyperproliferates_and_recovers() {
    let r = homeo().simulate_epidermis(90.0, 0.75, 0.0, None, 0.05).unwrap();
    let s = &r["summary"];
    assert!(n(s, &["peak_mitotic_fold"]) > 1.5);
    let d = n(s, &["barrier_95pct_recovery_day"]);
    assert!(d > 5.0 && d < 60.0, "{d}");
    assert!(n(s, &["barrier_integrity_fraction"]) > 0.96);
    assert!(n(s, &["conservation_residual_cells_mm2"]).abs() < 1e-6);
}

#[test]
fn inv04_tp53_loss_thickens_epidermis() {
    let h = homeo();
    let wt = h.simulate_epidermis(60.0, 0.0, 0.0, None, 0.1).unwrap();
    let mut g = Genes::new();
    g.insert("TP53".into(), 0.1);
    let ko = h.simulate_epidermis(60.0, 0.0, 0.0, Some(&g), 0.1).unwrap();
    assert!(n(&ko, &["summary", "final_thickness_um"]) > n(&wt, &["summary", "final_thickness_um"]));
    assert!(n(&ko, &["summary", "cumulative_cells_born_per_mm2"]) > n(&wt, &["summary", "cumulative_cells_born_per_mm2"]));
}

#[test]
fn inv05_hair_zero_drift_and_human_benchmarks() {
    let r = homeo().simulate_hair(365.0, "scalp", 0.0, 121).unwrap();
    let (ss, s) = (&r["steady_state"], &r["summary"]);
    near(n(s, &["final_anagen_fraction"]), n(ss, &["anagen_fraction"]), 6);
    near(n(s, &["final_catagen_fraction"]), n(ss, &["catagen_fraction"]), 6);
    near(n(s, &["final_telogen_fraction"]), n(ss, &["telogen_fraction"]), 6);
    assert!(n(s, &["max_phase_sum_error"]) < 1e-12);
    assert!((0.85..=0.91).contains(&n(ss, &["anagen_fraction"])));
    assert!((9.0..=12.0).contains(&n(&r, &["parameters", "growth_rate_mm_per_month"])));
    assert!((50.0..=105.0).contains(&n(ss, &["physiological_shed_per_day"])));
}

#[test]
fn inv06_telogen_effluvium_increases_shedding_and_recovers() {
    let h = homeo();
    let base = h.simulate_hair(365.0, "scalp", 0.0, 121).unwrap();
    let shock = h.simulate_hair(365.0, "scalp", 0.25, 121).unwrap();
    assert!(n(&shock, &["summary", "cumulative_hairs_shed"]) > n(&base, &["summary", "cumulative_hairs_shed"]));
    assert!(n(&shock, &["summary", "max_phase_sum_error"]) < 1e-12);
    assert!(n(&shock, &["summary", "final_telogen_fraction"]) < shock["series"]["telogen_fraction"][0].as_f64().unwrap());
}

#[test]
fn inv07_nail_growth_yaemsiri_and_bean_aging() {
    let h = homeo();
    let fnl = h.simulate_nail(180.0, "fingernail", 30.0, 121).unwrap();
    let tn = h.simulate_nail(365.0, "toenail", 30.0, 121).unwrap();
    near(n(&fnl, &["summary", "growth_rate_mm_per_month"]), 3.47, 2);
    near(n(&tn, &["summary", "growth_rate_mm_per_month"]), 1.62, 2);
    assert!((4.0..=6.0).contains(&n(&fnl, &["summary", "full_plate_replacement_months"])));
    assert!((12.0..=18.0).contains(&n(&tn, &["summary", "full_plate_replacement_months"])));
    let young = h.simulate_nail(365.0, "fingernail", 32.0, 121).unwrap();
    let older = h.simulate_nail(365.0, "fingernail", 67.0, 121).unwrap();
    let ratio = n(&older, &["summary", "growth_rate_mm_per_day"]) / n(&young, &["summary", "growth_rate_mm_per_day"]);
    assert!(ratio > 0.72 && ratio < 0.82, "{ratio}");
}

#[test]
fn inv08_all_appendages_snapshot() {
    let snap = homeo().simulate_appendages(90.0, "all", 30.0, 0.0).unwrap();
    let keys = |v: &Value| -> Vec<String> { v.as_object().unwrap().keys().cloned().collect() };
    assert_eq!(keys(&snap["hair"]), ["beard", "body", "eyebrow", "scalp"]);
    assert_eq!(keys(&snap["nails"]), ["fingernail", "toenail"]);
}

#[test]
fn inv09_uninjured_365_days_zero_drift_balanced_ecm() {
    let r = homeo().simulate_wound_repair(0.0, 30.0, 1.0, 365.0, 0.0, None, 0.1).unwrap();
    let s = &r["summary"];
    near(n(s, &["final_epithelium_integrity"]), 1.0, 6);
    near(n(s, &["final_ecm_integrity"]), 1.0, 6);
    near(n(s, &["final_cytokines"]), 0.0, 6);
    assert!(n(s, &["cumulative_ecm_degraded"]) > 0.5);
    near(n(s, &["ecm_net_balance"]), 0.0, 5);
}

#[test]
fn inv10_acute_5mm_wound_human_milestones() {
    let r = homeo().simulate_wound_repair(5.0, 30.0, 1.0, 60.0, 0.0, None, 0.05).unwrap();
    let ms = &r["milestones"];
    assert_eq!(ms["healed"], json!(true));
    assert!((0.5..=3.0).contains(&n(ms, &["neutrophil_peak_day"])));
    assert!((2.5..=6.5).contains(&n(ms, &["m1_to_m2_switch_day"])));
    assert!((5.0..=14.0).contains(&n(ms, &["reepithelialization_95pct_day"])));
    assert!(!ms["collagen_90pct_day"].is_null());
}

#[test]
fn inv11_aging_chronic_inflammation_and_tgfb1_fibrosis() {
    let h = homeo();
    let w = |age: f64, infl: f64, g: Option<&Genes>| h.simulate_wound_repair(5.0, age, infl, 60.0, 0.0, g, 0.05).unwrap();
    let young = w(25.0, 1.0, None);
    let elderly = w(75.0, 1.0, None);
    let chronic = w(30.0, 3.5, None);
    let mut gg = Genes::new();
    gg.insert("TGFB1".into(), 2.5);
    let fibrotic = w(30.0, 1.0, Some(&gg));
    assert!(n(&elderly, &["milestones", "reepithelialization_95pct_day"]) > n(&young, &["milestones", "reepithelialization_95pct_day"]));
    assert!(n(&chronic, &["summary", "final_cytokines"]) > n(&young, &["summary", "final_cytokines"]));
    if chronic["milestones"]["reepithelialization_95pct_day"].is_null() {
        assert_eq!(chronic["milestones"]["healed"], json!(false));
    } else {
        assert!(n(&chronic, &["milestones", "reepithelialization_95pct_day"]) > n(&young, &["milestones", "reepithelialization_95pct_day"]) * 1.4);
    }
    assert!(n(&fibrotic, &["milestones", "scar_fibrosis_index"]) > n(&young, &["milestones", "scar_fibrosis_index"]));
    assert!(n(&fibrotic, &["summary", "final_ecm_integrity"]) > n(&young, &["summary", "final_ecm_integrity"]));
}

#[test]
fn inv12_census_sender_milo_benchmarks_both_sexes() {
    let (h, m) = (homeo(), mol());
    let male = h.compute_turnover_census("male_ref", 1.0, None, m.blood_life_days, Some(&m)).unwrap();
    let female = h.compute_turnover_census("female_ref", 1.0, None, m.blood_life_days, Some(&m)).unwrap();
    let (mt, ft) = (&male["totals"], &female["totals"]);
    assert!((2.8e11..=4.2e11).contains(&n(mt, &["cells_per_day"])));
    assert!((60.0..=100.0).contains(&n(mt, &["biomass_g_per_day"])));
    assert!((0.80..=0.95).contains(&n(mt, &["blood_cell_count_share"])));
    assert!(n(mt, &["blood_plus_gut_mass_share"]) > 0.80);
    assert!(n(ft, &["cells_per_day"]) < n(mt, &["cells_per_day"]));
    assert!(n(ft, &["biomass_g_per_day"]) < n(mt, &["biomass_g_per_day"]));
    assert!(n(ft, &["biomass_g_per_day"]) > 50.0);
    assert_eq!(male["coupling"]["blood_erythropoiesis_coupled"], json!(true));
}

#[test]
fn inv13_census_gene_coupling() {
    let (h, m) = (homeo(), mol());
    let c = |g: Option<&Genes>| h.compute_turnover_census("male_ref", 30.0, g, m.blood_life_days, Some(&m)).unwrap();
    let base = c(None);
    let mut v = Genes::new();
    v.insert("VHL".into(), 0.05);
    let vhl = c(Some(&v));
    let mut t = Genes::new();
    t.insert("TP53".into(), 0.1);
    let tp53 = c(Some(&t));
    assert!(n(&tp53, &["totals", "cells_per_day"]) > n(&base, &["totals", "cells_per_day"]));
    assert_eq!(vhl["coupling"]["coupled_gene_bridge"], json!(true));
    assert!(n(&vhl, &["totals", "cells_per_day"]) > n(&base, &["totals", "cells_per_day"]));
}

#[test]
fn inv14_api_functions_serialise_to_json() {
    let (h, m) = (homeo(), mol());
    let cat = h.catalog().unwrap();
    let subs: Vec<&str> = cat["subjects"].as_array().unwrap().iter().map(|x| x.as_str().unwrap()).collect();
    assert!(subs.contains(&"male_ref") && subs.contains(&"female_ref"));
    for (action, payload) in [
        ("turnover", json!({"subject": "female_ref", "days": 7})),
        ("epidermis", json!({"days": 30, "barrier_loss": 0.5})),
        ("appendages", json!({"days": 120, "region": "fingernail", "age_years": 45})),
        ("wound", json!({"wound_mm": 5.0, "age_years": 30.0, "inflammation_factor": 1.0})),
    ] {
        let out = h.dispatch(action, &payload, m.blood_life_days, Some(&m)).unwrap();
        assert!(serde_json::to_string(&out).unwrap().len() > 100);
    }
}

#[test]
fn inv15_invalid_input_guards() {
    let (h, m) = (homeo(), mol());
    for (action, payload) in [
        ("turnover", json!({"subject": "alien_ref"})),
        ("epidermis", json!({"days": -5})),
        ("epidermis", json!({"barrier_loss": 1.5})),
        ("appendages", json!({"region": "antlers"})),
        ("wound", json!({"wound_mm": -1.0})),
        ("wound", json!({"age_years": 5.0})),
        ("unknown_action", json!({})),
    ] {
        assert!(h.dispatch(action, &payload, m.blood_life_days, Some(&m)).is_err(), "{action} {payload}");
    }
}

#[test]
fn compute_is_far_under_the_budget() {
    let (h, m) = (homeo(), mol());
    let t = std::time::Instant::now();
    let mut k = 0;
    for _ in 0..5 {
        for (a, p) in [
            ("turnover", json!({"subject": "male_ref", "days": 30})),
            ("epidermis", json!({"days": 60, "barrier_loss": 0.5})),
            ("appendages", json!({"days": 180, "region": "scalp"})),
            ("appendages", json!({"days": 180, "region": "all"})),
            ("wound", json!({"wound_mm": 5, "days": 60})),
        ] {
            h.dispatch(a, &p, m.blood_life_days, Some(&m)).unwrap();
            k += 1;
        }
    }
    let per = t.elapsed().as_secs_f64() * 1e3 / k as f64;
    println!("PERF homeostasis: {per:.3} ms per request over {k} requests (native)");
    assert!(per < 5.0, "{per} ms");
}
