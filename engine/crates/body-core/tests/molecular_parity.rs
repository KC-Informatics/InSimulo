//! Parity of the pure-Rust Molecular Sandbox against the Python/SciPy reference.
//! `molecular_golden.json` is written by `tools/gen_molecular_golden.py` (the Python output of the same inputs);
//! the three static routes are the ones the browser fetches.
use body_core::molecular::{pyround, fmt_g, Env, Molecular, TumourSpec};
use serde_json::Value;
use std::path::PathBuf;

fn repo() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../..")
}
fn read(p: &str) -> String {
    std::fs::read_to_string(repo().join(p)).unwrap_or_else(|e| panic!("{p}: {e}"))
}
fn engine() -> Molecular {
    Molecular::from_json(
        &read("data/routes/molecular/human1_core.json"),
        &read("data/routes/molecular/gene_bridge.json"),
        &read("data/routes/molecular/cascades_static.json"),
    )
    .expect("load molecular statics")
}
fn golden() -> Value {
    serde_json::from_str(&std::fs::read_to_string(PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/molecular_golden.json")).unwrap()).unwrap()
}

#[derive(Default)]
struct Stat {
    max_abs: f64,
    max_rel: f64,
    worst: String,
    numbers: usize,
    fails: Vec<String>,
}

/// Recursive structural compare. `tol` is the allowed absolute difference of a number (relative part `rel`).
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
            let r = d / b.abs().max(1e-12);
            if d > st.max_abs {
                st.max_abs = d;
                st.worst = format!("{path}: rust {a} python {b}");
            }
            if r > st.max_rel && d > 0.0 {
                st.max_rel = r;
            }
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

fn report(name: &str, st: &Stat) {
    println!("PARITY {name}: {} numbers, max |diff| {:e}, max rel {:e}, worst: {}", st.numbers, st.max_abs, st.max_rel, st.worst);
    assert!(st.fails.is_empty(), "{name}: {} mismatches, first: {:?}", st.fails.len(), &st.fails[..st.fails.len().min(8)]);
}

#[test]
fn python_number_formatting() {
    assert_eq!(pyround(2.675, 2), 2.67); // Python rounds the exact binary value, not the decimal text
    assert_eq!(pyround(0.5, 0), 0.0);
    assert_eq!(pyround(1.0000004, 6), 1.0);
    assert_eq!(fmt_g(0.02), "0.02");
    assert_eq!(fmt_g(1.0), "1");
    assert_eq!(fmt_g(2.0), "2");
    assert_eq!(fmt_g(0.123456789), "0.123457");
    assert_eq!(fmt_g(1.5), "1.5");
}

#[test]
fn pyround_fast_path_equals_exact_decimal_rounding() {
    // the fast path must agree with the exact (format-based) result on ties, near-ties, negatives and tiny values
    let mut x = 0.123456789_f64;
    let mut n = 0;
    for i in 0..400_000u64 {
        x = (x * 9301.0 + 49297.0 + i as f64 * 1e-3) % 233280.0 / 233280.0;
        for (v, nd) in [(x * 40.0 - 20.0, 2usize), (x * 3.0, 4), (-x * 1e-3, 6), (x * 1e5, 1), (x * 0.5, 3), ((i % 2000) as f64 / 8.0 + 0.0005, 3), ((i % 1000) as f64 + 0.5, 0), (-(i as f64) * 0.005, 2)] {
            let exact: f64 = format!("{:.*}", nd, v).parse().unwrap();
            let fast = pyround(v, nd);
            assert_eq!(fast.to_bits(), exact.to_bits(), "pyround({v}, {nd}): {fast} vs {exact}");
            n += 1;
        }
    }
    println!("PYROUND fast path == exact formatting on {n} values");
}

#[test]
fn catalog_matches_python() {
    let m = engine();
    let g = golden();
    let mut st = Stat::default();
    cmp(&m.catalog(), &g["catalog"], "catalog", 0.0, 0.0, &mut st);
    report("catalog", &st);
    let n = g["catalog"]["genes"].as_object().unwrap().len();
    assert!(n >= 700, "catalog has {n} genes");
}

#[test]
fn metabolism_core_matches_python() {
    let m = engine();
    let g = golden();
    let mut st = Stat::default();
    for (i, c) in g["metabolism"].as_array().unwrap().iter().enumerate() {
        let i_ = &c["in"];
        let mut env = Env { tissue: i_["tissue"].as_str().unwrap().into(), ..Env::default() };
        if let Some(x) = i_["po2_mmhg"].as_f64() { env.po2_mmhg = x; }
        if let Some(x) = i_["glucose_mM"].as_f64() { env.glucose_mm = x; }
        if let Some(x) = i_["insulin_rel"].as_f64() { env.insulin_rel = x; }
        if let Some(x) = i_["glutamine_mM"].as_f64() { env.glutamine_mm = x; }
        if let Some(x) = i_["fatty_acid_mM"].as_f64() { env.fatty_acid_mm = x; }
        if let Some(b) = i_["tumour_mode"].as_bool() { env.tumour_mode = b; }
        if let Some(d) = i_["drugs_uM"].as_object() { env.drugs_um = d.iter().map(|(k, v)| (k.clone(), v.as_f64().unwrap())).collect(); }
        if let Some(d) = i_["gene_multipliers"].as_object() { env.gene_multipliers = d.iter().map(|(k, v)| (k.clone(), v.as_f64().unwrap())).collect(); }
        let out = m.solve_metabolism(&env).unwrap().to_value();
        cmp(&out, &c["out"], &format!("metabolism[{i}]"), 1e-9, 0.0, &mut st);
    }
    report("metabolism core (11 environments x 100 reactions)", &st);
}

#[test]
fn signed_propagation_matches_python() {
    let m = engine();
    let g = golden();
    let mut st = Stat::default();
    for (i, c) in g["propagate"].as_array().unwrap().iter().enumerate() {
        let gm: Vec<(String, f64)> = c["in"].as_object().unwrap().iter().map(|(k, v)| (k.clone(), v.as_f64().unwrap())).collect();
        cmp(&m.propagate(&gm).to_value(), &c["out"], &format!("propagate[{i}]"), 1e-9, 0.0, &mut st);
    }
    report("signed gene propagation", &st);
}

fn run_perturb(m: &Molecular, c: &Value) -> Value {
    m.perturb(&c["in"]).unwrap_or_else(|e| panic!("{}: {e}", c["in"]))
}

#[test]
fn perturb_on_the_slider_grid_matches_python_exactly() {
    let m = engine();
    let g = golden();
    let mut st = Stat::default();
    for (i, c) in g["perturb"].as_array().unwrap().iter().enumerate() {
        cmp(&run_perturb(&m, c), &c["out"], &format!("perturb[{i}] {}", c["in"]), 1e-9, 0.0, &mut st);
    }
    report("perturb (VHL KO, CYP3A4 KD, SLC2A4 KD, SGLT2 KD, ... both bodies)", &st);
}

#[test]
fn named_cases_have_the_expected_science() {
    // The cases the brief names, checked by value as well as by parity.
    let m = engine();
    let p = |subject: &str, organ: &str, gene: &str, fold: f64| {
        m.perturb(&serde_json::json!({"subject": subject, "organ": organ, "gene": gene, "fold": fold})).unwrap()
    };
    for s in ["female_ref", "male_ref"] {
        let vhl = p(s, "kidney", "VHL", 0.0);
        assert_eq!(vhl["cascade"]["kind"], "marrow");
        let (b, c) = (&vhl["cascade"]["baseline"], &vhl["cascade"]["changed"]);
        assert!(c["hb_end_g_dL"].as_f64().unwrap() > b["hb_end_g_dL"].as_f64().unwrap(), "VHL KO raises haemoglobin ({s})");
        assert!(c["epo_peak_mU_mL"].as_f64().unwrap() > b["epo_peak_mU_mL"].as_f64().unwrap());
        assert!(vhl["local"]["changed"]["warburg_index"].as_f64().unwrap() > vhl["local"]["baseline"]["warburg_index"].as_f64().unwrap());
        let cyp = p(s, "liver", "CYP3A4", 0.1);
        let (b, c) = (&cyp["cascade"]["baseline"], &cyp["cascade"]["changed"]);
        assert!(c["auc_inf_mg_h_L"].as_f64().unwrap() > b["auc_inf_mg_h_L"].as_f64().unwrap(), "CYP3A4 KD raises exposure ({s})");
        assert!(c["cl_hepatic_mL_min"].as_f64().unwrap() < b["cl_hepatic_mL_min"].as_f64().unwrap());
        let glut = p(s, "skeletal muscle", "SLC2A4", 0.1);
        assert!(glut["cascade"]["changed"]["glucose_peak_mM"].as_f64().unwrap() > glut["cascade"]["baseline"]["glucose_peak_mM"].as_f64().unwrap());
        let sglt = p(s, "kidney", "SLC5A2", 0.1);
        assert!(sglt["cascade"]["changed"]["glucose_excretion_mmol_min"].as_f64().unwrap() > sglt["cascade"]["baseline"]["glucose_excretion_mmol_min"].as_f64().unwrap());
    }
    // the slider's two endpoints are served exactly, not approximately
    let at0 = p("male_ref", "liver", "CYP3A4", 0.0);
    assert!(at0["cascade"]["changed"]["auc_inf_mg_h_L"].is_null(), "zero clearance leaves exposure unavailable");
}

#[test]
fn tumour_matches_python_for_every_organ_drug_genotype_and_body() {
    let m = engine();
    let g = golden();
    let mut st = Stat::default();
    let cases = g["tme"].as_array().unwrap();
    assert_eq!(cases.len(), 3 * 4 * 2 * 2);
    for (i, c) in cases.iter().enumerate() {
        let out = m.tme(&c["in"]).unwrap_or_else(|e| panic!("{}: {e}", c["in"]));
        cmp(&out, &c["out"], &format!("tme[{i}] {}", c["in"]), 1e-9, 0.0, &mut st);
    }
    report("3D tumour (48 cases: liver/kidney/lung x 4 drugs x 2 genotypes x 2 bodies)", &st);
}

#[test]
fn full_tumour_output_matches_python() {
    let m = engine();
    let g = golden();
    let mut st = Stat::default();
    for (i, c) in g["tumour_full"].as_array().unwrap().iter().enumerate() {
        let i_ = &c["in"];
        let spec = TumourSpec {
            host_organ: i_["organ"].as_str().unwrap().into(),
            subject: i_["subject"].as_str().unwrap().into(),
            genotype: i_["genotype"].as_object().unwrap().iter().map(|(k, v)| (k.clone(), v.as_f64().unwrap())).collect(),
            plasma_drug_um: i_["drugs"].as_object().unwrap().iter().map(|(k, v)| (k.clone(), v.as_f64().unwrap())).collect(),
            ..TumourSpec::default()
        };
        let out = m.simulate_tumour(&spec).unwrap();
        cmp(&out, &c["out"], &format!("tumour_full[{i}]"), 1e-9, 0.0, &mut st);
    }
    report("full tumour output incl. every shell's metabolism", &st);
}

#[test]
fn off_grid_slider_values_interpolate_close_to_the_ode() {
    // Off-grid folds are not on the baked 0.05 grid: they are interpolated. Compared with the real ODE bridge the error
    // is measured relative to the size of the field (or of the knock-down effect, whichever is larger) plus the
    // 1.5e-4 rounding quantum of the 4-decimal fields.
    let m = engine();
    let g = golden();
    let mut worst: Vec<(String, f64)> = vec![];
    for c in g["perturb_offgrid"].as_array().unwrap() {
        let out = run_perturb(&m, c);
        let (a, b) = (&out["cascade"]["changed"], &c["out"]["cascade"]["changed"]);
        for (k, bv) in b.as_object().unwrap() {
            let base = c["out"]["cascade"]["baseline"][k].as_f64();
            match (a[k].as_f64(), bv.as_f64()) {
                (Some(av), Some(bv)) => {
                    let scale = bv.abs().max(base.map_or(0.0, |w| (w - bv).abs()));
                    let err = ((av - bv).abs() - 1.5e-4).max(0.0) / scale.max(1e-9);
                    worst.push((format!("{} {} {} fold {}", c["in"]["gene"], c["in"]["subject"], k, c["in"]["fold"]), err));
                }
                (None, None) => {}
                (x, y) => panic!("{} {k}: availability differs: rust {x:?} python {y:?}", c["in"]),
            }
        }
    }
    worst.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap());
    println!("PARITY off-grid interpolation ({} fields): worst relative error {:.3e}; top: {:?}", worst.len(), worst[0].1, &worst[..worst.len().min(4)]);
    assert!(worst[0].1 < 0.01, "interpolation error too large: {:?}", &worst[..3]);
}

#[test]
fn bad_requests_are_rejected_like_the_python_api() {
    let m = engine();
    let bad = |v: Value, msg: &str| assert_eq!(m.perturb(&v).unwrap_err(), msg, "{v}");
    bad(serde_json::json!([1]), "Expected a JSON object");
    bad(serde_json::json!({"subject": "female_ref"}), "Expected subject, organ, gene, fold");
    bad(serde_json::json!({"subject": "x", "organ": "liver", "gene": "VHL", "fold": 1}), "Unknown subject");
    bad(serde_json::json!({"subject": "female_ref", "organ": "spleen", "gene": "VHL", "fold": 1}), "Unknown organ");
    bad(serde_json::json!({"subject": "female_ref", "organ": "liver", "gene": "NOPE", "fold": 1}), "Unknown gene");
    bad(serde_json::json!({"subject": "female_ref", "organ": "liver", "gene": "VHL", "fold": 3.1}), "Fold must be a number from 0 to 3");
    bad(serde_json::json!({"subject": "female_ref", "organ": "liver", "gene": "VHL", "fold": "1"}), "Fold must be a number from 0 to 3");
    bad(serde_json::json!({"subject": "female_ref", "organ": "liver", "gene": "VHL", "fold": true}), "Fold must be a number from 0 to 3");
    let t = |v: Value| m.tme(&v).unwrap_err();
    assert_eq!(t(serde_json::json!({"subject": "female_ref", "organ": "brain", "genotype": "VHL", "drug": "5-FU"})), "Unknown organ");
    assert_eq!(t(serde_json::json!({"subject": "female_ref", "organ": "lung", "genotype": "x", "drug": "5-FU"})), "Unknown genotype");
    assert_eq!(t(serde_json::json!({"subject": "female_ref", "organ": "lung", "genotype": "VHL", "drug": "x"})), "Unknown drug");
}

#[test]
fn fold_slider_compute_is_far_under_the_budget() {
    let m = engine();
    let t = std::time::Instant::now();
    let mut n = 0;
    for i in 0..61 {
        let f = i as f64 * 0.05;
        for gene in ["VHL", "CYP3A4", "SLC2A4", "SLC5A2", "AQP2"] {
            let organ = if gene == "VHL" || gene == "SLC5A2" || gene == "AQP2" { "kidney" } else if gene == "CYP3A4" { "liver" } else { "skeletal muscle" };
            m.perturb(&serde_json::json!({"subject": "male_ref", "organ": organ, "gene": gene, "fold": f})).unwrap();
            n += 1;
        }
    }
    let per = t.elapsed().as_secs_f64() * 1e3 / n as f64;
    println!("PERF perturb: {per:.3} ms per request over {n} requests (native, includes the 100-reaction solve)");
    assert!(per < 5.0, "{per} ms");
    let t = std::time::Instant::now();
    m.tme(&serde_json::json!({"subject": "male_ref", "organ": "kidney", "genotype": "VHL", "drug": "doxorubicin"})).unwrap();
    println!("PERF tme: {:.3} ms", t.elapsed().as_secs_f64() * 1e3);
}
