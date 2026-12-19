//! Build 121 raw streaming output controls. The clock run is diagnostic only.
use crate::{living_body::step_string, research::ResearchEngine, sha256::sha256_hex};
use serde_json::{json, Value};

fn engine() -> ResearchEngine {
    let mut eng = ResearchEngine::from_json(
        include_str!("../../../../../../data/routes/research/research_graph.json"),
        include_str!("../../../../../../data/routes/research/signatures_and_drugs.json"),
    ).unwrap();
    eng.load_ode_bridges(include_str!("../../../../../../data/routes/research/ode_bridges.json")).unwrap();
    eng
}

// Same pre-stringified requests and order as tools/bench_full_living_body.mjs.
const BENCH: [&str; 8] = [
    r#"{"subject":"male_ref","horizon_days":365}"#,
    r#"{"subject":"female_ref","horizon_days":730,"exposures":{"smoking_pack_years":30,"active_smoker":true}}"#,
    r#"{"subject":"male_ref","horizon_days":730,"mi_events":[{"day":10,"territory":"lad_anterior","occlusion_fraction":1,"reperfusion_delay_hours":6}],"drugs":[{"id":"lisinopril"}]}"#,
    r#"{"subject":"female_ref","horizon_days":1825,"exposures":{"alcohol_drinks_day":8,"masld_metabolic_load":0.8},"drugs":[{"id":"sorafenib"}]}"#,
    r#"{"subject":"male_ref","horizon_days":1825,"exposures":{"chronic_hypertension_mmhg":190,"chronic_hyperglycemia_mmol_l":15},"drugs":[{"id":"sotalol"}]}"#,
    r#"{"subject":"female_ref","horizon_days":7,"systemic_clinical":{"t1d_insulin_deficiency":1,"thermal_burn_tbsa_pct":45,"rhabdomyolysis_severity":0.8,"menstrual_cycle_day":21},"acute_clinical":{"viral_pneumonia_severity":0.8,"fio2_fraction":0.6}}"#,
    r#"{"subject":"male_ref","horizon_days":365,"signature":"cancer_gbm","drugs":[{"id":"temozolomide"}]}"#,
    r#"{"subject":"female_ref","horizon_days":3650,"neuro":{"preset":"alzheimers","apoe4_copies":2},"drugs":[{"id":"lecanemab"}]}"#,
];

// Standalone optimization oracle, pinned to the baseline CPU and its
// libm. Run explicitly with --include-ignored before integrating other
// model changes. The archived WASM bytes have a separate target oracle.
#[test]
#[ignore = "Build 121 x86_64 Linux native output on the isolated speed branch"]
fn speed_raw_parity() {
    let eng = engine();
    let mut hashes = Vec::new();
    let mut observe = |tag: &str, raw: &str| {
        let out = step_string(&eng, raw).unwrap_or_else(|e| panic!("{tag} {e}"));
        let digest = sha256_hex(out.as_bytes());
        println!("CHECK122 {tag} {} {digest}", out.len());
        hashes.push(digest);
        serde_json::from_str::<Value>(&out).unwrap()
    };
    for (i, raw) in BENCH.iter().enumerate() {
        observe(&format!("S{i}"), raw);
    }
    for subject in ["female_ref", "male_ref"] {
        for (name, body, seconds) in [
            ("donor", json!({"trauma":{"haemorrhage":{"whole_blood_loss_ml":795,"bleed_duration_min":75}}}), 86400.),
            ("water", json!({"systemic_homeostasis_t2":{"heat_loss":{"enabled":true,
                "history":[{"start_min":0,"duration_min":60,"drink_ml":1000}]}}}), 14400.),
            ("ions", json!({"conservation_bus":{"cardiorenal":{"furosemide":0.5,"amiloride":0.25}}}), 21600.),
            ("dka", json!({"conservation_bus":{"metabolism":{"insulin_deficiency":0.95}}}), 21600.),
            ("exercise", json!({"systemic_homeostasis_t2":{"heat_loss":{"enabled":true,
                "history":[{"start_min":0,"duration_min":10,"mechanical_power_w":125.}]}}}), 1200.),
            ("drug", json!({"drugs":[{"id":"lisinopril"}]}), 864000.),
        ] {
            let mut run = |stage: &str, t: f64, prev: &Value| {
                let mut v = body.clone();
                if v["conservation_bus"].is_null() {
                    v["conservation_bus"] = json!({"maintenance_intake":"adaptive"});
                }
                v["subject"] = json!(subject);
                v["elapsed_seconds"] = json!(t);
                v["emit_checkpoint"] = json!(true);
                v["checkpoint"] = prev["life_checkpoint"].clone();
                observe(&format!("{subject}/{name}/{stage}"), &v.to_string())
            };
            let start = run("cut", 427.5, &Value::Null);
            assert!(start["life_checkpoint"].is_object());
            let zero = run("zero", 0., &start);
            run("tail", seconds - 427.5, &zero);
            run("direct", seconds - 427.5, &start);
            run("whole", seconds, &Value::Null);
        }
    }
    let aggregate = sha256_hex(hashes.concat().as_bytes());
    println!("ALL122 {aggregate}");
    let expected = [
        "b9a699370c5a3a41225a8de8aba932b0b03ca2f10c18e1884049706a408b5910",
        "54416357952a5d6d360e600c136e78002df87a722b87341d29f706fef1d08c55",
        "33314c7739e2d339c1d5dc9ad7f2785bee7a72f85c77c776d5a4bd88ea48c5fb",
        "0223cbc64eefaceff1a58e8722af7a5c6710b54dfe18d475a74326228faf1eaf",
        "fd80259c2c4367a9c84d8153b36af4b7f8d1a5a47ff9967c36b571e9f37d893b",
        "14499d883399ed12b7b3481f784cf5a331354992d9fb7f1178cfcf09c5fba6d1",
        "68caa529c5e183782465499d3f666d6f81d50f89cd57a4f528a5fdb6bbf5d12e",
        "c27412254db4d4c4bee04c636e94c22fae050bf7d40bf344c888bee4601fddae",
    ];
    for (i, expected) in expected.iter().enumerate() {
        assert_eq!(hashes[i], *expected, "S{i}");
    }
    assert_eq!(hashes.len(), 68);
    assert_eq!(aggregate, "f1c3f3cb1ec865f759004142aced9a1430201a1cfafa0dd8f861e44eb1618149");
}

#[test]
fn direct_and_materialized_benchmark_bytes_agree() {
    let eng = engine();
    for (i, request) in BENCH.iter().enumerate() {
        let raw = step_string(&eng, request).unwrap();
        let value = crate::living_body::step_json(&eng, request).unwrap().to_string();
        assert_eq!(sha256_hex(raw.as_bytes()), sha256_hex(value.as_bytes()), "S{i}");
    }
}

#[test]
#[ignore = "diagnostic timing only"]
fn speed_timing() {
    use std::time::Instant;
    let eng = engine();
    for p in BENCH { step_string(&eng, p).unwrap(); }
    for block in 0..2 {
        let mut times = [0u128; 8];
        for _ in 0..10 {
            for (i, p) in BENCH.iter().enumerate() {
                let start = Instant::now();
                drop(std::hint::black_box(step_string(&eng, p).unwrap()));
                times[i] += start.elapsed().as_nanos();
            }
        }
        println!("TIME122 {block} {times:?}");
    }
}
