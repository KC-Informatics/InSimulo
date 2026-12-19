//! Benchmark and Rust-vs-Python cross-validation runner for `body_core::gen::drugflow`.
//!
//! Usage:
//!   cargo run --release -p body-core --example drug_check -- --bench
//!   cargo run --release -p body-core --example drug_check -- --xval > rust_drug_xval.json

use body_core::gen::drugflow::{prepare_drug_tile, solve_drug_at_time, DrugParams};
use body_core::gen::microflow::{
    build_network_box, solve_flow, BackgroundField, MicroParams, NetworkSpec,
};
use serde_json::{json, Value};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn load_jsons() -> (Value, Value) {
    let base = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..");
    let mc: Value = serde_json::from_str(
        &fs::read_to_string(base.join("data/routes/tissue/microcirc.json")).expect("microcirc.json"),
    )
    .expect("parse microcirc.json");
    let dt: Value = serde_json::from_str(
        &fs::read_to_string(base.join("data/routes/pk/drug_transport.json"))
            .expect("drug_transport.json"),
    )
    .expect("parse drug_transport.json");
    (mc, dt)
}

fn run_bench() {
    let (mc, dt) = load_jsons();
    let mp = MicroParams::from_microcirc_json(&mc, "kidney_cortex", "male_ref").unwrap();
    let dp = DrugParams::from_json(&dt, "metformin", "kidney_cortex", "male_ref", false).unwrap();
    let field = BackgroundField::linear_kidney(&mp, 3.5e-4);
    let spec = NetworkSpec::kidney_cortex();
    // ~550 segments, 2,000 cells
    let g = build_network_box(&spec, [0.0, 0.0, 0.0], [2.24e-4, 1.92e-4, 1.92e-4], &field);
    let flows = solve_flow(&g, &mp);

    let mut pts = Vec::with_capacity(2000);
    for ix in 0..20 {
        for iy in 0..10 {
            for iz in 0..10 {
                pts.push([
                    1.0e-5 + (ix as f64) * (2.04e-4 / 19.0),
                    1.0e-5 + (iy as f64) * (1.72e-4 / 9.0),
                    1.0e-5 + (iz as f64) * (1.72e-4 / 9.0),
                ]);
            }
        }
    }

    // Warmup
    let _ = solve_drug_at_time(&g, &flows, &pts, &mp, &dp, 900.0);

    let iters = 25;
    let t0 = Instant::now();
    let mut checksum = 0.0;
    for _ in 0..iters {
        let st = solve_drug_at_time(&g, &flows, &pts, &mp, &dp, 900.0);
        checksum += st.cell_c_tissue[0] + st.seg_c_plasma[0];
    }
    let ms_oneshot = t0.elapsed().as_secs_f64() * 1e3 / (iters as f64);

    let cache = prepare_drug_tile(&g, &flows, &pts, &mp, &dp);
    let iters_fast = 200;
    let t1 = Instant::now();
    for k in 0..iters_fast {
        let t_s = 60.0 + (k as f64) * 30.0;
        let st = cache.eval_at_time(&dp, t_s);
        checksum += st.cell_c_tissue[0];
    }
    let ms_cached_ss = t1.elapsed().as_secs_f64() * 1e3 / (iters_fast as f64);

    let t2 = Instant::now();
    for k in 0..iters_fast {
        let t_s = 1.0 + (k as f64) * 0.2; // early transient sweep
        let st = cache.eval_at_time(&dp, t_s);
        checksum += st.seg_c_plasma[0];
    }
    let ms_cached_transient = t2.elapsed().as_secs_f64() * 1e3 / (iters_fast as f64);

    println!(
        "{}",
        json!({
            "n_nodes": g.nodes.len(),
            "n_segs": g.segs.len(),
            "n_cells": pts.len(),
            "oneshot_ms": ms_oneshot,
            "cached_steady_frame_ms": ms_cached_ss,
            "cached_transient_frame_ms": ms_cached_transient,
            "checksum": checksum
        })
    );
}

fn run_xval() {
    let (mc, dt) = load_jsons();
    let mut out = serde_json::Map::new();

    let cases = [
        ("prop_liver_male", "propranolol", "liver_sinusoids", "male_ref", false, [0.0, 0.0, 0.0], [4.32e-4, 2.88e-4, 1.08e-4]),
        ("prop_liver_female", "propranolol", "liver_sinusoids", "female_ref", false, [0.0, 0.0, 0.0], [4.32e-4, 2.88e-4, 1.08e-4]),
        ("prop_liver_ivive_male", "propranolol", "liver_sinusoids", "male_ref", true, [0.0, 0.0, 0.0], [4.32e-4, 2.88e-4, 1.08e-4]),
        ("metf_kidney_male", "metformin", "kidney_cortex", "male_ref", false, [0.0, 0.0, 0.0], [3.50e-4, 1.60e-4, 1.60e-4]),
        ("metf_kidney_female", "metformin", "kidney_cortex", "female_ref", false, [0.0, 0.0, 0.0], [3.50e-4, 1.60e-4, 1.60e-4]),
        ("metf_liver_male", "metformin", "liver_sinusoids", "male_ref", false, [0.0, 0.0, 0.0], [4.32e-4, 2.88e-4, 1.08e-4]),
        ("iohex_kidney_female", "iohexol", "kidney_cortex", "female_ref", false, [0.0, 0.0, 0.0], [3.50e-4, 1.60e-4, 1.60e-4]),
    ];

    for (key, comp, organ, subj, use_ivive, lo, hi) in cases {
        let mp = MicroParams::from_microcirc_json(&mc, organ, subj).unwrap();
        let dp = DrugParams::from_json(&dt, comp, organ, subj, use_ivive).unwrap();
        let field = if organ == "liver_sinusoids" {
            BackgroundField::hex_lobule_liver(&mp, 8.66e-4, 4.0e-5, 3.0e-5, 4.5e-5, [0.0, 0.0, 1.0])
        } else {
            BackgroundField::linear_kidney(&mp, 3.5e-4)
        };
        let spec = if organ == "liver_sinusoids" {
            NetworkSpec::liver_sinusoids()
        } else {
            NetworkSpec::kidney_cortex()
        };
        let g = build_network_box(&spec, lo, hi, &field);
        let flows = solve_flow(&g, &mp);

        let mut pts = Vec::new();
        for ix in 0..5 {
            for iy in 0..4 {
                let x = lo[0] + (hi[0] - lo[0]) * (0.1 + 0.8 * (ix as f64) / 4.0);
                let y = lo[1] + (hi[1] - lo[1]) * (0.1 + 0.8 * (iy as f64) / 3.0);
                let z = 0.5 * (lo[2] + hi[2]);
                pts.push([x, y, z]);
            }
        }

        let cache = prepare_drug_tile(&g, &flows, &pts, &mp, &dp);
        let mut times = serde_json::Map::new();
        for &t_s in &[15.0, 300.0, 1800.0, 7200.0] {
            let st = cache.eval_at_time(&dp, t_s);
            times.insert(
                format!("{t_s:.0}"),
                json!({
                    "inlet_c_plasma": st.inlet_c_plasma,
                    "bed_extraction": st.bed_extraction,
                    "organ_extraction": st.organ_extraction,
                    "seg_c_plasma": st.seg_c_plasma,
                    "seg_c_blood": st.seg_c_blood,
                    "cell_c_tissue": st.cell_c_tissue,
                }),
            );
        }

        out.insert(
            key.into(),
            json!({
                "compound": comp,
                "organ": organ,
                "subject": subj,
                "use_ivive": use_ivive,
                "lo": lo,
                "hi": hi,
                "n_nodes": g.nodes.len(),
                "n_segs": g.segs.len(),
                "pts": pts,
                "times": times,
            }),
        );
    }

    println!("{}", Value::Object(out));
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.iter().any(|a| a == "--xval") {
        run_xval();
    } else {
        run_bench();
    }
}
