//! CLI harness for cross-validating `body_core::gen::microflow` against the Python reference
//! (`sim/micro/microflow_ref.py`) and benchmarking native release performance.

use body_core::gen::microflow::{
    build_network_box, hill_so2, hypoxic_fraction, solve_flow_with_pressures, solve_oxygen, tissue_po2,
    BackgroundField, MicroParams, NetworkSpec,
};
use serde_json::{json, Value};
use std::time::Instant;

fn run_case(organ: &str, subject: &str, p: &MicroParams, spec: &NetworkSpec, lo: [f64; 3], hi: [f64; 3], field: &BackgroundField, pts: &[[f64; 3]]) -> Value {
    let g = build_network_box(spec, lo, hi, field);
    let (pres, flows) = solve_flow_with_pressures(&g, p);
    let ox = solve_oxygen(&g, &flows, pts, p);

    let segs_json: Vec<Value> = g
        .segs
        .iter()
        .enumerate()
        .map(|(i, s)| {
            json!({
                "a": s.a,
                "b": s.b,
                "len": s.len,
                "r": s.r,
                "q": flows[i].q_m3_s,
                "v_rbc": flows[i].v_rbc_m_s,
                "hd": flows[i].hd,
                "po2_mid": ox.seg_po2_mid[i],
                "so2_out": ox.seg_so2_out[i],
            })
        })
        .collect();

    json!({
        "organ": organ,
        "subject": subject,
        "n_nodes": g.nodes.len(),
        "n_segs": g.segs.len(),
        "nodes": g.nodes,
        "pressures_pa": pres,
        "node_po2": ox.node_po2,
        "segs": segs_json,
        "pts": pts,
        "tissue_po2": ox.tissue_po2,
        "hypoxic_frac_10mmHg": hypoxic_fraction(&ox.tissue_po2, p.hypoxia_threshold_mmhg),
        "hypoxic_frac_5mmHg": hypoxic_fraction(&ox.tissue_po2, 5.0),
    })
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mode = args.get(1).map(|s| s.as_str()).unwrap_or("bench");

    if mode == "bench" {
        // Benchmark ~550 segments and 2,000 cells for both kidney and liver (phase sep on & off)
        for &(label, phase_sep) in &[("phase_sep_on", true), ("phase_sep_off", false)] {
            let mut p = MicroParams::kidney_male();
            p.phase_separation = phase_sep;
            let spec = NetworkSpec::kidney_cortex();
            let field = BackgroundField::linear_kidney(&p, 3.5e-4);
            let g = build_network_box(&spec, [0.0, 0.0, 0.0], [2.0e-4, 2.0e-4, 1.6e-4], &field);
            let mut pts = Vec::with_capacity(2000);
            for ix in 0..16 {
                for iy in 0..16 {
                    for iz in 0..8 {
                        if pts.len() < 2000 {
                            pts.push([1.0e-5 + ix as f64 * 1.1e-5, 1.0e-5 + iy as f64 * 1.1e-5, 1.0e-5 + iz as f64 * 1.8e-5]);
                        }
                    }
                }
            }
            // Warmup
            let (_, fl0) = solve_flow_with_pressures(&g, &p);
            let _ = tissue_po2(&g, &fl0, &pts, &p);
            let reps = 20;
            let t0 = Instant::now();
            let mut fl = Vec::new();
            for _ in 0..reps {
                fl = solve_flow_with_pressures(&g, &p).1;
            }
            let t1 = Instant::now();
            for _ in 0..reps {
                let _ = tissue_po2(&g, &fl, &[], &p);
            }
            let t1b = Instant::now();
            let mut po2 = Vec::new();
            for _ in 0..reps {
                po2 = tissue_po2(&g, &fl, &pts, &p);
            }
            let t2 = Instant::now();
            let flow_ms = (t1 - t0).as_secs_f64() * 1e3 / (reps as f64);
            let adv_ms = (t1b - t1).as_secs_f64() * 1e3 / (reps as f64);
            let o2_ms = (t2 - t1b).as_secs_f64() * 1e3 / (reps as f64);
            let mean_po2 = po2.iter().sum::<f64>() / (po2.len() as f64);
            println!(
                "{}",
                json!({
                    "mode": label,
                    "nodes": g.nodes.len(),
                    "segs": g.segs.len(),
                    "cells": pts.len(),
                    "solve_flow_ms": flow_ms,
                    "o2_advect_ms": adv_ms,
                    "cell_eval_ms": (o2_ms - adv_ms).max(0.0),
                    "tissue_po2_ms": o2_ms,
                    "total_ms": flow_ms + o2_ms,
                    "mean_po2_mmHg": mean_po2,
                })
            );
        }
        return;
    }

    if mode == "xval" {
        // Cross-validation box for Rust vs Python (exact same NetworkSpec, box, and cell grid)
        let mut pts_k = Vec::new();
        for ix in 0..6 {
            for iy in 0..5 {
                for iz in 0..4 {
                    pts_k.push([2.0e-5 + ix as f64 * 3.0e-5, 2.0e-5 + iy as f64 * 3.0e-5, 2.0e-5 + iz as f64 * 3.0e-5]);
                }
            }
        }
        let mut pts_l = Vec::new();
        for ix in 0..8 {
            for iy in 0..6 {
                for iz in 0..2 {
                    pts_l.push([5.0e-5 + ix as f64 * 5.0e-5, 2.0e-5 + iy as f64 * 4.5e-5, 3.0e-5 + iz as f64 * 6.0e-5]);
                }
            }
        }
        let pm_k = MicroParams::kidney_male();
        let pf_k = MicroParams::kidney_female();
        let sk = NetworkSpec::kidney_cortex();
        let pm_l = MicroParams::liver_male();
        let pf_l = MicroParams::liver_female();
        let sl = NetworkSpec::liver_sinusoids();

        let out = json!({
            "kidney_male": run_case("kidney_cortex", "male_ref", &pm_k, &sk, [0.0, 0.0, 0.0], [2.0e-4, 1.6e-4, 1.6e-4], &BackgroundField::linear_kidney(&pm_k, 3.5e-4), &pts_k),
            "kidney_female": run_case("kidney_cortex", "female_ref", &pf_k, &sk, [0.0, 0.0, 0.0], [2.0e-4, 1.6e-4, 1.6e-4], &BackgroundField::linear_kidney(&pf_k, 3.5e-4), &pts_k),
            "liver_male": run_case("liver_sinusoids", "male_ref", &pm_l, &sl, [0.0, 0.0, 0.0], [4.6e-4, 3.0e-4, 1.2e-4], &BackgroundField::hex_lobule_liver(&pm_l, 8.66e-4, 4.0e-5, 3.0e-5, 4.5e-5, [0.0, 0.0, 1.0]), &pts_l),
            "liver_female": run_case("liver_sinusoids", "female_ref", &pf_l, &sl, [0.0, 0.0, 0.0], [4.6e-4, 3.0e-4, 1.2e-4], &BackgroundField::hex_lobule_liver(&pf_l, 8.66e-4, 4.0e-5, 3.0e-5, 4.5e-5, [0.0, 0.0, 1.0]), &pts_l),
            "hill_check": { "so2_at_26_8": hill_so2(26.8, 26.8, 2.7), "so2_at_95": hill_so2(95.0, 26.8, 2.7) },
        });
        println!("{}", out);
    }
}
