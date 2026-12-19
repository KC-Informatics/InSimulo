//! End-to-end comparisons on public reference inputs. No target response is fitted.
use crate::{living_body::step_json, research::ResearchEngine};
use serde_json::{json, Value};

fn engine() -> ResearchEngine {
    ResearchEngine::from_json(
        include_str!("../../../../data/routes/research/research_graph.json"),
        include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
    ).unwrap()
}
fn snap(x: &Value) -> &Value { &x["conservation_bus"]["snapshot"] }
fn mass(x: &Value) -> f64 {
    let a = &snap(x)["stocks"];
    a["albumin_plasma_g"].as_f64().unwrap() + a["albumin_isf_delta_g"].as_f64().unwrap_or(0.)
}

#[test]
fn albumin_course_replay() {
    let eng = engine();
    let mut failed = Vec::new();
    let mut largest = 0_f64;
    for subject in ["female_ref", "male_ref"] {
        for (arm, mut q) in [
            ("rest", json!({})),
            ("drink", json!({"systemic_homeostasis_t2":{"heat_loss":{"enabled":true,
                "history":[{"start_min":0,"duration_min":60,"drink_ml":1000}]}}})),
            ("renal", json!({"conservation_bus":{"maintenance_intake":"adaptive","cardiorenal":{"lisinopril":0.78}}})),
            ("loss",json!({"trauma":{"haemorrhage":{"whole_blood_loss_ml":500,"bleed_duration_min":10}}})),
            ("donor",json!({"trauma":{"haemorrhage":{"whole_blood_loss_ml":795,"bleed_duration_min":75}}})),
            ("liver",json!({"conservation_bus":{"maintenance_intake":"adaptive","liver_coag_brain":{"fibrosis_frac":0.5}}})),
            ("archived",json!({"trauma":{"penetrating":{"site":"carotid_artery","depth_mm":40,"length_mm":30,"elapsed_minutes":25}}})),
        ] {
            if arm == "archived" && subject != "female_ref" {continue;}
            if arm != "archived" && q["conservation_bus"].is_null() {
                q["conservation_bus"] = json!({"maintenance_intake":"adaptive"});
            }
            q["subject"] = json!(subject);
            q["emit_checkpoint"] = json!(true);
            let mut run = |time:f64, prev:&Value| {
                q["elapsed_seconds"] = json!(time);
                q["checkpoint"] = prev["life_checkpoint"].clone();
                step_json(&eng, &q.to_string()).unwrap()
            };
            let start = step_json(&eng, &json!({"subject":subject,"elapsed_seconds":0,
                "conservation_bus":{"maintenance_intake":"adaptive"}}).to_string()).unwrap();
            let cut = run(427.5,&Value::Null);
            let zero = run(0.,&cut);
            let tail = run(86400.-427.5,&zero);
            let direct = run(86400.-427.5,&cut);
            let day = run(86400.,&Value::Null);
            let match_end = snap(&tail) == snap(&day) && snap(&direct) == snap(&day);
            println!("REPLAY {subject} {arm} anchor={}=>{} match={match_end} delta_g={:.12e}",
                cut["life_checkpoint"]["stage1"]["anchor"]["elapsed_us"],
                zero["life_checkpoint"]["stage1"]["anchor"]["elapsed_us"],mass(&tail)-mass(&day));
            if !match_end { failed.push((subject, arm)); }
            let left = |x: &Value| x["life_checkpoint"]["stage1"]["anchor"]["elapsed_us"].as_u64();
            assert_eq!(left(&zero), left(&cut));
            assert_eq!(snap(&zero)["stocks"],snap(&cut)["stocks"]);
            assert_eq!(zero["conservation_bus"]["urine_ml"], 0.);
            assert_eq!(zero["conservation_bus"]["audit"]["boundary"]["albumin_g"], 0.);
            if matches!(arm, "rest" | "drink" | "renal") {
                assert_eq!(mass(&day), mass(&start));
                assert!(snap(&day)["stocks"]["albumin_isf_delta_g"].is_null());
            }
            if matches!(arm, "loss" | "donor" | "archived") {
                let stop = match arm { "loss" => 600., "donor" => 4500., _ => 1800. };
                let early = run(stop, &Value::Null);
                let retained = (mass(&early)-mass(&start))*2_f64.powf(-(86400.-stop)/(19.*86400.));
                assert!((retained - (mass(&day)-mass(&start))).abs()<1e-9);
                assert!(snap(&day)["stocks"]["albumin_isf_delta_g"].as_f64().unwrap()<0.);
            }
            if arm == "liver" {
                let long = run(19.*86400., &Value::Null);
                let a = &snap(&start)["stocks"];
                let tissue = 43.*crate::lymphatics::ISF_PLASMA_PROTEIN_RATIO
                    *a["interstitial_volume_l"].as_f64().unwrap();
                let k = std::f64::consts::LN_2 / 456.;
                let rate = 1./12.;
                let fraction = 1.-(rate*0.5-k*(-456_f64*rate).exp())/(rate-k);
                let expected = 0.5*(mass(&start)+tissue)*fraction;
                println!("TURNOVER {subject} expected={expected} actual={}",mass(&start)-mass(&long));
                // Continuous reserve vs five-minute midpoint kinetics.
                assert!((mass(&start)-mass(&long)-expected).abs()<1e-5);
            }
            for (p,x) in [(&cut,&zero),(&zero,&tail),(&start,&cut),(&start,&day)] {
                let b = &x["conservation_bus"]["audit"];
                let residual=mass(x)-mass(p)-b["boundary"]["albumin_g"].as_f64().unwrap();
                largest = largest.max(residual.abs());
                assert!(residual.abs()<1e-9, "{subject} {arm} {residual}");
            }
            for h in [0.5, 4., 24., 48.] {
                let out = run(h*3600.,&Value::Null);
                let v = &snap(&out)["derived"];
                let x = &snap(&out)["stocks"];
                println!("PANEL {subject} {arm} {h} {} {} {} {} {} {} {} {} {}",
                    x["plasma_volume_l"],x["interstitial_volume_l"],x["albumin_plasma_g"],
                    x["albumin_isf_delta_g"].as_f64().unwrap_or(0.),v["plasma_albumin_g_dl"],
                    v["map_mmhg"],v["co_l_min"],v["gfr_ml_min"],mass(&out)-mass(&start));
            }
        }
    }
    println!("MAX_ALBUMIN_CLOSURE_G {largest:e}");
    assert!(failed.is_empty(),"{failed:?}");
}
