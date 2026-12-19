//! Native comparisons at the public host boundary. No external data required.
use crate::{living_body::step_json, research::ResearchEngine};
use serde_json::{json, Value};

fn engine() -> ResearchEngine {
    ResearchEngine::from_json(
        include_str!("../../../../data/routes/research/research_graph.json"),
        include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
    ).unwrap()
}

fn read(x: &Value, k: &str) -> f64 {
    x[k].as_f64().unwrap_or_else(|| panic!("missing {k}"))
}

fn observe(x: &Value, arm: &str, seconds: f64) {
    let b = &x["conservation_bus"];
    let s = &b["snapshot"]["stocks"];
    let v = &b["snapshot"]["derived"];
    let z = &b["renal"];
    let o = &x["physical_exchange"]["flow_basis"]["committed"]["renal_oxygen"];
    let rpf = 1000. * read(z,"renal_blood_flow_l_min") * (1. - read(v,"hematocrit_frac"));
    let g = read(z,"gfr_ml_min");
    let ff = read(z,"filtration_fraction");
    assert!((g - ff*rpf).abs() < 1e-10);
    assert!((g - read(z,"kf_glom_ml_min_mmhg")*read(z,"net_filtration_mmhg").max(0.)).abs()<1e-9);
    let audit = &b["audit"];
    for k in ["max_volume_balance_residual","max_mass_balance_residual","max_ion_balance_residual"] {
        assert!(read(audit,k)<1e-12);
    }
    let c = read(v, "plasma_albumin_g_dl");
    if ff > 0. {
        assert!(super::oncotic(c, 2. * ff) <= read(z,"glomerular_pressure_mmhg") - read(z,"bowman_pressure_mmhg") + 1e-12);
    }
    let inventory = read(s, "albumin_plasma_g") + s["albumin_isf_delta_g"].as_f64().unwrap_or(0.);
    if arm != "water240" {
        let subject = serde_json::from_value(x["subject"].clone()).unwrap();
        let start = super::CompartmentState::reference(subject).albumin_plasma_g;
        assert!((inventory - start - read(&audit["boundary"],"albumin_g")).abs() < 1e-12);
    }
    let supply = 1000. * read(z,"renal_blood_flow_l_min")
        * crate::gen::oxygen::blood_o2_content(read(s,"pao2_mmhg"),read(v,"hematocrit_frac"));
    let row = json!({
        "bus_o2":supply, "serum_na":v["serum_na_mmol_l"],
        "subject":x["subject"], "arm":arm, "s":seconds, "gfr":g, "rpf":rpf, "ff":ff,
        "map":v["map_mmhg"], "co":v["co_l_min"], "rbf":z["renal_blood_flow_l_min"],
        "hct":v["hematocrit_frac"], "pao2":s["pao2_mmhg"], "o2":o["delivery_ml_min"],
        "pv":s["plasma_volume_l"], "albumin":s["albumin_plasma_g"],
        "isf":-s["albumin_isf_delta_g"].as_f64().unwrap_or(0.),
        "alb_dl":v["plasma_albumin_g_dl"],"kf":z["kf_glom_ml_min_mmhg"],
        "pgc":z["glomerular_pressure_mmhg"],"pb":z["bowman_pressure_mmhg"],
        "pi":z["oncotic_pressure_mmhg"],"nfp":z["net_filtration_mmhg"],
        "urine_rate":z["urine_flow_ml_min"],"urine":b["urine_ml"],
        "Na":x["renal_interval"]["sodium_mmol"], "K":x["renal_interval"]["potassium_mmol"],
        "Cl":x["renal_interval"]["chloride_mmol"],"boundary":audit["boundary"]["albumin_g"]
    });
    println!("R121 {row}");
}

#[test]
fn archived_shock_renal_endpoints() {
    let eng=engine();
    for subject in ["female_ref","male_ref"] {
        let run = |seconds: f64, cp: &Value| {
            let q=json!({"subject":subject,"elapsed_seconds":seconds,"checkpoint":cp,"emit_checkpoint":true,
                "trauma":{"penetrating":{"site":"carotid_artery","depth_mm":40,"length_mm":30,"elapsed_minutes":25}}});
            step_json(&eng,&q.to_string()).unwrap()
        };
        for seconds in [1800.,14400.,86400.,172800.] {
            let x=run(seconds,&Value::Null);
            observe(&x,"archive",seconds);
            if seconds == 172800. {
                // Cut during recovery, when the work constraint is active.
                let cut = run(86400. + 127.5, &Value::Null);
                let zero = run(0., &cut["life_checkpoint"]);
                assert_eq!(zero["conservation_bus"]["urine_ml"], 0.);
                assert_eq!(cut["conservation_bus"]["snapshot"]["stocks"],
                    zero["conservation_bus"]["snapshot"]["stocks"]);
                for prev in [&cut, &zero] {
                    let end = run(86400. - 127.5, &prev["life_checkpoint"]);
                    assert_eq!(x["conservation_bus"]["snapshot"], end["conservation_bus"]["snapshot"]);
                    assert_eq!(x["conservation_bus"]["renal"], end["conservation_bus"]["renal"]);
                }
            }
        }
    }
}

#[test]
fn shared_renal_water_controls() {
    let eng = engine();
    for subject in ["female_ref","male_ref"] {
        let go = |seconds: f64, request: &Value, cp: &Value| {
            let mut q=request.clone();
            q["subject"]=json!(subject);
            q["elapsed_seconds"]=json!(seconds);
            q["emit_checkpoint"]=json!(true);
            q["report_renal_interval"]=json!(true);
            q["checkpoint"]=cp.clone();
            step_json(&eng,&q.to_string()).unwrap()
        };
        let active=json!({"conservation_bus":{"maintenance_intake":"adaptive"}});
        let drink = |duration: u32, ml:f64, salt:f64| {
            let mut q=active.clone();
            q["systemic_homeostasis_t2"]=json!({"heat_loss":{"enabled":true,
                "history":[{"start_min":0,"duration_min":duration,"drink_ml":ml,"drink_na_mmol_l":salt}]}});
            q
        };
        // Time windows and host entry from tools/live_scorecard/studies.mjs.
        let mut small=drink(15,500.,0.);
        small["conservation_bus"]=json!({"metabolism":{"insulin_deficiency":1e-9}});
        let mut slow=drink(1,62.5,0.);
        slow["systemic_homeostasis_t2"]["heat_loss"]["history"]=json!((0..16)
            .map(|i|json!({"start_min":15*i,"duration_min":1,"drink_ml":62.5})).collect::<Vec<_>>());
        for (label,mut body,windows) in [
            ("water500",small,vec![7200,14400]),
            ("water60",drink(60,1000.,0.),vec![3600,7200,10800,14400]),
            ("water240",slow,vec![3600,7200,14400,21600]),
        ] {
            body["daily_life"]=json!({"enabled":true,"schedule":[{"minute":0,"state":"sitting"}]});
            let mut prior=Value::Null;
            let mut time=0;
            for t in windows {
                let x=if label=="water240" && time!=0 {
                    go((t-time) as f64,&json!({}),&prior)
                } else { go(t as f64,&body,&Value::Null) };
                observe(&x,label,t as f64);
                prior=x["life_checkpoint"].clone();
                time=t;
            }
        }
        let ckd=|ml:f64| {
            let mut q=drink(10,ml,0.);
            q["systemic_homeostasis_t2"]["heat_loss"]["elapsed_min"]=json!(10);
            q["excretion"]=json!({"elapsed_min":10,"renal_v2":{"active":true,
                "indexed_gfr":{"ml_min_per_1_73m2":25,"bsa_m2":1.73}}});
            q
        };
        for (arm,body,t) in [
            ("rest",active.clone(),86400.),
            ("saline",drink(10,1000.,154.),7200.),
            ("ckd0",ckd(0.),259200.),
            ("ckd1",ckd(1.),259200.),
            ("loss",json!({"conservation_bus":active["conservation_bus"],
                "trauma":{"haemorrhage":{"whole_blood_loss_ml":500,"bleed_duration_min":10}}}),86400.),
            ("donor",json!({"conservation_bus":active["conservation_bus"],
                "trauma":{"haemorrhage":{"whole_blood_loss_ml":795,"bleed_duration_min":75}}}),86400.),
        ] {
            let x=go(t,&body,&Value::Null);
            observe(&x,arm,t);
            if arm=="saline" {
                assert!(x["life_checkpoint"]["stage1"]["current"]["oral_limit_ml"].is_null());
            }
            if arm=="ckd1" {
                let cut=go(901.25,&body,&Value::Null);
                let zero=go(0.,&body,&cut["life_checkpoint"]);
                let tail=go(t-901.25,&body,&zero["life_checkpoint"]);
                assert_eq!(zero["conservation_bus"]["urine_ml"],0.);
                assert_eq!(x["conservation_bus"]["snapshot"],tail["conservation_bus"]["snapshot"]);
            }
        }
    }
}

#[test]
fn shared_renal_salt_controls() {
    let eng=engine();
    for subject in ["female_ref","male_ref"] {
        for (a,b,days,off) in [(100,100,7,""),(30,250,7,""),(100,275,5,""),(203,65,30,""),(200,10,7,""),
            (30,250,7,"anp_gain"), (30,250,7,"ncc_escape_gain"), (30,250,7,"tissue_binding_gain"), (30,250,7,"pressure_gain")] {
            let mut q=json!({"subject":subject,"horizon_days":0,"excretion":{"elapsed_min":1440,
                "renal_v2":{"dietary_sodium":{"baseline_mmol_day":a,"intake_mmol_day":b,"days":days}}}});
            if !off.is_empty() { q["excretion"]["renal_v2"]["dietary_sodium"][off]=json!(0); }
            let x=step_json(&eng,&q.to_string()).unwrap();
            let r=&x["excretion"]["urinary"]["renal_v2"]["dietary_sodium"];
            let d=r["days"].as_array().unwrap();
            assert_eq!(d.len(),days as usize);
            for day in d {
                assert!(read(day,"balance_error_mmol").abs()<1e-12);
                assert!((read(day,"water_delta_l")*140.-read(day,"mobile_delta_mmol")).abs()<1e-10);
            }
            println!("SALT {subject} {off} {a} {b} {days} {} {}",r["max_abs_balance_error_mmol"],d.last().unwrap()["retained_mmol"]);
        }
    }
}


#[test]
fn separate_pressure_cell_and_oxygen_limits() {
    use super::*;
    for subject in [Subject::FemaleRef, Subject::MaleRef] {
        let s = ConservationBusState::reference(subject).snapshot(0).unwrap();
        let mut v = s.derived;
        let mut x = s.stocks;
        let run = |v: &Intensives, x: &CompartmentState| filter(v, x, subject, 1., 1., 1.).0;
        let normal = run(&v, &x);
        assert!((normal.gfr - GFR0).abs() < 1e-9);
        let support = supported_gfr(subject, &v, &x, normal.rbf);
        assert!(support > normal.gfr);
        assert_eq!(supported_gfr(subject, &v, &x, normal.rbf / 2.), support / 2.);
        let mut high_load = v;
        high_load.serum_na_mmol_l *= 2.;
        assert_eq!(supported_gfr(subject, &high_load, &x, normal.rbf), support / 2.);
        v.hematocrit_frac *= 0.25;
        let dilute = run(&v, &x);
        assert_eq!(normal.pgc, dilute.pgc);
        assert_eq!(normal.rbf, dilute.rbf);
        assert!(dilute.gfr < normal.gfr);
        x.pao2_mmhg = 0.;
        let anoxic = run(&v, &x);
        assert_eq!(anoxic.gfr, 0.);
        assert_eq!(anoxic.rbf, normal.rbf);
        x.pao2_mmhg = s.stocks.pao2_mmhg;
        assert_eq!(run(&v, &x).gfr, dilute.gfr);
        v.map_mmhg = v.cvp_mmhg;
        assert_eq!(run(&v, &x).gfr, 0.);
    }
    let head = oncotic(4.3, 0.5);
    assert_eq!(equilibrium_bound(4.3, head, 0.2), 0.2);
    assert!((equilibrium_bound(4.3, head, 0.9) - 0.25).abs() < 1e-14);
}

#[test]
fn oral_withdrawal_replays_across_dilution_and_recovery() {
    let eng = engine();
    for subject in ["female_ref", "male_ref"] {
        let run = |seconds: f64, checkpoint: &Value| {
            let mut q = json!({
                "subject":subject, "elapsed_seconds":seconds, "emit_checkpoint":true,
                "checkpoint":checkpoint
            });
            if checkpoint.is_null() {
                q["daily_life"] = json!({"enabled":true,"schedule":[{"minute":0,"state":"sitting"}]});
                q["conservation_bus"] = json!({"maintenance_intake":"adaptive"});
                q["systemic_homeostasis_t2"] = json!({"heat_loss":{"enabled":true,"history":[
                    {"start_min":0,"duration_min":60,"drink_ml":1000}
                ]}});
            }
            step_json(&eng, &q.to_string())
        };
        let whole = run(14400., &Value::Null).unwrap();
        let first = run(3600., &Value::Null).unwrap();
        let second = run(7200., &Value::Null).unwrap();
        // First accepted delivery carries no withdrawal from the future.
        // Legacy saves with a water allowance but no memory remain readable.
        let onset = run(300., &Value::Null).unwrap();
        let start = &onset["life_checkpoint"]["stage1"]["current"];
        assert!(start["oral_limit_ml"].is_string() && start.get("oral_withdrawal").is_none());
        let read_start = run(0., &onset["life_checkpoint"]).unwrap();
        assert_eq!(read_start["life_checkpoint"]["stage1"]["current"], *start);
        let urine = |x: &Value| read(&x["conservation_bus"], "urine_ml");
        assert!(urine(&second) - urine(&first) > urine(&first));
        for cut in [3301.25, 7201.5] {
            let part = run(cut, &Value::Null).unwrap();
            let cp = &part["life_checkpoint"];
            let current = &cp["stage1"]["current"];
            let active = current["oral_withdrawal"].as_str().unwrap().parse::<f64>().unwrap();
            assert!(active > 0. && active <= 1.);
            let zero = run(0., cp).unwrap();
            assert_eq!(zero["life_checkpoint"]["stage1"]["current"], *current);
            assert_eq!(urine(&zero), 0.);
            let tail = run(14400. - cut, &zero["life_checkpoint"]).unwrap();
            assert_eq!(whole["life_checkpoint"]["stage1"]["current"],
                       tail["life_checkpoint"]["stage1"]["current"]);
            assert!((urine(&part) + urine(&tail) - urine(&whole)).abs() < 1e-9);
            for bad in ["-0.01","1.01","NaN","Infinity"] {
                let mut edited = cp.clone();
                edited["stage1"]["current"]["oral_withdrawal"] = json!(bad);
                assert!(run(0., &edited).unwrap_err().contains("oral withdrawal"));
            }
        }
    }
}

#[test]
fn oral_protocol_preload_and_collection_balance() {
    // Rodriguez-Sanchez & Galloway 2023, Supplementary Appendix 1.
    // Preserve the separate uniform-ingestion scorecard protocol.
    let eng = engine();
    for subject in ["female_ref", "male_ref"] {
        for (name, preload, portions, mode) in [
            ("uniform", false, false, "adaptive"),
            ("portions", false, true, "adaptive"),
            ("supplement", true, true, "adaptive"),
            ("supplement_dry", true, true, "no_water_or_salts"),
        ] {
            let start = if preload { 90 } else { 0 };
            let drink = |t: i32, dt: i32, ml: i32| {
                json!({"start_min":t,"duration_min":dt,"drink_ml":ml})
            };
            let mut history = vec![];
            if preload { history.push(drink(0, 1, 500)); }
            if portions {
                for n in 0..4 { history.push(drink(start + 15*n, 1, 250)); }
            } else {
                history.push(drink(start, 60, 1000));
            }
            let mut prior = [0.; 3];
            let mut collection = None;
            for minute in [0, 60, 120, 180, 240] {
                if minute == 0 && !preload { continue; }
                let q = json!({"subject":subject,"elapsed_seconds":60*(start + minute),
                    "conservation_bus":{"maintenance_intake":mode},
                    "daily_life":{"enabled":true,"schedule":[{"minute":0,"state":"sitting"}]},
                    "systemic_homeostasis_t2":{"heat_loss":{"enabled":true,"history":history}},
                    "report_renal_interval":true});
                let r = step_json(&eng, &q.to_string()).unwrap();
                let b = &r["conservation_bus"];
                let s = &b["snapshot"]["stocks"];
                let v = &b["snapshot"]["derived"];
                let tbw = read(s,"plasma_volume_l") + read(s,"interstitial_volume_l")
                    + read(s,"intracellular_volume_l") + read(s,"extravascular_lung_water_l");
                let transfer = &b["thermal_transfer"];
                let urine = read(b,"urine_ml");
                let absorbed = read(transfer,"water_ml");
                let other = read(transfer,"other_net_water_ml");
                let base = super::CompartmentState::reference(serde_json::from_value(json!(subject)).unwrap());
                let excess = tbw - (base.ecf_l() + base.intracellular_volume_l);
                let balance = excess - read(&b["audit"]["boundary"], "water_l");
                assert!(balance.abs() < 1e-12);
                assert!((other - read(&r["renal_interval"],"maintenance_water_ml")).abs() < 1e-9);
                let ingested = (if preload { 500. } else { 0. }) + if minute > 0 { 1000. } else { 0. };
                assert!(absorbed <= ingested + 1e-9 && absorbed >= prior[0]);
                assert!(urine >= prior[1]);
                if minute == 60 { collection = Some(urine); }
                let row = json!({"subject":subject,"arm":name,"min":minute,
                    "gut_ml":ingested-absorbed,"retained_ml":1000.*excess,"absorbed_ml":absorbed-prior[0],
                    "maintenance_ml":other-prior[2],"urine_ml":urine-prior[1],
                    "post_void_ml":collection.map(|at| urine-at),"balance_l":balance,
                    "na":v["serum_na_mmol_l"],"osm":v["plasma_osmolality_mosm_kg"]});
                println!("WINDOW126 {row}");
                prior = [absorbed, urine, other];
            }
        }
    }
}

#[test]
fn oral_v6_small_drink_cannot_suppress_three_days_of_background() {
    let eng = engine();
    for subject in ["female_ref", "male_ref"] {
        let run = |ml: f64| {
            let q = json!({
                "subject":subject, "elapsed_seconds":259200., "emit_checkpoint":true,
                "report_renal_interval":true,
                "conservation_bus":{"maintenance_intake":"adaptive"},
                "systemic_homeostasis_t2":{"heat_loss":{"enabled":true,"elapsed_min":10,
                    "history":[{"start_min":0,"duration_min":10,"drink_ml":ml,"drink_na_mmol_l":0.}]}},
                "excretion":{"elapsed_min":10,"renal_v2":{"active":true,
                    "indexed_gfr":{"ml_min_per_1_73m2":25,"bsa_m2":1.73}}}
            });
            step_json(&eng, &q.to_string()).unwrap()
        };
        let a = run(0.);
        let b = run(1.);
        let du = read(&b["conservation_bus"], "urine_ml") - read(&a["conservation_bus"], "urine_ml");
        let dm = read(&b["renal_interval"], "maintenance_water_ml")
            - read(&a["renal_interval"], "maintenance_water_ml");
        println!("W2CKD {subject} du={du} dm={dm}");
        assert!(du >= 0. && dm.abs() <= 1.);
    }
}
