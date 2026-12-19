//! Optional integration tests for the proposed active-solver adapters.
use crate::{living_body::step_json, research::ResearchEngine};
use serde_json::{json, Value};
fn engine() -> ResearchEngine {
    let g = include_str!("../../../../../data/routes/research/research_graph.json");
    let c = include_str!("../../../../../data/routes/research/signatures_and_drugs.json");
    ResearchEngine::from_json(g, c).unwrap()
}
fn close(x: f64, y: f64) {
    assert!((x - y).abs() < 1e-12, "{x} vs {y}")
}
fn case(id: &str, sepsis: f64, t: f64, packed: f64, crystal: f64) -> Value {
    json!({"subject":id,"elapsed_seconds":60.*t,"emit_checkpoint":true,
        "acute_clinical":{"bacterial_sepsis_inoculum":sepsis},
        "trauma":{"haemorrhage":{"whole_blood_loss_ml":1500.,"bleed_duration_min":30.,
        "packed_rbc_ml":packed,"crystalloid_ml":crystal,"resuscitation_start_min":30.,"infusion_duration_min":30.}}})
}
fn check(r: &Value, red0: f64) {
    let snap = &r["conservation_bus"]["snapshot"];
    let s = &snap["stocks"];
    let q = &r["trauma_biomechanics"]["haemorrhage"];
    let get = |k: &str| q[k].as_f64().unwrap();
    let red = s["rbc_volume_l"].as_f64().unwrap();
    let plasma = s["plasma_volume_l"].as_f64().unwrap();
    let h = red / (red + plasma);
    let p = &r["closed_loop_physiology"];
    // Use the full precision septic lung stock. Rounding the already
    // displayed PaO2 a second time changes the expected last O2 digit.
    let pao2 = if r["conservation_bus"]["lung_active"] == true {
        s["pao2_mmhg"].as_f64().unwrap()
    } else {
        p["pao2_mmhg"].as_f64().unwrap()
    };
    let oxygen = crate::gen::oxygen::blood_o2_content(pao2, h);
    assert!((100. * oxygen - p["arterial_o2_content_ml_dl"].as_f64().unwrap()).abs() < 0.000501);
    let viscosity = 1.2 * (1. + 2.15 * h / (1. - 0.85 * h));
    assert!((viscosity - p["blood_viscosity_mpa_s"].as_f64().unwrap()).abs() < 0.000501);
    close(red - red0, (get("rbc_in_ml") - get("rbc_lost_ml")) / 1000.);
    close(
        red / (plasma + red),
        snap["derived"]["hematocrit_frac"].as_f64().unwrap(),
    );
    assert!(
        (r["closed_loop_physiology"]["hct_fraction"]
            .as_f64()
            .unwrap()
            - red / (plasma + red))
            .abs()
            < 0.000051
    );
    assert!(
        (r["cardiovascular"]["blood_volume_ml"].as_f64().unwrap() - 1000. * (red + plasma)).abs()
            < 1e-8
    );
    for key in [
        "max_ion_balance_residual",
        "max_volume_balance_residual",
        "max_mass_balance_residual",
    ] {
        close(r["conservation_bus"]["audit"][key].as_f64().unwrap(), 0.);
    }
}
#[test]
fn explicit_haemorrhage_live() {
    let eng = engine();
    let run = |v: &Value| step_json(&eng, &v.to_string()).unwrap();
    for id in ["female_ref", "male_ref"] {
        for sepsis in [0., 0.9] {
            let a = run(&case(id, sepsis, 0., 0., 0.));
            let red0 = a["conservation_bus"]["snapshot"]["stocks"]["rbc_volume_l"]
                .as_f64()
                .unwrap();
            for (packed, crystal) in [(0., 0.), (1500., 0.), (0., 1500.)] {
                let direct = run(&case(id, sepsis, 60., packed, crystal));
                let b = &direct["conservation_bus"];
                println!("direct {id} sepsis={sepsis} p={packed} c={crystal} blood={} red={} Hct={} RBC boundary={} water={}",
        direct["cardiovascular"]["blood_volume_ml"],b["snapshot"]["stocks"]["rbc_volume_l"],direct["closed_loop_physiology"]["hct_fraction"],
        b["audit"]["boundary"]["rbc_l"],b["audit"]["boundary"]["water_l"]);
                check(&direct, red0);
                let mut previous = Value::Null;
                let mut last = 0.;
                let mut old_red = red0;
                let water = |sample: &Value| {
                    let s = &sample["conservation_bus"]["snapshot"]["stocks"];
                    [
                        "plasma_volume_l",
                        "interstitial_volume_l",
                        "intracellular_volume_l",
                        "extravascular_lung_water_l",
                    ]
                    .map(|k| s[k].as_f64().unwrap())
                };
                let mut old_water = water(&a);
                for t in [
                    0., 4.125, 12.345678, 18.38, 29.75, 30., 37.0625, 48.48, 60., 60.,
                ] {
                    let mut x = case(id, sepsis, t - last, packed, crystal);
                    if !previous.is_null() {
                        x["checkpoint"] = previous["life_checkpoint"].clone();
                    }
                    let r = run(&x);
                    close(
                        r["trauma_biomechanics"]["haemorrhage"]["elapsed_minutes"]
                            .as_f64()
                            .unwrap(),
                        t,
                    );
                    check(&r, red0);
                    let bus = &r["conservation_bus"];
                    let red = bus["snapshot"]["stocks"]["rbc_volume_l"].as_f64().unwrap();
                    close(
                        red - old_red,
                        bus["audit"]["boundary"]["rbc_l"].as_f64().unwrap(),
                    );
                    let now_water = water(&r);
                    let delta = now_water
                        .iter()
                        .zip(old_water)
                        .map(|(a, b)| a - b)
                        .sum::<f64>();
                    close(delta, bus["audit"]["boundary"]["water_l"].as_f64().unwrap());
                    old_water = now_water;
                    if t == last {
                        for v in bus["audit"]["boundary"].as_object().unwrap().values() {
                            close(v.as_f64().unwrap(), 0.);
                        }
                    }
                    if t == 60. {
                        assert_eq!(
                            bus["snapshot"], b["snapshot"],
                            "{id} sepsis={sepsis}, {packed} {crystal}"
                        );
                    }
                    old_red = red;
                    last = t;
                    previous = r;
                }
            }
        }
    }
}

#[test]
fn explicit_haemorrhage_conflicts() {
    let eng = engine();
    for id in ["female_ref", "male_ref"] {
        for sepsis in [0., 0.9] {
            let start = case(id, sepsis, 0., 1500., 0.);
            for other in [
                json!({"cardiovascular":{"venous_recruitment_ml":-60.}}),
                json!({"conservation_bus":{"liver_coag_brain":{"gi_bleed_l_h":0.45},"gi_bleed_duration_h":1.}}),
                json!({"systemic_homeostasis_t2":{"heat_loss":{"enabled":false,"whole_blood_loss_ml":450.,"bleed_duration_min":60.}}}),
                json!({"systemic_homeostasis_t2":{"heat_loss":{"enabled":true,"isotonic_volume_loss_ml":400.}}}),
                json!({"conservation_bus":{"probe":true}}),
            ] {
                let mut x = start.clone();
                x.as_object_mut()
                    .unwrap()
                    .extend(other.as_object().unwrap().clone());
                assert!(step_json(&eng, &x.to_string()).is_err());
            }
            let mut ahead = start.clone();
            ahead["trauma"]["haemorrhage"]["elapsed_minutes"] = json!(60.);
            assert!(step_json(&eng, &ahead.to_string()).is_err());
            let prior = step_json(&eng, &case(id, sepsis, 30., 1500., 0.).to_string()).unwrap();
            let mut resume = start.clone();
            resume["checkpoint"] = prior["life_checkpoint"].clone();
            resume["trauma"]["haemorrhage"]["whole_blood_loss_ml"] = json!(500.);
            assert!(step_json(&eng, &resume.to_string()).is_err());
            resume.as_object_mut().unwrap().remove("trauma");
            let r = step_json(&eng, &resume.to_string()).unwrap();
            assert_eq!(
                r["conservation_bus"]["snapshot"],
                prior["conservation_bus"]["snapshot"]
            );
            let inactive = case(id, sepsis, 60., 0., 0.);
            let mut off = inactive.clone();
            off["trauma"]["haemorrhage"]["whole_blood_loss_ml"] = json!(0.);
            let mut absent = off.clone();
            absent.as_object_mut().unwrap().remove("trauma");
            let run = |x: &Value| step_json(&eng, &x.to_string()).unwrap();
            let a = run(&off);
            let b = run(&absent);
            assert_eq!(a["conservation_bus"], b["conservation_bus"]);
            assert_eq!(a["cardiovascular"], b["cardiovascular"]);
        }
    }
}

#[test]
fn pending_course_does_not_activate_circulation() {
    let eng = engine();
    let run = |v: &Value| step_json(&eng, &v.to_string()).unwrap();
    for id in ["female_ref", "male_ref"] {
        for sepsis in [0., 0.9] {
            let mut base = json!({"subject":id, "bmi":42., "emit_checkpoint":true,
                "acute_clinical":{"bacterial_sepsis_inoculum":sepsis},
                "elapsed_seconds":1042.5});
            if sepsis == 0. {
                base["drugs"] = json!([{"id":"digoxin"}]);
            }
            let prelude = run(&base);
            let mut start = base.clone();
            start["checkpoint"] = prelude["life_checkpoint"].clone();
            start["trauma"] = json!({"haemorrhage":{
                "whole_blood_loss_ml":0., "bleed_duration_min":30.,
                "crystalloid_ml":100., "packed_rbc_ml":50.,
                "resuscitation_start_min":120.125, "infusion_duration_min":30.
            }});
            let mut control = start.clone();
            control.as_object_mut().unwrap().remove("trauma");
            let edge = 7207.5;
            for t in [0., 1234.125, edge] {
                control["elapsed_seconds"] = json!(t);
                start["elapsed_seconds"] = json!(t);
                let a = run(&control);
                let b = run(&start);
                for key in ["cardiovascular", "closed_loop_physiology", "physical_exchange",
                    "drug_pk_pd", "conservation_bus"] {
                    assert!(a[key] == b[key], "{id} sepsis={sepsis} {t}s {key}");
                }
                assert!(a["life_checkpoint"]["stage1"] == b["life_checkpoint"]["stage1"]);
                assert_eq!(b["life_checkpoint"]["pending_haemorrhage"]["origin_us"], 1_042_500_000);
            }

            // The original prescription, not the latest save, owns the clock.
            start["elapsed_seconds"] = json!(edge + 900.);
            let direct = run(&start);
            start["elapsed_seconds"] = json!(0.);
            let mut split = run(&start);
            let mut last = 0.;
            for t in [101.125, edge - 1e-6, edge, edge, edge + 1e-6, edge + 900.] {
                let mut resume = base.clone();
                resume["checkpoint"] = split["life_checkpoint"].clone();
                resume["elapsed_seconds"] = json!(t - last);
                split = run(&resume);
                let cp = &split["life_checkpoint"];
                assert_eq!(cp["pending_haemorrhage"].is_object(), t <= edge);
                assert_eq!(cp["stage1"]["haemorrhage"].is_object(), t > edge);
                last = t;
            }
            let episode = &split["life_checkpoint"]["stage1"];
            assert_eq!(episode["haemorrhage"]["origin_us"], 1_042_500_000);
            if sepsis == 0. {
                assert_eq!(episode["episodes"]["active_since"], 8_250_000_000_u64);
            }
            let h = &split["trauma_biomechanics"]["haemorrhage"];
            assert_eq!(h["crystalloid_infused_ml"], 50.);
            assert_eq!(h["packed_rbc_infused_ml"], 25.);
            assert!(episode == &direct["life_checkpoint"]["stage1"]);
            assert!(split["conservation_bus"]["snapshot"] == direct["conservation_bus"]["snapshot"]);
            for key in ["closed_loop_physiology", "cardiovascular", "drug_pk_pd"] {
                assert!(split[key] == direct[key], "{id} sepsis={sepsis} split {key}");
            }
        }
    }
}

#[test]
fn pending_course_empty_resume_and_guards() {
    let eng = engine();
    let run = |v: &Value| step_json(&eng, &v.to_string());
    for id in ["female_ref", "male_ref"] {
        let mut req = case(id, 0., 10., 0., 100.);
        req["trauma"]["haemorrhage"]["whole_blood_loss_ml"] = json!(0.);
        let a = run(&req).unwrap();
        let mut step = json!({"subject":id,"emit_checkpoint":true,"elapsed_seconds":1200.,
            "checkpoint":a["life_checkpoint"]});
        let b = run(&step).unwrap();
        assert!(b["life_checkpoint"]["stage1"].is_null());
        step["checkpoint"] = b["life_checkpoint"].clone();
        step["elapsed_seconds"] = json!(900.);
        let c = run(&step).unwrap();
        assert_eq!(c["trauma_biomechanics"]["haemorrhage"]["crystalloid_infused_ml"], 50.);
        let pending = &b["life_checkpoint"]["pending_haemorrhage"];
        let mut duplicate = step.clone();
        duplicate["checkpoint"] = c["life_checkpoint"].clone();
        duplicate["checkpoint"]["pending_haemorrhage"] = pending.clone();
        assert!(run(&duplicate).is_err());
        step["checkpoint"]["pending_haemorrhage"]["protocol"]["resuscitation_start_min"] = json!(1.);
        assert!(run(&step).is_err());
        req["elapsed_seconds"] = json!(7200.);
        req["trauma"]["haemorrhage"]["crystalloid_ml"] = json!(1e-12);
        let tiny = run(&req).unwrap();
        assert!(tiny["life_checkpoint"]["stage1"].is_null());
    }
}

#[test]
fn t1_ordinary_withdrawal_and_equal_crystalloid() {
    let eng = engine();
    for (id, reference) in [("female_ref", 2.6 / 0.60), ("male_ref", 3.1 / 0.56)] {
        let request = |loss: f64, bag: f64| json!({
            "subject":id,"elapsed_seconds":1800.,"emit_checkpoint":true,
            "trauma":{"haemorrhage":{"whole_blood_loss_ml":loss,"bleed_duration_min":30.,
            "crystalloid_ml":bag,"infusion_duration_min":30.}}
        });
        let run = |q: &Value| step_json(&eng, &q.to_string()).unwrap();
        let n = |x: &Value, k: &str| x["cardiovascular"][k].as_f64().unwrap();
        let baseline = run(&json!({"subject":id,"elapsed_seconds":1800.,"emit_checkpoint":true}));
        let zero = run(&request(0., 0.));
        for key in ["cardiovascular", "autonomic", "conservation_bus", "ecg", "daily_life"] {
            assert_eq!(baseline[key], zero[key], "{id} {key}");
        }
        let mut last = baseline.clone();
        // Percentage of actual shared reference, independent of the local
        // injury assay's class labels and nominal blood volumes.
        for loss in [1., 50., 100.*reference, 200.*reference, 350.*reference, 450.*reference] {
            let x = run(&request(loss, 0.));
            let b = &x["conservation_bus"];
            let s = &b["snapshot"]["stocks"];
            let hr = n(&x, "hr_bpm");
            let vol = n(&x, "blood_volume_ml");
            assert!(hr > n(&last,"hr_bpm") && vol < n(&last,"blood_volume_ml"));
            assert!(n(&x,"map_mmhg") < n(&last,"map_mmhg"));
            assert_eq!(x["ecg"]["bpm"], x["cardiovascular"]["hr_bpm"]);
            assert_eq!(b["snapshot"]["derived"]["hr_bpm"], x["cardiovascular"]["hr_bpm"]);
            assert_eq!(vol, 1000.*(s["plasma_volume_l"].as_f64().unwrap() +
                s["rbc_volume_l"].as_f64().unwrap()));
            assert!(b["audit"]["max_volume_balance_residual"].as_f64().unwrap() <= 1e-15);
            if loss == 1. {
                assert!(n(&last,"blood_volume_ml") - vol < 2.);
                assert!(hr - n(&last,"hr_bpm") < 1.);
                assert!(n(&last,"map_mmhg") - n(&x,"map_mmhg") < 1.);
            }
            println!("T1class {id} loss={loss} hr={hr} map={} co={} svr={} vol={vol}",
                n(&x,"map_mmhg"), n(&x,"forward_co_l_min"), n(&x,"svr_mmhg_min_l"));
            last = x;
        }
        assert!(n(&last,"hr_bpm") > 120. && n(&last,"svr_mmhg_min_l") > n(&zero,"svr_mmhg_min_l"));
        let loss = 450.*reference;
        let q = request(loss, loss);
        let paired = run(&q);
        let co = |v: &Value| n(v,"forward_co_l_min");
        let oxygen = |v: &Value| v["closed_loop_physiology"]["arterial_o2_content_ml_dl"].as_f64().unwrap();
        assert!(oxygen(&paired) < oxygen(&zero));
        assert!(n(&paired,"svr_mmhg_min_l") < n(&zero,"svr_mmhg_min_l"));
        assert!(co(&paired) > co(&zero));
        assert!(co(&paired)*oxygen(&paired) < co(&zero)*oxygen(&zero));
        assert!(paired["conservation_bus"]["audit"]["max_volume_balance_residual"].as_f64().unwrap() <= 1e-15);
        let mut leg = q.clone();
        leg["elapsed_seconds"] = json!(427.5);
        let cut = run(&leg);
        leg["elapsed_seconds"] = json!(0.);
        leg["checkpoint"] = cut["life_checkpoint"].clone();
        let read = run(&leg);
        assert_eq!(cut["conservation_bus"]["snapshot"]["stocks"],read["conservation_bus"]["snapshot"]["stocks"]);
        leg["checkpoint"] = read["life_checkpoint"].clone();
        leg["elapsed_seconds"] = json!(1372.5);
        let resume = run(&leg);
        assert_eq!(paired["conservation_bus"]["snapshot"],resume["conservation_bus"]["snapshot"]);
        assert_eq!(paired["cardiovascular"],resume["cardiovascular"]);
        let error = step_json(&eng, &request(3500., 0.).to_string()).unwrap_err();
        assert!(error.contains("3000 mL"), "{error}");
    }
}

#[test]
fn t1_awake_matched_infusions() {
    let eng = engine();
    for id in ["female_ref", "male_ref"] {
        let run = |loss: f64, bag: f64| {
            let mut q = json!({"subject":id,"elapsed_seconds":1800.,
                "daily_life":{"enabled":true,"schedule":[{"minute":0,"state":"lying"}]}});
            if loss + bag > 0. {
                q["trauma"] = json!({"haemorrhage":{"whole_blood_loss_ml":loss,
                    "bleed_duration_min":30., "crystalloid_ml":bag, "infusion_duration_min":30.}});
            }
            let y = step_json(&eng, &q.to_string()).unwrap();
            let c = &y["cardiovascular"];
            let b = &y["conservation_bus"];
            let st = &b["snapshot"]["stocks"];
            let s = |k: &str| st[k].as_f64().unwrap();
            let volume = s("plasma_volume_l") + s("rbc_volume_l");
            let residual = b["audit"]["max_volume_balance_residual"].as_f64().unwrap();
            assert!(residual <= 1e-15);
            assert_eq!(c["blood_volume_ml"].as_f64().unwrap(), volume * 1000.);
            let co = c["forward_co_l_min"].as_f64().unwrap();
            let svr = c["svr_mmhg_min_l"].as_f64().unwrap();
            let hct = s("rbc_volume_l") / volume;
            let ca = y["closed_loop_physiology"]["arterial_o2_content_ml_dl"].as_f64().unwrap();
            println!("T1bag {}", json!({"id":id,"loss":loss,"bag":bag,"co":co,"svr":svr,
                "hr":c["hr_bpm"],"map":c["map_mmhg"],"hct":hct,"do2":co*ca*10.,
                "hb":y["iron_heme"]["hb_g_dl"],"volume":volume,"rbc":s("rbc_volume_l"),
                "plasma":s("plasma_volume_l"),"residual":residual}));
            (co, svr, volume, hct)
        };
        let rest = run(0., 0.);
        let bleed = run(1875., 0.);
        for bag in [1875., 4000.] {
            let infusion = run(0., bag);
            let both = run(1875., bag);
            assert!(bleed.2 < both.2 && both.2 < infusion.2);
            assert!(both.3 < infusion.3 && infusion.3 < rest.3);
            assert!(both.1 < rest.1 && both.0 > rest.0 && both.0 > bleed.0);
        }
    }
}

#[test]
fn t2_venous_reserve_posture_and_replay() {
    let eng = engine();
    for (id, blood_ml) in [("female_ref", 2600. / 0.60), ("male_ref", 3100. / 0.56)] {
        let request = |degrees: f64, loss: f64| json!({
            "subject":id, "elapsed_seconds":1800., "emit_checkpoint":true,
            "conservation_bus":{"maintenance_intake":"adaptive"},
            "autonomic":{"enabled":true,"initial_posture_deg":0.,
                "tilt_angle_deg":degrees,"tilt_start_min":1.,"elapsed_min":10.},
            "trauma":{"haemorrhage":{"whole_blood_loss_ml":loss,"bleed_duration_min":10.}}
        });
        let run = |q: &Value| step_json(&eng, &q.to_string()).unwrap();
        let hr = |x: &Value| x["cardiovascular"]["hr_bpm"].as_f64().unwrap();
        let si = |x: &Value| hr(x) /
            x["arterial_flow"]["vessels"]["brachial"]["sbp_mmhg"].as_f64().unwrap();
        let mut previous = 0.;
        for angle in [0., 45., 90.] {
            let mut control = request(angle, 0.);
            let zero = run(&control);
            control.as_object_mut().unwrap().remove("trauma");
            let omitted = run(&control);
            for k in ["cardiovascular", "conservation_bus", "autonomic", "ecg"] {
                assert_eq!(zero[k], omitted[k], "{id}/{angle}/{k}");
            }
            let mut q = request(angle, 450.);
            let donated = run(&q);
            let bus = &donated["conservation_bus"];
            assert!(bus["audit"]["max_volume_balance_residual"].as_f64().unwrap() <= 1e-15);
            let delta = si(&donated) - si(&zero);
            assert!(delta > previous, "{id}/{angle} SI change {delta} vs {previous}");
            previous = delta;
            // An early donation should have a smaller pressure and pulse
            // effect per litre than loss beyond the venous reserve.
            let late = run(&request(angle, 0.35 * blood_ml));
            let map = |x: &Value| x["cardiovascular"]["map_mmhg"].as_f64().unwrap();
            if angle == 0. {
                assert!((hr(&donated) - hr(&zero)) / 450. <
                    (hr(&late) - hr(&zero)) / (0.35 * blood_ml));
                assert!((map(&zero) - map(&donated)) / 450. <
                    (map(&zero) - map(&late)) / (0.35 * blood_ml));
            }
            assert!(hr(&late) > hr(&donated) && map(&late) < map(&donated));
            // Restart within withdrawal, not just after the bag ends.
            q["elapsed_seconds"] = json!(427.5);
            let cut = run(&q);
            q["checkpoint"] = cut["life_checkpoint"].clone();
            q["elapsed_seconds"] = json!(0.);
            let read = run(&q);
            assert_eq!(cut["conservation_bus"]["snapshot"]["stocks"],
                read["conservation_bus"]["snapshot"]["stocks"]);
            q["checkpoint"] = read["life_checkpoint"].clone();
            q["elapsed_seconds"] = json!(1372.5);
            let continued = run(&q);
            assert_eq!(bus["snapshot"], continued["conservation_bus"]["snapshot"]);
            assert_eq!(donated["cardiovascular"], continued["cardiovascular"]);
        }
    }
}
