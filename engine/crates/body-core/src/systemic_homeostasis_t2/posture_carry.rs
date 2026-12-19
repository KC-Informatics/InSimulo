use crate::{living_body::step_json, research::ResearchEngine};
use serde_json::{json, Value};

fn engine() -> ResearchEngine {
    ResearchEngine::from_json(
        include_str!("../../../../../data/routes/research/research_graph.json"),
        include_str!("../../../../../data/routes/research/signatures_and_drugs.json"),
    )
    .unwrap()
}
fn run(e: &ResearchEngine, id: &str, seconds: f64, heat: Value, prior: &Value) -> Value {
    let q = json!({"subject":id,"elapsed_seconds":seconds,"emit_checkpoint":true,
        "checkpoint":prior["life_checkpoint"],"systemic_homeostasis_t2":{"heat_loss":heat}});
    step_json(e, &q.to_string()).unwrap()
}
fn clock(r: &Value) -> &Value {
    &r["life_checkpoint"]["continuation"]["exchange_clock"]
}
fn heat(r: &Value) -> &Value {
    &r["systemic_homeostasis_t2"]["heat_loss"]
}
fn skin(r: &Value) -> f64 {
    r["physical_exchange"]["skin_temp_c"].as_f64().unwrap()
}
fn hot(p: &str) -> Value {
    json!({"posture":p,"air_temp_c":36.0,"ambient_rh_01":0.65})
}

#[test]
fn change_on_read_preserves_heat() {
    let e = engine();
    let mut preserved = 0;
    for id in ["female_ref", "male_ref"] {
        let a = run(&e, id, 1800.25, hot("standing"), &Value::Null);
        let b = run(&e, id, 0., hot("lying"), &a);
        println!(
            "T2POSE {id} zero us {} -> {}, core {} -> {}, skin {} -> {}",
            clock(&a)["us"],
            clock(&b)["us"],
            heat(&a)["core_temp_c"],
            heat(&b)["core_temp_c"],
            skin(&a),
            skin(&b)
        );
        assert!(skin(&a) > 33.5);
        assert_eq!(clock(&a)["us"], 1_800_250_000u64);
        if clock(&a)["us"] == clock(&b)["us"] && heat(&a) == heat(&b) && skin(&a) == skin(&b) {
            preserved += 1;
        }
    }
    assert_eq!(preserved, 2);
}

#[test]
fn fractional_pose_changes_and_legacy_clock() {
    let e = engine();
    for id in ["female_ref", "male_ref"] {
        let a = run(&e, id, 1800.25, hot("standing"), &Value::Null);
        assert!(clock(&a).get("posture_prefix").is_none());
        let z = run(&e, id, 0., hot("lying"), &a);
        let cancel = run(&e, id, 0., hot("standing"), &z);
        assert_eq!(clock(&cancel), clock(&a));
        let b = run(&e, id, 1200.125, hot("lying"), &a);
        let short = run(&e, id, 0.001, hot("lying"), &z);
        assert!((skin(&short) - skin(&a)).abs() < 1e-4);
        let split = run(&e, id, 1200.124, hot("supine"), &short);
        assert_eq!(clock(&b), clock(&split));
        assert_eq!(heat(&b), heat(&split));
        assert_eq!(skin(&b).to_bits(), skin(&split).to_bits());
        let c = run(&e, id, 600.375, hot("standing"), &b);
        let constant = run(&e, id, 3600.75, hot("standing"), &Value::Null);
        let flat = run(&e, id, 1800.5, hot("standing"), &a);
        assert_eq!(heat(&constant), heat(&flat));
        assert_eq!(skin(&constant).to_bits(), skin(&flat).to_bits());
        assert_ne!(skin(&constant), skin(&c));
        assert_eq!(clock(&c)["us"], 3_600_750_000u64);
        assert_eq!(
            clock(&c)["posture_prefix"],
            json!([
            {"until_us":1_800_250_000u64,"posture":"standing"},
            {"until_us":3_000_375_000u64,"posture":"lying"}])
        );
        println!(
            "T2POSE {id} fractional skin {} -> {} -> {} same-pose delta={} split delta={}",
            skin(&a),
            skin(&b),
            skin(&c),
            skin(&constant) - skin(&flat),
            skin(&b) - skin(&split)
        );
        let mut bad = c["life_checkpoint"].clone();
        bad["continuation"]["exchange_clock"]["posture_prefix"][0]["until_us"] =
            json!(3_600_750_001u64);
        let q = json!({"subject":id,"checkpoint":bad,"elapsed_seconds":1.});
        assert!(step_json(&e, &q.to_string())
            .unwrap_err()
            .contains("invalid physical exchange"));
    }
}

#[test]
fn one_history_matches_three_positions() {
    let e = engine();
    for id in ["female_ref", "male_ref"] {
        let mut timeline = hot("standing");
        timeline["history"] = json!([{"start_min":20,"duration_min":25,"posture":"lying"}]);
        let start = run(&e, id, 1200., timeline.clone(), &Value::Null);
        let a = run(&e, id, 1200., hot("standing"), &Value::Null);
        assert_eq!(skin(&start), skin(&a));
        assert_eq!(start["physical_exchange"]["posture"], "lying");
        let middle = run(&e, id, 1800., timeline.clone(), &Value::Null);
        assert_eq!(middle["physical_exchange"]["posture"], "lying");
        let b = run(&e, id, 1500., hot("lying"), &a);
        let c = run(&e, id, 900., hot("standing"), &b);
        let d = run(&e, id, 3600., timeline.clone(), &Value::Null);
        assert_eq!(d["physical_exchange"]["posture"], "standing");
        for k in [
            "core_temp_c",
            "secreted_sweat_ml",
            "retained_surface_film_ml",
            "evaporated_sweat_ml",
            "ecf_volume_l",
        ] {
            assert!(heat(&d)[k].is_number());
            assert_eq!(heat(&d)[k], heat(&c)[k], "{id} {k}");
        }
        for k in [
            "skin_temp_c",
            "thermal_sites",
            "regional_skin",
            "heat_hours",
            "urine_ml",
        ] {
            assert!(!d["physical_exchange"][k].is_null(), "{k}");
            assert_eq!(
                d["physical_exchange"][k], c["physical_exchange"][k],
                "{id} {k}"
            );
        }
        println!(
            "T2POSE {id} history 20/25/15 core {} skin {} delta={} sweat {}",
            heat(&c)["core_temp_c"],
            skin(&c),
            skin(&c) - skin(&d),
            heat(&c)["secreted_sweat_ml"]
        );
        let replay = run(&e, id, 1800., timeline.clone(), &middle);
        assert_eq!(heat(&replay), heat(&d));
        timeline["history"][0]["posture"] = json!("standing");
        let q = json!({"subject":id,"checkpoint":middle["life_checkpoint"],"elapsed_seconds":1.,
            "systemic_homeostasis_t2":{"heat_loss":timeline}});
        assert!(step_json(&e, &q.to_string())
            .unwrap_err()
            .contains("cannot replace heat history"));
    }
}

#[test]
fn shared_sweat_uses_same_heat_trajectory() {
    let e = engine();
    for id in ["female_ref", "male_ref"] {
        for coupled in [true, false] {
            let observe = |p: &str, t: f64, prior: &Value| {
                let q = json!({"subject":id,"elapsed_seconds":t,"emit_checkpoint":true,
                    "checkpoint":prior["life_checkpoint"],"systemic_homeostasis_t2":{"heat_loss":hot(p)},
                    "conservation_bus":{"fluid_closure":{"enabled":true,"water_access":"restricted",
                        "sweat_coupling":coupled}}});
                step_json(&e, &q.to_string()).unwrap()
            };
            let a = observe("standing", 1200.25, &Value::Null);
            let b = observe("lying", 900.125, &a);
            let c = observe("standing", 600.125, &b);
            let z = observe("standing", 0., &b);
            assert_eq!(skin(&z), skin(&b));
            let mid = observe("standing", 12.25, &z);
            let end = observe("standing", 587.875, &mid);
            assert_eq!(clock(&c)["us"], 2_700_500_000u64);
            assert_eq!(heat(&c), heat(&end));
            assert_eq!(skin(&c), skin(&end));
            assert_eq!(
                c["conservation_bus"]["snapshot"],
                end["conservation_bus"]["snapshot"]
            );
            let f = &c["conservation_bus"]["fluid_closure"];
            let sweat = f["cum_sweat_water_ml"].as_f64().unwrap();
            let assay = heat(&c)["secreted_sweat_ml"].as_f64().unwrap();
            println!(
                "T2POSE {id} coupled={coupled} sweat={sweat} assay={assay} residual={}",
                f["water_closure_residual_l"]
            );
            assert!(f["water_closure_residual_l"].as_f64().unwrap().abs() < 1e-12);
            assert!(assay > 0.);
            if coupled {
                assert_eq!((sweat * 1e4).round() / 1e4, assay)
            } else {
                assert_eq!(sweat, 0.)
            }
        }
    }
}

#[test]
fn thermal_contact_does_not_prescribe_tilt() {
    let e = engine();
    for id in ["female_ref", "male_ref"] {
        let read = |angle: f64, p: &str| {
            let q = json!({"subject":id,"elapsed_seconds":600.,
                "autonomic":{"enabled":true,"elapsed_min":10.,"tilt_angle_deg":angle},
                "systemic_homeostasis_t2":{"heat_loss":hot(p)}});
            let r = step_json(&e, &q.to_string()).unwrap();
            (
                r["autonomic"]["baroreflex"]["pooled_venous_ml"]
                    .as_f64()
                    .unwrap(),
                skin(&r),
            )
        };
        let standing = read(0., "standing");
        let lying = read(0., "lying");
        let tilt = read(90., "standing");
        assert_eq!(standing.0, lying.0);
        assert_ne!(standing.1, lying.1);
        assert!(tilt.0 > standing.0);
        assert_eq!(tilt.1, standing.1);
        println!(
            "T2POSE {id} tilt pooled {} -> {} mL skin delta={}",
            standing.0,
            tilt.0,
            tilt.1 - standing.1
        );
    }
}

#[test]
fn scalar_change_preserves_bolus_but_new_protocol_starts_fresh() {
    let e = engine();
    for id in ["female_ref", "male_ref"] {
        let mut h = hot("standing");
        h["hypertonic_na_load_mmol"] = json!(75.);
        let first = run(&e, id, 600., h.clone(), &Value::Null);
        h["posture"] = json!("sitting");
        let mid = run(&e, id, 600., h.clone(), &first);
        let mut history = hot("standing");
        history["hypertonic_na_load_mmol"] = json!(75.);
        history["history"] = json!([{"start_min":10,"duration_min":20,"posture":"sitting"}]);
        let timeline = run(&e, id, 1200., history, &Value::Null);
        for k in [
            "plasma_na_mmol_l",
            "plasma_k_mmol_l",
            "ecf_volume_l",
            "core_temp_c",
        ] {
            assert!(heat(&mid)[k].is_number());
            assert_eq!(heat(&mid)[k], heat(&timeline)[k]);
        }
        assert_eq!(clock(&mid)["us"], 1_200_000_000u64);
        let mut fresh = hot("lying");
        fresh["air_temp_c"] = json!(26.);
        let reset = run(&e, id, 60., fresh.clone(), &mid);
        let control = run(&e, id, 60., fresh, &Value::Null);
        assert_eq!(clock(&reset), clock(&control));
        assert_eq!(heat(&reset), heat(&control));
    }
}

#[test]
fn timed_drink_stays_signed_through_posture_schedule() {
    let e = engine();
    for id in ["female_ref", "male_ref"] {
        let mut h = hot("standing");
        h["history"] = json!([
            {"start_min":0,"duration_min":5,"drink_ml":150},
            {"start_min":5,"duration_min":10,"posture":"lying"}
        ]);
        let a = run(&e, id, 480.125, h.clone(), &Value::Null);
        let b = run(&e, id, 719.875, h.clone(), &a);
        let all = run(&e, id, 1200., h, &Value::Null);
        let stimulus: Value =
            serde_json::from_str(clock(&a)["stimulus"].as_str().unwrap()).unwrap();
        assert!(stimulus["history"][0].get("posture").is_none());
        assert_eq!(stimulus["history"][1]["posture"], "lying");
        assert!(clock(&a)["drink_source"].is_object());
        assert_eq!(clock(&a)["drink_source"], clock(&b)["drink_source"]);
        assert_eq!(heat(&b), heat(&all));
        assert_eq!(skin(&b), skin(&all));
        assert_eq!(b["physical_exchange"]["posture"], "standing");
        assert_eq!(
            b["physical_exchange"]["absorbed_water_ml"],
            all["physical_exchange"]["absorbed_water_ml"]
        );
        assert!(
            b["physical_exchange"]["absorbed_water_ml"]
                .as_f64()
                .unwrap()
                > 0.
        );
    }
}

// A new oral schedule owns a fresh local clock but the same host ledger.
fn leg(
    e: &ResearchEngine,
    id: &str,
    seconds: f64,
    prior: &Value,
    h: Value,
    bus: Value,
) -> Result<Value, String> {
    step_json(
        e,
        &json!({"subject":id, "elapsed_seconds":seconds, "emit_checkpoint":true,
        "checkpoint":prior["life_checkpoint"], "systemic_homeostasis_t2":{"heat_loss":h},
        "conservation_bus":bus})
        .to_string(),
    )
}

fn drink(ml: f64) -> Value {
    if ml == 0. {
        return json!({"enabled":true,"history":[{"start_min":0,"duration_min":10}]});
    }
    json!({"enabled":true,"history":[{"start_min":0,"duration_min":10,"drink_ml":ml,
        "drink_na_mmol_l":50,"drink_k_mmol_l":10}]})
}

fn budget(row: &Value) -> f64 {
    let b = &row["conservation_bus"];
    let mut worst = 0.0_f64;
    for key in [
        "max_volume_balance_residual",
        "max_mass_balance_residual",
        "max_ion_balance_residual",
    ] {
        let r = b["audit"][key].as_f64().unwrap().abs();
        assert!(r < 1e-12, "{key}={r}");
        worst = worst.max(r);
    }
    worst
}

#[test]
fn drink_after_one_day_or_one_more_tick() {
    let e = engine();
    let mut passed = 0;
    for id in ["female_ref", "male_ref"] {
        for sec in [86400., 86430.] {
            let no_water = json!({"maintenance_intake":"no_water"});
            let dry = leg(
                &e,
                id,
                sec,
                &Value::Null,
                json!({"enabled":true}),
                no_water.clone(),
            )
            .unwrap();
            assert_eq!(clock(&dry).is_object(), sec == 86400.);
            let result = leg(&e, id, 3600., &dry, drink(500.), no_water);
            let row = match result {
                Ok(row) => row,
                Err(err) => {
                    println!("T2WATER {id} restriction={sec}s failed: {err}");
                    continue;
                }
            };
            let transfer = &row["conservation_bus"]["thermal_transfer"];
            assert_eq!(clock(&row)["us"], 3_600_000_000u64);
            assert_eq!(clock(&row)["drink_source"]["origin_us"], (sec * 1e6) as u64);
            let receipt = transfer["water_ml"].as_f64().unwrap();
            assert!(receipt > 0.);
            assert_eq!(transfer["prior_local_water_ml"], 0.);
            let gut = row["physical_exchange"]["unabsorbed_water_ml"]
                .as_f64()
                .unwrap();
            assert!((receipt + gut - 500.).abs() < 1e-12);
            println!(
                "T2WATER {id} restriction={sec}s credited={receipt} gut={gut} max={}",
                budget(&row)
            );
            passed += 1;
        }
    }
    assert_eq!(passed, 4);
}

#[test]
fn restriction_to_drink_conserves_salts_and_replays() {
    let e = engine();
    for id in ["female_ref", "male_ref"] {
        let dry = leg(
            &e,
            id,
            86400.,
            &Value::Null,
            json!({"enabled":true}),
            json!({"fluid_closure":{"water_access":"restricted"}}),
        )
        .unwrap();
        assert_eq!(clock(&dry)["us"], 86_400_000_000u64);
        let scheduled = json!({"fluid_closure":{"water_access":"scheduled_only"}});
        let next = |seconds, prev: &Value, load| {
            leg(&e, id, seconds, prev, drink(load), scheduled.clone()).unwrap()
        };
        let full = next(3600., &dry, 500.);
        let empty = next(3600., &dry, 0.);
        let start = next(0., &dry, 500.);
        assert_eq!(clock(&start)["us"], 0);
        let day_read = step_json(
            &e,
            &json!({
                "subject":id, "horizon_days":0., "emit_checkpoint":true,
                "checkpoint":dry["life_checkpoint"], "conservation_bus":scheduled,
                "systemic_homeostasis_t2":{"heat_loss":drink(500.)}
            })
            .to_string(),
        )
        .unwrap();
        assert_eq!(clock(&day_read), clock(&start));
        assert_eq!(
            clock(&start)["drink_source"]["origin_us"],
            86_400_000_000u64
        );
        let stocks = |r: &Value| r["conservation_bus"]["snapshot"]["stocks"].clone();
        assert_eq!(stocks(&dry), stocks(&start));
        let a = next(301.125, &start, 500.);
        let z = next(0., &a, 500.);
        let b = next(3298.875, &z, 500.);
        assert_eq!(clock(&a), clock(&z));
        assert_eq!(stocks(&a), stocks(&z));
        assert_eq!(clock(&b), clock(&full));
        assert_eq!(stocks(&b), stocks(&full));
        assert_ne!(stocks(&empty), stocks(&full));
        assert_eq!(heat(&b), heat(&full));
        let paid = |r: &Value, k: &str| {
            r["conservation_bus"]["thermal_transfer"][k]
                .as_f64()
                .unwrap()
        };
        let mut worst = 0.0_f64;
        for row in [&dry, &start, &a, &z, &b, &full, &empty] {
            let f = &row["conservation_bus"]["fluid_closure"];
            assert_eq!(f["thirst_bout_count"], 0);
            worst = worst
                .max(budget(row))
                .max(f["water_closure_residual_l"].as_f64().unwrap().abs());
        }
        assert!(worst < 1e-12);
        for (k, gut, total) in [
            ("water_ml", "unabsorbed_water_ml", 500.),
            ("sodium_mmol", "unabsorbed_na_mmol", 25.),
            ("potassium_mmol", "unabsorbed_k_mmol", 5.),
            ("chloride_mmol", "unabsorbed_na_mmol", 25.),
        ] {
            assert_eq!(paid(&z, k), 0.);
            assert!(paid(&a, k) > 0. && paid(&b, k) > 0.);
            let delivered = paid(&full, k);
            let retained = full["physical_exchange"][gut].as_f64().unwrap();
            assert!((delivered + retained - total).abs() < 1e-12);
            assert!((paid(&a, k) + paid(&b, k) - delivered).abs() < 1e-12);
            println!(
                "T2WATER {id} {k} delivered={delivered} gut={retained} split={} max_bus={worst}",
                paid(&a, k) + paid(&b, k) - delivered
            );
        }
    }
}

#[test]
fn new_drink_requires_retired_schedule_and_empty_gut() {
    let e = engine();
    let live = json!({"fluid_closure":{"water_access":"scheduled_only"}});
    for id in ["female_ref", "male_ref"] {
        let next =
            |seconds, prev: &Value, load| leg(&e, id, seconds, prev, drink(load), live.clone());
        let mid_sip = next(300., &Value::Null, 500.).unwrap();
        assert!(next(60., &mid_sip, 250.)
            .unwrap_err()
            .contains("unabsorbed scheduled drink"));
        let pending = next(601.25, &Value::Null, 500.).unwrap();
        for k in [
            "unabsorbed_water_ml",
            "unabsorbed_na_mmol",
            "unabsorbed_k_mmol",
        ] {
            assert!(pending["physical_exchange"][k].as_f64().unwrap() > 0.);
        }
        for dt in [0., 60.] {
            let err = next(dt, &pending, 250.).unwrap_err();
            assert!(err.contains("unabsorbed scheduled drink"), "{err}");
        }
        let drained = next(43200., &Value::Null, 500.).unwrap();
        for k in [
            "unabsorbed_water_ml",
            "unabsorbed_na_mmol",
            "unabsorbed_k_mmol",
        ] {
            assert_eq!(drained["physical_exchange"][k], 0.);
        }
        let swapped = next(3600., &drained, 250.).unwrap();
        assert_eq!(clock(&swapped)["us"], 3_600_000_000u64);
        assert_eq!(
            clock(&swapped)["drink_source"]["origin_us"],
            43_200_000_000u64
        );
        let new_ml = swapped["conservation_bus"]["thermal_transfer"]["water_ml"]
            .as_f64()
            .unwrap();
        let gut = swapped["physical_exchange"]["unabsorbed_water_ml"]
            .as_f64()
            .unwrap();
        assert!(new_ml > 0. && (new_ml + gut - 250.).abs() < 1e-12);
        println!(
            "T2WATER {id} swap new_ml={new_ml} gut={gut} max={}",
            budget(&swapped)
        );
        let same = next(3600., &drained, 500.).unwrap();
        assert_eq!(clock(&same)["us"], 46_800_000_000u64);
        assert_eq!(same["conservation_bus"]["thermal_transfer"]["water_ml"], 0.);
        let mut future = drink(500.);
        future["history"][0]["start_min"] = json!(30.);
        let before = leg(&e, id, 300., &Value::Null, future, live.clone()).unwrap();
        assert!(next(60., &before, 250.)
            .unwrap_err()
            .contains("cannot replace heat history"));
    }
}

#[test]
fn delayed_sip_and_work_after_restriction() {
    let e = engine();
    for id in ["female_ref", "male_ref"] {
        let dry = leg(
            &e,
            id,
            86400.,
            &Value::Null,
            json!({"enabled":true}),
            json!({"fluid_closure":{"water_access":"restricted"}}),
        )
        .unwrap();
        let mut h = drink(200.);
        h["history"][0]["start_min"] = json!(2.5);
        h["history"][0]["mechanical_power_w"] = json!(40.);
        let run = |t, prior: &Value| {
            leg(
                &e,
                id,
                t,
                prior,
                h.clone(),
                json!({"fluid_closure":{"water_access":"scheduled_only"}}),
            )
            .unwrap()
        };
        let full = run(1200., &dry);
        let edge = run(150., &dry);
        assert_eq!(edge["physical_exchange"]["absorbed_water_ml"], 0.);
        assert_eq!(edge["physical_exchange"]["external_work_j"], 0.);
        let mid = run(212.125, &edge);
        let tail = run(837.875, &mid);
        assert!(
            full["conservation_bus"]["thermal_transfer"]["water_ml"]
                .as_f64()
                .unwrap()
                > 0.
        );
        assert_eq!(full["physical_exchange"]["external_work_j"], 24000.);
        assert_eq!(
            full["conservation_bus"]["snapshot"],
            tail["conservation_bus"]["snapshot"]
        );
        assert_eq!(clock(&full), clock(&tail));
        assert_eq!(heat(&full), heat(&tail));
        budget(&tail);
    }
}
