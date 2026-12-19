//! Synthetic timing checks. Distinguish transfer to portal blood, net
//! systemic appearance and the separate saturating oral signal.
use super::*;
use crate::living_body::step_json;
use crate::research::ResearchEngine;

const ONSET: u64 = 12 * 3600 * 1_000_000;

fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-8, "{a} vs {b}");
}

fn trace(male: bool, protocol: &GiTransitInput, seconds: f64) -> (MealTrace, Value) {
    let history = MotorHistory::default();
    let mut meal = MealTrace::new(protocol, ONSET, male, &history, 1.).unwrap();
    // As in living_body, allocate the host source before setting the local
    // tracer horizon. An explicitly requested assay owns no host receipt.
    let mut view = protocol.clone();
    view.elapsed_minutes = Some(seconds / 60.);
    assert!(MealTrace::new(&view, ONSET, male, &history, 1.).is_none());
    let drive = GastricDrive::Meal {
        history: &history,
        origin_us: ONSET,
    };
    let out = evaluate_traced(&view, male, drive, false, 1., 8., Some(&mut meal));
    (meal, out.json)
}

#[test]
fn oral_receipts_partition_the_dose_and_survive_a_fractional_cut() {
    let mixed: GiTransitInput = serde_json::from_value(json!({
        "meal_kcal":300, "digestible_carb_g":75
    }))
    .unwrap();
    let liquid = GiTransitInput {
        meal_solid_fraction: 0.,
        ..mixed.clone()
    };
    let cut = ONSET + 317_375_000;
    let end = ONSET + 1800_000_000;
    for male in [false, true] {
        let mut portals = Vec::new();
        for input in [&liquid, &mixed] {
            let (meal, report) = trace(male, input, 1800.);
            let carb = &report["exchange"]["carb_mg"];
            let full = meal.receipt(ONSET, end);
            let left = meal.receipt(ONSET, cut);
            let right = meal.receipt(cut, end);
            let (prefix, _) = trace(male, input, 317.375);
            close(prefix.receipt(ONSET, cut).portal_mg, left.portal_mg);
            assert_eq!(meal.receipt(0, ONSET).portal_mg, 0.);
            assert_eq!(meal.receipt(cut, cut).systemic_mg, 0.);
            // Two sequential 7.5 s transfers precede appearance.
            assert_eq!(meal.receipt(ONSET, ONSET + 15_000_000).portal_mg, 0.);
            assert!(meal.receipt(ONSET, ONSET + 22_500_000).portal_mg > 0.);
            let upper = carb["upper"].as_f64().unwrap();
            let lumen = carb["small_bowel"].as_f64().unwrap();
            close(upper + lumen + full.portal_mg, 75_000.);
            close(full.portal_mg, carb["portal_transfer"].as_f64().unwrap());
            close(left.portal_mg + right.portal_mg, full.portal_mg);
            close(left.systemic_mg + right.systemic_mg, full.systemic_mg);
            for x in [left, right, full] {
                close(x.systemic_mg, x.portal_mg * GlucoseParams::adult(false).f);
                close(
                    x.systemic_mg + x.first_pass_storage_mg + x.first_pass_disposal_mg,
                    x.portal_mg,
                );
                assert_eq!((x.iv_glucose_mg, x.iv_insulin_pmol), (0., 0.));
            }
            eprintln!(
                "male={male} solids={} 30 min portal={} mg systemic={} mg",
                input.meal_solid_fraction, full.portal_mg, full.systemic_mg
            );
            portals.push(full.portal_mg);
        }
        assert!(portals[0] > portals[1] && portals[1] > 0.);
    }
}

#[test]
fn initial_secretion_and_advanced_reads_share_the_portal_source() {
    let eng = ResearchEngine::from_json(
        include_str!("../../../../../data/routes/research/research_graph.json"),
        include_str!("../../../../../data/routes/research/signatures_and_drugs.json"),
    ).unwrap();
    for subject in ["female_ref", "male_ref"] {
        for shared in [false, true] {
            for hour in [5, 8] {
                let sample = |t: f64| {
                    let mut q = json!({"subject":subject, "elapsed_seconds":t,
                        "neuro":{"circadian_hour":hour},
                        "gi_transit":{"active":true,"meal_kcal":200,"meal_solid_fraction":0,
                            "digestible_carb_g":50,"meal_water_ml":225}});
                    if shared { q["conservation_bus"]=json!({"maintenance_intake":"adaptive"}); }
                    let r=step_json(&eng,&q.to_string()).unwrap();
                    let exchange=&r["gi_transit"]["exchange"];
                    let secretion=exchange["insulin_secretion_pmol_kg_min"].as_f64().unwrap();
                    let portal=exchange["dynamics"]["portal_insulin_pmol_kg"].as_f64().unwrap();
                    assert_eq!(secretion,0.5*portal);
                    if !shared && t==0. {
                        let multiplier=if hour==5 {1.1} else {1.};
                        close(exchange["insulin_pmol_l"].as_f64().unwrap(),25.49*multiplier);
                    }
                    secretion
                };
                close(sample(0.),sample(1e-6));
                sample(1.);
                sample(900.);
            }
        }
    }
}

#[test]
fn early_oral_signal_uses_post_first_pass_rate_once() {
    let eng = ResearchEngine::from_json(
        include_str!("../../../../../data/routes/research/research_graph.json"),
        include_str!("../../../../../data/routes/research/signatures_and_drugs.json"),
    )
    .unwrap();
    for (subject, kg) in [("female_ref", 60.), ("male_ref", 73.)] {
        let night = step_json(
            &eng,
            &json!({
                "subject":subject, "elapsed_seconds":43200, "emit_checkpoint":true,
                "neuro":{"circadian_hour":20},
                // This fixture explicitly selects two_pool in both post-fast arms.
                // Generate the historical reduced prelude even after default changes.
                "conservation_bus":{"maintenance_intake":"adaptive","metabolism":{
                    "glucose_model":"reduced","fasting":true}}
            })
            .to_string(),
        )
        .unwrap();
        let run = |seconds: f64, oral: bool, rate: f64, cp: &Value| {
            let mut q = json!({
                "subject":subject, "elapsed_seconds":seconds, "emit_checkpoint":true,
                "checkpoint":cp, "neuro":{"circadian_hour":20},
                "conservation_bus":{"maintenance_intake":"adaptive","metabolism":{
                    "glucose_model":"two_pool", "glucose_intake_mmol_h":rate
                }}
            });
            if oral {
                q["gi_transit"] =
                    json!({"meal_kcal":300,"digestible_carb_g":75,"meal_solid_fraction":0});
            }
            step_json(&eng, &q.to_string())
        };
        let cp = &night["life_checkpoint"];
        let oral = run(300., true, 0., cp).unwrap();
        let receipt = &oral["gi_transit"]["exchange"]["host_transfer"];
        assert_eq!(receipt["from_us"], ONSET);
        assert_eq!(receipt["through_us"], ONSET + 300_000_000);
        let mg = receipt["amounts"]["systemic_mg"].as_f64().unwrap();
        assert!(mg > 0.);
        let rate = mg / 180.16 * 12.; // five minutes of systemic input in mmol/h
        let matched = run(300., false, rate, cp).unwrap();
        assert!(run(300., true, rate, cp)
            .unwrap_err()
            .contains("duplicate glucose"));
        let inc = |r: &Value| {
            r["life_checkpoint"]["stage1"]["current"]["fed"][4]
                .as_str()
                .unwrap()
                .parse::<f64>()
                .unwrap()
        };
        assert_eq!(inc(&matched), 0.);
        // Current limitation: stage 1 holds the five-minute mean across
        // twenty 15 s midpoint updates. Independently solve the linear
        // filter for that held rate, without borrowing the GI tracer ISR.
        let appearance = mg / (kg * 5.);
        let h = 0.25_f64 / 7.;
        let decay = (1. - h + 0.5 * h * h).powi(20);
        close(inc(&oral), appearance / (appearance + 0.5) * (1. - decay));
        let stocks = "/conservation_bus/snapshot/stocks";
        let before = run(15., true, 0., cp).unwrap();
        let null = run(15., false, 0., cp).unwrap();
        assert_eq!(
            before.pointer(stocks).unwrap(),
            null.pointer(stocks).unwrap()
        );
        assert_eq!(inc(&before), 0.);
        let rest = run(285., true, 0., &before["life_checkpoint"]).unwrap();
        assert_eq!(rest.pointer(stocks).unwrap(), oral.pointer(stocks).unwrap());
        close(inc(&rest), inc(&oral));
    }
}

// Test against dimensionless dose fractions, independently of glucose
// disposal and of the clinical readouts.
#[test]
fn liquid_brake_has_continuous_water_and_texture_limits() {
    let omitted: GiTransitInput = serde_json::from_value(json!({
        "meal_kcal":300, "digestible_carb_g":75
    }))
    .unwrap();
    for male in [false, true] {
        let sample = |solid, water| {
            let q = GiTransitInput {
                meal_solid_fraction: solid,
                meal_water_ml: water,
                ..omitted.clone()
            };
            let (meal, report) = trace(male, &q, 1800.);
            let a = meal.receipt(ONSET, ONSET + 1_800_000_000);
            let x = &report["exchange"];
            let c = &x["carb_mg"];
            let w = &x["water_ml"];
            let t50 = report["stomach_breakdown"]["gastric_t50_min"]
                .as_f64()
                .unwrap();
            close(
                c["upper"].as_f64().unwrap() + c["small_bowel"].as_f64().unwrap() + a.portal_mg,
                75_000.,
            );
            close(
                a.portal_mg,
                a.systemic_mg + a.first_pass_storage_mg + a.first_pass_disposal_mg,
            );
            assert_eq!(w["dose"], water);
            close(w["residual"].as_f64().unwrap(), 0.);
            eprintln!(
                "male={male} solid={solid} water={water} portal={} systemic={} t50={t50}",
                a.portal_mg, a.systemic_mg
            );
            (a.portal_mg / 75_000., t50)
        };
        let liquid = sample(0., 0.);
        let mixed = sample(0.7, 0.);
        let drink = sample(0., 250.);
        let (default, _) = trace(male, &omitted, 1800.);
        close(
            default.receipt(ONSET, ONSET + 1_800_000_000).portal_mg / 75_000.,
            mixed.0,
        );
        for (solid, water, reference) in [
            (0., 1e-12, liquid),
            (1e-12, 0., liquid),
            (1e-12, 1e-12, liquid),
            (0.7, 1e-12, mixed),
            (1e-12, 250., drink),
            (1e-12, 50., sample(0., 50.)),
            (0., 100. - 1e-10, sample(0., 100.)),
        ] {
            let actual = sample(solid, water);
            close(actual.0, reference.0);
            assert_eq!(actual.1, reference.1);
        }
        assert_ne!(liquid, drink);
        assert_ne!(liquid, mixed);
        for solid in [0.01, 0.25, 0.5, 1.] {
            sample(solid, 0.);
        }
        sample(0.7, 250.);
    }
}

#[test]
fn legacy_meal_uses_one_gastric_law_through_zero_reads_and_later_receipts() {
    let eng = ResearchEngine::from_json(
        include_str!("../../../../../data/routes/research/research_graph.json"),
        include_str!("../../../../../data/routes/research/signatures_and_drugs.json"),
    ).unwrap();
    for subject in ["female_ref", "male_ref"] {
        let run = |seconds: f64, cp: &Value| {
            let mut q = json!({"subject":subject, "elapsed_seconds":seconds,
                               "emit_checkpoint":true, "checkpoint":cp});
            if cp.is_null() {
                // V1 partial gastric receipts predate the linear common brake.
                q["conservation_bus"] = json!({"maintenance_intake":"adaptive",
                    "metabolism":{"glucose_model":"reduced"}});
                q["gi_transit"] = json!({"meal_kcal":300,"digestible_carb_g":75,
                                         "meal_solid_fraction":0,"meal_water_ml":50});
            }
            step_json(&eng, &q.to_string()).unwrap()
        };
        // Both laws have exactly zero receipt before any pyloric outflow.
        // A positive-duration opening carries a version, a fresh meal does not.
        let mut old = run(7.5, &Value::Null)["life_checkpoint"].clone();
        let key = old["stage1"]["protocol"].as_str().unwrap();
        assert!(key.contains("meal-v2:0:"));
        old["stage1"]["protocol"] = json!(key.replace("meal-v2:", "meal-v1:"));
        let zero = run(0., &old);
        let first = run(1792.5, &zero["life_checkpoint"]);
        let next = run(12600., &first["life_checkpoint"]);
        let mg = |r: &Value| r["gi_transit"]["exchange"]["host_transfer"]["amounts"]["portal_mg"]
            .as_f64().unwrap();
        assert_eq!(mg(&zero), 0.);
        assert!(mg(&first) > mg(&run(1800., &Value::Null)) + 1000.);
        for r in [&zero, &first, &next] {
            assert!(r["life_checkpoint"]["stage1"]["protocol"].as_str().unwrap().contains("meal-v1:0:"));
        }
        let c = &next["gi_transit"]["exchange"]["carb_mg"];
        close(mg(&first)+mg(&next)+c["upper"].as_f64().unwrap()+c["small_bowel"].as_f64().unwrap(), 75_000.);
    }
}

#[test]
fn overlapping_liquid_labels_survive_split_and_zero_read() {
    let eng = ResearchEngine::from_json(
        include_str!("../../../../../data/routes/research/research_graph.json"),
        include_str!("../../../../../data/routes/research/signatures_and_drugs.json"),
    )
    .unwrap();
    for subject in ["female_ref", "male_ref"] {
        let run = |seconds: f64, cp: &Value| {
            let mut q = json!({
                "subject":subject,"elapsed_seconds":seconds,"emit_checkpoint":true,"checkpoint":cp
            });
            if cp.is_null() {
                q["conservation_bus"] = json!({"maintenance_intake":"adaptive","metabolism":{"glucose_model":"two_pool"}});
                q["gi_transit"] = json!({"meal_kcal":300,"digestible_carb_g":75,"meal_solid_fraction":0.05,
                    "meal_water_ml":50,"second_meal_min":6.125,"second_meal_carb_g":65});
            }
            step_json(&eng, &q.to_string()).unwrap()
        };
        let full = run(1800., &Value::Null);
        let left = run(952.375, &Value::Null);
        let zero = run(0., &left["life_checkpoint"]);
        let right = run(847.625, &zero["life_checkpoint"]);
        let stocks = "/conservation_bus/snapshot/stocks";
        assert_eq!(left.pointer(stocks).unwrap(), zero.pointer(stocks).unwrap());
        assert_eq!(
            full.pointer(stocks).unwrap(),
            right.pointer(stocks).unwrap()
        );
        let amounts = |r: &Value, k: &str| {
            r["gi_transit"]["exchange"]["host_transfer"]["amounts"][k]
                .as_f64()
                .unwrap()
        };
        for key in [
            "portal_mg",
            "systemic_mg",
            "first_pass_storage_mg",
            "first_pass_disposal_mg",
        ] {
            assert_eq!(amounts(&zero, key), 0.);
            close(
                amounts(&full, key),
                amounts(&left, key) + amounts(&right, key),
            );
        }
        let g = &full["gi_transit"]["exchange"];
        let c = &g["carb_mg"];
        close(
            c["upper"].as_f64().unwrap()
                + c["small_bowel"].as_f64().unwrap()
                + amounts(&full, "portal_mg"),
            140_000.,
        );
        close(g["water_ml"]["residual"].as_f64().unwrap(), 0.);
        assert_eq!(g["water_ml"]["dose"], 50.);
        assert_eq!(amounts(&full, "iv_insulin_pmol"), 0.);
        close(
            amounts(&full, "systemic_mg"),
            amounts(&full, "portal_mg") * GlucoseParams::adult(false).f,
        );
    }
}
