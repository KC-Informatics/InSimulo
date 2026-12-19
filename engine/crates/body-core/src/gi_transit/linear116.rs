//! Paired live-host regression. Development targets stay outside the binary.
use crate::living_body::step_json;
use crate::research::ResearchEngine;
use serde_json::{json, Value};

#[path = "substrate120.rs"]
mod substrate120;

const LINEAR: &str = "two_pool_linear";
const OLD: &str = "two_pool";
const RED: &str = "reduced";

fn engine() -> ResearchEngine {
    ResearchEngine::from_json(
        include_str!("../../../../../data/routes/research/research_graph.json"),
        include_str!("../../../../../data/routes/research/signatures_and_drugs.json"),
    )
    .unwrap()
}
fn meal(g: f64, v: f64) -> Value {
    json!({"meal_kcal":4.*g,"meal_solid_fraction":0.,"digestible_carb_g":g,"meal_water_ml":v})
}
fn request(
    s: &str,
    h: i32,
    sec: f64,
    save: &Value,
    model: &str,
    mut m: Value,
    gi: &Value,
) -> Value {
    if !model.is_empty() {
        m["glucose_model"] = json!(model);
    }
    let mut q = json!({"subject":s,"neuro":{"circadian_hour":32-h},"elapsed_seconds":sec,
        "checkpoint":save["life_checkpoint"],"emit_checkpoint":true,"report_renal_interval":true,
        "conservation_bus":{"maintenance_intake":"adaptive","metabolism":m}});
    if !gi.is_null() {
        q["gi_transit"] = gi.clone();
    }
    q
}
fn run(e: &ResearchEngine, q: Value) -> Value {
    step_json(e, &q.to_string()).unwrap()
}
fn n(v: &Value, key: &str) -> f64 {
    v[key].as_f64().unwrap_or_else(|| panic!("missing {key}"))
}
fn stock(v: &Value) -> &Value {
    &v["conservation_bus"]["snapshot"]["stocks"]
}
fn amount(v: &Value) -> [f64; 4] {
    let q = &v["gi_transit"]["exchange"]["host_transfer"]["amounts"];
    if q.is_null() {
        return [0.; 4];
    }
    [
        "portal_mg",
        "systemic_mg",
        "first_pass_storage_mg",
        "first_pass_disposal_mg",
    ]
    .map(|k| n(q, k))
}
fn carbon(v: &Value) -> f64 {
    let x = stock(v);
    n(x, "glucose_ecf_mmol")
        + n(x, "liver_glycogen_mmol")
        + n(x, "muscle_glycogen_mmol")
        + x["glucose_tissue_delta_mmol"].as_f64().unwrap_or_default()
}
fn observe(r: &Value) -> Value {
    let d = &r["conservation_bus"]["snapshot"]["derived"];
    let x = stock(r);
    json!({"G":n(d,"glucose_mg_dl"),"I":n(x,"insulin_plasma_pmol")/n(x,"plasma_volume_l"),
        "ph":n(d,"arterial_ph"),"ketone":n(d,"ketone_mmol_l"),
        "K":n(d,"serum_k_mmol_l"),"liver":n(x,"liver_glycogen_mmol"),"muscle":n(x,"muscle_glycogen_mmol")})
}

// Timing and carbon accounting on the shared host. Compare paired
// no-load reads, since the post-fast baseline itself changes with time.
#[test]
fn meal128_early_appearance_and_split() {
    let e = engine();
    for id in ["female_ref", "male_ref"] {
        let night = run(&e, request(id, 12, 43200., &Value::Null, "", json!({"fasting":true}), &Value::Null));
        let sample = |food: &Value, t, cp: &Value| run(&e, request(id, 12, t, cp, "", json!({}), food));
        for food in [meal(75., 0.), json!({"meal_kcal":404.,"digestible_carb_g":57.,"meal_solid_fraction":0.7})] {
            let mut prev = [0.; 4];
            let mut dg = Vec::new();
            for minutes in [15., 30., 45., 60., 90., 120., 240.] {
                let t = 60. * minutes;
                let host = sample(&food, t, &night);
                let sham = sample(&Value::Null, t, &night);
                dg.push(n(&observe(&host), "G") - n(&observe(&sham), "G"));
                let now = amount(&host);
                for k in 0..4 { assert!(now[k] >= prev[k]); }
                assert!(now[0] <= n(&food, "digestible_carb_g") * 1000.);
                assert!((now[0] - now[1] - now[2] - now[3]).abs() / 180.16 < 1e-12);
                assert!(n(&host["conservation_bus"]["audit"], "max_mass_balance_residual") < 1e-12);
                if minutes == 120. {
                    let cut = 1021.625;
                    let part = sample(&food, cut, &night);
                    let read = sample(&food, 0., &part);
                    let tail = sample(&food, t - cut, &read);
                    assert_eq!(amount(&read), [0.; 4]);
                    assert_eq!(read["life_checkpoint"]["stage1"]["current"], part["life_checkpoint"]["stage1"]["current"]);
                    assert_eq!(host["life_checkpoint"]["stage1"]["current"], tail["life_checkpoint"]["stage1"]["current"]);
                    for k in 0..4 {
                        assert!((amount(&part)[k] + amount(&tail)[k] - now[k]).abs() / 180.16 < 1e-12);
                    }
                }
                prev = now;
            }
            assert!(dg[1] > dg[0] && dg[2] > dg[3] && dg[3] > dg[4], "{id} {dg:?}");
            if n(&food, "meal_solid_fraction") > 0. { assert!(dg[1] > dg[2]); }
        }
    }
}

#[test]
fn meal129_sieving_and_receipts_survive_fractional_read() {
    let e = engine();
    for id in ["female_ref", "male_ref"] {
        let mut last_half = 0.;
        let mut last_portal = f64::INFINITY;
        for solid in [0., 0.5, 1.] {
            let mut food = meal(75., 300.);
            food["meal_solid_fraction"] = json!(solid);
            let sample = |sec, cp: &Value| run(&e, request(id, 12, sec, cp, LINEAR, json!({}), &food));
            let direct = sample(1800., &Value::Null);
            let half = n(&direct["gi_transit"]["stomach_breakdown"], "gastric_t50_min");
            let portal = amount(&direct)[0];
            assert!(half > last_half && portal > 0. && portal < last_portal);
            last_half = half;
            last_portal = portal;
            let part = sample(613.125, &Value::Null);
            let zero = sample(0., &part);
            let rest = sample(1186.875, &zero);
            assert_eq!(amount(&zero), [0.; 4]);
            assert_eq!(stock(&part), stock(&zero));
            assert_eq!(direct["life_checkpoint"]["stage1"]["current"], rest["life_checkpoint"]["stage1"]["current"]);
            for v in [&part, &zero, &rest] {
                assert!(v["life_checkpoint"]["stage1"]["protocol"].as_str().unwrap().contains("linear:solution-v5:"));
            }
            for ((a, b), c) in amount(&part).into_iter().zip(amount(&rest)).zip(amount(&direct)) {
                assert!((a + b - c).abs() / 180.16 < 1e-12);
            }
        }
    }
}

#[test]
fn clearance127_liquid_appearance_and_recovery() {
    let e = engine();
    for s in ["female_ref", "male_ref"] {
        let night = run(&e, request(s, 12, 43200., &Value::Null, "", json!({"fasting":true}), &Value::Null));
        for water in [0., 296.] {
            let food = meal(75., water);
            let go = |sec, cp: &Value| run(&e, request(s, 12, sec, cp, "", json!({}), &food));
            let hour = go(3600., &night);
            let end = go(7200., &night);
            let a = amount(&hour);
            let b = amount(&end);
            assert!(a[0] > b[0] - a[0] && b[0] > a[0]);
            assert!(n(&observe(&end), "G") < n(&observe(&hour), "G"));
            let split = go(1723.625, &night);
            let read = go(0., &split);
            let tail = go(7200. - 1723.625, &read);
            assert_eq!(amount(&read), [0.; 4]);
            let state = |r: &Value| r["life_checkpoint"]["stage1"]["current"].clone();
            assert_eq!(state(&read), state(&split));
            assert_eq!(state(&tail), state(&end));
            for j in 0..4 {
                assert!((amount(&split)[j] + amount(&tail)[j] - b[j]).abs() < 1e-8);
            }
            for v in [&hour, &end, &split, &read, &tail] {
                let bus = &v["conservation_bus"];
                for key in ["max_n_residual_mmol", "max_c6_residual_mmol"] {
                    assert!(n(&bus["nitrogen_balance"], key).abs() < 1e-12);
                }
                assert!(n(&bus["audit"], "max_mass_balance_residual").abs() < 1e-12);
            }
        }
    }
}

#[test]
fn linear_host_comparisons() {
    let e = engine();
    for s in ["female_ref", "male_ref"] {
        for model in [RED, OLD, LINEAR] {
            for pre in [RED, model] {
                for (case, h, g, w) in [
                    ("50", 12, 50., 225.),
                    ("75", 12, 75., 0.),
                    ("100", 13, 100., 360.),
                    ("sham12", 12, 0., 0.),
                    ("sham13", 13, 0., 0.),
                ] {
                    let night = run(
                        &e,
                        request(
                            s,
                            h,
                            h as f64 * 3600.,
                            &Value::Null,
                            pre,
                            json!({"fasting":true}),
                            &Value::Null,
                        ),
                    );
                    let gi = if g > 0. { meal(g, w) } else { Value::Null };
                    let leg = |sec, x: &Value, controller| {
                        run(
                            &e,
                            request(s, h, sec, x, controller, json!({"fasting":false}), &gi),
                        )
                    };
                    let mut prev = night.clone();
                    let mut q = [0.; 4];
                    let mut last = 0;
                    for t in (0..=360).step_by(5).filter(|x| *x <= 90 || x % 15 == 0) {
                        let r = leg(((t - last) * 60) as f64, &prev, model);
                        let bus = &r["conservation_bus"];
                        if model == RED {
                            assert!(bus["glucose_model"].is_null());
                        } else {
                            assert_eq!(bus["glucose_model"], model);
                        }
                        let b = &bus["audit"]["boundary"];
                        let dc = carbon(&r) - carbon(&prev) - n(b, "glucose_equiv_mmol");
                        let di = n(stock(&r), "insulin_plasma_pmol")
                            - n(stock(&prev), "insulin_plasma_pmol")
                            - n(b, "insulin_pmol");
                        let u = amount(&r);
                        for j in 0..4 {
                            q[j] += u[j];
                        }
                        let a = n(&bus["audit"], "max_mass_balance_residual");
                        println!(
                            "R116 {}",
                            json!({"s":s,"pre":pre,"model":model,"case":case,"t":t,"dc":dc,"di":di,
                            "q":q,"audit":a,"y":observe(&r),"urine":n(&r["renal_interval"],"glucose_mmol")})
                        );
                        assert!(dc.abs() < 1e-8 && di.abs() < 1e-8 && a < 1e-12);
                        assert!((q[0] - q[1] - q[2] - q[3]).abs() < 1e-7);
                        if t == 0 {
                            assert_eq!(stock(&night), stock(&r));
                        }
                        prev = r;
                        last = t;
                    }
                    let direct = leg(21600., &night, model);
                    let part = leg(1073.625, &night, model);
                    let resume = |sec, save: &Value| {
                        run(
                            &e,
                            json!({"subject":s,"checkpoint":save["life_checkpoint"],
                        "neuro":{"circadian_hour":32-h},"elapsed_seconds":sec,"emit_checkpoint":true}),
                        )
                    };
                    let z = resume(0., &part);
                    let tail = resume(21600. - 1073.625, &z);
                    assert_eq!(stock(&part), stock(&z));
                    assert_eq!(amount(&z), [0.; 4]);
                    assert_eq!(stock(&direct), stock(&prev));
                    assert_eq!(stock(&tail), stock(&direct));
                    for j in 0..4 {
                        assert!((amount(&part)[j] + amount(&tail)[j] - q[j]).abs() < 1e-7);
                        assert!((amount(&direct)[j] - q[j]).abs() < 1e-7);
                    }
                    println!("RESTART116 {s} {pre} {model} {case}");
                }
                if model == RED {
                    break;
                }
            }
        }
    }
}

#[test]
fn linear_backgrounds() {
    let e = engine();
    for s in ["female_ref", "male_ref"] {
        for model in [RED, OLD, LINEAR] {
            let fresh = |sec, m| request(s, 12, sec, &Value::Null, model, m, &Value::Null);
            for (case, sec, m) in [
                ("rest", 86400., json!({})),
                ("fast", 86400., json!({"fasting":true})),
                ("systemic", 7200., json!({"glucose_intake_mmol_h":150.})),
                ("work", 3600., json!({"exercise":0.5})),
                (
                    "deficit",
                    43200.,
                    json!({"insulin_deficiency":0.75,"fasting":true}),
                ),
                (
                    "loss",
                    43200.,
                    json!({"insulin_deficiency":1.,"fasting":true}),
                ),
            ] {
                let r = run(&e, fresh(sec, m.clone()));
                let p = run(&e, fresh(2431.123, m.clone()));
                let tail = run(
                    &e,
                    request(s, 12, sec - 2431.123, &p, "", m.clone(), &Value::Null),
                );
                assert_eq!(stock(&tail), stock(&r));
                if case == "deficit" {
                    let mut q = fresh(sec, json!({"fasting":true}));
                    q["systemic_clinical"] = json!({"t1d_insulin_deficiency":0.75});
                    let x = run(&e, q);
                    assert_eq!(stock(&r), stock(&x));
                    if model != RED {
                        assert_eq!(
                            x["systemic_clinical"]["dka_acid_base"]["status"],
                            "insulin_deficiency_challenge"
                        );
                    }
                }
                let recovered = run(&e, request(s, 12, 14400., &r, "", json!({}), &Value::Null));
                println!(
                    "BG116 {}",
                    json!({"s":s,"model":model,"case":case,"sec":sec,"y":observe(&r),
                   "recovery":observe(&recovered),"audit":r["conservation_bus"]["audit"]["max_mass_balance_residual"]})
                );
            }
        }
    }
}

#[test]
fn linear_guards() {
    let e = engine();
    for s in ["female_ref", "male_ref"] {
        let start = run(
            &e,
            request(
                s,
                12,
                43200.,
                &Value::Null,
                LINEAR,
                json!({"fasting":true}),
                &Value::Null,
            ),
        );
        let after = |g: &Value, model: &str, met| request(s, 12, 7200., &start, model, met, g);
        let null = run(&e, after(&Value::Null, "", json!({})));
        let zero = run(&e, after(&meal(0., 0.), LINEAR, json!({})));
        assert_eq!(stock(&zero), stock(&null));
        let mut last = 0.;
        for grams in [1e-9, 0.001] {
            let r = run(&e, after(&meal(grams, 0.), "", json!({})));
            assert_eq!(r["conservation_bus"]["glucose_model"], LINEAR);
            let dg = n(&observe(&r), "G") - n(&observe(&null), "G");
            println!("TINY116 {s} {grams} {dg} {}", amount(&r)[1]);
            assert!(dg.abs() < if grams < 0.001 { 1e-7 } else { 0.01 });
            assert!(amount(&r)[1] > last);
            last = amount(&r)[1];
        }
        let full = meal(50., 225.);
        for wrong in [RED, OLD, "typo"] {
            assert!(step_json(&e, &after(&full, wrong, json!({})).to_string()).is_err());
        }
        for met in [json!({"fasting":true}), json!({"glucose_intake_mmol_h":1.})] {
            assert!(step_json(&e, &after(&full, "", met).to_string()).is_err());
        }
        let mut tamper = after(&full, "", json!({}));
        tamper["checkpoint"]["stage1"]
            .as_object_mut()
            .unwrap()
            .remove("linear_meal_controller");
        assert!(step_json(&e, &tamper.to_string()).is_err());
        let mut timed = full.clone();
        timed["elapsed_minutes"] = json!(30.);
        assert_eq!(stock(&run(&e, after(&timed, "", json!({})))), stock(&null));
        let fresh = |m| request(s, 12, 1073.625, &Value::Null, m, json!({}), &full);
        let reduced = run(&e, fresh(RED));
        let default = run(&e, fresh(""));
        assert_eq!(default["conservation_bus"]["glucose_model"], LINEAR);
        assert_eq!(stock(&default), stock(&run(&e, fresh(LINEAR))));
        assert!(reduced["conservation_bus"]["glucose_model"].is_null());
        let selected = run(&e, fresh(OLD));
        for r in [&reduced, &selected] {
            let q = request(s, 12, 0., r, LINEAR, json!({}), &full);
            assert!(step_json(&e, &q.to_string()).is_err());
        }
        // The preference-only control needs a passive host in both arms.
        let mut implicit = json!({"subject":s,"elapsed_seconds":7200.,
            "emit_checkpoint":true,"daily_life":{"enabled":false}});
        let plain = run(&e, implicit.clone());
        implicit["conservation_bus"] = json!({"metabolism":{"glucose_model":LINEAR}});
        let forced = run(&e, implicit);
        println!(
            "PASSIVE116 {s} ordinary_active={} candidate_active={}",
            plain["life_checkpoint"]["stage1"].is_object(),
            forced["life_checkpoint"]["stage1"].is_object()
        );
        assert!(plain["life_checkpoint"]["stage1"].is_null());
        assert!(forced["life_checkpoint"]["stage1"].is_null());
        assert_eq!(serde_json::to_vec(&plain).unwrap(), serde_json::to_vec(&forced).unwrap());
        let insulin = json!([{"id":"insulin"}]);
        let mut unexposed = json!({"subject":s,"elapsed_seconds":0.,
            "systemic_clinical":{"t1d_insulin_deficiency":0.92,"dka_fluids_given":true},
            "conservation_bus":{"metabolism":{"glucose_model":LINEAR}}});
        let initial = run(&e, unexposed.clone());
        unexposed["drugs"] = insulin.clone();
        let at_zero = run(&e, unexposed);
        assert_eq!(stock(&initial), stock(&at_zero));
        assert_eq!(at_zero["systemic_clinical"]["dka_acid_base"]["status"],
            "insulin_deficiency_challenge");
        for challenge in [
            json!({"gi_transit":full}),
            json!({"systemic_clinical":{"t1d_insulin_deficiency":1.}}),
            json!({"drugs":insulin}),
        ] {
            let mut q = json!({"subject":s,"elapsed_seconds":7200.,"emit_checkpoint":true,
                "conservation_bus":{"metabolism":{"glucose_model":LINEAR}}});
            q.as_object_mut().unwrap().extend(challenge.as_object().unwrap().clone());
            let active = run(&e, q);
            assert_eq!(active["conservation_bus"]["glucose_model"], LINEAR);
            assert!(active["life_checkpoint"]["stage1"].is_object());
        }
    }
}

// Optional cross-build check using only synthetic saves generated by legacy.mjs.
// The same-version tests above are independent of external files.
#[test]
fn linear_cross_build() {
    let Some(path) = std::env::var_os("KC_LINEAR_OLD") else {
        println!("Legacy fixture unavailable; cross-build portion skipped");
        return;
    };
    let old: Value = serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap();
    let e = engine();
    let cases = old["cases"].as_array().unwrap();
    assert_eq!(cases.len(), 4);
    for c in cases {
        let mut q = c["request"].clone();
        let z = run(&e, q.clone());
        // The legacy meal is already 1073.625 s old. Compare uninterrupted
        // continuation from that exact saved state to a zero-read and an
        // off-grid checkpoint. A fresh day would have different prehistory.
        let duration = 7200. - 1073.625;
        q["elapsed_seconds"] = json!(duration);
        let tail = run(&e, q.clone());
        q["checkpoint"] = z["life_checkpoint"].clone();
        let after_read = run(&e, q.clone());
        assert_eq!(stock(&tail), stock(&after_read));
        assert_eq!(amount(&tail), amount(&after_read));
        let split = 1103.375;
        q["elapsed_seconds"] = json!(split);
        let leg = run(&e, q.clone());
        q["checkpoint"] = leg["life_checkpoint"].clone();
        q["elapsed_seconds"] = json!(duration - split);
        let resumed = run(&e, q);
        assert_eq!(stock(&tail), stock(&resumed));
        // Phase 2A transfers 480 mmol K per kg muscle protein from ECF
        // to ICF. The Cl counterion and renal outflow change with it.
        // Close the live exchanges rather than pinning obsolete stocks.
        let mut residual = 0_f64;
        for (from, to) in [(&z, &tail), (&z, &leg), (&leg, &resumed)] {
            let audit = &to["conservation_bus"]["audit"];
            let edge = &audit["boundary"];
            let delta = |k| n(stock(to), k) - n(stock(from), k);
            let k = delta("potassium_ecf_mmol") + delta("potassium_icf_mmol");
            residual = residual.max((k - n(edge, "potassium_mmol")).abs())
                .max((delta("chloride_ecf_mmol") - n(edge, "chloride_mmol")).abs());
            assert!(n(audit, "max_ion_balance_residual") < 1e-12);
        }
        assert!(residual < 1e-8, "K/Cl closure {residual:e}");
        assert!(n(stock(&tail), "muscle_protein_delta_kg") > 0.);
        assert!(n(stock(&tail),"potassium_icf_mmol") > n(&c["tail"],"potassium_icf_mmol"));
        for j in 0..4 {
            assert!((amount(&leg)[j] + amount(&resumed)[j] - amount(&tail)[j]).abs() < 1e-8);
        }
        let mut worst = 0_f64;
        // Build 115 predates the four energy and five mineral deltas.
        // Keep every old key and value, and require exact receipt keys.
        const NEW_STOCKS: [&str; 9] = [
            "urea_tbw_delta_mmol", "amino_acid_ecf_delta_mmol",
            "muscle_protein_delta_kg", "adipose_tg_delta_kg",
            "po4_ecf_delta_mmol", "po4_icf_delta_mmol", "mg_ecf_delta_mmol",
            "mg_icf_delta_mmol", "ca_ecf_delta_mmol",
        ];
        for (actual, prior, stocks, legacy_values) in [
            (stock(&z), &c["left"], true, true),
            (stock(&tail), &c["tail"], true, false),
            (
                &tail["gi_transit"]["exchange"]["host_transfer"]["amounts"],
                &c["q"],
                false, true,
            ),
        ] {
            let old = prior.as_object().unwrap();
            for (k, v) in actual.as_object().unwrap() {
                if !old.contains_key(k) {
                    assert!(stocks && NEW_STOCKS.contains(&k.as_str()) && v.is_number(),
                        "unexpected legacy extension {k}={v}");
                }
            }
            for (k, v) in old {
                assert!(actual.get(k).is_some(), "missing legacy field {k}");
                if let Some(value) = v.as_f64() {
                    let observed = n(actual, k);
                    assert!(observed.is_finite());
                    if !legacy_values && (observed - value).abs() >= 1e-8 {
                        println!("TAIL124C {} {} {k} diff={:e}", c["subject"], c["glucose_model"], observed-value);
                    }
                    if legacy_values {
                        worst = worst.max((observed - value).abs());
                    }
                } else {
                    assert_eq!(&actual[k], v);
                }
            }
        }
        println!("OLD116 {} {} {worst} closure={residual:e}", c["subject"], c["glucose_model"]);
        assert!(worst < 1e-8);
    }
}

// A direct pmol/h request and the catalog source must enter only once.
#[test]
fn catalog121_matches_source_and_preserves_legacy_units() {
    let e = engine();
    for (s, kg) in [("female_ref", 60.), ("male_ref", 73.)] {
        for model in [RED, OLD, LINEAR] {
            let rate = if model == LINEAR { 36. * kg } else { 900. };
            let mut direct = json!({"subject":s,"elapsed_seconds":7200.,
                "conservation_bus":{"metabolism":{"glucose_model":model,"insulin_deficiency":1.,
                "insulin_infusion_pmol_h":rate}}});
            let a = run(&e, direct.clone());
            direct["conservation_bus"]["metabolism"]["insulin_infusion_pmol_h"] = json!(0.);
            direct["drugs"] = json!([{"id":"insulin"}]);
            let b = run(&e, direct);
            assert_eq!(stock(&a), stock(&b));
            println!("UNIT121 {s} {model} {rate}");
        }
        for loss in [0., 0.92, 1.] {
            for start in [0., 0.5] {
                let mut save = Value::Null;
                let mut last = 0.;
                for t in [0., 0.25, 0.5, 1., 2., 4., 6., 12., 12.25, 13., 16., 18., 24., 28., 36., 48.] {
                    let req = |seconds: f64, cp: &Value| json!({"subject":s,
                        "elapsed_seconds":seconds,"emit_checkpoint":true,"checkpoint":cp,
                        "systemic_clinical":{"t1d_insulin_deficiency":loss,"dka_fluids_given":true},
                        "conservation_bus":{"metabolism":{"glucose_model":LINEAR}},
                        "drugs":[{"id":"insulin","start_day":start}]});
                    let q = req((t-last)*3600., &save);
                    let r = run(&e, q);
                    if t == 12. && start > 0. && loss > 0. {
                        let mut plain = req(t*3600., &Value::Null);
                        plain["drugs"] = json!([]);
                        assert_eq!(stock(&run(&e, plain)), stock(&r));
                    }
                    if t == 48. {
                        assert_eq!(stock(&run(&e, req(t*3600., &Value::Null))), stock(&r));
                    }
                    let y = if r["conservation_bus"]["glucose_model"] == LINEAR {
                        observe(&r)
                    } else { Value::Null };
                    println!("UNITCURVE121 {}", json!({"s":s,"loss":loss,"start":start,"t":t,"y":y}));
                    save = r["life_checkpoint"].clone();
                    last = t;
                }
            }
        }
    }
}

#[test]
fn future_insulin_does_not_enroll_an_active_renal_host() {
    let e = engine();
    for subject in ["female_ref", "male_ref"] {
        for days in [1, 2] {
            // Isolate the renal assay. Ordinary living days already enroll
            // the glucose owner for meals, before any exogenous insulin.
            let mut q = json!({"subject":subject,"horizon_days":days,"emit_checkpoint":true,
                "daily_life":{"enabled":false},"drugs":[{"id":"furosemide","start_day":0.}]});
            let control = run(&e, q.clone());
            q["drugs"].as_array_mut().unwrap().push(json!({"id":"insulin","start_day":2.}));
            let future = run(&e, q);
            assert!(future["life_checkpoint"]["stage1"].is_object());
            assert!(future["conservation_bus"]["glucose_model"].is_null());
            assert!(serde_json::to_vec(&future).unwrap() == serde_json::to_vec(&control).unwrap(),
                "{subject} day {days} changed before exposure: {:?}",
                future.as_object().unwrap().keys().filter(|k| future[*k] != control[*k]).collect::<Vec<_>>());
        }
    }
}

#[test]
fn default121_onset_and_legacy() {
    let e = engine();
    for s in ["female_ref", "male_ref"] {
        let req = |sec, cp: &Value, model, met, meal: &Value| request(s, 12, sec, cp, model, met, meal);
        let fast = json!({"fasting":true});
        let none = Value::Null;
        for (duration,met) in [(43200.,fast.clone()),(187200.,fast.clone()),(259200.,fast.clone()),
            (43200.,json!({"insulin_deficiency":1.,"fasting":true})),
            (7200.,json!({"glucose_intake_mmol_h":150.})),
            (3600.,json!({"exercise":0.5}))] {
            let a = run(&e, req(duration,&none,"",met.clone(),&none));
            let b = run(&e, req(duration,&none,LINEAR,met,&none));
            assert_eq!(a["conservation_bus"]["glucose_model"], LINEAR);
            assert_eq!(stock(&a),stock(&b));
        }
        let oral = meal(75.,0.);
        for model in [RED, OLD, LINEAR, ""] {
            let night = run(&e,req(43200.,&none,model,fast.clone(),&none));
            let a = run(&e,req(1073.625,&night,"",json!({}),&oral));
            let z = run(&e,req(0.,&a,"",json!({}),&oral));
            let b = run(&e,req(7200.-1073.625,&z,"",json!({}),&oral));
            let control = if model.is_empty() { LINEAR } else { model };
            let expected = run(&e,req(7200.,&night,control,json!({}),&oral));
            assert_eq!(stock(&a),stock(&z));
            assert_eq!(stock(&expected),stock(&b));
        }
        for insulin in [false,true] {
            let mut q = json!({"subject":s,"horizon_days":2,"systemic_clinical":{
                "t1d_insulin_deficiency":0.92,"dka_fluids_given":true}});
            if insulin { q["drugs"] = json!([{"id":"insulin","dose_scale":1.}]); }
            let default = run(&e,q.clone());
            q["conservation_bus"] = json!({"metabolism":{"glucose_model":LINEAR}});
            let explicit = run(&e,q);
            assert_eq!(stock(&default),stock(&explicit));
            assert_eq!(default["systemic_clinical"]["dka_acid_base"],
                explicit["systemic_clinical"]["dka_acid_base"]);
        }
        println!("DEFAULT121 {s} matched");
    }
}

// Read the original quarter-hour crossings with the actual delayed
// catalog edge. Record every miss for comparison against the JS criteria.
#[test]
fn delayed121_crossover() {
    let e = engine();
    for subject in ["female_ref", "male_ref"] {
        for loss in [0.9, 0.95, 1.] {
            let q = |sec, cp: &Value| json!({"subject":subject,"elapsed_seconds":sec,
                "checkpoint":cp,"emit_checkpoint":true,"report_renal_interval":true,
                "systemic_clinical":{"t1d_insulin_deficiency":loss},
                "drugs":[{"id":"insulin","start_day":0.5}]});
            let mut r = run(&e, q(43200., &Value::Null));
            let mut plain = q(43200., &Value::Null);
            plain["drugs"] = json!([]);
            assert_eq!(stock(&r), stock(&run(&e, plain)));
            let mut ketone = n(&observe(&r),"ketone");
            let mut steps = 0;
            let mut lowest = n(&observe(&r),"G");
            while steps < 80 && ketone >= 1. {
                r = run(&e,q(900., &r["life_checkpoint"]));
                let y = observe(&r);
                let value = n(&y,"ketone");
                assert!(value < ketone);
                ketone = value;
                lowest = lowest.min(n(&y,"G"));
                steps += 1;
            }
            let hours = steps as f64 / 4.;
            let direct = run(&e,q(43200.+3600.*hours,&Value::Null));
            assert_eq!(stock(&direct),stock(&r));
            println!("CROSS121 {subject} {loss} {hours} {lowest}");
        }
    }
}

// Read the synthetic 24 h public panel as a default-compatibility probe.
// Report conflicting contracts separately. Keep established tests untouched.
#[test]
fn linear_panel_compatibility() {
    let e = engine();
    for s in ["female_ref", "male_ref"] {
        for model in [RED, OLD, LINEAR] {
            for mode in ["baseline", "support", "combined", "preset", "preset_alt"] {
                let mut q = json!({"subject":s,"horizon_days":1,
                  "systemic_clinical":{"t1d_insulin_deficiency":1.,"dka_fluids_given":mode!="baseline"}});
                q["conservation_bus"] = json!({"metabolism":{"glucose_model":model}});
                // Also use the exact 48 h public preset, a different challenge.
                if mode.starts_with("preset") {
                    q["horizon_days"] = json!(2);
                    q["systemic_clinical"]["t1d_insulin_deficiency"] = json!(0.92);
                }
                if mode == "preset_alt" {
                    q["drugs"] = json!([{"id":"insulin","dose_scale":1.0}]);
                }
                if mode == "combined" {
                    q["drugs"] = json!([{"id":"insulin"}]);
                }
                let r = run(&e, q);
                let a = &r["systemic_clinical"]["dka_acid_base"];
                let risk = n(
                    &r["acute_clinical"]["heart_arrhythmia_and_thrombus"],
                    "acidosis_cardiac_depression_risk",
                );
                let d = &r["conservation_bus"]["snapshot"]["derived"];
                assert_eq!(a["arterial_ph"], d["arterial_ph"]);
                assert_eq!(a["beta_hydroxybutyrate_mmol_l"], d["ketone_mmol_l"]);
                println!(
                    "PANEL116 {}",
                    json!({"s":s,"model":model,"mode":mode,
                    "ph":n(a,"arterial_ph"),"ketone":n(a,"beta_hydroxybutyrate_mmol_l"),
                    "G":n(a,"glucose_mg_dl"),"status":a["status"],"cardiac":risk,
                    "insulin_pmol_l":observe(&r)["I"]})
                );
            }
        }
    }
}

// Paired active and zero-carbohydrate courses. No human outcomes enter these tests.
#[test]
fn appearance122() {
    use crate::bus_metabolism_acidbase::{FUEL_TRACE, RENAL_TRACE};
    for s in ["female_ref", "male_ref"] {
        for (label, h, grams, ml) in [
            ("50", 12, 50., 225.),
            ("75", 12, 75., 0.),
            ("100", 13, 100., 360.),
            ("oba", 10, 75., 225.),
        ] {
            // Repeated null courses can reuse a cached prefix and skip
            // the test-only flux observer. Start each pair on a fresh thread.
            std::thread::Builder::new().stack_size(32 * 1024 * 1024).spawn(move || {
                let eng = engine();
                let night = run(&eng, request(s, h, h as f64 * 3600., &Value::Null, "",
                    json!({"fasting":true}), &Value::Null));
                for g in [0., grams] {
                    let gi = meal(g, ml);
                    let mut prev = night.clone();
                    for t in (0..=360).step_by(5) {
                        RENAL_TRACE.with(|slot| slot.set(0.));
                        FUEL_TRACE.with(|slot| slot.set(Some([0.; 12])));
                        let dt = if t == 0 { 0. } else { 300. };
                        let r = run(&eng, request(s, h, dt, &prev, "", json!({}), &gi));
                        let trace = FUEL_TRACE.with(|slot| slot.take().unwrap());
                        assert!((trace[0] * 3600. - dt).abs() < 1e-8);
                        let b = &r["conservation_bus"];
                        assert_eq!(b["glucose_model"], LINEAR);
                        let residual = n(&b["audit"],"max_mass_balance_residual");
                        assert!(residual < 1e-12);
                        let dc = carbon(&r) - carbon(&prev) - n(&b["audit"]["boundary"],"glucose_equiv_mmol");
                        assert!(dc.abs() < 1e-8);
                        let renal = RENAL_TRACE.with(|slot| slot.get());
                        assert!(trace[1] >= renal && renal >= 0. && trace[2] >= 0.);
                        assert!(n(stock(&r),"liver_glycogen_mmol") >= 0.);
                        assert!(n(stock(&r),"muscle_glycogen_mmol") >= 0.);
                        let dose = amount(&r);
                        assert!((trace[4]*180.16 - dose[1]).abs() < 1e-7);
                        if t == 0 { assert_eq!(stock(&r), stock(&night)); }
                        println!("APPEAR122 {}",json!({"s":s,"case":label,"grams":g,"t":t,
                            "y":observe(&r),"trace":trace,"renal":renal,"mg":dose,"audit":residual,"dc":dc,
                            "blood":n(stock(&r),"glucose_ecf_mmol"),
                            "tissue":stock(&r)["glucose_tissue_delta_mmol"],
                            "urine":n(&r["renal_interval"],"glucose_mmol")}));
                        prev = r;
                    }
                    let direct = run(&eng, request(s, h, 21600., &night, "", json!({}), &gi));
                    assert_eq!(stock(&direct), stock(&prev));
                }
            }).unwrap().join().unwrap();
        }
    }
}

// Scheduled-meal glucose/insulin bit pairs from b3380285, independently
// reproduced on e5e94dec. Retain all 9 samples per sex and condition,
// plus an actual fractional JSON checkpoint and zero-duration read.
#[test]
fn b124c_ogtt_roundtrip_bits() {
    use std::fmt::Write;
    let e = ResearchEngine::from_json_with_odes(
        include_str!("../../../../../data/routes/research/research_graph.json"),
        include_str!("../../../../../data/routes/research/signatures_and_drugs.json"),
        Some(include_str!("../../../../../data/routes/research/ode_bridges.json")),
    ).unwrap();
    for (id, wet, expected) in [
        ("female_ref", false, "7b54e5658f9ed49078f8811cc1ff3ff38a6bcb0d5b0d3db750883ea845c388f4"),
        ("female_ref", true, "11e4fca7c480b79497e3f9fb9acea32f1afb66572b64b793867c9458607d8b95"),
        ("male_ref", false, "de4239f0467ca4005dd7d99ca9a3a3875d1979a751e45e1019f1fcdd396a34c3"),
        ("male_ref", true, "d0c075a7349b3239201e011a15748241cc176ffa6799ae380c7e733bc1ccb867"),
    ] {
        let mut bits = String::new();
        for min in [0, 5, 15, 30, 60, 90, 120, 180, 240] {
            let mut food = json!({"minute":0,"carb_g":75,"fat_g":0,"protein_g":0,
                "sodium_mmol":0,"potassium_mmol":0});
            if wet {
                food["water_ml"] = json!(300.);
                food["fibre_g"] = json!(0.);
            }
            let mut q = json!({"subject":id,"elapsed_seconds":min*60,
                "daily_life":{"enabled":true,"meals":[food]}});
            if wet {
                q["daily_life"]["nutrition"] = json!("custom");
                q["daily_life"]["drinks"] = json!([]);
                q["elapsed_seconds"] = json!(min as f64 * 60.);
            }
            if min == 120 {
                let mut start = q.clone();
                let cut = 1723.625;
                start["elapsed_seconds"] = json!(cut);
                start["emit_checkpoint"] = json!(true);
                let part = run(&e, start);
                let restart = |from: &Value, seconds| run(&e, json!({
                    "subject":id,"elapsed_seconds":seconds,"emit_checkpoint":true,
                    "checkpoint":from["life_checkpoint"]
                }));
                let read = restart(&part, 0.);
                assert_eq!(stock(&part), stock(&read));
                let tail = restart(&read, 7200. - cut);
                assert_eq!(stock(&run(&e, q.clone())), stock(&tail));
            }
            let v = run(&e, q);
            let g = n(&v["conservation_bus"]["snapshot"]["derived"], "glucose_mg_dl");
            let i = n(stock(&v), "insulin_plasma_pmol") / n(stock(&v), "plasma_volume_l");
            println!("BITS124C {id} {wet} {min} {} {}", g.to_bits(), i.to_bits());
            writeln!(bits, "{} {}", g.to_bits(), i.to_bits()).unwrap();
        }
        assert_eq!(crate::sha256::sha256_hex(bits.as_bytes()), expected, "{id} wet={wet}");
    }
}
