use crate::{living_body::step_json, research::ResearchEngine};
use serde_json::{json, Value};

fn engine() -> ResearchEngine {
    ResearchEngine::from_json(
        include_str!("../../../../../../data/routes/research/research_graph.json"),
        include_str!("../../../../../../data/routes/research/signatures_and_drugs.json"),
    )
    .unwrap()
}

fn query(e: &ResearchEngine, subject: &str, seconds: f64, mut q: Value, cp: &Value) -> Value {
    q["subject"] = json!(subject);
    q["elapsed_seconds"] = json!(seconds);
    q["emit_checkpoint"] = json!(true);
    q["checkpoint"] = cp.clone();
    let r = step_json(e, &q.to_string()).unwrap();
    if let Some(a) = r
        .pointer("/conservation_bus/audit/max_mass_balance_residual")
        .and_then(Value::as_f64)
    {
        assert!(a < 1e-12, "{a}");
    }
    r
}
fn fast() -> Value {
    json!({"conservation_bus":{"maintenance_intake":"adaptive","metabolism":{"fasting":true}}})
}
fn meal() -> Value {
    json!({"conservation_bus":{"maintenance_intake":"adaptive"},"gi_transit":{"meal_kcal":300.,"digestible_carb_g":75.,"meal_solid_fraction":0.}})
}

#[test]
fn matched_host123() {
    let e = engine();
    for subject in ["female_ref", "male_ref"] {
        let run = |s, q, cp: &Value| query(&e, subject, s, q, cp);
        let plain = run(3600., json!({"daily_life":{"enabled":false}}), &Value::Null);
        assert!(plain.get("cellular_bioenergetics").is_none());
        let rest = run(3600., json!({"daily_life":{"enabled":false},"conservation_bus":{}}), &Value::Null);
        assert!(rest.get("cellular_bioenergetics").is_none());
        assert_eq!(
            rest["conservation_bus"]["cellular_bioenergetics"]["eff_mito"],
            1.
        );
        assert!(plain["life_checkpoint"]["stage1"].is_null());
        let night = run(43200., fast(), &Value::Null);
        for (case, q, cp, times) in [
            (
                "meal",
                meal(),
                &night["life_checkpoint"],
                vec![15., 30., 60., 90., 120., 180., 1440.],
            ),
            ("fast", fast(), &Value::Null, vec![1440., 3120., 4320.]),
            (
                "work",
                json!({"conservation_bus":{"maintenance_intake":"adaptive"},"systemic_homeostasis_t2":{"heat_loss":{"enabled":true,"mechanical_power_w":150.,"work_duration_min":60.}}}),
                &Value::Null,
                vec![60., 90.],
            ),
            (
                "dka",
                json!({"systemic_clinical":{"t1d_insulin_deficiency":0.92,"dka_fluids_given":true}}),
                &Value::Null,
                vec![2880.],
            ),
            (
                "combined",
                json!({"systemic_clinical":{"t1d_insulin_deficiency":0.92,"dka_fluids_given":true},"drugs":[{"id":"insulin"}]}),
                &Value::Null,
                vec![2880.],
            ),
        ] {
            for m in times {
                let r = run(m * 60., q.clone(), cp);
                let v = &r["cellular_bioenergetics"];
                let val = |k: &str| v[k].as_f64().unwrap();
                if case == "meal" && m == 120. {
                    assert!(val("fuel_share_carb") > 0.90 && val("fuel_share_fat") < 0.05);
                    assert!(val("mtorc1") > 0.55 && val("ampk") < 0.18);
                }
                if case == "fast" && m == 4320. {
                    assert!(
                        val("fuel_share_ketone") > 0.1 && val("ampk") > 0.2 && val("mtorc1") < 0.22
                    );
                }
                if case == "work" && m == 60. {
                    assert!(val("pmf") < 1. && val("ampk") > 0.7 && val("pgc1a") > 1.);
                }
                let s = &r["conservation_bus"]["snapshot"];
                let a = &s["stocks"];
                let d = &s["derived"];
                let i = a["insulin_plasma_pmol"].as_f64().unwrap()
                    / a["plasma_volume_l"].as_f64().unwrap();
                println!(
                    "HOST123 {}",
                    json!({"subject":subject,"case":case,"min":m,"g":d["glucose_mg_dl"],"i":i,"ph":d["arterial_ph"],"b":d["ketone_mmol_l"],"bio":r["cellular_bioenergetics"],"audit":r["conservation_bus"]["audit"]["max_mass_balance_residual"]})
                );
            }
        }
        if let Some(path) = std::env::var_os("KC_MITO_OLD") {
            let cases: Value = serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap();
            for r in cases
                .as_array()
                .unwrap()
                .iter()
                .filter(|r| r["subject"] == subject)
            {
                let z = run(0., r["q"].clone(), &r["cp"]);
                let current = &z["life_checkpoint"]["stage1"]["current"];
                assert_eq!(current, &r["cp"]["stage1"]["current"]);
                let after = run(300., r["q"].clone(), &z["life_checkpoint"]);
                assert!(after["life_checkpoint"]["stage1"]["current"]["mito_v2"].is_array());
                println!("MIGRATE123 {subject} {}", r["q"]);
            }
        }
    }
}
use crate::conservation_bus::{
    active::{advance_observed, Drive, Metformin, Outcome, Pump, Saved},
    ConservationBusState, FluxExecutionOrder, MaintenanceIntake, Subject,
};
const H: u64 = 3_600_000_000;
pub(crate) fn drive(subject: Subject) -> Drive {
    let v = ConservationBusState::reference(subject)
        .snapshot(0)
        .unwrap()
        .derived;
    Drive {
        innate: None,
        finite_energy: None,
        pump: Pump {
            dependent_fraction: None,
            map: v.map_mmhg,
            cvp: v.cvp_mmhg,
            la: v.la_pcwp_mmhg,
            co: v.co_l_min,
            pa: v.pa_mean_mmhg,
            hr: v.hr_bpm,
            conductance: 1.,
        },
        haemorrhage: None,
        track_sepsis: false,
        suppress_dilution: false,
        maintenance_intake: Some(MaintenanceIntake::Adaptive),
        pulmonary: None,
        hepatic: None,
        renal: Default::default(),
        metabolism: Default::default(),
        daily_fast: false,
        metformin: None,
        acid_only: false,
        duct_only: false,
        ventilation: false,
        cycling_reserve: None,
        work_respiration: false,
        treatment_start_us: 0,
        tgf_start_us: None,
        capacity: 1.,
        age_origin: None,
        injury: None,
    }
}
fn solve(subject: Subject, at: u64, dt: u64, d: Drive, cp: Option<&Saved>) -> (Outcome, Saved) {
    let (o, c) = advance_observed(
        subject,
        at,
        dt,
        FluxExecutionOrder::Canonical,
        d,
        cp,
        None,
        false,
        None,
    )
    .unwrap();
    assert!(o.audit.max_mass_balance_residual < 1e-12, "{:?}", o.audit);
    (o, c)
}
fn report(subject: Subject, name: &str, o: &Outcome) {
    let (m, i) = o.bio;
    let mut q = m.telemetry(i);
    q["acid"] = json!(o.metformin_mmol / o.snapshot.stocks.ecf_l());
    q["ph"] = json!(o.snapshot.derived.arterial_ph);
    q["gfr"] = json!(o.snapshot.derived.gfr_ml_min);
    q["audit"] = json!(o.audit.max_mass_balance_residual);
    println!("DAY123 {subject:?} {name} {q}");
}

#[test]
fn training123() {
    for subject in [Subject::FemaleRef, Subject::MaleRef] {
        let base = drive(subject);
        let heat = crate::systemic_homeostasis_t2::HeatLossInput {
            mechanical_power_w: 150.,
            work_duration_min: Some(60.),
            ..Default::default()
        };
        let effort = heat.cycling_bouts(0, subject == Subject::MaleRef)[0].2;
        let mut d = base;
        d.metabolism.exercise = effort;
        d.cycling_reserve = Some(effort);
        let mut cp = None;
        for day in 0..21 {
            let at = day * 24 * H;
            let (bout, post) = solve(subject, at, H, d, cp.as_ref());
            let (rest, next) = solve(subject, at + H, 23 * H, base, Some(&post));
            if day == 0 || day == 20 {
                report(subject, "bout", &bout);
                report(subject, "trained", &rest);
            }
            assert_eq!(rest.metformin_mmol, 0.);
            if day == 20 {
                let v = rest.bio.0.telemetry(rest.bio.1);
                assert!(v["mito_mass"].as_f64().unwrap() > 1.08 && rest.bio.0.eff() > 1.07);
            }
            cp = Some(next);
        }
    }
}

#[test]
fn receipt123() {
    for subject in [Subject::FemaleRef, Subject::MaleRef] {
        let base = drive(subject);
        // Fixed free exposure via the existing renal scaling at fixed GFR.
        let m = Metformin {
            start_day: 0.,
            nonrenal_ml_min: 0.,
            renal_ml_min: 105.,
            input: 200. * 15.,
        };
        let d = Drive {
            acid_only: true,
            capacity: 15. / 105.,
            metformin: Some(m),
            ..base
        };
        let (short, _) = solve(subject, 0, 2 * H, d, None);
        let fixed = super::metformin_lactate(200., 120.).unwrap();
        println!(
            "EXPOSURE123 {subject:?} {} {}",
            short.metformin_mmol / short.snapshot.stocks.ecf_l(),
            fixed["lactate_elevation_mmol_l"]
        );
        for hours in [24, 48] {
            let (o, _) = solve(subject, 0, hours * H, d, None);
            report(subject, "mala", &o);
            assert_eq!(o.snapshot.derived.gfr_ml_min, 15.);
            assert!(o.metformin_mmol > 0.);
            let bio = o.bio.0.telemetry(o.bio.1);
            assert!(bio["atp_mm"].as_f64().unwrap() < 5. && bio["ampk"].as_f64().unwrap() > 0.2);
            assert!(bio["ros_um"].as_f64().unwrap() > 1. && bio["gsh_mm"].as_f64().unwrap() < 4.9);
            assert!((o.audit.boundary.lactate_mmol - o.metformin_mmol).abs() < 1e-12);
            assert!((o.audit.boundary.bicarbonate_mmol + o.metformin_mmol).abs() < 1e-12);
        }
        for arm in [
            d,
            base,
            Drive {
                metformin: Some(m),
                ..base
            },
        ] {
            let end = 24 * H + 234_567;
            let cut = H + 42_123_456;
            let (direct, one) = solve(subject, 0, end, arm, None);
            let (prefix, part) = solve(subject, 0, cut, arm, None);
            let wire = serde_json::to_value(part).unwrap();
            let saved = serde_json::from_value(wire.clone()).unwrap();
            let (read, z) = solve(subject, cut, 0, arm, Some(&saved));
            assert_eq!(prefix.bio.0, read.bio.0);
            assert_eq!(read.metformin_mmol, prefix.metformin_mmol);
            let (split, two) = solve(subject, cut, end - cut, arm, Some(&z));
            assert_eq!(split.bio.0, direct.bio.0);
            assert_eq!(
                serde_json::to_value(one).unwrap()["current"],
                serde_json::to_value(two).unwrap()["current"]
            );
            if arm.metformin.is_some() {
                let mut bad = wire.clone();
                bad["current"]["mito_control"] = Value::Null;
                assert!(serde_json::from_value::<Saved>(bad).is_err());
            }
            let mut bad = wire.clone();
            bad["current"]["mito_v2"][10] = json!("0");
            assert!(serde_json::from_value::<Saved>(bad).is_err());
            let mut bad = wire;
            bad["current"]["mito"] = json!(["0", "0", "0", "0", "0", "0"]);
            assert!(serde_json::from_value::<Saved>(bad).is_err());
            println!(
                "REPLAY123 {subject:?} {} {} {}",
                arm.acid_only,
                arm.metformin.is_some(),
                direct.audit.max_mass_balance_residual
            );
        }
    }
}
#[test]
fn chronic123() {
    for subject in [Subject::FemaleRef, Subject::MaleRef] {
        let mut d = drive(subject);
        d.capacity = 0.6;
        d.renal.lisinopril = 0.71;
        for _ in 0..2 {
            let t = std::time::Instant::now();
            let (o, _) = solve(subject, 0, 1825 * 24 * H, d, None);
            println!(
                "PERF123 {subject:?} {:?} {}",
                t.elapsed(),
                o.audit.max_mass_balance_residual
            );
            assert!(o.renal_amounts.is_none());
            report(subject, "chronic", &o);
        }
    }
}
#[test]
fn rest123() {
    let e = engine();
    for subject in ["female_ref", "male_ref"] {
        for h in [0., 24., 336.] {
            let q = json!({"conservation_bus":{"maintenance_intake":"adaptive"}});
            let r = query(&e, subject, h * 3600., q, &Value::Null);
            let bio = &r["cellular_bioenergetics"];
            println!("DAY123 {subject} active{h} {bio}");
            assert!(bio.is_object());
            let wire = &r["life_checkpoint"]["stage1"]["current"]["mito_v2"];
            if h > 0. {
                let values = wire.as_array().unwrap();
                assert_eq!(values.len(), 13);
                let diff = values
                    .iter()
                    .zip(super::MitoState::REST_LIVE.encode_live())
                    .map(|(x, y)| {
                        let parse = |v: &str| f64::from_bits(v.parse().unwrap());
                        (parse(x.as_str().unwrap()) - parse(&y)).abs()
                    })
                    .fold(0., f64::max);
                println!("DRIFT123 {subject} {h} {diff:e}");
                assert!(diff < 1e-13);
            }
            println!(
                "REST123 {subject} {h} {wire} {}",
                r["conservation_bus"]["snapshot"]["derived"]["glucose_mg_dl"]
            );
            let (o, _) = solve(
                Subject::parse(subject).unwrap(),
                0,
                h as u64 * H,
                drive(Subject::parse(subject).unwrap()),
                None,
            );
            report(Subject::parse(subject).unwrap(), "ref", &o);
        }
    }
}

#[test]
fn surplus123() {
    for subject in [Subject::FemaleRef, Subject::MaleRef] {
        let mut d = drive(subject);
        d.metabolism.glucose_model =
            Some(crate::bus_metabolism_acidbase::GlucoseModel::TwoPoolLinear);
        d.metabolism.glucose_intake_mmol_h = 75.;
        let (o, _) = solve(subject, 0, 21 * 24 * H, d, None);
        report(subject, "surplus_systemic", &o);
        let bio = o.bio.0.telemetry(o.bio.1);
        assert!(
            bio["ros_um"].as_f64().unwrap() > 1.1
                && bio["mito_quality"].as_f64().unwrap() < 0.93
                && o.bio.0.eff() < 0.95
        );
    }
}
#[test]
fn split_meal123() {
    let engine = engine();
    for s in ["female_ref", "male_ref"] {
        for mut q in [meal(), fast()] {
            q["drugs"] = json!([{"id":"metformin"}]);
            let run = |t, c: &Value| query(&engine, s, t, q.clone(), c);
            let a = run(721.354321, &Value::Null);
            let z = run(0., &a["life_checkpoint"]);
            let b = run(86400. - 721.354321, &z["life_checkpoint"]);
            let r = run(86400., &Value::Null);
            for (x, y) in [(&a, &z), (&b, &r)] {
                assert_eq!(x["cellular_bioenergetics"], y["cellular_bioenergetics"]);
                assert_eq!(
                    x["life_checkpoint"]["stage1"]["current"],
                    y["life_checkpoint"]["stage1"]["current"]
                );
            }
            println!("SPLIT123 {s} {q}");
        }
    }
}

#[test]
fn simultaneous_work_and_drug123() {
    for subject in [Subject::FemaleRef, Subject::MaleRef] {
        let mut d = drive(subject);
        d.metabolism.exercise = 0.5;
        d.cycling_reserve = Some(0.5);
        let (off, _) = solve(subject, 0, H / 2, d, None);
        let zero = Metformin {
            start_day: 0.,
            input: 0.,
            nonrenal_ml_min: 1.,
            renal_ml_min: 0.,
        };
        let (sham, _) = solve(
            subject,
            0,
            H / 2,
            Drive {
                metformin: Some(zero),
                ..d
            },
            None,
        );
        assert_eq!(off.snapshot, sham.snapshot);
        assert_eq!(off.metformin_mmol, 0.);
        assert!(off.work_cell.unwrap().produced_mmol > 0.);
        let arm = Drive {
            metformin: Some(Metformin {
                input: 200.,
                ..zero
            }),
            ..d
        };
        let (drug, _) = solve(subject, 0, H / 2, arm, None);
        let (a, save) = solve(subject, 0, 798_321_123, arm, None);
        let save = serde_json::from_value(serde_json::to_value(save).unwrap()).unwrap();
        let (b, _) = solve(subject, 798_321_123, H / 2 - 798_321_123, arm, Some(&save));
        assert_eq!(drug.bio.0, b.bio.0);
        assert_eq!(drug.snapshot, b.snapshot);
        let debt = drug.audit.boundary.lactate_mmol
            - a.audit.boundary.lactate_mmol
            - b.audit.boundary.lactate_mmol;
        assert!(debt.abs() < 1e-12 && drug.metformin_mmol > 0.);
        println!(
            "JOINT123 {subject:?} {} {} {debt}",
            off.metformin_mmol, drug.metformin_mmol
        );
    }
}

#[test]
fn daily123() {
    let e = engine();
    for subject in ["female_ref", "male_ref"] {
        let q = json!({"daily_life":{"enabled":true,"schedule":[{"minute":0,"state":"sitting"},{"minute":5,"state":"walking"},{"minute":35,"state":"sitting"}]},"conservation_bus":{"maintenance_intake":"adaptive"}});
        let run = |s, c: &Value| query(&e, subject, s, q.clone(), c);
        let a = run(997.25, &Value::Null);
        let z = run(0., &a["life_checkpoint"]);
        let b = run(1800. - 997.25, &z["life_checkpoint"]);
        let r = run(1800., &Value::Null);
        let key = "cellular_bioenergetics";
        assert_eq!(a[key], z[key]);
        assert_eq!(r[key], b[key]);
        assert!(r[key]["ampk"].as_f64().unwrap() > 0.2);
        println!("DAY123 {subject} daily {}", r[key]);
    }
}

#[test]
fn feedback123() {
    use crate::bus_metabolism_acidbase::{fed::Gains, Module};
    assert_eq!(Gains::default().with_capacity(1.).peripheral, 1.);
    assert!(Gains::default().with_capacity(1.1).peripheral > 1.);
    assert!(Gains::default().with_capacity(0.9).peripheral < 1.);
    assert_eq!(Module::aerobic_reserve(1.25, 1.), 1.25);
    assert_eq!(Module::aerobic_reserve(1.25, 0.8), 1.);
    assert_eq!(Module::aerobic_reserve(0.5, 1.1), 0.5);
}
