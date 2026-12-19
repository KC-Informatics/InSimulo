//! Paired engineering controls, not observations fitted to an external score.
use crate::{living_body::step_json, research::ResearchEngine};
use serde_json::{json, Value};

fn engine() -> ResearchEngine {
    ResearchEngine::from_json(
        include_str!("../../../../../data/routes/research/research_graph.json"),
        include_str!("../../../../../data/routes/research/signatures_and_drugs.json"),
    )
    .unwrap()
}

fn protocol(id: &str, hot: bool, coupled: bool, scheduled: bool) -> Value {
    let mut h = json!({"enabled":true,"posture":"sitting",
        "air_temp_c":if hot {35.} else {25.},
        "ambient_rh_01":if hot {0.65} else {0.30},
        "air_speed_m_s":if hot {0.1} else {1.1}});
    if scheduled {
        h["history"] = json!([{"start_min":0,"duration_min":60,"mechanical_power_w":180.}]);
    } else {
        h["mechanical_power_w"] = json!(180.);
    }
    let mut q = json!({"subject":id,"emit_checkpoint":true,
        "systemic_homeostasis_t2":{"heat_loss":h}});
    if coupled {
        q["conservation_bus"] = json!({
            "fluid_closure":{"enabled":true,"sweat_coupling":true,"water_access":"restricted"}});
    }
    q
}

fn run(e: &ResearchEngine, q: &Value, seconds: f64, prior: &Value) -> Value {
    let mut req = q.clone();
    req["elapsed_seconds"] = json!(seconds);
    req["checkpoint"] = prior["life_checkpoint"].clone();
    step_json(e, &req.to_string()).unwrap()
}

fn f(r: &Value, path: &str) -> f64 {
    r.pointer(path)
        .and_then(Value::as_f64)
        .unwrap_or_else(|| panic!("missing {path}"))
}

const HR: &str = "/cardiovascular/hr_bpm";
const SV: &str = "/cardiovascular/net_forward_sv_ml";
const GAS: &str = "/autonomic/chemoreflex_and_ventilation";
const VO2: &str = "/physical_exchange/vo2_ml_min";
const VE: &str = "/autonomic/chemoreflex_and_ventilation/ve_l_min_btps";
const RR: &str = "/autonomic/chemoreflex_and_ventilation/respiratory_rate_bpm";
const POOL: &str = "/autonomic/baroreflex/pooled_venous_ml";
const CORE: &str = "/systemic_homeostasis_t2/heat_loss/core_temp_c";

#[test]
fn same_power_heat_load_and_recovery() {
    let e = engine();
    for id in ["female_ref", "male_ref"] {
        for coupled in [false, true] {
            let q = protocol(id, true, coupled, true);
            let cool = protocol(id, false, coupled, true);
            let early = run(&e, &q, 300., &Value::Null);
            let mid = run(&e, &q, 1800., &Value::Null);
            let a = run(&e, &cool, 3600., &Value::Null);
            let b = run(&e, &q, 3600., &Value::Null);
            let again = run(&e, &cool, 3600., &Value::Null);
            for path in [CORE, HR, SV, POOL, VO2, VE, RR, "/cardiovascular/map_mmhg"] {
                println!(
                    "HEAT128 {id} {coupled} {path} {} -> {}",
                    f(&a, path),
                    f(&b, path)
                );
                assert_eq!(f(&a, path), f(&again, path));
            }
            for path in [CORE, HR, POOL, VO2, VE, RR] {
                assert!(f(&b, path) > f(&a, path), "{id} {coupled} {path}");
            }
            assert!(f(&b, SV) < f(&a, SV));
            assert!(f(&b, CORE) > f(&mid, CORE));
            assert!(f(&b, HR) > f(&mid, HR));
            assert!(f(&b, VE) > f(&mid, VE));
            assert!(f(&b, VO2) > f(&mid, VO2));
            assert!(f(&b, "/physical_exchange/peak_vo2_ml_min") >= f(&b, VO2));
            assert!(f(&b, "/physical_exchange/flow_residual_l_min").abs() < 1e-12);
            assert!(f(&b, "/cardiovascular/max_beat_drift_ml").abs() < 1e-11);
            for field in [
                "mechanical_w",
                "external_work_j",
                "heat_j",
                "exercise_heat_w",
            ] {
                assert_eq!(a["physical_exchange"][field], b["physical_exchange"][field]);
            }
            assert_eq!(f(&b, HR), f(&b, "/autonomic/baroreflex/hr_bpm"));
            assert_eq!(f(&b, HR), f(&b, "/ecg/bpm"));
            assert!(f(&b, "/autonomic/baroreflex/venous_volume_residual_ml").abs() < 1e-10);
            assert_eq!(
                b.pointer(GAS).unwrap()["activity_metabolism"]["accepted_cell"].is_object(),
                coupled
            );
            if coupled {
                for key in [
                    "max_volume_balance_residual",
                    "max_mass_balance_residual",
                    "max_ion_balance_residual",
                ] {
                    assert!(b["conservation_bus"]["audit"][key].as_f64().unwrap().abs() < 1e-12);
                }
            }
            for x in [&a, &early] {
                assert!(x["physical_exchange"].get("exercise_heat_strain").is_none());
            }
            let stopped = run(&e, &q, 600., &b);
            assert!(stopped["physical_exchange"]
                .get("exercise_heat_strain")
                .is_none());
            assert!(f(&stopped, HR) < f(&b, HR));
        }
    }
}

#[test]
fn heat_checkpoint_no_lookahead() {
    let e = engine();
    for id in ["female_ref", "male_ref"] {
        for scheduled in [true, false] {
            for coupled in [false, true] {
                let q = protocol(id, true, coupled, scheduled);
                let a = run(&e, &q, 1935.125, &Value::Null);
                let z = run(&e, &q, 0., &a);
                let b = run(&e, &q, 1664.875, &z);
                let d = run(&e, &q, 3600., &Value::Null);
                for (x, y) in [(&a, &z), (&b, &d)] {
                    for path in [
                        CORE,
                        HR,
                        SV,
                        VO2,
                        VE,
                        RR,
                        POOL,
                        "/physical_exchange/skin_temp_c",
                        "/ecg/bpm",
                        "/life_checkpoint/qt_adaptation",
                        "/physical_exchange/exercise_heat_strain",
                        GAS,
                    ] {
                        assert_eq!(
                            x.pointer(path).unwrap(),
                            y.pointer(path).unwrap(),
                            "{id} {scheduled} {coupled} {path}"
                        );
                    }
                    if coupled {
                        let st = &x["conservation_bus"]["snapshot"]["stocks"];
                        assert!(st.is_object());
                        for (key, v) in st.as_object().unwrap() {
                            assert_eq!(
                                v, &y["conservation_bus"]["snapshot"]["stocks"][key],
                                "{id} {scheduled} {key}"
                            );
                        }
                    }
                }
                println!("SPLIT128 {id} scheduled={scheduled} coupled={coupled} exact");
            }
        }
    }
}

#[test]
fn warm_work_late_fractional_replay() {
    let e = engine();
    for id in ["female_ref", "male_ref"] {
        for scheduled in [true, false] {
            let mut q = protocol(id, true, false, scheduled);
            q["conservation_bus"] = json!({"maintenance_intake":"adaptive"});
            let a = run(&e, &q, 3391.125, &Value::Null);
            let z = run(&e, &q, 0., &a);
            let b = run(&e, &q, 208.875, &z);
            let d = run(&e, &q, 3600., &Value::Null);
            for (x, y) in [(&a, &z), (&b, &d)] {
                for path in [
                    CORE,
                    HR,
                    SV,
                    VO2,
                    VE,
                    RR,
                    POOL,
                    "/life_checkpoint/qt_adaptation",
                    GAS,
                ] {
                    assert_eq!(
                        x.pointer(path).unwrap(),
                        y.pointer(path).unwrap(),
                        "{id} history={scheduled} {path}"
                    );
                }
                assert_eq!(
                    x["conservation_bus"]["snapshot"]["stocks"],
                    y["conservation_bus"]["snapshot"]["stocks"]
                );
            }
        }
    }
}

#[test]
fn thermal_controls() {
    let e = engine();
    for id in ["female_ref", "male_ref"] {
        let mut q = protocol(id, true, false, false);
        q["autonomic"] = json!({"enabled":true});
        let unblocked = run(&e, &q, 3600., &Value::Null);
        let original = q.clone();
        let mut blocked = q.clone();
        blocked["autonomic"]["beta1_blockade_occ"] = json!(0.75);
        let beta = run(&e, &blocked, 3600., &Value::Null);
        assert!(f(&beta, HR) < f(&unblocked, HR));
        blocked["autonomic"] = json!({"enabled":true,"airway_obstruction_fraction":0.5});
        let airway = run(&e, &blocked, 3600., &Value::Null);
        assert!(f(&airway, VE) < f(&unblocked, VE));
        blocked["autonomic"] = json!({"enabled":true,"opioid_effect_ratio":1.});
        let opioid = run(&e, &blocked, 3600., &Value::Null);
        assert!(f(&opioid, VE) < f(&unblocked, VE));
        for b in [&airway, &beta, &opioid] {
            assert_eq!(f(b, CORE), f(&unblocked, CORE));
            assert_eq!(f(b, VO2), f(&unblocked, VO2));
        }
        let qh = &mut q["systemic_homeostasis_t2"]["heat_loss"];
        qh["air_temp_c"] = json!(28.35);
        let neutral = run(&e, &q, 3600., &Value::Null);
        q["systemic_homeostasis_t2"]["heat_loss"]["air_temp_c"] = json!(20.);
        let cool = run(&e, &q, 3600., &Value::Null);
        for path in [HR, SV, POOL, VO2, VE, RR] {
            assert_eq!(f(&neutral, path), f(&cool, path));
        }
        assert_eq!(
            f(&cool, "/cardiovascular/blood_volume_ml"),
            f(&unblocked, "/cardiovascular/blood_volume_ml")
        );
        assert!(f(&unblocked, HR) > f(&cool, HR));
        assert_eq!(
            f(&unblocked, HR),
            f(&run(&e, &original, 3600., &Value::Null), HR)
        );
        for air in [20., 28.35, 35.] {
            let mut rest = protocol(id, true, false, false);
            let h = &mut rest["systemic_homeostasis_t2"]["heat_loss"];
            h["mechanical_power_w"] = json!(0.);
            h["air_temp_c"] = json!(air);
            let r = run(&e, &rest, 3600., &Value::Null);
            assert!(r["physical_exchange"].get("exercise_heat_strain").is_none());
        }
    }
}
