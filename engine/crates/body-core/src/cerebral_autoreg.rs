//! Perfusion at the observed cardiac beat. No new blood, respiratory,
//! glucose or ketone inventories. All rates are oxidative equivalents
//! for the brain bed, never a second debit from circulating substrates.
use crate::gen::oxygen::hill_so2;

#[derive(Clone, Copy)]
pub(crate) struct Sample {
    pub map: f64,
    pub cvp: f64,
    pub trauma_icp: f64,
    pub oedema: f64,
    pub tilt_deg: f64,
    pub gravity: f64,
    pub po2: f64,
    pub pco2: f64,
    pub relative_hb: f64,
    pub glucose: f64,
    pub bhb: f64,
    pub mct1_brain: f64,
}

// Declaration order must match serde_json::Value's sorted map. The
// streaming endpoint serializes this struct without materializing a map.
#[derive(Debug, Clone, Copy, serde::Serialize)]
pub(crate) struct Report {
    pub arterial_column_mmhg: f64,
    pub cbf_ml_100g_min: f64,
    pub cerebral_atp_fraction: f64,
    pub cerebral_hypoperfusion_presyncope: bool,
    pub cmro2_ml_min: f64,
    pub co2_reactivity: f64,
    pub cpp_mmhg: f64,
    pub cushing_drive_mmhg: f64,
    pub glucose_mmol_l: f64,
    pub glucose_ox_o2_ml_min: f64,
    pub icp_mmhg: f64,
    pub ketone_equivalent_mmol_l: f64,
    pub ketone_ox_o2_ml_min: f64,
    pub ketone_share: f64,
    pub map_brain_mmhg: f64,
    pub map_heart_mmhg: f64,
    pub mct1_brain: f64,
    pub o2_reactivity: f64,
    pub paco2_mmhg: f64,
    pub pao2_mmhg: f64,
    pub pressure_flow_scale: f64,
    pub relative_o2_delivery: f64,
    pub scope: &'static str,
    pub tilt_deg: f64,
}

// The printed sigmoid has a 1.225 resting value. Use the specified
// 20/40/60 anchors (0.62/1/1.55) in its normalized sigmoid coordinate.
// Quadratic interpolation in that bounded coordinate is monotone even
// at saturation and has a continuous derivative at normocapnia.
fn co2(p: f64) -> f64 {
    let sigmoid = |x: f64| 1. / (1. + (-0.085 * x).exp()) - 0.5;
    let u = sigmoid(p - 40.) / sigmoid(20.);
    1. + 0.5 * u * ((1.55 - 0.62) + u * (1.55 + 0.62 - 2.))
}
fn o2(p: f64) -> f64 {
    let drive = |x: f64| 0.55 / (1. + (0.14 * (x - 48.)).exp());
    1. + (drive(p) - drive(95.)).max(0.)
}
pub(crate) fn head_drop(angle: f64, gravity: f64) -> f64 {
    23.3 * (gravity / 9.80665) * angle.to_radians().sin()
}
fn autoreg(cpp: f64) -> f64 {
    let plateau = |p: f64| 1. + 0.0004 * (p - 82.);
    if cpp < 55. {
        plateau(55.) * (cpp / 55.).powf(1.4)
    } else if cpp > 150. {
        plateau(150.) + 0.45 * (cpp - 150.) / 50.
    } else {
        plateau(cpp)
    }
}

// Trauma already computed 10 exp(0.022 V) for its mass. Combine log
// volumes, not two baseline pressures. The oedema end points are 10 and
// 34 mmHg. Signed gas displacement also permits hypocapnic decompression.
// Venous outflow pressure sets a lower bound only in congestion.
pub(crate) fn pressure(trauma_icp: f64, oedema: f64, cvp: f64, pco2: f64) -> f64 {
    let structural = trauma_icp.max(10.) * (34_f64 / 10.).powf(oedema.clamp(0., 1.));
    (structural + 4. * (co2(pco2) - 1.)).max(cvp).clamp(5., 75.)
}

// Pressure error attributable to elevated ICP only. A low systemic MAP
// alone belongs to the existing arterial baroreceptor.
pub(crate) fn pressor(map: f64, icp: f64, drop: f64) -> f64 {
    (55. + icp + 0.55 * drop - map)
        .max(0.)
        .min((icp - 10.).max(0.))
}

impl Sample {
    pub(crate) fn project(self) -> Report {
        let icp = pressure(self.trauma_icp, self.oedema, self.cvp, self.pco2);
        let drop = head_drop(self.tilt_deg, self.gravity);
        let head = self.map - 0.55 * drop;
        let cpp = (head - icp).max(0.);
        let (carbon, oxygen, scale) = (co2(self.pco2), o2(self.po2), autoreg(cpp));
        let flow = (50. * scale * carbon * oxygen).clamp(5., 140.);
        let delivery = flow / 50. * self.relative_hb * hill_so2(self.po2) / 0.975;
        let g = (self.glucose / 3.5).powf(1.6).clamp(0.05, 1.);
        let transported = self.bhb * self.mct1_brain;
        let k = 0.65 * transported / (2.2 + transported);
        let atp = ((g + k).min(1.) * delivery.min(1.).powf(1.1)).clamp(0.10, 1.);
        Report{map_heart_mmhg:self.map,tilt_deg:self.tilt_deg,arterial_column_mmhg:drop,
            map_brain_mmhg:head,icp_mmhg:icp,cpp_mmhg:cpp,paco2_mmhg:self.pco2,pao2_mmhg:self.po2,
            co2_reactivity:carbon,o2_reactivity:oxygen,pressure_flow_scale:scale,
            cbf_ml_100g_min:flow,cerebral_hypoperfusion_presyncope:flow<25.,
            cushing_drive_mmhg:pressor(self.map,icp,drop),relative_o2_delivery:delivery,
            glucose_mmol_l:self.glucose,ketone_equivalent_mmol_l:self.bhb,mct1_brain:self.mct1_brain,
            ketone_share:k,cerebral_atp_fraction:atp,
            glucose_ox_o2_ml_min:0.,ketone_ox_o2_ml_min:0.,cmro2_ml_min:0.,
            scope:"Illustrative endpoint. CBF is the unlesioned bed target before regional tone and cardiac limits. CMRO2 is the regional uptake partition. Ketone equivalents proxy BHB. No second systemic fuel debit."}
    }
}

#[cfg(test)]
mod tests {
    use crate::{living_body::step_json, research::ResearchEngine};
    use serde_json::{json, Value};
    const ADULTS: [&str; 2] = ["female_ref", "male_ref"];

    fn engine() -> ResearchEngine {
        ResearchEngine::from_json_with_odes(
            include_str!("../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
            Some(include_str!(
                "../../../../data/routes/research/ode_bridges.json"
            )),
        )
        .unwrap()
    }

    fn run(e: &ResearchEngine, id: &str, seconds: f64, q: &Value, cp: &Value) -> Value {
        let mut req = q.clone();
        req["subject"] = json!(id);
        req["elapsed_seconds"] = json!(seconds);
        req["emit_checkpoint"] = json!(true);
        req["checkpoint"] = cp.clone();
        step_json(e, &req.to_string()).unwrap()
    }

    fn trace(tag: &str, id: &str, secs: f64, v: &Value) {
        let b = &v["autonomic"]["baroreflex"];
        let brain = &v["brain_neuro"];
        println!(
            "P4C {}",
            json!({
                "tag":tag,"id":id,"s":secs,"hr":b["hr_bpm"],"map":b["map_mmhg"],
                "sbp":v["arterial_flow"]["vessels"]["ascending_aorta"]["sbp_mmhg"],
                "svr":b["svr_mmhg_min_l"],"pool":b["pooled_venous_ml"],"central":b["central_venous_ml"],
                "err":b["venous_volume_residual_ml"],"co":b["cardiac_output_l_min"],
                "cpp":brain["cerebral_exchange"]["cpp_mmhg"],"regional_ml":brain["cerebral_exchange"]["brain_flow_ml_min"],
                "atp":brain["energy_and_circadian"]["cerebral_atp_fraction"],"flow":brain["cerebral_autoreg"]
            })
        );
    }

    fn day() -> Value {
        json!({"daily_life":{"enabled":true,"schedule":[{"minute":0,"state":"sleep"},
            {"minute":5,"state":"sitting"},{"minute":10,"state":"standing"},
            {"minute":15,"state":"walking"},{"minute":20,"state":"lying"}]}})
    }
    fn loss() -> Value {
        // The passive tilt protocol provides no oral rescue. Bleeding
        // itself does not imply a restriction on access to water.
        json!({"conservation_bus":{"fluid_closure":{"water_access":"restricted"}},
            "trauma":{"haemorrhage":{"whole_blood_loss_ml":1200.,"bleed_duration_min":10.}},
            "daily_life":{"enabled":true,"schedule":[{"minute":0,"state":"lying"},
                                               {"minute":11,"state":"standing"}]}})
    }

    #[test]
    fn posture_observations() {
        let e = engine();
        for id in ADULTS {
            for sec in [240., 540., 600., 615., 660., 840., 1140., 1800.] {
                let v = run(&e, id, sec, &day(), &Value::Null);
                trace("day", id, sec, &v);
                ledger(&v);
                let b = bar(&v);
                assert!(
                    (n(b, "pooled_venous_ml") + n(b, "central_venous_ml")
                        - crate::autonomic::venous_reservoir_ml(id == ADULTS[1]))
                    .abs()
                        / 1000.
                        < 1e-12
                );
                let angle = n(obs(&v), "tilt_deg");
                if sec == 615. {
                    let before = 27. * (1. - (-300_f64 / 15.).exp());
                    assert!((angle - (90. + (before - 90.) * (-1_f64).exp())).abs() < 1e-12);
                }
            }
            for sec in [660., 720., 900.] {
                trace("loss", id, sec, &run(&e, id, sec, &loss(), &Value::Null));
            }
            for (tag, q) in [
                ("passive", json!({"daily_life":{"enabled":false}})),
                (
                    "manual",
                    json!({"autonomic":{"enabled":true,
                "tilt_angle_deg":90.,"elapsed_min":1.,"muscle_pump_fraction":0.05}}),
                ),
            ] {
                let v = run(&e, id, 840., &q, &Value::Null);
                trace(tag, id, 840., &v);
                let hash = crate::sha256::sha256_hex(v.to_string().as_bytes());
                println!("HASH4 {id} {tag} {hash}");
                if tag == "passive" {
                    assert_eq!(
                        hash,
                        if id == ADULTS[0] {
                            "3ee9d583db15172f12b0769bcd5f0acff34fde6bb954ecb1c6797425461438ff"
                        } else {
                            "a44510a43c7976979af403b21419d7d3021a2969686f9d2934d4009fc7652d8f"
                        }
                    );
                    let read = run(&e, id, 0., &q, &v["life_checkpoint"]);
                    assert_eq!(
                        read["autonomic"]["baroreflex"],
                        v["autonomic"]["baroreflex"]
                    );
                    assert!(read["brain_neuro"]["cerebral_autoreg"].is_null());
                }
            }
        }
    }

    fn n(v: &Value, k: &str) -> f64 {
        v[k].as_f64().unwrap_or_else(|| panic!("missing {k}"))
    }
    fn obs(v: &Value) -> &Value {
        &v["brain_neuro"]["cerebral_autoreg"]
    }
    fn bar(v: &Value) -> &Value {
        &v["autonomic"]["baroreflex"]
    }
    fn ledger(v: &Value) {
        let a = obs(v);
        let b = &v["brain_neuro"]["cerebral_exchange"];
        let q = n(b, "brain_flow_ml_min");
        let u = n(b, "brain_uptake_o2_ml_min");
        assert_eq!(n(&v["brain_neuro"]["regional"], "cmro2_ml_min"), u);
        assert_eq!(n(a, "cmro2_ml_min"), u);
        let oxygen = n(b, "arterial_o2_ml_min")
            - n(b, "nonbrain_delivery_o2_ml_min")
            - u
            - q * n(b, "cerebral_venous_o2_ml_dl") / 100.;
        let carb = n(b, "arterial_glucose_mmol_min")
            - n(b, "nonbrain_delivery_glucose_mmol_min")
            - n(b, "brain_uptake_glucose_mmol_min")
            - q * n(b, "cerebral_venous_glucose_mmol_l") / 1000.;
        let debit = u - n(a, "glucose_ox_o2_ml_min") - n(a, "ketone_ox_o2_ml_min");
        assert_eq!(n(a, "cpp_mmhg"), n(b, "cpp_mmhg"));
        for err in [
            oxygen,
            carb,
            debit,
            n(bar(v), "venous_volume_residual_ml") / 1000.,
        ] {
            assert!(err.abs() < 1e-12, "residual {err}");
        }
        println!("CLOSE4 {oxygen:e} {carb:e} {debit:e}");
    }

    fn fixed(state: &str) -> Value {
        json!({"daily_life":{"enabled":true,"schedule":[{"minute":0,"state":state}]}})
    }
    #[test]
    fn bleed_water_access_contrast() {
        let e = engine();
        for id in ADULTS {
            for frozen in [false, true] {
                let mut q = loss();
                if frozen {
                    q["autonomic"] = json!({"enabled":true,"freeze_baroreflex":true});
                }
                let dry = run(&e, id, 900., &q, &Value::Null);
                q["conservation_bus"]["fluid_closure"]["water_access"] = json!("free_access");
                let free = run(&e, id, 900., &q, &Value::Null);
                let pv = |v: &Value| n(&v["conservation_bus"]["snapshot"]["stocks"], "plasma_volume_l");
                let flow = |v: &Value| n(obs(v), "cbf_ml_100g_min");
                let drink = |v: &Value| n(&v["conservation_bus"]["fluid_closure"], "cum_thirst_ingested_ml");
                println!("TILT124C {id} frozen={frozen} free_ml={} pv={} -> {} cbf={} -> {} presyncope={}",
                    drink(&free), pv(&dry), pv(&free), flow(&dry), flow(&free),
                    obs(&dry)["cerebral_hypoperfusion_presyncope"]);
                ledger(&dry);
                ledger(&free);
                assert_eq!(drink(&dry), 0.);
                assert!(drink(&free) > 0. && pv(&free) > pv(&dry) && flow(&free) > flow(&dry));
                if frozen {
                    assert!(flow(&dry) < 25.);
                    assert_eq!(obs(&dry)["cerebral_hypoperfusion_presyncope"], true);
                }
            }
        }
    }

    #[test]
    fn waking_and_volume_controls() {
        let e = engine();
        for id in ADULTS {
            let mut q = loss();
            q["trauma"] = json!({});
            q["daily_life"]["schedule"][0]["state"] = json!("sleep");
            let sup = run(&e, id, 659., &q, &Value::Null);
            let stand = run(&e, id, 900., &q, &Value::Null);
            let mut bleed = loss();
            let mut frozen = loss();
            frozen["autonomic"] = json!({"enabled":true,"freeze_baroreflex":true});
            bleed["daily_life"] = fixed("lying")["daily_life"].clone();
            for (tag, v) in [
                ("sup", &sup),
                ("upright", &stand),
                ("loss_sup", &run(&e, id, 900., &bleed, &Value::Null)),
                ("frozen", &run(&e, id, 900., &frozen, &Value::Null)),
                ("loss_stand", &run(&e, id, 900., &loss(), &Value::Null)),
            ] {
                trace(tag, id, if tag == "sup" { 659. } else { 900. }, v);
                ledger(v);
            }
            let mut severe = loss();
            severe["trauma"]["haemorrhage"]["whole_blood_loss_ml"] = json!(1600.);
            let v = run(&e, id, 900., &severe, &Value::Null);
            trace("severe", id, 900., &v);
            ledger(&v);
            let failure = run(&e, id, 900., &frozen, &Value::Null);
            assert_eq!(obs(&failure)["cerebral_hypoperfusion_presyncope"], true);
            let deficit = run(&e, id, 900., &loss(), &Value::Null);
            assert!(n(obs(&deficit), "cbf_ml_100g_min") < 35.);
            let pressure = |v: &Value| {
                n(
                    &v["arterial_flow"]["vessels"]["ascending_aorta"],
                    "sbp_mmhg",
                )
            };
            assert!(pressure(&sup) - pressure(&deficit) > 20.);
            assert!((n(bar(&stand), "map_mmhg") - n(bar(&sup), "map_mmhg")).abs() <= 3.);
            let mut conflict = q.clone();
            conflict["autonomic"] = json!({"tilt_angle_deg":45.});
            conflict["subject"] = json!(id);
            assert!(step_json(&e, &conflict.to_string())
                .unwrap_err()
                .contains("daily_life cannot share"));
            // Separate the autonomic sleep transition from the postural
            // HR increment. For the tilt pair keep both arms awake and
            // supine until minute 11, then vary only posture at minute 11.
            let mut awake = q.clone();
            awake["daily_life"]["schedule"][0]["state"] = json!("lying");
            let upright = run(&e, id, 900., &awake, &Value::Null);
            awake["daily_life"] = fixed("lying")["daily_life"].clone();
            let lying = run(&e, id, 900., &awake, &Value::Null);
            ledger(&upright);
            ledger(&lying);
            let dh = n(bar(&upright), "hr_bpm") - n(bar(&lying), "hr_bpm");
            println!("WAKE124C {id} asleep={} stand={} awake={} upright={} posture={dh}",
                n(bar(&sup), "hr_bpm"), n(bar(&stand), "hr_bpm"),
                n(bar(&lying), "hr_bpm"), n(bar(&upright), "hr_bpm"));
            assert!(n(bar(&stand), "hr_bpm") > n(bar(&sup), "hr_bpm"));
            assert!((8. ..=15.).contains(&dh));
            assert!((48. ..=51.).contains(&n(obs(&stand), "cbf_ml_100g_min")));
            for state in ["lying", "sitting"] {
                let q = fixed(state);
                let a = run(&e, id, 900., &q, &Value::Null);
                let b = run(&e, id, 14. * 86400., &q, &Value::Null);
                trace(state, id, 900., &a);
                trace(state, id, 14. * 86400., &b);
                // Posture is stationary, but a continuously awake day is
                // no longer a constant autonomic input (sleep debt).
                assert_eq!(obs(&a)["tilt_deg"], obs(&b)["tilt_deg"]);
                ledger(&a);
                ledger(&b);
                assert!(n(&b["circadian_endocrine"], "sleep_debt") > n(&a["circadian_endocrine"], "sleep_debt"));
                let q = json!({"autonomic":{"enabled":true,"elapsed_min":15.,
                    "tilt_angle_deg":n(obs(&a), "tilt_deg"),
                    "muscle_pump_fraction":if state == "lying" {0.} else {0.15}}});
                let a = run(&e, id, 900., &q, &Value::Null);
                let b = run(&e, id, 14. * 86400., &q, &Value::Null);
                for k in [
                    "pooled_venous_ml",
                    "central_venous_ml",
                    "hr_bpm",
                    "map_mmhg",
                ] {
                    assert_eq!(bar(&a)[k], bar(&b)[k], "{state} {id} {k}");
                }
                assert_eq!(obs(&a)["cbf_ml_100g_min"], obs(&b)["cbf_ml_100g_min"]);
            }
        }
    }

    #[test]
    fn gas_pressure_and_fuel() {
        let e = engine();
        for id in ADULTS {
            let gas = |p: f64, c: f64, o: f64| {
                let q = json!({"autonomic":{"enabled":true,"isocapnic_paco2_mmhg":c,"prescribed_pao2_mmhg":o},"neuro":{"regional":{"map_mmhg":p}}});
                let v = run(&e, id, 600., &q, &Value::Null);
                ledger(&v);
                let a = obs(&v);
                let f = n(a, "cbf_ml_100g_min");
                println!(
                    "GAS4 {id} {p} {c} {o} {} {} {f} {}",
                    n(a, "cpp_mmhg"),
                    n(a, "icp_mmhg"),
                    n(&v["brain_neuro"]["cerebral_exchange"], "brain_flow_ml_min")
                );
                (f, n(a, "icp_mmhg"))
            };
            assert_eq!(gas(92., 40., 95.), (50., 10.));
            for p in [70., 80., 100., 120., 140., 150.] {
                assert!((gas(p, 40., 95.).0 - 50.).abs() < 2.5);
            }
            assert!(gas(45., 40., 95.).0 < 30.);
            assert!(gas(180., 40., 95.).0 > 55.);
            let low = gas(92., 20., 95.);
            let high = gas(92., 60., 95.);
            assert!((29. ..=35.).contains(&low.0) && low.1 < 10.);
            assert!((72.5..=80.).contains(&high.0) && high.1 > 10.);
            let mid = gas(92., 25., 95.);
            assert!(mid.0 > low.0 && mid.0 < 50. && mid.1 < 10.);
            assert!(gas(92., 40., 40.).0 > 65.);
            let sample = |glucose, bhb, mct1_brain| {
                super::Sample {
                    map: 92.,
                    cvp: 4.,
                    trauma_icp: 10.,
                    oedema: 0.,
                    tilt_deg: 0.,
                    gravity: 9.80665,
                    po2: 95.,
                    pco2: 40.,
                    relative_hb: 1.,
                    glucose,
                    bhb,
                    mct1_brain,
                }
                .project()
            };
            let a = sample(2., 0.1, 1.);
            let b = sample(2., 5., 1.);
            let c = sample(3.2, 5., 2.2);
            println!(
                "FUEL4 {id} {} {} {}",
                a.cerebral_atp_fraction, b.cerebral_atp_fraction, c.cerebral_atp_fraction
            );
            assert!(
                a.cerebral_atp_fraction < 0.55
                    && b.cerebral_atp_fraction > a.cerebral_atp_fraction
                    && c.cerebral_atp_fraction > 0.95
            );
        }
    }
    #[test]
    fn live_fuel() {
        let e = engine();
        for id in ADULTS {
            let mut prior = 0.;
            for fasting in [false, true] {
                let mut q = json!({"conservation_bus":{"maintenance_intake":"adaptive","metabolism":{"fasting":fasting}}});
                for clamp in [false, true] {
                    if clamp {
                        q["neuro"] = json!({"blood_glucose_mmol_l":2.});
                    }
                    let v = run(&e, id, 24. * 3600., &q, &Value::Null);
                    trace(if clamp { "clamp" } else { "host" }, id, 86400., &v);
                    ledger(&v);
                    let d = &v["conservation_bus"]["snapshot"]["derived"];
                    let a = obs(&v);
                    assert_eq!(n(a, "ketone_equivalent_mmol_l"), n(d, "ketone_mmol_l"));
                    assert_eq!(
                        n(a, "glucose_mmol_l"),
                        if clamp {
                            2.
                        } else {
                            n(d, "glucose_mg_dl") / 18.016
                        }
                    );
                    if clamp {
                        let atp = n(a, "cerebral_atp_fraction");
                        assert!(atp > prior);
                        prior = atp;
                    }
                }
            }
        }
    }
    #[test]
    fn intracranial_volume() {
        let e = engine();
        for id in ADULTS {
            let mut last = 0.;
            for min in [5., 15., 25., 35.] {
                let req = json!({"trauma":{"blunt_impact":{"site":"head","energy_joules":350.,"elapsed_minutes":min}}});
                let v = run(&e, id, 60. * min, &req, &Value::Null);
                trace("mass", id, 60. * min, &v);
                let icp = n(obs(&v), "icp_mmhg");
                assert!(icp > last);
                last = icp;
                ledger(&v);
                if min == 35. {
                    // Match the awake injury arm rather than a sleeping default day.
                    let awake = json!({"daily_life":{"enabled":false}});
                    let control = run(&e, id, 60. * min, &awake, &Value::Null);
                    println!("ICP124C {id} awake={} head={}", n(bar(&control),"hr_bpm"), n(bar(&v),"hr_bpm"));
                    assert!(n(bar(&v), "map_mmhg") > n(bar(&control), "map_mmhg"));
                    assert!(n(bar(&v), "hr_bpm") < n(bar(&control), "hr_bpm"));
                }
            }
        }
    }
    #[test]
    fn cushing_reflex() {
        use crate::autonomic::*;
        for is_male in [false, true] {
            let ctx = AutonomicContext {
                is_male,
                host_beta_blocker_occ: 0.,
                host_acei_occ: 0.,
                host_pao2_mmhg: 95.,
                age_brs_scale: 1.,
                age_hr_max_bpm: None,
            };
            let f = |icp, frozen| {
                evaluate_autonomic(
                    &AutonomicInput {
                        enabled: true,
                        intracranial_mmhg: icp,
                        elapsed_min: 1.,
                        freeze_baroreflex: frozen,
                        ..Default::default()
                    },
                    ctx,
                )
            };
            let a = f(10., false);
            let b = f(60., false);
            let c = f(60., true);
            let p = |v| super::pressure(10., v, 4., 40.);
            assert!(p(1.) - p(0.5) > p(0.5) - p(0.));
            assert_eq!(super::pressure(10., 0., 19., 40.), 19.);
            println!(
                "ICP4 {is_male} {} {} {} {} {} {}",
                a.map_mmhg, a.hr_bpm, b.map_mmhg, b.hr_bpm, c.map_mmhg, c.hr_bpm
            );
            assert!(b.map_mmhg > a.map_mmhg && b.hr_bpm < a.hr_bpm && c.map_mmhg < b.map_mmhg);
        }
    }

    #[test]
    fn replay() {
        let e = engine();
        for id in ADULTS {
            let mut live = day();
            live["conservation_bus"] = json!({"maintenance_intake":"adaptive"});
            for (i, q) in [day(), live, loss()].iter().enumerate() {
                let whole = run(&e, id, 1020., q, &Value::Null);
                for sec in [300.125, 600., 612.123456, 680.25, 900.] {
                    let a = run(&e, id, sec, q, &Value::Null);
                    let z = run(&e, id, 0., q, &a["life_checkpoint"]);
                    let b = run(&e, id, 1020. - sec, q, &z["life_checkpoint"]);
                    for (tag, v, w) in [("read", &a, &z), ("split", &whole, &b)] {
                        for k in [
                            "/autonomic/baroreflex",
                            "/brain_neuro/cerebral_autoreg",
                            "/brain_neuro/cerebral_exchange",
                            "/conservation_bus/snapshot",
                            "/life_checkpoint/qt_adaptation",
                        ] {
                            if k != "/conservation_bus/snapshot" || i != 0 {
                                assert!(v.pointer(k).is_some(), "{i} {k}");
                            }
                            assert!(v.pointer(k) == w.pointer(k), "{id} {i} {sec} {tag} {k}");
                        }
                    }
                    println!("REPLAY4 {id} {i} {sec}");
                }
            }
        }
    }
}
