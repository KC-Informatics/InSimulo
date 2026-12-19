use super::*;
use crate::{living_body::step_json, research::ResearchEngine};
use serde_json::{json, Value};

#[test]
fn delivery_and_finite_glycolysis() {
    for subject in [Subject::FemaleRef, Subject::MaleRef] {
        let mut s = ConservationBusState::reference(subject).snapshot(TICK).unwrap();
        assert_eq!(haemorrhagic_oxygen_debt(&s), (0., 1.));
        // Independently alter pressure, flow and oxygen carriage.
        s.derived.map_mmhg = 45.;
        assert_eq!(haemorrhagic_oxygen_debt(&s), (0., 1.));
        s.derived.co_l_min = 2.;
        s.derived.hepatic_blood_flow_l_min = 0.6;
        let (acid, clearance) = haemorrhagic_oxygen_debt(&s);
        assert!(acid > 0. && acid <= acid_limit(&s) && (0.5..1.).contains(&clearance));
        s.derived.hematocrit_frac *= 0.5;
        assert!(haemorrhagic_oxygen_debt(&s).0 > acid);
        s.derived.co_l_min = 10.;
        assert_eq!(haemorrhagic_oxygen_debt(&s), (0., 1.));

        let retained = lactate_retained(s.dt_h, clearance);
        assert!(retained < 1. && retained > lactate_retained(s.dt_h, 1.));
        let half = lactate_retained(s.dt_h / 2., clearance);
        let decay = (-clearance * s.dt_h).exp();
        assert!((retained - 0.5 * half * (1. + decay)).abs() < 1e-15);
        for available in [0., 0.5, 100.] {
            let mut p = [FluxChannel::Metabolism, FluxChannel::AcidBase]
                .map(|ch| FluxProposal::new(ch, Transfers::default(), Boundary::default()));
            s.stocks.muscle_glycogen_mmol = 1. + available;
            p[0].delta.d_muscle_glycogen_mmol = -1.;
            p[0].boundary.glucose_equiv_mmol = -1.;
            shock_glycolysis(&s, 0., acid, retained, &mut p).unwrap();
            let lac = p[0].delta.d_lactate_mmol;
            assert_eq!(lac, acid.min(2. * available) * retained);
            assert_eq!(p[1].delta.d_hco3_ecf_mmol, -lac);
            assert_eq!(p[1].boundary.bicarbonate_mmol, -lac);
            assert!((p[0].delta.d_muscle_glycogen_mmol + 1. + 0.5 * lac / retained).abs() < 1e-12);
            assert!(s.stocks.muscle_glycogen_mmol + p[0].delta.d_muscle_glycogen_mmol >= 0.);
        }
    }
}

#[test]
fn withdrawal_lactate_and_fractional_resume() {
    let eng = ResearchEngine::from_json(
        include_str!("../../../../data/routes/research/research_graph.json"),
        include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
    ).unwrap();
    for (id, bv) in [("female_ref", 4300.), ("male_ref", 5200.)] {
        let run = |fraction: f64, t: f64, cp: &Value| {
            let q = json!({"subject":id,"elapsed_seconds":t,"emit_checkpoint":true,
                "checkpoint":cp,"conservation_bus":{"maintenance_intake":"adaptive"},
                "trauma":{"haemorrhage":{"whole_blood_loss_ml":bv*fraction,"bleed_duration_min":10.}}});
            step_json(&eng, &q.to_string()).unwrap()
        };
        let mut last = 0.;
        let mut previous_buffer = f64::INFINITY;
        for f in [0., 0.15, 0.30, 0.45] {
            let direct = run(f, 1800., &Value::Null);
            let bus = &direct["conservation_bus"];
            let v = &bus["snapshot"]["derived"];
            let lac = v["lactate_mmol_l"].as_f64().unwrap();
            let ph = v["arterial_ph"].as_f64().unwrap();
            let co2 = bus["snapshot"]["stocks"]["paco2_mmhg"].as_f64().unwrap();
            println!("T7TEST {id} loss={f} lactate={lac} pH={ph} CO2={co2}");
            let stocks = &bus["snapshot"]["stocks"];
            let ecf: f64 = ["plasma_volume_l", "interstitial_volume_l", "extravascular_lung_water_l"]
                .iter().map(|k| stocks[k].as_f64().unwrap()).sum();
            let buffer = stocks["hco3_ecf_mmol"].as_f64().unwrap() / ecf;
            assert!((ph - 6.1 - (buffer / (0.03 * co2)).log10()).abs() < 1e-12);
            assert_eq!(v["lactate_mmol_l"], direct["systemic_homeostasis_t2"]["acid_base"]["lactate_mmol_l"]);
            if f >= 0.30 { assert!(buffer < previous_buffer); }
            previous_buffer = buffer;
            assert!(lac > last);
            last = lac;
            assert!(bus["audit"]["max_volume_balance_residual"].as_f64().unwrap() <= 1e-15);
            for k in ["max_ion_balance_residual", "max_mass_balance_residual"] {
                assert!(bus["audit"][k].as_f64().unwrap() <= 1e-12);
            }
            if f < 0.45 { continue; }
            assert!(lac > 2. && ph < 7.35 && co2 < 40.);
            for t in [427.5, 913.125] {
                let cut = run(f, t, &Value::Null);
                let read = run(f, 0., &cut["life_checkpoint"]);
                assert_eq!(cut["conservation_bus"]["snapshot"]["stocks"],
                    read["conservation_bus"]["snapshot"]["stocks"]);
                let resumed = run(f, 1800. - t, &read["life_checkpoint"]);
                assert_eq!(bus["snapshot"], resumed["conservation_bus"]["snapshot"]);
                assert_eq!(direct["cardiovascular"], resumed["cardiovascular"]);
            }
        }
    }
}
