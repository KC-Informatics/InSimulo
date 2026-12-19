use body_core::breath::*;
use serde_json::Value;

#[test]
fn python_geometry_and_phases() {
    let data: Value =
        serde_json::from_str(include_str!("../../../testdata/motion/breath.json")).unwrap();
    let mut total = 0;
    for row in data.as_array().unwrap() {
        let p = profile(row["subject"].as_str().unwrap()).unwrap();
        let v = tidal(row["phase"].as_f64().unwrap(), p.ti) * row["vt"].as_f64().unwrap();
        assert!((v - row["litres"].as_f64().unwrap()).abs() < 1e-12);
        for i in 0..10 {
            let pt = std::array::from_fn(|j| row["points"][i][j].as_f64().unwrap());
            let d = displacement(pt, p.bounds, v);
            for (j, a) in d.iter().enumerate() {
                assert!((a - row["delta"][i][j].as_f64().unwrap()).abs() < 1e-12);
            }
            total += 1;
        }
    }
    assert_eq!(total, 700);
    assert!(profile("unknown").is_none());
}

#[test]
fn load_pause_scenario_and_deep_stabilisation() {
    for name in ["female_ref", "male_ref"] {
        let p = profile(name).unwrap();
        let mut c = Clock::default();
        c.tick(name, 0., 1.);
        assert_eq!(c.rates, p.rest);
        for (mode, expected) in [
            (1, p.bike),
            (8, p.run[0]),
            (9, p.run[1]),
            (10, p.run[2]),
            (0, p.rest),
        ] {
            c.drive.activity = mode;
            let mut last = c.phase;
            for _ in 0..600 {
                c.tick(name, 1. / 60., 0.45);
                assert!((c.phase - last).rem_euclid(1.) < 0.011);
                last = c.phase;
            }
            for (x, y) in c.rates.iter().zip(expected) {
                assert!((x - y).abs() < 0.001);
            }
            c.speed = Some(0.);
            let frozen = (c.rates, c.phase);
            c.tick(name, 0.25, 0.001);
            assert_eq!((c.rates, c.phase), frozen);
            assert_eq!(c.rows()[1][0], 0.);
            c.speed = Some(1.);
        }
        c.speed = Some(0.);
        c.drive = Drive {
            hr: 142.,
            load: 1.,
            ..Drive::default()
        };
        let phase = c.phase;
        c.tick(name, 0.1, 1.);
        assert_eq!(phase, c.phase);
        assert_eq!(c.rates[0], 142.);
        assert!((c.rates[1] - p.bike[1]).abs() < 1e-8);
        let d = Drive {
            hr: 123.,
            load: 0.5,
            rr: 19.,
            vt: 1.2,
            activity: 1,
        };
        assert_eq!(p.target(d), [123., 19., 1.2]);
        assert_eq!(
            p.target(Drive {
                hr: f64::NAN,
                ..Drive::default()
            }),
            p.rest
        );
    }
}
