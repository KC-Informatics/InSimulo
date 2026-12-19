use body_core::muscles::{BodyMuscles, MaterialFrame};
use body_core::pose::BodyPose;
use body_core::sarcomere::{Cycle, Effort};
use serde_json::Value;
use std::path::PathBuf;

#[test]
fn bilateral_contact_and_cell_clocks_match_the_master() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../..");
    let vectors: Value =
        serde_json::from_str(include_str!("../../../testdata/motion/run.json")).unwrap();
    for s in ["female_ref", "male_ref"] {
        let data: Value = serde_json::from_str(
            &std::fs::read_to_string(root.join(format!("data/routes/motion/{s}_run.json")))
                .unwrap(),
        )
        .unwrap();
        let pose = BodyPose::parse(&data["pose"].to_string()).unwrap();
        let mut count = 0;
        let mut checks = 0;
        for row in vectors
            .as_array()
            .unwrap()
            .iter()
            .filter(|r| r["subject"] == s)
        {
            let theta = row["angle"].as_f64().unwrap();
            let world = pose.world(theta);
            let (rel, base) = pose.rel(theta);
            let gpu = pose.gpu_rows(theta);
            for i in 0..11 {
                let expected = base.compose(&world[i]);
                for j in 0..3 {
                    for k in 0..4 {
                        let q = if k == 3 {
                            world[i].t[j]
                        } else {
                            world[i].r[j][k]
                        };
                        assert!(
                            (q - row["world"][i][j][k].as_f64().unwrap()).abs() < 1e-10,
                            "{s}/{theta} seg {i}"
                        );
                        let r = if k == 3 {
                            expected.t[j]
                        } else {
                            expected.r[j][k]
                        };
                        assert_eq!(gpu[3 * i + j][k], r as f32);
                    }
                }
            }
            assert_eq!(rel[11].t, rel[0].t);
            for (j, m) in data["models"].as_array().unwrap().iter().enumerate() {
                let model = BodyMuscles::parse(&m.to_string()).unwrap();
                for (side, name) in ["vastus_lateralis_l", "vastus_lateralis_r"]
                    .iter()
                    .enumerate()
                {
                    let slot = model.slot_of(name).unwrap();
                    let entry = &model.list[slot].1;
                    let sample = model.sample_slot(slot, theta).unwrap();
                    let centre =
                        std::array::from_fn(|k| entry.p0[k] + 0.5 * entry.axis[k] * entry.length_m);
                    let frame = MaterialFrame::at(entry, sample, &rel[1 + side], centre).unwrap();
                    assert_eq!(frame.display_focus(centre, 0.00028), frame.centre);
                    assert_eq!(frame.display_focus(centre, 1.35e-6), frame.centre);
                    let expected = &row["cells"][j * 2 + side];
                    assert_eq!(expected["name"], *name);
                    let cycle = Cycle::at_cadence(entry, m["cadence_rpm"].as_f64().unwrap());
                    let cell = cycle.sample(
                        sample,
                        theta,
                        Effort {
                            turns: 2.,
                            working: true,
                            elapsed_s: 47.,
                            recovery_s: 0.,
                        },
                    );
                    let v = serde_json::to_value(cell).unwrap();
                    for (key, y) in expected["values"].as_object().unwrap() {
                        assert!(
                            (v[key].as_f64().unwrap() - y.as_f64().unwrap()).abs() < 1e-9,
                            "{s}/{theta}/{name} {key}"
                        );
                    }
                    checks += 1;
                }
            }
            count += 1;
        }
        assert_eq!((count, checks), (13, 78));
        let parts = body_core::bike::parts(&pose);
        assert!(parts.iter().any(|p| p.name == "tread"));
        assert!(!parts.iter().any(|p| p.name == "saddle"));
    }
}
