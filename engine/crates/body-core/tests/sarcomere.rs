use body_core::{
    muscles::BodyMuscles,
    sarcomere::{head, params, Cycle, Effort},
};
use serde_json::Value;
#[test]
fn both_thighs_match_the_python_model() {
    let test: Value =
        serde_json::from_str(include_str!("../../../testdata/motion/sarcomere.json")).unwrap();
    let mut counts = [[0; 2]; 2];
    for (i, s) in ["female_ref", "male_ref"].iter().enumerate() {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join(format!("../../../data/routes/motion/{s}_muscles.json"));
        let muscles = BodyMuscles::parse(&std::fs::read_to_string(path).unwrap()).unwrap();
        for (j, name) in ["vastus_lateralis_l", "vastus_lateralis_r"]
            .iter()
            .enumerate()
        {
            let cycle = Cycle::new(&muscles.list[muscles.slot_of(name).unwrap()].1);
            for row in test["states"]
                .as_array()
                .unwrap()
                .iter()
                .filter(|r| r["subject"] == *s && r["name"] == *name)
            {
                let a = |k: usize| row["args"][k].as_f64().unwrap();
                let sample = muscles.sample_pkg(name, a(0)).unwrap();
                let cell = cycle.sample(
                    sample,
                    a(0),
                    Effort {
                        turns: a(1),
                        working: a(2) == params().watts,
                        elapsed_s: a(3),
                        recovery_s: a(4),
                    },
                );
                assert_eq!(cell.ls_um, sample.ls_um);
                let v = serde_json::to_value(cell).unwrap();
                for (k, expected) in row["values"].as_object().unwrap() {
                    assert!(
                        (v[k].as_f64().unwrap() - expected.as_f64().unwrap()).abs() < 1e-10,
                        "{s} {name} {k} theta {}",
                        a(0)
                    );
                }
                counts[i][j] += 1;
            }
        }
    }
    assert_eq!(counts, [[87; 2]; 2]);
    for r in test["heads"].as_array().unwrap() {
        let (stage, stroke) = head(r[0].as_f64().unwrap(), r[1].as_f64().unwrap());
        assert_eq!(stage, r[2].as_u64().unwrap() as u8);
        assert!((stroke - r[3].as_f64().unwrap()).abs() < 1e-12);
    }
}
