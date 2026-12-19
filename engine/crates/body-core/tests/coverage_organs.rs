//! Dispatch, template and primitive checks across recipe families.
//! The plane is a contract probe, not a substitute for the packaged grids.
use body_core::gen::{batch::enforce_budget, registry, spec::GenSpec, BodyQuery, GenInit};
use std::{collections::HashMap, fs, path::Path};
struct Plane(f64);
impl BodyQuery for Plane {
    fn field(&self, name: &str, p: [f64; 3]) -> Option<[f64; 3]> {
        match name {
            "signed_distance" => Some([-p[2] - self.0, 0., 0.]),
            "tissue_axis" | "tissue_axis0" => Some([1., 0., 0.]),
            _ => None,
        }
    }
    fn inside(&self, p: [f64; 3]) -> bool {
        p[2] + self.0 > 0.
    }
}
#[test]
fn every_descriptor_has_a_native_registration() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../generators");
    let mut checked = 0;
    for dir in fs::read_dir(root).unwrap() {
        let path = dir.unwrap().path();
        if !path.join("generator.json").exists() {
            continue;
        }
        let raw = fs::read_to_string(path.join("generator.json")).unwrap();
        let v: serde_json::Value = serde_json::from_str(&raw).unwrap();
        if v["level"].as_u64().unwrap_or(0) < 3 {
            continue;
        }
        let s = GenSpec::parse(&raw).unwrap_or_else(|e| panic!("{path:?}: {e}"));
        assert!(registry(&s.id).is_some(), "{}", s.id);
        for t in &s.templates {
            assert!(path.join(&t.file).is_file(), "{} {}", s.id, t.name);
        }
        checked += 1;
    }
    eprintln!("Registered L3+ descriptors {checked}");
    assert!(checked > 100);
}
#[test]
fn distinct_cells_and_clear_lumen() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../generators");
    for (family, kind, depth) in [
        ("enthesis", "fibrochondrocyte", 0.0003),
        ("spleen", "erythrocyte", 0.003),
        ("thymus", "thymocyte", 0.003),
        ("thyroid", "thyroid_follicular_cell", 0.001),
        ("seminal_vesicle", "seminal_secretory_cell", 0.00072),
        ("sclera", "fibroblast", 0.0002),
    ] {
        let path = root.join(format!("tissue.{family}.l4/generator.json"));
        let s = GenSpec::parse(&fs::read_to_string(path).unwrap()).unwrap();
        for sid in &s.structure_ids {
            let g = registry(&s.id).unwrap()(&GenInit {
                spec: &s,
                templates: &HashMap::new(),
                structure_id: sid,
                shared: None,
            })
            .unwrap();
            let mut n = 0;
            for i in -1..=1 {
                for j in -1..=1 {
                    let mut bs = g.generate(&Plane(depth), [i, j, 0]);
                    assert!(
                        !enforce_budget(&mut bs, s.budget.max_instances, s.budget.max_bytes),
                        "{sid} thinned"
                    );
                    for b in bs {
                        let k = b.kind.as_deref().unwrap_or("").rsplit('#').next().unwrap();
                        if k == kind {
                            n += b.count;
                        }
                        if family == "thymus" {
                            assert_ne!(k, "lymphoid_follicle");
                        }
                    }
                }
            }
            assert!(n > 0, "{sid} missing {kind}");
            if family == "seminal_vesicle" {
                assert_eq!(s.interior.as_ref().unwrap().lumen_depth_m, Some(0.0008));
                assert!(g
                    .generate(&Plane(0.002), [0; 3])
                    .iter()
                    .all(|b| b.count == 0));
            }
        }
    }
}
