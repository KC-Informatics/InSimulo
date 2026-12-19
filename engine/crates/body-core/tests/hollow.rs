//! Python's expected package, lining and lumen vectors. A wall cuts a
//! synthetic planar tile in half. A second tile lies deep in the lumen.
use body_core::gen::{registry, spec::GenSpec, BodyQuery, GenInit};
use serde_json::Value;
use std::{collections::HashMap, fs, path::Path};

struct Plane(f64);
impl BodyQuery for Plane {
    fn field(&self, name: &str, p: [f64; 3]) -> Option<[f64; 3]> {
        match name {
            "signed_distance" => Some([self.0 - p[2], 0., 0.]),
            "tissue_axis" | "tissue_axis0" => Some([1., 0., 0.]),
            _ => None,
        }
    }
    fn inside(&self, p: [f64; 3]) -> bool {
        p[2] > self.0
    }
}

#[test]
fn hollow_vectors() {
    let rows: Vec<Value> = serde_json::from_str(include_str!("hollow_reference.json")).unwrap();
    assert_eq!(rows.len(), 20);
    for row in rows {
        let sid = row["sid"].as_str().unwrap();
        let group = row["group"].as_str().unwrap();
        let depth = row["depth_um"].as_f64().map(|x| x * 1e-6);
        let clear = depth == Some(0.);
        for level in 3..=if clear { 3 } else { 4 } {
            let path = Path::new(env!("CARGO_MANIFEST_DIR")).join(format!(
                "../../../generators/tissue.{group}.l{level}/generator.json"
            ));
            let s = GenSpec::parse(&fs::read_to_string(path).unwrap()).unwrap();
            assert!(s.structure_ids.iter().any(|id| id == sid));
            let g = registry(&s.id).unwrap()(&GenInit {
                spec: &s,
                templates: &HashMap::new(),
                structure_id: sid,
                shared: None,
            })
            .unwrap();
            let Some(d) = depth else {
                assert!(s.interior.unwrap().lumen_depth_m.is_none());
                continue;
            };
            let body = Plane(s.tile_edge_m * 0.5 - d);
            let wall = g.generate(&body, [0; 3]);
            assert!(
                g.generate(&body, [0, 0, 2]).iter().all(|b| b.count == 0),
                "{sid} filled lumen"
            );
            if clear {
                assert!(wall.is_empty() && s.children.is_empty());
                continue;
            }
            assert!((s.interior.unwrap().lumen_depth_m.unwrap() - d).abs() < 1e-10);
            assert!(
                wall.iter().any(|b| b.count > 0),
                "{sid} L{level} missing wall"
            );
            if level == 4 {
                let kind = row["kind"].as_str().unwrap();
                assert!(
                    wall.iter()
                        .any(|b| b.count > 0 && b.kind.as_deref().unwrap().ends_with(kind)),
                    "{sid} missing {kind}"
                );
            }
        }
    }
}
