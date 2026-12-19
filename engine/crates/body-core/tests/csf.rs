//! A wall normal in the Python vectors selects the plexus-bearing
//! region. Reversing it must leave a ciliated wall without fronds.
use body_core::gen::{registry, spec::GenSpec, BodyQuery, GenInit};
use serde_json::Value;
use std::{
    collections::{HashMap, HashSet},
    fs,
    path::Path,
};

struct Wall {
    outward: [f64; 3],
    depth: f64,
    male: bool,
}
impl BodyQuery for Wall {
    fn male(&self) -> Option<bool> {
        Some(self.male)
    }
    fn inside(&self, p: [f64; 3]) -> bool {
        self.field("signed_distance", p).unwrap()[0] < 0.
    }
    fn field(&self, name: &str, p: [f64; 3]) -> Option<[f64; 3]> {
        match name {
            "signed_distance" => Some([
                self.outward.iter().zip(p).map(|(n, x)| n * x).sum::<f64>() - self.depth,
                0.,
                0.,
            ]),
            "tissue_axis" | "tissue_axis0" => Some([0., 1., 0.]),
            _ => None,
        }
    }
}

#[test]
fn ventricular_regions() {
    let rows: Vec<Value> = serde_json::from_str(include_str!("csf_reference.json")).unwrap();
    assert_eq!(rows.len(), 36);
    for level in [3, 4] {
        let p = Path::new(env!("CARGO_MANIFEST_DIR")).join(format!(
            "../../../generators/tissue.csf.l{level}/generator.json"
        ));
        let s = GenSpec::parse(&fs::read_to_string(p).unwrap()).unwrap();
        assert_eq!(s.structure_ids.len(), 36);
        assert!((s.interior.as_ref().unwrap().lumen_depth_m.unwrap() - 170e-6).abs() < 1e-12);
        for row in &rows {
            let sid = row["sid"].as_str().unwrap();
            assert!(s.structure_ids.iter().any(|x| x == sid));
            let g = registry(&s.id).unwrap()(&GenInit {
                spec: &s,
                templates: &HashMap::new(),
                structure_id: sid,
                shared: None,
            })
            .unwrap();
            let region: Option<[f64; 3]> = serde_json::from_value(row["normal"].clone()).unwrap();
            let mut wall = Wall {
                outward: region.unwrap_or([0., 0., 1.]),
                depth: row["wall"].as_f64().unwrap(),
                male: row["subject"] == "male_ref",
            };
            for front in [true, false] {
                let mut kinds = HashSet::new();
                // A single 320 um square can touch the side of a villus
                // whose core is in the next tile. Cover three lattice pitches.
                let last = |i: usize| {
                    if level == 4 && wall.outward[i] == 0. {
                        1
                    } else {
                        0
                    }
                };
                for x in -1..=last(0) {
                    for y in -1..=last(1) {
                        for z in -1..=last(2) {
                            for b in g.generate(&wall, [x, y, z]) {
                                let k = b.kind.as_deref().unwrap().rsplit('#').next().unwrap();
                                if k == "cilium" {
                                    for (tf, param) in
                                        b.transforms.chunks_exact(12).zip(b.params.chunks_exact(4))
                                    {
                                        let len =
                                            (tf[2].powi(2) + tf[6].powi(2) + tf[10].powi(2)).sqrt();
                                        assert!(
                                            (len as f64 - row["length"].as_f64().unwrap()).abs()
                                                < 1e-10
                                        );
                                        assert_eq!(param[2] as f64, row["hz"]);
                                        assert!((10.0..11.0).contains(&param[3]));
                                    }
                                }
                                if k == "erythrocyte" {
                                    assert!(b
                                        .params
                                        .chunks_exact(4)
                                        .all(|v| v[2] > 0. && v[3] < 0.));
                                }
                                if b.count > 0 {
                                    kinds.insert(k.to_owned());
                                }
                            }
                        }
                    }
                }
                let expected = front && region.is_some();
                if level == 3 {
                    assert!(kinds.contains("ependymal_layer"));
                    assert_eq!(kinds.contains("choroid_plexus_villus"), expected, "{sid}");
                } else {
                    for key in [
                        "ependymal_cell",
                        "cilium",
                        "capillary",
                        "erythrocyte",
                        "astrocyte",
                        "subependymal_neuropil",
                    ] {
                        assert!(kinds.contains(key), "{sid} missing {key}");
                    }
                    for key in [
                        "choroid_plexus_epithelial_cell",
                        "fenestrated_choroidal_capillary",
                    ] {
                        assert_eq!(kinds.contains(key), expected, "{sid} {key}");
                    }
                }
                wall.outward = wall.outward.map(|a| -a);
            }
            wall.depth = 0.01;
            assert!(
                g.generate(&wall, [0; 3]).is_empty(),
                "{sid} deep CSF is clear"
            );
        }
    }
}
