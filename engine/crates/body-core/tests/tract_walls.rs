//! Exercise the same preview path as the viewer on flat signed-distance
//! fields. The shell depth is exact here; the real grids are interpolated.
use body_core::gen::{batch::enforce_budget, recipe, registry, spec::GenSpec, BodyQuery, GenInit};
use std::{collections::HashMap, fs, path::Path};

struct Plane(f64);
impl BodyQuery for Plane {
    fn inside(&self, p: [f64; 3]) -> bool {
        self.0 > p[2]
    }
    fn field(&self, name: &str, p: [f64; 3]) -> Option<[f64; 3]> {
        match name {
            "signed_distance" => Some([p[2] - self.0, 0., 0.]),
            "tissue_axis" | "tissue_axis0" => Some([0., 1., 0.]),
            _ => None,
        }
    }
}

#[test]
fn epithelial_preview_keeps_nuclei_and_fills_depth_samples() {
    for (key, depth, layers) in [
        ("esophagus", 0.0035, 27),
        ("bladder", 0.003, 4),
        ("gallbladder", 0.0015, 1),
    ] {
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join(format!(
            "../../../generators/tissue.{key}.l4/generator.json"
        ));
        let mut spec = GenSpec::parse(&fs::read_to_string(path).unwrap()).unwrap();
        recipe::sections::prepare(&mut spec);
        let g = registry(&spec.id).unwrap()(&GenInit {
            spec: &spec,
            templates: &HashMap::new(),
            structure_id: &spec.structure_ids[0],
            shared: None,
        })
        .unwrap();
        let mut cells = 0;
        let mut nuclei = 0;
        let mut strata = std::collections::BTreeSet::new();
        for k in -1..=3 {
            let (mut rows, _) = g.preview(&Plane(depth), [0, 0, k]);
            assert!(!enforce_budget(
                &mut rows,
                spec.budget.max_instances,
                spec.budget.max_bytes
            ));
            for b in rows {
                if b.kind.as_deref().is_some_and(|s| s.ends_with("#nucleus")) {
                    nuclei += b.count;
                }
                if b.sheet_prisms {
                    cells += b.count;
                    for p in b.params.chunks_exact(4) {
                        // First apical rim vertex. The dome itself rises slightly above the rim.
                        let i = p[2] as usize;
                        let z = b.points[4 * i + 2] as f64 + k as f64 * spec.tile_edge_m;
                        assert!(z >= -1e-9, "{key} rim past the reference surface");
                        strata.insert((z * 1e6).round() as i32);
                    }
                }
            }
        }
        assert!(cells > 0, "{key}");
        assert_eq!(cells, nuclei, "{key}");
        assert!(strata.len() >= layers, "{key} {strata:?}");
    }
}
