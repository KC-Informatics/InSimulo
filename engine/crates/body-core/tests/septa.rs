//! Python intersects microvascular faces with sac walls. Rust clips sac faces.
use body_core::{
    gen::{batch::enforce_budget, registry, spec::GenSpec, BodyQuery, GenInit},
    sha256::sha256_hex,
};
use std::{
    collections::{HashMap, HashSet},
    fs,
    path::Path,
};
struct Interior;
impl BodyQuery for Interior {
    fn field(&self, name: &str, _: [f64; 3]) -> Option<[f64; 3]> {
        match name {
            "signed_distance" => Some([-0.004, 0., 0.]),
            "tissue_axis" | "tissue_axis0" => Some([0., 0., 1.]),
            _ => None,
        }
    }
    fn inside(&self, _: [f64; 3]) -> bool {
        true
    }
}
#[test]
fn independent_faces() {
    let source = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../../generators/tissue.lung.l4/generator.json");
    let s = GenSpec::parse(&fs::read_to_string(source).unwrap()).unwrap();
    let vectors: Vec<serde_json::Value> =
        serde_json::from_str(include_str!("septal_vectors.json")).unwrap();
    let mut errors = 0;
    for v in vectors {
        let tile = serde_json::from_value(v["tile"].clone()).unwrap();
        let sid = v["sid"].as_str().unwrap();
        let g = registry(&s.id).unwrap()(&GenInit {
            spec: &s,
            templates: &HashMap::new(),
            structure_id: sid,
            shared: None,
        })
        .unwrap();
        let mut rows = Vec::new();
        for b in g.generate(&Interior, tile) {
            if b.kind.as_deref().unwrap_or("").ends_with("#capillary") {
                for seg in b.points.chunks_exact(8) {
                    let pt = |i: usize| -> [i32; 3] {
                        std::array::from_fn(|k| (seg[i + k] as f64 * 1e9).round() as i32)
                    };
                    let mut pair = [pt(0), pt(4)];
                    pair.sort();
                    rows.push(pair);
                }
            }
        }
        rows.sort();
        let bytes = rows
            .iter()
            .flatten()
            .flatten()
            .flat_map(|i| i.to_le_bytes())
            .collect::<Vec<_>>();
        let sha = sha256_hex(&bytes);
        if rows.len() != v["n"].as_u64().unwrap() as usize || sha != v["sha256"] {
            eprintln!("{sid} {tile:?} got {} vs {} {sha}", rows.len(), v["n"]);
            errors += 1;
        }
    }
    assert_eq!(errors, 0);
}
#[test]
fn seam_degree_and_budget() {
    let s = GenSpec::parse(include_str!(
        "../../../../generators/tissue.lung.l4/generator.json"
    ))
    .unwrap();
    for sid in [
        "posterior_basal_bronchopulmonary_segment_r",
        "apical_bronchopulmonary_segment_l",
        "apical_bronchopulmonary_segment_r",
        "posterior_basal_bronchopulmonary_segment_l",
        "posetrior_basal_bronchopulmonary_segment_l",
    ] {
        let g = registry(&s.id).unwrap()(&GenInit {
            spec: &s,
            templates: &HashMap::new(),
            structure_id: sid,
            shared: None,
        })
        .unwrap();
        let mut degree = HashMap::new();
        let mut segments = HashSet::new();
        let mut max_instances = 0;
        let mut red = 0;
        for x in -1..=1 {
            for y in -1..=1 {
                for z in -1..=1 {
                    let tile = [x, y, z];
                    let mut bs = g.generate(&Interior, tile);
                    max_instances = max_instances.max(bs.iter().map(|b| b.count).sum::<usize>());
                    assert!(!enforce_budget(
                        &mut bs,
                        s.budget.max_instances,
                        s.budget.max_bytes
                    ));
                    for b in bs {
                        if b.template.as_deref() == Some("rbc") {
                            red += b.count;
                        }
                        if !b.kind.as_deref().unwrap_or("").ends_with("#capillary") {
                            continue;
                        }
                        for seg in b.points.chunks_exact(8) {
                            let pt = |i: usize| -> [i64; 3] {
                                std::array::from_fn(|k| {
                                    ((seg[i + k] as f64 + tile[k] as f64 * s.tile_edge_m) * 1e9)
                                        .round() as i64
                                })
                            };
                            let mut pair = [pt(0), pt(4)];
                            pair.sort();
                            assert!(segments.insert(pair));
                            for p in pair {
                                if p.iter().all(|&v| (-90000..250000).contains(&v)) {
                                    *degree.entry(p).or_insert(0) += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
        let loose = degree.values().filter(|&&n| n < 2).count();
        eprintln!("{sid}: {} edges {} nodes {loose} loose endpoints {max_instances} max instances {red} RBC",segments.len(),degree.len());
        assert!(degree.len() > 100 && red > 100);
        assert_eq!(loose, 0);
    }
}

/// Stereology of the emitted sac anchors, not explicit Voronoi-equivalent
/// diameters or projected airspace areas. Each interior tile is 8 mm^3.
#[test]
fn emitted_alveolar_profiles() {
    let s = GenSpec::parse(include_str!(
        "../../../../generators/tissue.lung.l3/generator.json"
    ))
    .unwrap();
    let mut n = 0;
    let mut diameter = 0.;
    for sid in &s.structure_ids {
        let g = registry(&s.id).unwrap()(&GenInit {
            spec: &s,
            templates: &HashMap::new(),
            structure_id: sid,
            shared: None,
        })
        .unwrap();
        let mut bs = g.generate(&Interior, [0; 3]);
        assert!(!enforce_budget(
            &mut bs,
            s.budget.max_instances,
            s.budget.max_bytes
        ));
        for b in bs {
            if b.kind
                .as_deref()
                .unwrap_or("")
                .ends_with("#pulmonary_alveolus")
            {
                for t in b.transforms.chunks_exact(12) {
                    diameter += 1e6
                        * [0, 4, 8]
                            .iter()
                            .map(|&i| (t[i] as f64).powi(2))
                            .sum::<f64>()
                            .sqrt();
                    n += 1;
                }
            }
        }
    }
    let density = n as f64 / (s.tile_edge_m * 1e3).powi(3) / s.structure_ids.len() as f64;
    let mean = diameter / n as f64;
    eprintln!(
        "{} lung sites, {n} sacs, {density:.2}/mm3, {mean:.2} um mean profile",
        s.structure_ids.len()
    );
    assert!((145.0..=195.0).contains(&density));
    assert!((185.0..=209.0).contains(&mean));
}
