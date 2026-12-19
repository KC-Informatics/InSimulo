// Compile the worker's CPU display pass against the native reference batches.
#[allow(dead_code)]
#[path = "../../body-view/src/tissue_finish.rs"]
mod display;

use body_core::{
    field::Field,
    gen::{batch::enforce_budget, registry, spec::GenSpec, FieldBody, GenInit},
};
use std::{collections::HashMap, fs, path::Path};

/// Test the material inside each real structure, clear of the organ boundary
/// where a transect necessarily has open ends. An unmatched point is allowed
/// up to one nanometre of f32 quantisation between neighbouring tiles.
#[test]
#[ignore = "needs KC_BODY_PACKAGES with both registered field sets"]
fn actual_sections() {
    let packages = std::env::var_os("KC_BODY_PACKAGES").unwrap();
    for subject in ["female_ref", "male_ref"] {
        let right = if subject == "female_ref" {
            "renal_pyramid_a_r"
        } else {
            "renal_pyramid_a"
        };
        for (system, id) in [
            ("urinary", "renal_pyramid_a_l"),
            ("urinary", right),
            ("respiratory", "anterior_basal_bronchopulmonary_segment_l"),
            ("respiratory", "anterior_basal_bronchopulmonary_segment_r"),
        ] {
            let dir = Path::new(&packages)
                .join(subject)
                .join(system)
                .join(id)
                .join("fields");
            let fields: HashMap<_, _> = ["signed_distance", "tissue_axis", "tissue_axis0"]
                .into_iter()
                .map(|name| {
                    (
                        name,
                        Field::from_parts(
                            &fs::read_to_string(dir.join(format!("{name}.json"))).unwrap(),
                            &fs::read(dir.join(format!("{name}.bin"))).unwrap(),
                        )
                        .unwrap(),
                    )
                })
                .collect();
            let body = FieldBody::from_refs(
                fields.iter().map(|(&k, v)| (k, v)).collect(),
                None,
                subject == "male_ref",
            );
            let sd = &fields["signed_distance"];
            let frame = display::Pyramid::new(sd, fields.get("tissue_axis")).unwrap();
            let q = frame.section();
            let renal = system == "urinary";
            let spec = GenSpec::parse(if renal {
                include_str!("../../../../generators/tissue.renal_medulla.l4/generator.json")
            } else {
                include_str!("../../../../generators/tissue.lung.l4/generator.json")
            })
            .unwrap();
            let g = registry(&spec.id).unwrap()(&GenInit {
                spec: &spec,
                templates: &HashMap::new(),
                structure_id: id,
                shared: None,
            })
            .unwrap();
            let e = spec.tile_edge_m;
            let centre: [i64; 3] = std::array::from_fn(|i| (q[i] / e).floor() as i64);
            let mut ends = HashMap::new();
            let mut max_count = 0;
            for x in -1..=1 {
                for y in -1..=1 {
                    for z in -1..=1 {
                        let tile = std::array::from_fn(|i| centre[i] + [x, y, z][i]);
                        let mut batches = if renal {
                            frame.draw(&body, tile, e)
                        } else {
                            g.preview(&body, tile).0
                        };
                        display::surfaces(&spec.id, &mut batches);
                        assert!(!enforce_budget(
                            &mut batches,
                            spec.budget.max_instances,
                            spec.budget.max_bytes
                        ));
                        max_count = max_count.max(batches.iter().map(|b| b.count).sum::<usize>());
                        for (n, b) in batches.iter().enumerate() {
                            let group = if renal && n < 5 {
                                [0, 0, 1, 2, 2][n]
                            } else if b
                                .kind
                                .as_deref()
                                .unwrap_or_default()
                                .ends_with("#capillary")
                            {
                                3
                            } else {
                                continue;
                            };
                            for (i, start) in b.index.iter().enumerate() {
                                let end = b
                                    .index
                                    .get(i + 1)
                                    .map_or(b.points.len() / 4, |v| *v as usize);
                                for j in [*start as usize, end - 1] {
                                    let point: [f64; 3] = std::array::from_fn(|k| {
                                        b.points[4 * j + k] as f64 + tile[k] as f64 * e
                                    });
                                    if (0..3).all(|k| {
                                        (point[k] / e - centre[k] as f64 - 0.5).abs() < 0.75
                                    }) {
                                        assert!(sd.sample1(point) < -0.0001);
                                        *ends
                                            .entry((group, point.map(|x| (x * 1e9).round() as i64)))
                                            .or_insert(0) += 1usize;
                                    }
                                }
                            }
                        }
                    }
                }
            }
            assert!(ends.len() > 10);
            let mut loose = 0;
            for (&(group, [x, y, z]), &degree) in &ends {
                if degree != 1 {
                    continue;
                }
                let mut adjacent = 0;
                for a in x - 1..=x + 1 {
                    for b in y - 1..=y + 1 {
                        for c in z - 1..=z + 1 {
                            adjacent += ends.get(&(group, [a, b, c])).copied().unwrap_or(0);
                        }
                    }
                }
                if adjacent < 2 {
                    loose += 1
                }
            }
            eprintln!(
                "{subject} {id}: {} endpoints, {loose} loose, peak {max_count}",
                ends.len()
            );
            assert_eq!(loose, 0);
        }
    }
}
