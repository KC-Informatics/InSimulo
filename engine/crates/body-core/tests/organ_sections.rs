use body_core::gen::{
    batch::enforce_budget, registry, spec::GenSpec, BodyQuery, GenInit, TemplateData, TileGenerator,
};
use body_core::meshproc::decode_glb;
use std::{collections::HashMap, fs, path::Path};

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
fn load(
    key: &str,
) -> (
    GenSpec,
    HashMap<String, TemplateData>,
    Box<dyn TileGenerator>,
) {
    let path =
        Path::new(env!("CARGO_MANIFEST_DIR")).join(format!("../../../generators/tissue.{key}.l4"));
    let s = GenSpec::parse(&fs::read_to_string(path.join("generator.json")).unwrap()).unwrap();
    let templates = s
        .templates
        .iter()
        .map(|t| {
            let mesh = decode_glb(&fs::read(path.join(&t.file)).unwrap()).unwrap();
            (
                t.name.clone(),
                TemplateData {
                    pos: mesh.pos,
                    idx: mesh.idx,
                },
            )
        })
        .collect();
    let g = registry(&s.id).unwrap()(&GenInit {
        spec: &s,
        templates: &templates,
        structure_id: &s.structure_ids[0],
        shared: None,
    })
    .unwrap();
    (s, templates, g)
}

#[test]
fn cortical_capillaries_have_shared_junctions_and_red_cells() {
    let (spec, _, g) = load("cortex");
    let edge = spec.tile_edge_m;
    let mut degree = HashMap::new();
    let mut length = 0.;
    let mut red = 0;
    let mut links = 0;
    for i in -2..=2 {
        for j in -2..=2 {
            for k in -2..=2 {
                let mut bs = g.generate(&Interior, [i, j, k]);
                assert!(!enforce_budget(
                    &mut bs,
                    spec.budget.max_instances,
                    spec.budget.max_bytes
                ));
                for b in bs {
                    if b.template.as_deref() == Some("rbc") {
                        red += b.count;
                    }
                    if !b.kind.as_deref().unwrap_or("").ends_with("#capillary") {
                        continue;
                    }
                    for pts in b.points.chunks_exact(7 * 4) {
                        let a = &pts[..3];
                        let z = &pts[24..27];
                        length += (0..3)
                            .map(|d| f64::from(z[d] - a[d]).powi(2))
                            .sum::<f64>()
                            .sqrt();
                        links += 1;
                        for q in [a, z] {
                            let p: [f64; 3] = std::array::from_fn(|d| {
                                [i, j, k][d] as f64 * edge + f64::from(q[d])
                            });
                            if p.iter().all(|v| *v > -edge && *v < 2. * edge) {
                                let key = p.map(|v| (v * 1e8).round() as i64);
                                *degree.entry(key).or_insert(0) += 1;
                            }
                        }
                    }
                }
            }
        }
    }
    let density = length * 1e3 / (5. * edge * 1e3).powi(3);
    println!("cortical links={links} interior junctions={} incomplete={} RBCs={red} end-to-end mm/mm3={density}",degree.len(),degree.values().filter(|&&n| n!=6).count());
    assert!(red > links && !degree.is_empty());
    assert!(degree.values().all(|&n| n == 6));
    assert!((411.0..614.0).contains(&density));
}
#[test]
fn acini_are_hollow_and_pneumocytes_follow_walls() {
    for (key, a, b) in [
        ("lung", "alveolar_leaflet", "pneumocyte_ii"),
        ("pancreas", "wedge", "rbc"),
        ("cartilage", "lacuna", "chondrocyte"),
    ] {
        let (spec, _, g) = load(key);
        let mut counts = HashMap::new();
        for i in 0..2 {
            for j in 0..2 {
                for k in 0..2 {
                    let mut bs = g.generate(&Interior, [i, j, k]);
                    assert!(!enforce_budget(
                        &mut bs,
                        spec.budget.max_instances,
                        spec.budget.max_bytes
                    ));
                    for batch in bs {
                        assert!(!batch.kind.as_deref().unwrap_or("").ends_with("#acinus"));
                        // The cartilage renderer now uses differently sized
                        // ball meshes for the lacuna, cell and nucleus. Count
                        // their identities so a field of plain balls fails.
                        let name = if key == "cartilage" {
                            batch.kind.as_deref().unwrap_or_default()
                                .rsplit('#').next().unwrap_or_default().to_owned()
                        } else {
                            batch.template.unwrap_or_default()
                        };
                        *counts.entry(name).or_insert(0) += batch.count;
                    }
                }
            }
        }
        println!("{key} {counts:?}");
        if key == "cartilage" {
            assert_eq!(counts.get("lacuna"), counts.get("chondrocyte"));
            assert_eq!(counts.get("chondrocyte"), counts.get("chondrocyte_nucleus"));
        }
        assert!(counts.get(a).copied().unwrap_or(0) > 0 && counts.get(b).copied().unwrap_or(0) > 0);
    }
}
#[test]
fn vessel_depth_matches_lining() {
    for (key, depth) in [("artery", 0.0006), ("aorta", 0.0018), ("vein", 0.0004)] {
        let (spec, _, g) = load(key);
        assert_eq!(spec.interior.unwrap().lumen_depth_m, Some(depth));
        assert!(g.generate(&Interior, [0; 3]).iter().all(|b| b.count == 0));
    }
}

struct Mucosa;
impl BodyQuery for Mucosa {
    fn field(&self, name: &str, p: [f64; 3]) -> Option<[f64; 3]> {
        match name {
            "signed_distance" => Some([-p[2], 0., 0.]),
            "tissue_axis" | "tissue_axis0" => Some([0., 1., 0.]),
            _ => None,
        }
    }
    fn inside(&self, p: [f64; 3]) -> bool {
        p[2] > 0.
    }
}
#[test]
fn villus_core_meets_basal_poles_and_brush_faces_lumen() {
    let (s, _, g) = load("small_intestine");
    let mut tips = 0;
    let mut cores = 0;
    for i in -1..=1 {
        for j in -1..=1 {
            for k in 8..=12 {
                let mut batches = g.generate(&Mucosa, [i, j, k]);
                assert!(!enforce_budget(
                    &mut batches,
                    s.budget.max_instances,
                    s.budget.max_bytes
                ));
                for b in batches {
                    for (a, p) in b.transforms.chunks_exact(12).zip(b.params.chunks_exact(4)) {
                        let size = |axis: usize| {
                            (0..3)
                                .map(|d| (a[d * 4 + axis] as f64 * 1e6).powi(2))
                                .sum::<f64>()
                                .sqrt()
                        };
                        match b.template.as_deref() {
                            Some("villus_profile") => {
                                assert!((size(0) - 58.).abs() < 1e-3);
                                assert!((size(2) - 624.).abs() < 1e-3);
                                cores += 1;
                            }
                            Some("absorptive") => {
                                assert_eq!(p[3], 61.);
                                assert!((size(2) - 26.).abs() < 1e-3);
                                let apex =
                                    s.tile_edge_m * k as f64 + a[11] as f64 + 0.5 * a[10] as f64;
                                assert!(apex > 0.0013 && apex <= 0.002001);
                                if a[10] > 24e-6 {
                                    tips += 1
                                }
                            }
                            _ => (),
                        }
                    }
                }
            }
        }
    }
    println!("villi cores={cores} apical cells towards lumen={tips}");
    assert!(cores > 0 && tips > cores);
}

#[test]
fn villus_exchange_paths_remain_within_their_own_core() {
    let (s, _, g) = load("small_intestine");
    let mut count = 0;
    for i in -2..=2 {
        for j in -2..=2 {
            for k in 9..=11 {
                let batches = g.generate(&Mucosa, [i, j, k]);
                let Some(core) = batches
                    .iter()
                    .find(|b| b.template.as_deref() == Some("villus_profile"))
                else {
                    continue;
                };
                if core.count == 0 {
                    continue;
                }
                let get = |kind: &str| {
                    batches
                        .iter()
                        .find(|b| b.kind.as_deref().is_some_and(|x| x.ends_with(kind)))
                        .unwrap()
                };
                let vessel = get("#capillary");
                let lymph = get("#lacteal");
                assert_eq!(core.count, vessel.count);
                assert_eq!(core.count, lymph.count);
                for (n, t) in core.transforms.chunks_exact(12).enumerate() {
                    let z = [t[2], t[6], t[10]].map(|x| x / 624e-6);
                    let dot = |a: [f32; 3], b: [f32; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
                    for b in [vessel, lymph] {
                        let end = b
                            .index
                            .get(n + 1)
                            .map_or(b.points.len(), |a| 4 * *a as usize);
                        let mut highest = 0f32;
                        for q in b.points[4 * b.index[n] as usize..end].chunks_exact(4) {
                            let v = [q[0] - t[3], q[1] - t[7], q[2] - t[11]];
                            let h = dot(v, z);
                            let r2 = (dot(v, v) - h * h).max(0.) + (h - 283e-6).max(0.).powi(2);
                            assert!(r2.sqrt() + q[3] <= 29.01e-6);
                            assert!(h >= -312.01e-6);
                            highest = highest.max(h);
                        }
                        assert!(highest > 230e-6);
                    }
                    count += 1;
                }
            }
        }
    }
    assert!(s.tile_edge_m > 0. && count > 2);
}

#[test]
fn pancreatic_ducts_are_local_and_have_no_duplicate_owners() {
    let (s, _, g) = load("pancreas");
    let mut seen = std::collections::HashSet::new();
    for i in -1..=1 {
        for j in -1..=1 {
            for b in g.generate(&Interior, [i, j, 0]) {
                if b.kind
                    .as_deref()
                    .is_none_or(|k| !k.ends_with("#intercalated_duct"))
                {
                    continue;
                }
                for tube in b.points.chunks_exact(20) {
                    let grid = |n: usize| {
                        [
                            ((tube[n] as f64 + i as f64 * s.tile_edge_m) / 60e-6).floor() as i64,
                            ((tube[n + 1] as f64 + j as f64 * s.tile_edge_m) / 60e-6).floor()
                                as i64,
                            (tube[n + 2] as f64 / 60e-6).floor() as i64,
                        ]
                    };
                    let first = grid(0);
                    assert!(seen.insert(first));
                    assert_eq!(grid(16), [first[0] + 1, first[1], first[2]]);
                }
            }
        }
    }
    assert!(seen.len() > 20);
}
