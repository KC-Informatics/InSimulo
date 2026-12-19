//! Frozen, Python-authored endocrine geometry. Regenerate with tools/islet_reference.py --write.
use body_core::gen::{
    batch::{checksum, enforce_budget},
    output::{TileOut, INST_STRIDE},
    registry,
    spec::GenSpec,
    BodyQuery, GenInit, TemplateData, TileGenerator,
};
use body_core::meshproc::decode_glb;
use serde_json::Value;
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
fn load(lv: u32, sid: &str) -> (GenSpec, HashMap<String, TemplateData>, Box<dyn TileGenerator>) {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join(format!("../../../generators/tissue.pancreas.l{lv}"));
    let s = GenSpec::parse(&fs::read_to_string(path.join("generator.json")).unwrap()).unwrap();
    let templates = s
        .templates
        .iter()
        .map(|t| {
            let mesh = decode_glb(&fs::read(path.join(&t.file)).unwrap()).unwrap();
            (t.name.clone(), TemplateData { pos: mesh.pos, idx: mesh.idx })
        })
        .collect();
    let g = registry(&s.id).unwrap()(&GenInit { spec: &s, templates: &templates, structure_id: sid, shared: None }).unwrap();
    (s, templates, g)
}

#[test]
fn endocrine_geometry_matches_python_on_sparse_tiles() {
    let records: Vec<Value> = serde_json::from_str(include_str!("islet_reference.json")).unwrap();
    assert_eq!(records.len(), 2);
    for record in records {
        let sid = record["sid"].as_str().unwrap();
        let (s, tm, mut g) = load(4, sid);
        let (s3, _, mut g3) = load(3, sid);
        let seed = record["seed"].as_i64().unwrap();
        g.set_global_seed(seed);
        g3.set_global_seed(seed);
        let c: [f64; 3] = std::array::from_fn(|i| record["centre"][i].as_f64().unwrap());
        let parent = c.map(|x| (x / s3.tile_edge_m).floor() as i64);
        let ell = g3.generate(&Interior, parent);
        let envelopes = ell.iter().find(|b| b.kind.as_deref().unwrap().ends_with("#islet_of_langerhans")).unwrap();
        assert_eq!(
            envelopes
                .transforms
                .chunks_exact(12)
                .filter(|m| (0..3).all(|i| (parent[i] as f64 * s3.tile_edge_m + m[4 * i + 3] as f64 - c[i]).abs() < 3e-10))
                .count(),
            1
        );
        let tiles = record["tiles"].as_array().unwrap();
        assert!(tiles.len() >= 4);
        let mut hits = 0;
        let mut cells = 0;
        for t in tiles.iter().rev() {
            let addr = std::array::from_fn(|i| t["tile"][i].as_i64().unwrap());
            let mut batches = g.generate(&Interior, addr);
            assert!(!enforce_budget(&mut batches, s.budget.max_instances, s.budget.max_bytes));
            assert!(!batches.iter().any(|b| b.kind.as_deref().unwrap().ends_with("#islet_of_langerhans")));
            let islet = |b: &body_core::gen::batch::Batch| b.kind.as_deref().unwrap().contains("#pancreatic_islet_");
            let expected: Vec<_> = batches.iter().filter(|b| islet(b)).cloned().collect();
            assert_eq!(expected.iter().map(|b|b.count).collect::<Vec<_>>(),
                t["counts"].as_array().unwrap().iter().map(|x|x.as_u64().unwrap() as usize).collect::<Vec<_>>());
            assert_eq!(checksum(&expected, s.tile_edge_m), t["checksum"].as_str().unwrap(), "{addr:?}");
            assert_eq!(expected.iter().map(|b| b.bytes()).sum::<usize>(), t["bytes"].as_u64().unwrap() as usize);
            let count = |id: &str| expected.iter().filter(|b|b.kind.as_deref().unwrap().ends_with(id)).map(|b|b.count).sum::<usize>();
            let n=count("#pancreatic_islet_cell");
            assert_eq!(n,count("#pancreatic_islet_nucleus"));
            cells += n;
            let out = TileOut::from_batches(0, addr, expected, &tm, 0.);
            for part in out.parts {
                let b = part.batch;
                assert_eq!(b.o2_coord.len(), b.count);
                assert_eq!(part.pick.len(), 4 * b.count);
                assert_eq!(part.inst.len(), INST_STRIDE * b.count);
                let marker = b.template.as_deref().unwrap().contains("islet_of_langerhans");
                for row in part.inst.chunks_exact(INST_STRIDE) {
                    let p: [f64; 3] = std::array::from_fn(|i| addr[i] as f64 * s.tile_edge_m + row[4 * i + 3] as f64);
                    assert_eq!(p.map(|v| (v / s.tile_edge_m).floor() as i64), addr);
                    if marker {
                        assert!((0..3).map(|i| (p[i] - c[i]).powi(2)).sum::<f64>().sqrt() < 33e-6);
                        hits += 1;
                    }
                }
            }
            let _ = g.generate(&Interior, [0, 5, -4]);
            let again: Vec<_> = g.generate(&Interior, addr).into_iter().filter(islet).collect();
            assert_eq!(checksum(&again, s.tile_edge_m), t["checksum"].as_str().unwrap());
        }
        assert!(hits > 0 && cells > hits);
        eprintln!("seed {seed}, {} tiles, {cells} cells, {hits} core nuclei", tiles.len());
    }
}

#[test]
fn no_islet_in_ampullary_sphincter() {
    for level in [3, 4] {
        let (_, _, g) = load(level, "sphincter_of_heptopancreatic_ampulla");
        for i in -2..=2 {
            assert!(!g
                .generate(&Interior, [i, -1, 0])
                .iter()
                .any(|b| b.count > 0 && b.kind.as_deref().unwrap().contains("islet")));
        }
    }
}
