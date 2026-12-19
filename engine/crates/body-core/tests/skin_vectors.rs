//! The 24 test vectors of the three skin generators (generators/*/vectors/*.json) against the Rust ports, plus seamless
//! tiling (two half boxes = the whole tile) and per-tile timing.
use body_core::field::Field;
use body_core::gen::batch::{checksum, enforce_budget, Batch, Prim};
use body_core::gen::skin_tissue::{FieldSkin, SiteGrid, SkinQuery, SyntheticSkin};
use body_core::gen::spec::GenSpec;
use body_core::gen::{registry, BodyQuery, GenInit};
use serde_json::Value;
use std::collections::HashMap;
use std::path::PathBuf;
use std::time::Instant;

fn repo() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../../")
}

fn skin_fields(subject: &str) -> Option<PathBuf> {
    let mut roots: Vec<PathBuf> = Vec::new();
    if let Ok(env_root) = std::env::var("KC_BODY_PACKAGES") {
        if !env_root.trim().is_empty() {
            roots.push(PathBuf::from(env_root));
        }
    }
    roots.push(PathBuf::from("./packages"));
    roots.push(PathBuf::from("./packages"));
    // Optional local fixtures: commit 7158fe9 refreshed skin/hair vectors against the V4 smooth overlay
    roots.push(PathBuf::from("./optional-fixtures/smooth/overlay"));
    roots.push(PathBuf::from("./optional-fixtures/smooth/overlay"));
    roots.push(PathBuf::from("./optional-fixtures/final/overlay"));
    roots.push(PathBuf::from("./optional-fixtures/final/overlay"));
    roots.push(PathBuf::from("./packages"));
    roots.push(PathBuf::from("./packages"));
    for root in roots {
        for rel in [format!("{subject}/integumentary/skin/fields"), format!("_stage_skin/{subject}/integumentary/skin/fields")] {
            let p = root.join(&rel);
            if p.join("skin_site.json").exists() && p.join("signed_distance.json").exists() {
                return Some(p);
            }
        }
    }
    None
}

fn load_field(folder: &std::path::Path, n: &str) -> Field {
    let hs = std::fs::read_to_string(folder.join(format!("{n}.json"))).unwrap();
    let hd: body_core::field::FieldHeader = serde_json::from_str(&hs).unwrap();
    let bytes = std::fs::read(folder.join(&hd.file)).unwrap();
    Field::new(hd, &bytes).unwrap()
}

struct SkinBody<'a> {
    sk: Box<dyn SkinQuery + 'a>,
}
impl<'a> BodyQuery for SkinBody<'a> {
    fn field(&self, _name: &str, _p: [f64; 3]) -> Option<[f64; 3]> {
        None
    }
    fn inside(&self, p: [f64; 3]) -> bool {
        self.sk.sd(p) < 0.0
    }
    fn skin(&self) -> Option<&dyn SkinQuery> {
        Some(self.sk.as_ref())
    }
}

fn anchors(b: &Batch, corner: [f64; 3]) -> Vec<[f64; 3]> {
    let mut o = vec![];
    for i in 0..b.count.min(3) {
        let q: [f32; 3] = match b.prim {
            Prim::Mesh | Prim::Spheres => [b.transforms[i * 12 + 3], b.transforms[i * 12 + 7], b.transforms[i * 12 + 11]],
            Prim::Tube => {
                let s = b.index[i] as usize;
                [b.points[s * 4], b.points[s * 4 + 1], b.points[s * 4 + 2]]
            }
            Prim::Sheet => {
                let s = b.params[i * 4 + 2] as usize;
                [b.points[s * 4], b.points[s * 4 + 1], b.points[s * 4 + 2]]
            }
        };
        o.push([(q[0] as f64 + corner[0]) - corner[0], (q[1] as f64 + corner[1]) - corner[1], (q[2] as f64 + corner[2]) - corner[2]]);
    }
    o
}

struct Outcome {
    name: String,
    counts_ok: bool,
    counts: Vec<(usize, usize)>,
    max_diff_rel: f64,
    checksum_ok: bool,
    bytes: (usize, usize),
    ms: f64,
}

fn run_generator(folder: &str) -> Vec<Outcome> {
    let gdir = repo().join("generators").join(folder);
    let spec = GenSpec::parse(&std::fs::read_to_string(gdir.join("generator.json")).unwrap()).unwrap();
    let templates = HashMap::new();
    let maker = registry(&spec.id).expect("registered");
    // KC_VECTORS_ROOT=<dir containing <generator id>/vectors/*.json> reads regenerated vectors instead of the committed ones
    let vdir = match std::env::var("KC_VECTORS_ROOT") {
        Ok(r) if !r.is_empty() => PathBuf::from(r).join(folder).join("vectors"),
        _ => gdir.join("vectors"),
    };
    let mut files: Vec<_> = std::fs::read_dir(vdir).unwrap().map(|e| e.unwrap().path()).collect();
    files.sort();
    let mut fields: HashMap<String, (Field, SiteGrid)> = HashMap::new();
    for s in ["female_ref", "male_ref"] {
        if let Some(f) = skin_fields(s) {
            fields.insert(s.to_string(), (load_field(&f, "signed_distance"), SiteGrid::from_field(&load_field(&f, "skin_site"))));
        }
    }
    let mut out = vec![];
    for f in files {
        let v: Value = serde_json::from_str(&std::fs::read_to_string(&f).unwrap()).unwrap();
        let subject = v["subject"].as_str().unwrap().to_string();
        let tile: Vec<i64> = v["place"]["tile"].as_array().unwrap().iter().map(|x| x.as_i64().unwrap()).collect();
        let tile = [tile[0], tile[1], tile[2]];
        let exp = &v["expected"];
        let body = if subject == "synthetic" {
            SkinBody { sk: Box::new(SyntheticSkin { site_id: v["site_id"].as_i64().unwrap() as i32, male: false }) }
        } else {
            match fields.get(&subject) {
                Some((sd, st)) => SkinBody { sk: Box::new(FieldSkin::new(sd, st, subject == "male_ref")) },
                None => {
                    eprintln!("SKIPPED {}: skin fields not found", f.display());
                    continue;
                }
            }
        };
        let mut gen = maker(&GenInit { spec: &spec, templates: &templates, structure_id: "skin", shared: None }).unwrap();
        gen.set_global_seed(v["global_seed"].as_i64().unwrap());
        let t0 = Instant::now();
        let mut batches = gen.generate(&body, tile);
        enforce_budget(&mut batches, spec.budget.max_instances, spec.budget.max_bytes);
        let ms = t0.elapsed().as_secs_f64() * 1000.0;
        let eb = exp["batches"].as_array().unwrap();
        let counts: Vec<(usize, usize)> = batches.iter().enumerate().map(|(i, b)| (b.count, eb.get(i).map(|x| x["count"].as_u64().unwrap() as usize).unwrap_or(usize::MAX))).collect();
        let counts_ok = batches.len() == eb.len() && counts.iter().all(|c| c.0 == c.1);
        let edge = spec.tile_edge_m;
        let corner = [tile[0] as f64 * edge, tile[1] as f64 * edge, tile[2] as f64 * edge];
        let mut max_diff = 0.0f64;
        let samples = exp["first_anchor_positions_rel_to_tile_corner_m"].as_array().unwrap();
        for (i, b) in batches.iter().enumerate() {
            let mine = anchors(b, corner);
            if let Some(s) = samples.get(i).and_then(|x| x.as_array()) {
                for (a, e) in mine.iter().zip(s.iter()) {
                    let e = e.as_array().unwrap();
                    for c in 0..3 {
                        max_diff = max_diff.max((a[c] - e[c].as_f64().unwrap()).abs());
                    }
                }
            }
        }
        let cs = checksum(&batches, edge);
        let tb: usize = batches.iter().map(|b| b.bytes()).sum();
        out.push(Outcome {
            name: f.file_name().unwrap().to_string_lossy().to_string(),
            counts_ok,
            counts,
            max_diff_rel: max_diff / edge,
            checksum_ok: cs == exp["checksum_sha256"].as_str().unwrap(),
            bytes: (tb, exp["total_bytes"].as_u64().unwrap() as usize),
            ms,
        });
    }
    out
}

fn report(id: &str, o: &[Outcome]) {
    eprintln!("--- {id}");
    for x in o {
        eprintln!(
            "{:<28} counts {} {:?}  anchor diff {:.2e} x edge  bytes {}/{}  checksum {}  ({:.2} ms)",
            x.name,
            if x.counts_ok { "EQUAL" } else { "DIFFER" },
            x.counts,
            x.max_diff_rel,
            x.bytes.0,
            x.bytes.1,
            if x.checksum_ok { "EQUAL" } else { "differs" },
            x.ms
        );
    }
}

fn check(id: &str) {
    let o = run_generator(id);
    report(id, &o);
    let n_ok = o.iter().filter(|x| x.counts_ok && x.checksum_ok && x.bytes.0 == x.bytes.1).count();
    eprintln!("{id}: {n_ok}/{} vectors identical", o.len());
    assert_eq!(o.len(), 8);
    assert_eq!(n_ok, o.len(), "{id}: every vector must match");
}

#[test]
fn hair_l2_vectors() {
    check("hair.l2.shafts");
}
#[test]
fn skin_l3_vectors() {
    check("skin.l3.layers_and_appendages");
}
#[test]
fn skin_l4_vectors() {
    check("skin.l4.epidermis_cells");
}

/// Seamless tiling: a tile split in two halves along each axis gives, instance for instance, the same cells as the
/// whole tile (every element is kept by its own anchor in [lo, hi)).
#[test]
fn halves_equal_whole() {
    use body_core::gen::{hair_l2::HairL2, skin_l3::SkinL3, skin_l4::SkinL4};
    let mut fields: HashMap<String, (Field, SiteGrid)> = HashMap::new();
    for s in ["female_ref", "male_ref"] {
        if let Some(f) = skin_fields(s) {
            fields.insert(s.to_string(), (load_field(&f, "signed_distance"), SiteGrid::from_field(&load_field(&f, "skin_site"))));
        }
    }
    let sp = |g: &str| GenSpec::parse(&std::fs::read_to_string(repo().join("generators").join(g).join("generator.json")).unwrap()).unwrap();
    let (s2, s3, s4) = (sp("hair.l2.shafts"), sp("skin.l3.layers_and_appendages"), sp("skin.l4.epidermis_cells"));
    let (g2, g3, g4) = (HairL2::from_spec(&s2), SkinL3::from_spec(&s3), SkinL4::from_spec(&s4));
    let mut checked = 0;
    for (subject, tiles) in [("female_ref", vec![([2i64, 81, -1], 0.02f64), ([-6, 822, -6], 0.002), ([-143, 10297, -121], 0.00016)]), ("male_ref", vec![([0, 80, 6], 0.02), ([-28, 797, 30], 0.002), ([367, 11207, 252], 0.00016)])] {
        let Some((sd, st)) = fields.get(subject) else { continue };
        let body = SkinBody { sk: Box::new(FieldSkin::new(sd, st, subject == "male_ref")) };
        for (tile, edge) in tiles {
            let lo = [tile[0] as f64 * edge, tile[1] as f64 * edge, tile[2] as f64 * edge];
            let hi = [lo[0] + edge, lo[1] + edge, lo[2] + edge];
            let run = |l: [f64; 3], h: [f64; 3]| -> Vec<usize> {
                let b = match edge {
                    e if e > 0.01 => g2.region(&body, l, h, lo),
                    e if e > 0.001 => g3.region(&body, l, h, lo),
                    _ => g4.region(&body, l, h, lo),
                };
                b.iter().map(|x| x.count).collect()
            };
            let whole = run(lo, hi);
            for axis in 0..3 {
                let mut mid_hi = hi;
                mid_hi[axis] = lo[axis] + 0.5 * edge;
                let mut mid_lo = lo;
                mid_lo[axis] = lo[axis] + 0.5 * edge;
                let a = run(lo, mid_hi);
                let b = run(mid_lo, hi);
                let sum: Vec<usize> = a.iter().zip(b.iter()).map(|(x, y)| x + y).collect();
                assert_eq!(sum, whole, "{subject} edge {edge} axis {axis}: halves must add up to the whole tile");
                checked += 1;
            }
            eprintln!("{subject} edge {edge}: whole {:?}", whole);
        }
    }
    eprintln!("halves_equal_whole: {checked} splits checked");
}
