//! The 16 test vectors of the two heart generators (generators/*/vectors/*.json) against the Rust ports.
//! All 8 vectors of each generator (female, male, synthetic, empty tile) must match exactly: counts, anchor positions,
//! bytes and checksum (v2 generators).
use body_core::field::Field;
use body_core::gen::batch::{checksum, enforce_budget, Batch, Prim};
use body_core::gen::spec::GenSpec;
use body_core::gen::{registry, BodyQuery, FieldBody, GenInit, TemplateData};
use body_core::meshproc::decode_glb;
use serde_json::Value;
use std::collections::HashMap;
use std::path::PathBuf;
use std::time::Instant;

fn repo() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../../")
}

fn packages() -> Option<PathBuf> {
    for p in ["./packages", "./packages", "./packages", "./packages"] {
        if PathBuf::from(p).exists() {
            return Some(PathBuf::from(p));
        }
    }
    None
}

struct Synthetic;
impl BodyQuery for Synthetic {
    fn field(&self, name: &str, p: [f64; 3]) -> Option<[f64; 3]> {
        if name == "wall_depth" {
            Some([0.5 + 10.0 * p[2], 0.0, 0.0])
        } else {
            Some([0.8, 0.6, 0.0])
        }
    }
    fn inside(&self, _p: [f64; 3]) -> bool {
        true
    }
}

struct Real {
    fields: HashMap<String, Field>,
}
impl Real {
    fn load(subject: &str) -> Option<Real> {
        let rel = if subject == "female_ref" { "cardiovascular/ventricle_l" } else { "cardiovascular/heart_ventricle_l" };
        let folder = packages()?.join(subject).join(rel).join("fields");
        let mut fields = HashMap::new();
        for n in ["wall_depth", "fibre_dir", "signed_distance"] {
            let h = folder.join(format!("{n}.json"));
            if !h.exists() {
                continue;
            }
            let hs = std::fs::read_to_string(&h).unwrap();
            let hd: body_core::field::FieldHeader = serde_json::from_str(&hs).unwrap();
            let bytes = std::fs::read(folder.join(&hd.file)).unwrap();
            fields.insert(n.to_string(), Field::new(hd, &bytes).unwrap());
        }
        Some(Real { fields })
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
        // as the Python harness: float32 value + corner, minus corner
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

fn load_templates(gdir: &std::path::Path, spec: &GenSpec) -> HashMap<String, TemplateData> {
    let mut templates = HashMap::new();
    for t in &spec.templates {
        let raw = decode_glb(&std::fs::read(gdir.join(&t.file)).unwrap()).unwrap();
        templates.insert(t.name.clone(), TemplateData { pos: raw.pos, idx: raw.idx });
    }
    templates
}

fn run_generator(folder: &str) -> Vec<Outcome> {
    let gdir = repo().join("generators").join(folder);
    let spec = GenSpec::parse(&std::fs::read_to_string(gdir.join("generator.json")).unwrap()).unwrap();
    let templates = load_templates(&gdir, &spec);
    let shared = spec.shared_id.as_ref().map(|id| {
        let d = std::fs::read_dir(repo().join("generators")).unwrap().map(|e| e.unwrap().path()).find(|p| p.file_name().unwrap().to_string_lossy() == id.as_str()).expect("shared generator folder");
        GenSpec::parse(&std::fs::read_to_string(d.join("generator.json")).unwrap()).unwrap()
    });
    let maker = registry(&spec.id).expect("registered");
    let mut gens: HashMap<String, Box<dyn body_core::gen::TileGenerator>> = HashMap::new();
    let mut files: Vec<_> = std::fs::read_dir(gdir.join("vectors")).unwrap().map(|e| e.unwrap().path()).collect();
    files.sort();
    let female = Real::load("female_ref");
    let male = Real::load("male_ref");
    let fb_f = female.as_ref().map(|r| FieldBody::new(&r.fields));
    let fb_m = male.as_ref().map(|r| FieldBody::new(&r.fields));
    let synth = Synthetic;
    let mut out = vec![];
    for f in files {
        let v: Value = serde_json::from_str(&std::fs::read_to_string(&f).unwrap()).unwrap();
        let subject = v["subject"].as_str().unwrap().to_string();
        let tile: Vec<i64> = v["place"]["tile"].as_array().unwrap().iter().map(|x| x.as_i64().unwrap()).collect();
        let tile = [tile[0], tile[1], tile[2]];
        let exp = &v["expected"];
        let body: &dyn BodyQuery = match subject.as_str() {
            "synthetic" => &synth,
            "female_ref" => match &fb_f {
                Some(r) => r,
                None => {
                    eprintln!("SKIPPED {}: packages folder not found", f.display());
                    continue;
                }
            },
            _ => match &fb_m {
                Some(r) => r,
                None => {
                    eprintln!("SKIPPED {}: packages folder not found", f.display());
                    continue;
                }
            },
        };
        let sid = v["place"]["structure_id"].as_str().unwrap().to_string();
        let gen = gens.entry(sid.clone()).or_insert_with(|| maker(&GenInit { spec: &spec, templates: &templates, structure_id: &sid, shared: shared.as_ref() }).unwrap());
        let t0 = Instant::now();
        let mut batches = gen.generate(body, tile);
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
            "{:<44} counts {} {:?}  largest anchor diff {:.3e} x tile edge  bytes {}/{}  checksum {}  ({:.2} ms native)",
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

fn check_exact(id: &str, o: &[Outcome]) {
    for x in o {
        assert!(x.counts_ok && x.max_diff_rel <= 1e-6 && x.checksum_ok && x.bytes.0 == x.bytes.1, "{id} {}: vector must match exactly", x.name);
    }
}

#[test]
fn heart_l3_vectors() {
    let o = run_generator("heart.l3.myocardial_architecture");
    report("heart.l3.myocardial_architecture", &o);
    assert_eq!(o.len(), 8);
    check_exact("l3", &o);
}

#[test]
fn heart_l4_vectors() {
    let o = run_generator("heart.l4.cardiomyocyte_and_capillary");
    report("heart.l4.cardiomyocyte_and_capillary", &o);
    check_exact("l4", &o);
}

#[test]
fn heart_l5_vectors() {
    let o = run_generator("heart.l5.organelles_and_capillary_lumen");
    report("heart.l5.organelles_and_capillary_lumen", &o);
    assert_eq!(o.len(), 8);
    check_exact("l5", &o);
}

/// Where the time of one level-3 tile goes (native, release): run with `-- --ignored --nocapture`.
#[test]
#[ignore]
fn profile_l3_parts() {
    use body_core::gen::heart_tissue::*;
    let g4 = repo().join("generators/heart.l4.cardiomyocyte_and_capillary");
    let spec4 = GenSpec::parse(&std::fs::read_to_string(g4.join("generator.json")).unwrap()).unwrap();
    let tp = TPar::from_spec(&spec4).unwrap();
    let real = Real::load("female_ref").unwrap();
    let fb = FieldBody::new(&real.fields);
    let edge = 0.002;
    for tile in [[18i64, 612, -24], [19, 612, -48], [44, 601, -29]] {
        let (lo, hi) = tile_box(tile, edge);
        let n = 20;
        let t0 = Instant::now();
        for _ in 0..n {
            let tis = Tissue::new(&tp, &fb, 0, "ventricle_l");
            let _ = tis.blocks_in(lo, hi, EDGE_MARGIN).iter().map(|k| tis.block_info(*k).ok).count();
        }
        let t_blocks = t0.elapsed().as_secs_f64() * 1000.0 / n as f64;
        let t0 = Instant::now();
        for _ in 0..n {
            let tis = Tissue::new(&tp, &fb, 0, "ventricle_l");
            let _ = tis.laminae(lo, hi, 0.25);
        }
        let t_lam = t0.elapsed().as_secs_f64() * 1000.0 / n as f64;
        let t0 = Instant::now();
        for _ in 0..n {
            let tis = Tissue::new(&tp, &fb, 0, "ventricle_l");
            let _ = tis.chains(lo, hi, 0.01);
        }
        let t_ch = t0.elapsed().as_secs_f64() * 1000.0 / n as f64;
        eprintln!("tile {:?}: block_info {:.2} ms, laminae {:.2} ms (incl. block_info), chains {:.2} ms (incl. block_info)", tile, t_blocks, t_lam, t_ch);
    }
}
