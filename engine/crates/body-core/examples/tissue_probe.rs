//! Headless check of the generic tissue recipes on a real body: for each probe in a plan (one structure of one subject,
//! a field folder, a generator.json and a list of world points), build a block of tiles around every point with the
//! same Rust generator the viewer runs and write what came out: instances per kind (cell type) and, for pictures, the
//! world position, depth below the organ surface and colour class of each instance (tube control points for fibres).
//!
//! cargo run --release --example tissue_probe -- plan.json out.json
//! plan.json: [{"subject","group","sid","fields":"<folder>","gen":"<generator.json>","points":[[x,y,z],...],"block":n}, ...]
use body_core::field::{Field, FieldHeader};
use body_core::gen::batch::Prim;
use body_core::gen::spec::GenSpec;
use body_core::gen::{registry, BodyQuery, FieldBody, GenInit};
use serde_json::{json, Value};
use std::collections::{BTreeMap, HashMap};
use std::path::Path;
use std::time::Instant;

fn load_field(folder: &Path, n: &str) -> Option<Field> {
    let hs = std::fs::read_to_string(folder.join(format!("{n}.json"))).ok()?;
    let hd: FieldHeader = serde_json::from_str(&hs).ok()?;
    let bytes = std::fs::read(folder.join(&hd.file)).ok()?;
    Field::new(hd, &bytes).ok()
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let plan: Vec<Value> = serde_json::from_str(&std::fs::read_to_string(&a[1]).expect("plan")).expect("plan json");
    let max_keep: usize = a.get(3).and_then(|s| s.parse().ok()).unwrap_or(4000);
    let mut out = vec![];
    let mut cache_dir = String::new();
    let mut fields: HashMap<String, Field> = HashMap::new();
    for p in &plan {
        let dir = p["fields"].as_str().unwrap().to_string();
        if dir != cache_dir {
            fields.clear();
            for n in ["signed_distance", "tissue_axis", "tissue_axis0"] {
                if let Some(f) = load_field(Path::new(&dir), n) {
                    fields.insert(n.to_string(), f);
                }
            }
            cache_dir = dir.clone();
        }
        let gpath = p["gen"].as_str().unwrap();
        let spec = match std::fs::read_to_string(gpath).map_err(|e| e.to_string()).and_then(|s| GenSpec::parse(&s)) {
            Ok(s) => s,
            Err(e) => {
                out.push(json!({"subject": p["subject"], "group": p["group"], "sid": p["sid"], "gen": gpath, "error": e}));
                continue;
            }
        };
        let sid = p["sid"].as_str().unwrap();
        let mut templates = HashMap::new();
        // The clearance test needs the same vertices used by the viewer.
        // Let the normal generation error report a missing or invalid shape
        // for this row without aborting all unrelated probes in the plan.
        if spec.id == "tissue.pancreas.l4" {
            let root = Path::new(gpath).parent().unwrap_or(Path::new("."));
            for t in &spec.templates {
                if !t.name.starts_with("islet_cell_") { continue; }
                let Ok(bytes) = std::fs::read(root.join(&t.file)) else { continue };
                let Ok(raw) = body_core::meshproc::decode_glb(&bytes) else { continue };
                templates.insert(t.name.clone(), body_core::gen::TemplateData { pos: raw.pos, idx: raw.idx });
            }
        }
        let init = GenInit { spec: &spec, templates: &templates, structure_id: sid, shared: None };
        let g = match registry(&spec.id).ok_or("no maker".to_string()).and_then(|mk| mk(&init)) {
            Ok(g) => g,
            Err(e) => {
                out.push(json!({"subject": p["subject"], "group": p["group"], "sid": sid, "gen": spec.id, "error": e}));
                continue;
            }
        };
        let body = FieldBody::new(&fields);
        let edge = spec.tile_edge_m;
        let block = p["block"].as_i64().unwrap_or(1);
        for (pi, pt) in p["points"].as_array().unwrap().iter().enumerate() {
            let c = [pt[0].as_f64().unwrap(), pt[1].as_f64().unwrap(), pt[2].as_f64().unwrap()];
            let t0 = [(c[0] / edge).floor() as i64, (c[1] / edge).floor() as i64, (c[2] / edge).floor() as i64];
            let lo = -(block / 2);
            let hi = lo + block;
            let mut counts: BTreeMap<String, usize> = BTreeMap::new();
            let mut inst: Vec<[f64; 6]> = vec![];
            let mut kinds: Vec<String> = vec![];
            let mut tubes = 0usize;
            let t = Instant::now();
            let mut worst_ms = 0f64;
            let mut tiles = 0;
            for dx in lo..hi {
                for dy in lo..hi {
                    for dz in lo..hi {
                        let tile = [t0[0] + dx, t0[1] + dy, t0[2] + dz];
                        let corner = [tile[0] as f64 * edge, tile[1] as f64 * edge, tile[2] as f64 * edge];
                        let t1 = Instant::now();
                        let bs = g.generate(&body, tile);
                        worst_ms = worst_ms.max(t1.elapsed().as_secs_f64() * 1e3);
                        tiles += 1;
                        for b in &bs {
                            let k = b.kind.clone().unwrap_or_default();
                            let k = k.rsplit('#').next().unwrap_or("").to_string();
                            *counts.entry(k.clone()).or_default() += b.count;
                            let ki = match kinds.iter().position(|x| *x == k) {
                                Some(i) => i,
                                None => {
                                    kinds.push(k.clone());
                                    kinds.len() - 1
                                }
                            };
                            let mut push = |q: [f64; 3], cls: f32| {
                                let d = body.field("signed_distance", q).map(|v| -v[0]).unwrap_or(f64::NAN);
                                inst.push([q[0], q[1], q[2], d, cls as f64, ki as f64]);
                            };
                            match b.prim {
                                Prim::Mesh | Prim::Spheres => {
                                    for i in 0..b.count {
                                        let tr = &b.transforms[i * 12..i * 12 + 12];
                                        let q = [corner[0] + tr[3] as f64, corner[1] + tr[7] as f64, corner[2] + tr[11] as f64];
                                        push(q, b.params[i * 4]);
                                    }
                                }
                                Prim::Tube => {
                                    tubes += b.count;
                                    let np = b.points.len() / 4;
                                    for s in 0..np {
                                        let q = [corner[0] + b.points[s * 4] as f64, corner[1] + b.points[s * 4 + 1] as f64, corner[2] + b.points[s * 4 + 2] as f64];
                                        push(q, b.params.first().copied().unwrap_or(0.0));
                                    }
                                }
                                Prim::Sheet => {
                                    let np = b.points.len() / 4;
                                    for s in 0..np {
                                        let q = [corner[0] + b.points[s * 4] as f64, corner[1] + b.points[s * 4 + 1] as f64, corner[2] + b.points[s * 4 + 2] as f64];
                                        push(q, b.params.first().copied().unwrap_or(0.0));
                                    }
                                }
                            }
                        }
                    }
                }
            }
            // keep a bounded, evenly thinned sample for the pictures
            // per kind, so rare kinds (arterioles, venules) are not thinned away by the many cells
            let per = (max_keep / kinds.len().max(1)).max(600);
            let mut kept: Vec<Vec<f64>> = vec![];
            let mut step = 1usize;
            for ki in 0..kinds.len() {
                let all: Vec<&[f64; 6]> = inst.iter().filter(|v| v[5] as usize == ki).collect();
                let st = (all.len() / per).max(1);
                step = step.max(st);
                kept.extend(all.iter().step_by(st).map(|v| v.to_vec()));
            }
            let d_here = body.field("signed_distance", c).map(|v| -v[0]).unwrap_or(f64::NAN);
            out.push(json!({"subject": p["subject"], "group": p["group"], "sid": sid, "gen": spec.id, "level": spec.level, "point": pi,
                "at": c, "depth_m": d_here, "edge": edge, "block": block, "tiles": tiles, "ms": t.elapsed().as_secs_f64() * 1e3,
                "worst_tile_ms": worst_ms, "budget": spec.budget.max_instances, "counts": counts, "tubes": tubes, "kinds": kinds,
                "n_inst": inst.len(), "sample_step": step, "inst": kept}));
        }
        eprintln!("{} {} {} done", p["subject"], sid, spec.id);
    }
    std::fs::write(&a[2], serde_json::to_string(&out).unwrap()).unwrap();
}
