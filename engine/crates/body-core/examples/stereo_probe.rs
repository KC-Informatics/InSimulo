//! Drawn-geometry stereology probe (docs/SCORECARD.md): runs the viewer's own Rust generator on a block of tiles round
//! each plan point, as tools/tissue_probe.py's plan describes (examples/tissue_probe.rs), and writes the geometry itself:
//! per batch its kind, primitive and template, tube polylines with radii, mesh instance transforms and sheet pieces, all
//! in world metres. sim/scorecard/stereology.py measures what the generators draw from it. Reads, never changes, the
//! generators. Loads every field of the structure, the generator's templates and its shared spec, and gives the skin
//! generators a skin body, the way the viewer host feeds a generator slot.
//!
//! cargo run --release --example stereo_probe -- plan.json out.json
use body_core::field::{Field, FieldHeader};
use body_core::gen::batch::Prim;
use body_core::gen::spec::GenSpec;
use body_core::gen::skin_tissue::{FieldSkin, SiteGrid, SkinQuery};
use body_core::gen::{registry, BodyQuery, FieldBody, GenInit, TemplateData};
use body_core::meshproc::decode_glb;
use serde_json::{json, Value};
use std::collections::HashMap;
use std::path::Path;

fn load_field(folder: &Path, n: &str) -> Option<Field> {
    let hs = std::fs::read_to_string(folder.join(format!("{n}.json"))).ok()?;
    let hd: FieldHeader = serde_json::from_str(&hs).ok()?;
    let bytes = std::fs::read(folder.join(&hd.file)).ok()?;
    Field::new(hd, &bytes).ok()
}

/// The skin generators read the skin through `BodyQuery::skin` (as tests/skin_vectors.rs and the viewer host do).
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

/// Templates named in the spec, decoded from the generator folder (tests/kidney_vectors.rs `load_templates`).
fn load_templates(gdir: &Path, spec: &GenSpec) -> HashMap<String, TemplateData> {
    let mut templates = HashMap::new();
    for t in &spec.templates {
        if let Some(raw) = std::fs::read(gdir.join(&t.file)).ok().and_then(|b| decode_glb(&b).ok()) {
            templates.insert(t.name.clone(), TemplateData { pos: raw.pos, idx: raw.idx });
        }
    }
    templates
}

fn r6(x: f64) -> f64 {
    (x * 1e9).round() / 1e9
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let plan: Vec<Value> = serde_json::from_str(&std::fs::read_to_string(&a[1]).expect("plan")).expect("plan json");
    let mut out = vec![];
    let mut cache_dir = String::new();
    let mut fields: HashMap<String, Field> = HashMap::new();
    for p in &plan {
        let dir = p["fields"].as_str().unwrap().to_string();
        if dir != cache_dir {
            fields.clear();
            // every field the structure has (kidney/skin generators read more than the tissue recipes do)
            let mut names: Vec<String> = std::fs::read_dir(&dir).map(|rd| rd.filter_map(|e| e.ok())
                .filter_map(|e| e.file_name().to_str().and_then(|s| s.strip_suffix(".json")).map(|s| s.to_string())).collect())
                .unwrap_or_default();
            names.sort();
            for n in names {
                if let Some(f) = load_field(Path::new(&dir), &n) {
                    fields.insert(n, f);
                }
            }
            cache_dir = dir.clone();
        }
        let gpath = p["gen"].as_str().unwrap();
        let spec = match std::fs::read_to_string(gpath).map_err(|e| e.to_string()).and_then(|s| GenSpec::parse(&s)) {
            Ok(s) => s,
            Err(e) => {
                out.push(json!({"subject": p["subject"], "group": p["group"], "gen": gpath, "error": e}));
                continue;
            }
        };
        let sid = p["sid"].as_str().unwrap();
        // templates from the generator folder and the shared spec (L3 reads the tissue parameters of L4), as the viewer host does
        let gdir = Path::new(gpath).parent().unwrap().to_path_buf();
        let templates = load_templates(&gdir, &spec);
        let shared = spec.shared_id.as_ref().filter(|id| **id != spec.id).and_then(|id| {
            std::fs::read_to_string(gdir.parent().unwrap().join(id).join("generator.json")).ok().and_then(|s| GenSpec::parse(&s).ok())
        });
        let init = GenInit { spec: &spec, templates: &templates, structure_id: sid, shared: shared.as_ref() };
        let g = match registry(&spec.id).ok_or("no maker".to_string()).and_then(|mk| mk(&init)) {
            Ok(g) => g,
            Err(e) => {
                out.push(json!({"subject": p["subject"], "group": p["group"], "gen": spec.id, "error": e}));
                continue;
            }
        };
        let fb = FieldBody::new(&fields);
        let site = fields.get("skin_site").map(SiteGrid::from_field);
        let sb = match (&site, fields.get("signed_distance")) {
            (Some(st), Some(sd)) => Some(SkinBody { sk: Box::new(FieldSkin::new(sd, st, p["subject"].as_str() == Some("male_ref"))) }),
            _ => None,
        };
        let body: &dyn BodyQuery = match &sb {
            Some(s) => s,
            None => &fb,
        };
        let edge = spec.tile_edge_m;
        let block = p["block"].as_i64().unwrap_or(1);
        for (pi, pt) in p["points"].as_array().unwrap().iter().enumerate() {
            let c = [pt[0].as_f64().unwrap(), pt[1].as_f64().unwrap(), pt[2].as_f64().unwrap()];
            let t0 = [(c[0] / edge).floor() as i64, (c[1] / edge).floor() as i64, (c[2] / edge).floor() as i64];
            let lo = -(block / 2);
            let hi = lo + block;
            let mut batches = vec![];
            let mut tiles = vec![];
            for dx in lo..hi {
                for dy in lo..hi {
                    for dz in lo..hi {
                        let tile = [t0[0] + dx, t0[1] + dy, t0[2] + dz];
                        let corner = [tile[0] as f64 * edge, tile[1] as f64 * edge, tile[2] as f64 * edge];
                        // depth below the organ surface at the tile centre (inside when > 0)
                        let mid = [corner[0] + 0.5 * edge, corner[1] + 0.5 * edge, corner[2] + 0.5 * edge];
                        let dmid = match body.skin() {
                            Some(sk) => -sk.sd(mid),
                            None => body.field("signed_distance", mid).map(|v| -v[0]).unwrap_or(f64::NAN),
                        };
                        tiles.push(json!({"tile": tile, "depth_m": r6(dmid)}));
                        for b in g.generate(body, tile) {
                            let kind = b.kind.clone().unwrap_or_default();
                            let kind = kind.rsplit('#').next().unwrap_or("").to_string();
                            let w = |x: f32, k: usize| r6(corner[k] + x as f64);
                            let mut o = json!({"kind": kind, "count": b.count, "template": b.template, "fibre": b.fibre, "tile": tile});
                            match b.prim {
                                Prim::Tube => {
                                    let np = b.points.len() / 4;
                                    let pts: Vec<[f64; 4]> = (0..np).map(|s| [w(b.points[s * 4], 0), w(b.points[s * 4 + 1], 1), w(b.points[s * 4 + 2], 2), r6(b.points[s * 4 + 3] as f64)]).collect();
                                    o["prim"] = json!("tube");
                                    o["starts"] = json!(b.index);
                                    o["pts"] = json!(pts);
                                }
                                Prim::Mesh | Prim::Spheres => {
                                    let tr: Vec<Vec<f64>> = (0..b.count).map(|i| {
                                        let t = &b.transforms[i * 12..i * 12 + 12];
                                        let mut v: Vec<f64> = t.iter().map(|x| r6(*x as f64)).collect();
                                        v[3] = w(t[3], 0);
                                        v[7] = w(t[7], 1);
                                        v[11] = w(t[11], 2);
                                        v
                                    }).collect();
                                    o["prim"] = json!(if b.prim == Prim::Mesh { "mesh" } else { "spheres" });
                                    o["tr"] = json!(tr);
                                }
                                Prim::Sheet => {
                                    let np = b.points.len() / 4;
                                    let pts: Vec<[f64; 3]> = (0..np).map(|s| [w(b.points[s * 4], 0), w(b.points[s * 4 + 1], 1), w(b.points[s * 4 + 2], 2)]).collect();
                                    let pieces: Vec<[f32; 2]> = (0..b.count).map(|i| [b.params[i * 4 + 2], b.params[i * 4 + 3]]).collect();
                                    o["prim"] = json!("sheet");
                                    o["pts"] = json!(pts);
                                    o["pieces"] = json!(pieces);
                                }
                            }
                            batches.push(o);
                        }
                    }
                }
            }
            out.push(json!({"subject": p["subject"], "group": p["group"], "sid": sid, "gen": spec.id, "level": spec.level, "point": pi,
                "at": c, "edge": edge, "block": block, "tiles": tiles, "batches": batches}));
        }
        eprintln!("{} {} {} done", p["subject"], sid, spec.id);
    }
    std::fs::write(&a[2], serde_json::to_string(&out).unwrap()).unwrap();
}
