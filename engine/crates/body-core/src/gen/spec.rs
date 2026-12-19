//! `generator.json` (contract/GENERATORS.md section 6) as the runtime reads it. Everything a generator needs to know
//! about itself comes from here; the runtime hard-codes nothing about a specific generator.
use serde_json::Value;
use std::collections::HashMap;

#[derive(Clone, Debug)]
pub struct Budget {
    pub max_instances: usize,
    pub max_bytes: usize,
    pub max_generate_ms: f64,
}

#[derive(Clone, Debug)]
pub struct TemplateRef {
    pub name: String,
    pub file: String,
    pub tier: String,
}

/// One thin anatomical layer band of a generator (depths in metres below the outer surface).
/// Used to slow camera zoom smoothly while thin layers are on screen at readable scale (~0.1x..1x screen width).
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct LayerBand {
    pub d_lo: f64,
    pub d_hi: f64,
    pub thick_m: f64,
}

#[derive(Clone, Debug)]
pub struct Interior {
    /// linear RGB fill colour for the organ interstitium when the camera eye is inside
    pub fill_rgb: [f32; 3],
    /// fraction of screen width w (behind the focal plane) at which exponential fog reaches 1 - 1/e (~63.2 %)
    pub fog_frac: f32,
    /// optional batch kind ids kept intact through the focal plane (clipped only close to the camera lens)
    pub uncut_kinds: Vec<String>,
    /// hollow organs (stomach, gut, bladder, airways, vessels): the wall is this thick (m below the outer surface); deeper
    /// is the hollow inside (lumen), which gets no organ fill and a "you are in the hollow" readout
    pub lumen_depth_m: Option<f64>,
}

#[derive(Clone, Debug)]
pub struct GenSpec {
    pub id: String,
    pub version: u32,
    pub level: u32,
    pub mode: String,
    pub tile_edge_m: f64,
    pub ontology: Vec<String>,
    pub structure_ids: Vec<String>,
    pub w_show_m: f64,
    pub w_hide_m: f64,
    pub fields: Vec<String>,
    pub budget: Budget,
    /// `parameters` and `structural` values (name -> value), as the Python reference's `load_pars` merges them
    pub par: HashMap<String, f64>,
    /// array-valued `parameters` / `structural` entries (e.g. `bin_M0_um`)
    pub arr: HashMap<String, Vec<f64>>,
    /// id of the generator whose parameters this one shares (`lattices[].seed_generator_id`), if any
    pub shared_id: Option<String>,
    pub templates: Vec<TemplateRef>,
    pub children: Vec<String>,
    /// optional human name of what the generator draws ("Heart muscle tissue"); the viewer derives one when absent
    pub label: Option<String>,
    /// fills a thin shell along a surface (the skin) rather than a volume: the tiles follow `signed_distance`
    pub surface: bool,
    /// how far an instance can reach out of the tile that owns it (a cell is kept by the tile holding its anchor): the
    /// sample block grows by this much so a cell from a neighbouring tile is not missing at a tile edge. `overhang_m` in
    /// generator.json, else 15 % of the tile edge.
    pub overhang_m: f64,
    /// draws INSIDE the instances of the coarser level (the organelles inside the L4 cells), so it does not take over from
    /// it: the coarser level keeps holding below its band while this one fades in. `overlay` in generator.json.
    pub overlay: bool,
    /// optional organ interior background fill + distance fog (`interior` in generator.json)
    pub interior: Option<Interior>,
    /// the tissue recipe of the generic generators (`tissue.*`, gen/recipe.rs), kept as JSON
    pub recipe: Option<Value>,
    /// thin anatomical layer bands extracted from `recipe.motifs` / `interior` (depths below outer surface, metres)
    pub layer_bands: Vec<LayerBand>,
}

/// A template entry such as `templates/x_b0.glb ... _b7.glb` stands for the series `x_b0 .. x_b7` (named `<entry>_b<i>`);
/// every other entry is one template.
pub fn expand_template(name: &str, file: &str) -> Vec<(String, String)> {
    if let Some((first, last)) = file.split_once(" ... ") {
        // first = `templates/stem_b0.glb`, last = `_b7.glb`
        if let (Some(a), Some(b)) = (first.rfind("_b"), last.rfind("_b")) {
            let stem = &first[..a];
            let ext_pos = last.rfind('.').unwrap_or(last.len());
            if let Ok(n) = last[b + 2..ext_pos].parse::<usize>() {
                let ext = &last[ext_pos..];
                return (0..=n).map(|i| (format!("{name}_b{i}"), format!("{stem}_b{i}{ext}"))).collect();
            }
        }
    }
    vec![(name.to_string(), file.to_string())]
}

fn num(v: &Value, what: &str) -> Result<f64, String> {
    v.as_f64().ok_or_else(|| format!("generator.json: {what} is not a number"))
}

/// The `band` (screen widths in metres at which a generator is shown) when generator.json has none, from the level:
/// level 2 (hair shafts, 2 cm tiles) 0.5 mm to 15 cm; level 3 (2 mm tiles) 0.3 mm to 3 cm; level 4 (160 um tiles) 15 um to
/// 1.5 mm; any other level from the tile edge.
fn default_band(level: u32, tile_edge: f64) -> (f64, f64) {
    match level {
        2 => (5e-4, 0.15),
        3 => (3e-4, 3e-2),
        4 => (1.5e-5, 1.5e-3),
        _ => (tile_edge * 0.075, tile_edge * 4.0),
    }
}

impl GenSpec {
    pub fn parse(json: &str) -> Result<GenSpec, String> {
        let v: Value = serde_json::from_str(json).map_err(|e| format!("generator.json: {e}"))?;
        let s = |k: &str| v.get(k).and_then(|x| x.as_str()).map(|x| x.to_string());
        let id = s("id").ok_or("generator.json: no id")?;
        let level = v.get("level").and_then(|x| x.as_u64()).unwrap_or(0) as u32;
        let tile_edge = num(v.get("tile_edge_m").ok_or("generator.json: no tile_edge_m")?, "tile_edge_m")?;
        // generators of the skin family declare no `band`: show at ~12 tiles' reach, hide at ~64 tile edges (see detail.rs)
        let band = v.get("band");
        let applies = v.get("applies_to").ok_or("generator.json: no applies_to")?;
        let strs = |x: Option<&Value>| -> Vec<String> {
            x.and_then(|a| a.as_array()).map(|a| a.iter().filter_map(|e| e.as_str().map(|t| t.to_string())).collect()).unwrap_or_default()
        };
        let bud = v.get("budget").ok_or("generator.json: no budget")?;
        let mut par = HashMap::new();
        let mut arr = HashMap::new();
        for section in ["parameters", "structural"] {
            if let Some(p) = v.get(section).and_then(|p| p.as_object()) {
                for (k, e) in p {
                    let val = if e.is_object() { e.get("value") } else { Some(e) };
                    match val {
                        Some(x) if x.is_number() => {
                            par.insert(k.clone(), x.as_f64().unwrap());
                        }
                        Some(x) if x.is_array() => {
                            let a: Vec<f64> = x.as_array().unwrap().iter().filter_map(|y| y.as_f64()).collect();
                            arr.insert(k.clone(), a);
                        }
                        _ => {}
                    }
                }
            }
        }
        let shared_id = v
            .get("lattices")
            .and_then(|l| l.as_array())
            .and_then(|l| l.iter().find_map(|e| e.get("seed_generator_id").and_then(|x| x.as_str()).map(|x| x.to_string())));
        let mut templates = vec![];
        // generators of the skin family list their template files in `batches[].template` (the path is the template's name)
        if v.get("templates").is_none() {
            if let Some(b) = v.get("batches").and_then(|b| b.as_array()) {
                for e in b {
                    if let Some(f) = e.get("template").and_then(|x| x.as_str()) {
                        if !templates.iter().any(|t: &TemplateRef| t.name == f) {
                            templates.push(TemplateRef { name: f.to_string(), file: f.to_string(), tier: "illustrative".into() });
                        }
                    }
                }
            }
        }
        if let Some(t) = v.get("templates").and_then(|t| t.as_object()) {
            for (name, e) in t {
                let file = e.get("file").and_then(|x| x.as_str()).unwrap_or_default().to_string();
                let tier = e.get("tier").and_then(|x| x.as_str()).unwrap_or("illustrative").to_string();
                for (n, f) in expand_template(name, &file) {
                    templates.push(TemplateRef { name: n, file: f, tier: tier.clone() });
                }
            }
        }
        let recipe = v.get("recipe").cloned();
        let interior = match v.get("interior").and_then(|x| x.as_object()) {
            Some(m) => {
                let rgb = m.get("fill_rgb").and_then(|x| x.as_array()).ok_or("generator.json: interior.fill_rgb missing")?;
                if rgb.len() < 3 {
                    return Err("generator.json: interior.fill_rgb needs 3 numbers".into());
                }
                let fill_rgb = [
                    num(&rgb[0], "interior.fill_rgb[0]")? as f32,
                    num(&rgb[1], "interior.fill_rgb[1]")? as f32,
                    num(&rgb[2], "interior.fill_rgb[2]")? as f32,
                ];
                let fog_frac = match m.get("fog_frac") {
                    Some(x) => num(x, "interior.fog_frac")? as f32,
                    None => 0.75,
                };
                let uncut_kinds = strs(m.get("uncut_kinds"));
                let lumen_depth_m = match m.get("lumen_depth_m") {
                    Some(x) => Some(num(x, "interior.lumen_depth_m")?).filter(|d| *d > 0.0),
                    None => None,
                };
                Some(Interior { fill_rgb, fog_frac: fog_frac.max(1e-3), uncut_kinds, lumen_depth_m })
            }
            None => None,
        };
        let layer_bands = extract_layer_bands(&id, recipe.as_ref(), interior.as_ref());
        Ok(GenSpec {
            id,
            version: v.get("version").and_then(|x| x.as_u64()).unwrap_or(1) as u32,
            level,
            mode: s("mode").unwrap_or_else(|| "tile".into()),
            tile_edge_m: tile_edge,
            ontology: {
                let mut o = strs(applies.get("ontology"));
                o.extend(strs(applies.get("uberon")));
                o
            },
            structure_ids: strs(applies.get("structure_ids")),
            overhang_m: match v.get("overhang_m") {
                Some(x) => num(x, "overhang_m")?,
                None => 0.15 * tile_edge,
            },
            w_show_m: match band.and_then(|b| b.get("w_show_m")) {
                Some(x) => num(x, "w_show_m")?,
                None => default_band(level, tile_edge).0,
            },
            w_hide_m: match band.and_then(|b| b.get("w_hide_m")) {
                Some(x) => num(x, "w_hide_m")?,
                None => default_band(level, tile_edge).1,
            },
            fields: {
                let f = strs(v.get("needs").and_then(|n| n.get("fields")));
                if !f.is_empty() {
                    f
                } else {
                    v.get("uses_fields")
                        .and_then(|a| a.as_array())
                        .map(|a| a.iter().filter_map(|e| e.get("name").and_then(|n| n.as_str()).map(|n| n.to_string())).collect())
                        .unwrap_or_default()
                }
            },
            budget: Budget {
                max_instances: num(bud.get("max_instances").ok_or("no max_instances")?, "max_instances")? as usize,
                max_bytes: num(bud.get("max_bytes").ok_or("no max_bytes")?, "max_bytes")? as usize,
                max_generate_ms: bud.get("max_generate_ms").and_then(|x| x.as_f64()).unwrap_or(4.0),
            },
            par,
            arr,
            shared_id,
            templates,
            children: strs(v.get("children")),
            label: s("label"),
            surface: strs(applies.get("structure_ids")) == ["skin".to_string()],
            overlay: v.get("overlay").and_then(|x| x.as_bool()).unwrap_or(false),
            recipe,
            interior,
            layer_bands,
        })
    }

    /// A named number from `parameters` / `structural`; a missing one is a load-time error of that generator.
    pub fn p(&self, name: &str) -> f64 {
        *self.par.get(name).unwrap_or_else(|| panic!("generator {}: parameter {name} missing in generator.json", self.id))
    }

    /// A named array from `parameters` / `structural`.
    pub fn a(&self, name: &str) -> &[f64] {
        self.arr.get(name).unwrap_or_else(|| panic!("generator {}: array parameter {name} missing in generator.json", self.id))
    }

    /// Does this generator apply to a structure with these ontology ids (e.g. "UBERON:0002084")?
    pub fn applies_to(&self, ontology: &[String]) -> bool {
        self.ontology.iter().any(|o| ontology.iter().any(|x| x == o))
    }
}

/// Extract thin anatomical layer bands (<= 3.8 mm thick) from a generator's `recipe.motifs` and `interior`.
fn extract_layer_bands(id: &str, recipe: Option<&Value>, interior: Option<&Interior>) -> Vec<LayerBand> {
    const MAX_THIN_M: f64 = 0.0038;
    const MIN_SHEET_THICK_M: f64 = 6.0e-5;
    let mut out: Vec<LayerBand> = Vec::new();
    let push_dedup = |out: &mut Vec<LayerBand>, b: LayerBand| {
        if !(b.d_lo.is_finite() && b.d_hi.is_finite() && b.thick_m.is_finite() && b.thick_m > 0.0) {
            return;
        }
        let dup = out.iter().any(|e| {
            (e.d_lo - b.d_lo).abs() <= 2e-5 && (e.d_hi - b.d_hi).abs() <= 2e-5 && (e.thick_m - b.thick_m).abs() <= 2e-5
        });
        if !dup {
            out.push(b);
        }
    };
    if let Some(motifs) = recipe.and_then(|r| r.get("motifs")).and_then(|m| m.as_array()) {
        for m in motifs {
            let kind = m.get("kind").and_then(|x| x.as_str()).unwrap_or("");
            if kind == "sheet" {
                if let Some(at) = m.get("at_m").and_then(|x| x.as_f64()) {
                    let raw_t = m
                        .get("size_m")
                        .and_then(|a| a.as_array())
                        .and_then(|a| a.get(2))
                        .and_then(|x| x.as_f64())
                        .unwrap_or(MIN_SHEET_THICK_M);
                    let thick = raw_t.clamp(MIN_SHEET_THICK_M, 2.5e-3);
                    push_dedup(
                        &mut out,
                        LayerBand { d_lo: (at - 0.5 * thick).max(0.0), d_hi: (at + 0.5 * thick).max(0.0), thick_m: thick },
                    );
                }
            } else if let Some(dm) = m.get("d_m").and_then(|x| x.as_array()) {
                if dm.len() >= 2 {
                    if let (Some(lo), Some(hi)) = (dm[0].as_f64(), dm[1].as_f64()) {
                        let lo = lo.max(0.0);
                        let span = hi - lo;
                        if span > 0.0 && span <= MAX_THIN_M {
                            push_dedup(&mut out, LayerBand { d_lo: lo, d_hi: hi, thick_m: span.max(MIN_SHEET_THICK_M) });
                        }
                    }
                }
            }
        }
    }
    if out.is_empty() {
        if let Some(lum) = interior.and_then(|i| i.lumen_depth_m) {
            if lum > 0.0 && lum <= MAX_THIN_M {
                push_dedup(&mut out, LayerBand { d_lo: 0.0, d_hi: lum, thick_m: lum.max(MIN_SHEET_THICK_M) });
            }
        }
        // Custom kidney generator: outer fibrous renal capsule (deep renal cortex stays 1.0x fast)
        if id.starts_with("kidney.") {
            push_dedup(&mut out, LayerBand { d_lo: 0.0, d_hi: 2.0e-4, thick_m: 1.5e-4 });
        }
    }
    out
}

#[inline]
fn smoothstep(e0: f64, e1: f64, x: f64) -> f64 {
    let t = ((x - e0) / (e1 - e0)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

/// How strongly a thin anatomical layer `band` at local surface depth `depth_m` should slow the camera
/// at screen width `w` (metres). Returns 0.0 (no slowdown) .. 1.0 (full slowdown).
///
/// Three C^1 smooth factors:
///  - Thinness: 1.0 up to 2.2 mm, fading to 0 by 3.8 mm (thick uniform tissue stays at full speed).
///  - Readable scale: peaks when layer thickness is ~0.1x..1.0x screen width (`w` in `[T, 10*T]`),
///    ramping smoothly in from `25*T -> 8*T` and back out from `1.25*T -> 0.45*T`.
///  - Depth proximity: 1.0 inside `[d_lo, d_hi]`, fading smoothly to 0 from `0.25*w` to `0.75*w` outside.
pub fn layer_slowdown_weight(w: f64, depth_m: f64, band: LayerBand) -> f64 {
    if !(w.is_finite() && w > 0.0 && depth_m.is_finite() && band.thick_m > 0.0) {
        return 0.0;
    }
    let thin = 1.0 - smoothstep(0.0022, 0.0038, band.thick_m);
    if thin <= 0.0 {
        return 0.0;
    }
    let u = (w / band.thick_m).log10();
    let scale = (1.0 - smoothstep(0.90, 1.40, u)) * smoothstep(-0.35, 0.10, u);
    if scale <= 0.0 {
        return 0.0;
    }
    let dist = if depth_m < band.d_lo {
        band.d_lo - depth_m
    } else if depth_m > band.d_hi {
        depth_m - band.d_hi
    } else {
        0.0
    };
    let prox = 1.0 - smoothstep(0.25 * w, 0.75 * w, dist);
    thin * scale * prox
}

/// Map a peak layer weight (0..1) into a strictly positive speed factor in `[min_speed, 1.0]`.
pub fn thin_layer_speed_factor(peak_weight: f64, min_speed: f64) -> f64 {
    let p = peak_weight.clamp(0.0, 1.0);
    let m = min_speed.clamp(0.1, 1.0);
    1.0 - (1.0 - m) * p
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn parses_heart_like_json() {
        let j = r#"{"id":"g.x","version":2,"level":4,"mode":"tile","tile_edge_m":0.00016,
          "applies_to":{"ontology":["UBERON:0002084"],"structure_ids":["ventricle_l"]},
          "band":{"w_show_m":1.2e-5,"w_hide_m":6e-4},"needs":{"fields":["wall_depth","fibre_dir"]},
          "budget":{"max_instances":2500,"max_bytes":400000,"max_generate_ms":4},
          "parameters":{"a":{"value":141,"unit":"um"}},"structural":{"b":{"value":0.3}},
          "templates":{"t1":{"file":"templates/t1.glb","tier":"illustrative"}},"children":["c"]}"#;
        let s = GenSpec::parse(j).unwrap();
        assert_eq!(s.id, "g.x");
        assert_eq!(s.p("a"), 141.0);
        assert_eq!(s.p("b"), 0.3);
        assert!(s.applies_to(&["UBERON:0002084".to_string()]));
        assert!(!s.applies_to(&["UBERON:1".to_string()]));
        assert_eq!(s.templates[0].file, "templates/t1.glb");
        assert_eq!(s.budget.max_instances, 2500);
        assert!(s.interior.is_none());

        let j2 = r#"{"id":"g.y","version":1,"level":4,"mode":"tile","tile_edge_m":0.00016,
          "applies_to":{"ontology":["UBERON:0002113"]},
          "interior":{"fill_rgb":[0.28,0.13,0.14],"fog_frac":0.55},
          "budget":{"max_instances":1000,"max_bytes":100000,"max_generate_ms":4}}"#;
        let s2 = GenSpec::parse(j2).unwrap();
        let int = s2.interior.expect("interior parsed");
        assert!((int.fill_rgb[0] - 0.28).abs() < 1e-6);
        assert!((int.fog_frac - 0.55).abs() < 1e-6);
    }

    #[test]
    fn layer_bands_and_slowdown_weight_behave_smoothly() {
        let j = r#"{"id":"tissue.test.l4","version":1,"level":4,"mode":"tile","tile_edge_m":0.00016,
          "applies_to":{"ontology":["UBERON:0000945"]},
          "budget":{"max_instances":2000,"max_bytes":200000,"max_generate_ms":4},
          "recipe":{"family":"wall","motifs":[
            {"name":"epith","kind":"sheet","at_m":0.004,"size_m":[1e-5,1e-5,8e-5]},
            {"name":"submuc","kind":"scatter","d_m":[0.0025,0.0033]},
            {"name":"bulk","kind":"scatter","d_m":[0.0,0.04]}
          ]}}"#;
        let s = GenSpec::parse(j).unwrap();
        // bulk 40 mm volume is excluded; thin sheet (80 um) and submucosa (800 um) are kept
        assert_eq!(s.layer_bands.len(), 2);
        let epith = s.layer_bands[0];
        let submuc = s.layer_bands[1];
        assert!((epith.thick_m - 8e-5).abs() < 1e-9);
        assert!((submuc.thick_m - 8e-4).abs() < 1e-9);
        // At readable scale (w = 3 * T = 240 um) and right at depth 4 mm: full slowdown weight
        assert!(layer_slowdown_weight(2.4e-4, 0.004, epith) > 0.99);
        // At macro scale (w = 50 mm): zero slowdown
        assert_eq!(layer_slowdown_weight(0.05, 0.004, epith), 0.0);
        // Far away in depth (d = 1 mm, dist = 3 mm >> 0.75 * 240 um): zero slowdown
        assert_eq!(layer_slowdown_weight(2.4e-4, 0.001, epith), 0.0);
        // Deep past the layer (w = 20 um << 80 um): zero slowdown
        assert_eq!(layer_slowdown_weight(2.0e-5, 0.004, epith), 0.0);
        // Thick uniform band (10 mm): zero slowdown everywhere
        let thick = LayerBand { d_lo: 0.0, d_hi: 0.01, thick_m: 0.01 };
        assert_eq!(layer_slowdown_weight(0.03, 0.005, thick), 0.0);
        // Speed factor respects strictly positive minimum floor
        assert!((thin_layer_speed_factor(0.0, 0.36) - 1.0).abs() < 1e-12);
        assert!((thin_layer_speed_factor(1.0, 0.36) - 0.36).abs() < 1e-12);
    }
}
