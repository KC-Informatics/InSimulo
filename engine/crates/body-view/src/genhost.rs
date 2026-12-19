//! Worker side of the generator runtime (E4). `web-src/genworker.js` loads this same wasm, creates a `GenHost`, hands it
//! each generator's `generator.json`, templates and fields, then asks for tiles. Everything a generator may know about
//! the body comes through `BodyQuery`: named fields and inside / outside from `signed_distance` (or, until a package
//! carries that field, from `wall_depth` being defined).
use body_core::field::Field;
use body_core::gen::batch::enforce_budget;
use body_core::gen::output::TileOut;
use body_core::gen::spec::GenSpec;
use body_core::gen::skin_tissue::SiteGrid;
use body_core::gen::{registry, BodyQuery, FieldBody, GenInit, TemplateData, TileGenerator};
use body_core::meshproc::decode_glb;
use std::collections::{HashMap, HashSet};
use std::rc::Rc;
use wasm_bindgen::prelude::*;

use crate::tissue_finish as finish;

struct Slot {
    pyramid: Option<finish::Pyramid>,
    spec: GenSpec,
    templates: HashMap<String, TemplateData>,
    fields: HashMap<String, Rc<Field>>,
    site: Option<Rc<SiteGrid>>,
    male: bool,
    gen: Option<Box<dyn TileGenerator>>,
    structure_id: String,
    shared: Option<GenSpec>,
}

#[wasm_bindgen]
pub struct GenHost {
    slots: HashMap<u32, Slot>,
    /// big fields held once per worker and shared by every generator slot that uses them (the skin fields are 40-50 MB each)
    pool: HashMap<String, Rc<Field>>,
    sites: HashMap<String, Rc<SiteGrid>>,
    /// pooled fields of one structure (its L3 and L4 slots share them): dropped with the last slot that uses them, where
    /// the skin fields stay for the session
    temp: HashSet<String>,
    meta: String,
    blob: Vec<u8>,
}

#[wasm_bindgen]
impl GenHost {
    #[wasm_bindgen(constructor)]
    pub fn new() -> GenHost {
        GenHost { slots: HashMap::new(), pool: HashMap::new(), sites: HashMap::new(), temp: HashSet::new(), meta: String::new(), blob: vec![] }
    }

    /// `structure_id`: the structure (of the body) this generator fills; it is part of every seed. `shared_json`: the
    /// generator.json of the generator whose lattice this one shares (L3 shares L4's), or "".
    pub fn load_generator(&mut self, slot: u32, spec_json: &str, structure_id: &str, shared_json: &str) -> Result<(), JsValue> {
        let spec = GenSpec::parse(spec_json).map_err(|e| JsValue::from_str(&e))?;
        let shared = if shared_json.is_empty() { None } else { Some(GenSpec::parse(shared_json).map_err(|e| JsValue::from_str(&e))?) };
        self.slots.insert(slot, Slot { spec, pyramid: None, templates: HashMap::new(), fields: HashMap::new(), site: None, male: false, gen: None, structure_id: structure_id.to_string(), shared });
        Ok(())
    }

    /// A template `.glb` (positions in the template's own units). Other template kinds are ignored here: the generator
    /// only needs the geometry of meshes (its size and volume).
    pub fn add_template(&mut self, slot: u32, name: &str, glb: &[u8]) -> Result<(), JsValue> {
        let s = self.slots.get_mut(&slot).ok_or_else(|| JsValue::from_str("no such slot"))?;
        let raw = decode_glb(glb).map_err(|e| JsValue::from_str(&format!("template {name}: {e}")))?;
        s.templates.insert(name.to_string(), TemplateData { pos: raw.pos, idx: raw.idx });
        Ok(())
    }

    pub fn set_field(&mut self, slot: u32, name: &str, header_json: &str, bytes: &[u8]) -> Result<(), JsValue> {
        let s = self.slots.get_mut(&slot).ok_or_else(|| JsValue::from_str("no such slot"))?;
        let f = Field::from_parts(header_json, bytes).map_err(|e| JsValue::from_str(&e))?;
        s.fields.insert(name.to_string(), Rc::new(f));
        Ok(())
    }

    /// Is the pooled field `key` ("subject/pkg/name") already in this worker?
    pub fn has_pooled(&self, key: &str) -> bool {
        self.pool.contains_key(key) || self.sites.contains_key(key)
    }

    /// A cache eviction must never invalidate a generator or a live snap.
    pub fn evict_unused(&mut self, key: &str) -> bool {
        if self.pool.get(key).is_some_and(|f| Rc::strong_count(f) > 1)
            || self.sites.get(key).is_some_and(|f| Rc::strong_count(f) > 1) {
            return false;
        }
        self.pool.remove(key);
        self.sites.remove(key);
        self.temp.remove(key);
        true
    }

    /// Put a field in the worker's pool (kept as one byte per node when it is the categorical `skin_site`).
    pub fn pool_field(&mut self, key: &str, name: &str, header_json: &str, bytes: &[u8]) -> Result<(), JsValue> {
        if name == "skin_site" {
            let g = SiteGrid::from_parts(header_json, bytes).map_err(|e| JsValue::from_str(&e))?;
            self.sites.insert(key.to_string(), Rc::new(g));
        } else {
            let f = Field::from_parts(header_json, bytes).map_err(|e| JsValue::from_str(&e))?;
            self.pool.insert(key.to_string(), Rc::new(f));
        }
        Ok(())
    }

    /// As `pool_field`, for a structure's own fields: freed when no slot uses it any more (`drop_slot`).
    pub fn pool_field_temp(&mut self, key: &str, name: &str, header_json: &str, bytes: &[u8]) -> Result<(), JsValue> {
        self.pool_field(key, name, header_json, bytes)?;
        self.temp.insert(key.to_string());
        Ok(())
    }

    /// Hand a pooled field to a slot under the name the generator asks for.
    pub fn use_pooled(&mut self, slot: u32, name: &str, key: &str) -> Result<(), JsValue> {
        let s = self.slots.get_mut(&slot).ok_or_else(|| JsValue::from_str("no such slot"))?;
        if name == "skin_site" {
            s.site = Some(self.sites.get(key).cloned().ok_or_else(|| JsValue::from_str("field not pooled"))?);
        } else {
            s.fields.insert(name.to_string(), self.pool.get(key).cloned().ok_or_else(|| JsValue::from_str("field not pooled"))?);
        }
        Ok(())
    }

    /// The sex of the subject (the skin model has sex dependent thicknesses).
    pub fn set_male(&mut self, slot: u32, male: bool) {
        if let Some(s) = self.slots.get_mut(&slot) {
            s.male = male;
        }
    }

    /// Coarse map of where the skin is, for the main thread (which must not hold the 40 MB field): one value per 4 x 4 x 4
    /// block of signed_distance nodes, node centred (so `nearest` is the block): the `skin_site` of the node of the block
    /// nearest to the surface where signed_distance is defined, else NaN. Header json first, then the f32 bytes.
    pub fn band_map_header(&self, sd_key: &str) -> String {
        match self.pool.get(sd_key) {
            Some(f) => {
                let [nx, ny, nz] = f.shape();
                let c = |n: i64| (n - 1 + 2) / 4 + 1;
                format!(
                    "{{\"file\":\"band_map.bin\",\"name\":\"band_map\",\"shape\":[{},{},{}],\"components\":1,\"origin_m\":[{:?},{:?},{:?}],\"spacing_m\":{:?}}}",
                    c(nx), c(ny), c(nz), f.origin()[0], f.origin()[1], f.origin()[2], f.spacing() * 4.0
                )
            }
            None => String::new(),
        }
    }

    pub fn band_map(&self, sd_key: &str, site_key: &str) -> Vec<u8> {
        let (Some(f), Some(st)) = (self.pool.get(sd_key), self.sites.get(site_key)) else { return vec![] };
        let [nx, ny, nz] = f.shape();
        let c = |n: i64| ((n - 1 + 2) / 4 + 1) as usize;
        let (cx, cy, cz) = (c(nx), c(ny), c(nz));
        let mut best = vec![f32::INFINITY; cx * cy * cz];
        let mut val = vec![f32::NAN; cx * cy * cz];
        let o = f.origin();
        let h = f.spacing();
        let nzu = nz as usize;
        for i in 0..nx as usize {
            for j in 0..ny as usize {
                let row = (i * ny as usize + j) * nzu;
                for k in 0..nzu {
                    let v = f.data[row + k];
                    if !v.is_finite() {
                        continue;
                    }
                    let ci = ((i + 2) / 4 * cy + (j + 2) / 4) * cz + (k + 2) / 4;
                    if v.abs() < best[ci] {
                        let site = st.nearest([o[0] + i as f64 * h, o[1] + j as f64 * h, o[2] + k as f64 * h]).unwrap_or(0);
                        best[ci] = v.abs();
                        // the block is "skin" even where the site is 0 (outside the site map): 0.5 then
                        val[ci] = if site > 0 { site as f32 } else { 0.5 };
                    }
                }
            }
        }
        let mut out = Vec::with_capacity(val.len() * 4);
        for v in val {
            out.extend_from_slice(&v.to_le_bytes());
        }
        out
    }

    /// The point of the generated skin surface (signed_distance = 0) nearest to (x, y, z): a few Newton steps on the
    /// trilinear field. Returns [x, y, z, px, py, pz, sd_at_input, nx, ny, nz] (n: outward unit normal of the field at the
    /// snapped point, zero when it cannot be had); empty when the point is outside the field.
    pub fn snap(&self, sd_key: &str, x: f64, y: f64, z: f64) -> Vec<f64> {
        let Some(f) = self.pool.get(sd_key) else { return vec![] };
        let h = 0.5 * f.spacing();
        let sd = |q: [f64; 3]| f.sample1(q);
        let mut p = [x, y, z];
        let s0 = sd(p);
        if !s0.is_finite() {
            return vec![];
        }
        for _ in 0..4 {
            let s = sd(p);
            if !s.is_finite() || s.abs() < 1e-7 {
                break;
            }
            let mut g = [0.0; 3];
            for ax in 0..3 {
                let (mut a, mut b) = (p, p);
                a[ax] += h;
                b[ax] -= h;
                g[ax] = (sd(a) - sd(b)) / (2.0 * h);
            }
            let gn = (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt();
            if !(gn > 1e-9) {
                break;
            }
            for ax in 0..3 {
                p[ax] -= s * g[ax] / (gn * gn);
            }
        }
        let mut n = [0.0f64; 3];
        for ax in 0..3 {
            let (mut a, mut b) = (p, p);
            a[ax] += h;
            b[ax] -= h;
            n[ax] = sd(a) - sd(b);
        }
        let nl = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
        if nl.is_finite() && nl > 1e-12 {
            for v in n.iter_mut() {
                *v /= nl;
            }
        } else {
            n = [0.0; 3];
        }
        vec![x, y, z, p[0], p[1], p[2], s0, n[0], n[1], n[2]]
    }

    /// Build the generator from the registry once its templates and fields are in.
    pub fn finish_generator(&mut self, slot: u32) -> Result<(), JsValue> {
        let s = self.slots.get_mut(&slot).ok_or_else(|| JsValue::from_str("no such slot"))?;
        if s.spec.id == finish::MEDULLA {
            s.pyramid = s.fields.get("signed_distance")
                .and_then(|sd| finish::Pyramid::new(sd,s.fields.get("tissue_axis").map(Rc::as_ref)));
        }
        finish::display_recipe(&mut s.spec);
        let maker = registry(&s.spec.id).ok_or_else(|| JsValue::from_str(&format!("no Rust module for generator {}", s.spec.id)))?;
        let g = maker(&GenInit { spec: &s.spec, templates: &s.templates, structure_id: &s.structure_id, shared: s.shared.as_ref() }).map_err(|e| JsValue::from_str(&e))?;
        s.gen = Some(g);
        Ok(())
    }

    /// Forget one generator slot (unloaded far from the camera). Pooled skin fields stay.
    pub fn drop_slot(&mut self, slot: u32) {
        self.slots.remove(&slot);
        let (pool, sites) = (&mut self.pool, &mut self.sites);
        self.temp.retain(|k| {
            let held = pool.get(k).map(|f| Rc::strong_count(f) > 1).or_else(|| sites.get(k).map(|g| Rc::strong_count(g) > 1)).unwrap_or(false);
            if !held {
                pool.remove(k);
                sites.remove(k);
            }
            held
        });
    }

    pub fn clear(&mut self) {
        self.slots.clear();
        self.pool.clear();
        self.sites.clear();
        self.temp.clear();
    }

    pub fn nephron_landmarks(&self, slot: u32, x: f64, y: f64, z: f64) -> Result<String, JsValue> {
        use body_core::gen::kidney_tissue::{KPar, Tissue, L4_ID};
        let s = self.slots.get(&slot).ok_or_else(|| JsValue::from_str("Kidney slot unloaded"))?;
        if s.spec.id != L4_ID || s.gen.is_none() { return Err(JsValue::from_str("L4 kidney required")); }
        let p = KPar::from_spec(&s.spec).map_err(|e| JsValue::from_str(&e))?;
        let q = FieldBody::from_refs(s.fields.iter().map(|(k,v)| (k.as_str(), &**v)).collect(), s.site.as_deref(),s.male);
        let tis = Tissue::new(&p,&q,0,&s.structure_id);
        let result = tis.landmarks([x,y,z]);
        Ok(serde_json::json!({"structure":s.structure_id,"unit":result,
            "water":body_core::gen::kidney_l4::filtrate::baseline()}).to_string())
    }

    pub fn may_have_podocytes(&self, slot: u32, ti: f64, tj: f64, tk: f64) -> bool {
        let Some(s) = self.slots.get(&slot) else { return true };
        let Some(g) = s.gen.as_ref() else { return true };
        let q = FieldBody::from_refs(s.fields.iter().map(|(k,v)| (k.as_str(), &**v)).collect(), s.site.as_deref(),s.male);
        g.may_have_podocytes(&q,[ti as i64,tj as i64,tk as i64])
    }

    /// Generate one tile. The result stays in `meta()` / `take_blob()` until the next call.
    pub fn generate(&mut self, slot: u32, ti: f64, tj: f64, tk: f64) -> bool {
        let Some(s) = self.slots.get(&slot) else { return false };
        let Some(g) = s.gen.as_ref() else { return false };
        let tile = [ti as i64, tj as i64, tk as i64];
        let q = FieldBody::from_refs(s.fields.iter().map(|(k, v)| (k.as_str(), &**v)).collect(), s.site.as_deref(), s.male);
        let (mut batches, warning) = if let Some(frame) = &s.pyramid {
            (frame.draw(&q,tile,s.spec.tile_edge_m), None)
        } else {
            g.preview(&q,tile)
        };
        if s.spec.level == 4 {
            finish::surfaces(&s.spec.id,&mut batches);
        }
        enforce_budget(&mut batches, s.spec.budget.max_instances, s.spec.budget.max_bytes);
        if s.spec.id.starts_with("skin.l4") {
            // dermal fibroblasts under the epidermis (display only: body_core skin_l4::dermal_fibroblasts)
            batches.extend(body_core::gen::skin_l4::dermal_fibroblasts(&q, tile, s.spec.tile_edge_m));
        }
        // Supplemental surfaces never compete with measured anatomy for
        // rank thinning or change the Python vector payload.
        if s.spec.id == body_core::gen::kidney_tissue::L4_ID {
            finish::capsule(&q, &s.spec, &s.structure_id, tile, &mut batches);
        }
        if s.spec.level == 4 {
            finish::flora(&q, &s.spec.id, &s.structure_id, s.male, tile, s.spec.tile_edge_m, &mut batches);
        }
        // tubes: at least 12 sides at cell scale, 6 at tissue scale, more where a tube is thick on screen: the reference
        // pixel is the middle of the level's band (geometric mean of its show / hide widths) over 1280 px; tissue and
        // cell levels close their tube ends (an open end showed the hollow inside as a dark polygon)
        let tube_sides = if s.spec.level >= 4 { 12 } else { 6 };
        let (ws, wh) = (s.spec.w_show_m, s.spec.w_hide_m);
        let w_ref = if ws > 0.0 && wh > ws { (ws * wh).sqrt() } else { 4.0 * s.spec.tile_edge_m };
        let out = TileOut::from_batches_lod(slot, tile, batches, &s.templates, 0.0, tube_sides, w_ref / 1280.0, s.spec.level >= 3);
        let (mut meta, blob) = out.encode();
        if let Some(message) = warning {
            let mut info: serde_json::Value = serde_json::from_str(&meta).expect("worker tile metadata");
            info["warning"] = serde_json::Value::String(message);
            meta = info.to_string();
        }
        self.meta = meta;
        self.blob = blob;
        true
    }

    /// The canal nearest to (x, y, z) in tissue whose cells ring canals (compact bone): [px, py, pz, ax, ay, az], the point
    /// of its axis nearest the input and the axis (unit); empty for other tissue.
    pub fn canal(&self, slot: u32, x: f64, y: f64, z: f64) -> Vec<f64> {
        let Some(s) = self.slots.get(&slot) else { return vec![] };
        let Some(g) = s.gen.as_ref() else { return vec![] };
        let q = FieldBody::from_refs(s.fields.iter().map(|(k, v)| (k.as_str(), &**v)).collect(), s.site.as_deref(), s.male);
        if let Some(frame) = &s.pyramid { return frame.section(); }
        match g.canal_near(&q, [x, y, z]) {
            Some((p, a)) => vec![p[0], p[1], p[2], a[0], a[1], a[2]],
            None => vec![],
        }
    }

    pub fn meta(&self) -> String {
        self.meta.clone()
    }

    pub fn take_blob(&mut self) -> Vec<u8> {
        std::mem::take(&mut self.blob)
    }

    /// `n` tile addresses (as i,j,k triples) that lie inside the structure, spread through it. For benchmarks.
    pub fn inside_tiles(&self, slot: u32, n: u32, seed: f64) -> Vec<f64> {
        let Some(s) = self.slots.get(&slot) else { return vec![] };
        let edge = s.spec.tile_edge_m;
        let f = match s.fields.get("signed_distance").or_else(|| s.fields.get("wall_depth")).or_else(|| s.fields.values().next()) {
            Some(f) => f,
            None => return vec![],
        };
        let (lo, hi) = f.bounds();
        let q = FieldBody::from_refs(s.fields.iter().map(|(k, v)| (k.as_str(), &**v)).collect(), s.site.as_deref(), s.male);
        let mut state = (seed as u64) ^ 0x9E37_79B9_7F4A_7C15;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut out = vec![];
        let mut tries = 0;
        while out.len() < n as usize * 3 && tries < 2_000_000 {
            tries += 1;
            let p = [lo[0] + next() * (hi[0] - lo[0]), lo[1] + next() * (hi[1] - lo[1]), lo[2] + next() * (hi[2] - lo[2])];
            if q.inside(p) {
                out.push((p[0] / edge).floor());
                out.push((p[1] / edge).floor());
                out.push((p[2] / edge).floor());
            }
        }
        out
    }
}

impl Default for GenHost {
    fn default() -> Self {
        Self::new()
    }
}
