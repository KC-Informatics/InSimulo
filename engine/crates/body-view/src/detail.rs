//! E4: generated detail in the viewer. Owns the generator slots (one per generator x structure), the tile requests, the
//! GPU tile cache and the draw lists of the four primitives (instanced meshes, round tubes, sphere impostors, sheets).
//!
//! Navigation never waits for this: generation runs in `web-src/genworker.js` workers, results arrive as transferable
//! buffers and are uploaded under a 2 ms per frame budget, requests for tiles that left the sample block are cancelled,
//! and nothing here blocks on a fetch.
use crate::body::Body;
use crate::gpu::Gpu;
use body_core::camera::CameraState;
use body_core::field::Field;
use body_core::gen::batch::Tier;
use body_core::gen::drugflow::{sample_custom_curves_12h, stenosis_flow_fraction, viewer_eval, viewer_eval_custom, CustomDrugSpec, DrugCompound};
use body_core::gen::oxygen::{viewer_eval_o2, viewer_eval_o2_drive, MB_P50, O2Drive, OxygenOrgan, OxygenScenario, ViewerO2Eval};
use body_core::gen::plan::{band_weight, finer_band_on, Block, Lru};
use body_core::gen::skin_tissue;
use body_core::gen::{cell_l5_organelles as cell,molecular,spatial,skeletal_l5_sarcomere as sar};
use body_core::gen::spec::{layer_slowdown_weight, thin_layer_speed_factor, GenSpec, Interior, LayerBand};
use body_core::math::{v3, V3};
use body_core::meshproc::{decode_glb, orient_shells, refine_smooth, smooth_normals};
use std::collections::{HashMap, HashSet};
use std::sync::{Arc, atomic::{AtomicU8, Ordering}};
use std::rc::{Rc, Weak};
use std::num::NonZeroU64;
use wasm_bindgen::prelude::*;
use wasm_bindgen::JsCast;

#[wasm_bindgen]
extern "C" {
    /// Start loading generator `slot` (templates and fields) for `subject`/`pkg`; JS answers with gen_template / gen_field
    /// calls and finally gen_ready or gen_failed.
    #[wasm_bindgen(js_name = kcGenLoad)]
    fn kc_gen_load(slot: u32, spec_json: &str, subject: &str, pkg: &str, shared_json: &str);
    #[wasm_bindgen(js_name = kcGenReq)]
    fn kc_gen_req(token: f64, slot: u32, i: f64, j: f64, k: f64);
    #[wasm_bindgen(js_name = kcGenCancel)]
    fn kc_gen_cancel(token: f64);
    #[wasm_bindgen(js_name = kcGenTake)]
    fn kc_gen_take() -> JsValue;
    #[wasm_bindgen(js_name = kcGenReset)]
    fn kc_gen_reset();
    /// Generator `slot` was unloaded: the workers drop its fields and templates (a later kcGenLoad of the same slot loads it again).
    #[wasm_bindgen(js_name = kcGenDrop)]
    fn kc_gen_drop(slot: u32);
    #[wasm_bindgen(js_name = kcSnap)]
    fn kc_snap(key: &str, x: f64, y: f64, z: f64) -> JsValue;
    #[wasm_bindgen(js_name = kcSnapFocus)]
    fn kc_snap_focus(key: &str, x: f64, y: f64, z: f64) -> JsValue;
}

fn now_ms() -> f64 {
    web_sys::window().and_then(|w| w.performance()).map(|p| p.now()).unwrap_or(0.0)
}

pub const MAX_TILES: usize = 200;
pub const MAX_INSTANCES: usize = 300_000;
pub const CACHE_CAP: usize = 256 * 1024 * 1024;
/// A structure generator slot is unloaded when the camera and the focus are both this many times its load reach away
/// (load at 4 x w_hide, unload at 16 x w_hide): without it every structure ever zoomed into kept its fields in the
/// page and in every worker (an 18 MB heart field five times over) until the tab ran out of memory.
pub const UNLOAD_REACH: f64 = 4.0;
/// New generator slots started per trigger check (nearest first).
pub const MAX_NEW_LOADS: usize = 8;
/// Structure slots loading at once. Every started load queues behind the ones before it in the page (downloads, then one
/// main-thread step per frame for each worker), so starting every structure whose box holds the focus (100 and more in the
/// gut) made the one being looked at wait for all of them: its tissue came after 10 s or, on a slow-frame machine, never.
/// The best candidates (see `load_rank`) start first; the rest wait for a free place and are re-ranked at every check.
pub const MAX_LOADING: usize = 6;
/// ... except the structure under the view centre and the ones around it, which may go over the cap by this many.
pub const MAX_LOADING_CENTRE: usize = 6;
/// Two octaves of lead for a dive. Look ahead at the destination
/// width too, so a flight to a whole organ cannot bypass the gate.
pub const LOAD_WIDE: f64 = 4.0;
const LOW_MEMORY_LEAD: f64 = 2.5;
/// ... and, once zoomed in, only within this many screen widths of the camera or the focus. The 4 x w_hide reach alone
/// is 48 mm for every L3 generator (w_hide 12 mm), so a zoom to a 300 um view of the liver loaded the L3 and L4 slots of
/// 15-38 structures around it (ribs, colon, vertebrae, lung segments: 50-240 MB of signed_distance fetched and copied to
/// every worker) though none of them was on screen. The structure holding the focus is at distance 0 and always loads.
pub const LOAD_SCREENS: f64 = 1.0;
/// at most this many tile / load notes are kept (they are for the report only)
const MAX_NOTES: usize = 200;
pub const INGEST_BUDGET_MS: f64 = 2.0;
/// A tile blob bigger than this goes to the GPU a slice per frame (`Upload`): one write of a big kidney / heart tile held a
/// frame for 100-150 ms (copy into wasm and write_buffer in one go). A multiple of 4 (write_buffer).
pub const UPLOAD_SLICE: usize = 4 << 20;
/// Time per frame for sending big tiles up (at least one slice). Small tiles do not wait behind them.
pub const UPLOAD_BUDGET_MS: f64 = 8.0;

/// A big tile on its way to the GPU, a slice per frame; it is drawn once all of it is up (and drawn the same).
struct Upload {
    key: Key,
    meta: String,
    src: js_sys::Uint8Array,
    blob: Vec<u8>,
    buf: wgpu::Buffer,
    ms: f64,
}
const MAX_OUT: usize = 16;
const DEPTH_FRAC: f64 = 0.35;
const FADE_IN_S: f64 = 0.15;
const SECTION_TIMEOUT_MS: f64 = 2500.;
/// Minimum zoom / flight speed factors when passing through thin anatomical layers (never stalls).
const LAYER_MIN_SPEED_FREE: f64 = 0.36;
const LAYER_MIN_SPEED_FLIGHT: f64 = 0.30;
const LAYER_SPEED_TAU_S: f64 = 0.10;
const UNI_STRIDE: u64 = 256;

/// a generator's family for the expression table: its id without a trailing level ("tissue.pancreas.l4" -> "tissue.pancreas";
/// "skin.l4.epidermis_cells" stays as it is)
fn spec_family(id: &str) -> &str {
    match id.rsplit_once('.') {
        Some((head, tail)) if tail.len() == 2 && tail.starts_with('l') && tail.as_bytes()[1].is_ascii_digit() => head,
        _ => id,
    }
}
// These colours identify contents at the focus, not measured attenuation.
fn duct_fluid(spec: &GenSpec) -> Option<(&'static str, [f32; 3])> {
    match spec.recipe.as_ref()?.get("fluid")?.as_str()? {
        "bile" => Some(("Bile", [0.54, 0.62, 0.08])),
        "urine" => Some(("Urine", [0.89, 0.81, 0.46])),
        _ => None,
    }
}

// A resolved, deliberately empty L4 lumen is a completed view. Otherwise
// the L3 fallback can paint distant coarse wall plates across clear fluid.
fn replaces_coarse_wall(weight: f32, drawn_tiles: usize, fluid_at_focus: bool) -> bool {
    weight > 0.5 && (drawn_tiles > 0 || fluid_at_focus)
}

fn vessel_wall(spec: &GenSpec) -> bool {
    matches!(spec_family(&spec.id), "tissue.aorta" | "tissue.artery" | "tissue.vein" | "tissue.ocular_artery" | "tissue.ocular_vein")
}

// Subregion envelopes overlap their parent by construction. On a
// free dive prefer the complete organ where both fields are present.
// An explicit regional lock still picks just the requested schematic.
fn regional_label(spec: &GenSpec) -> Option<&'static str> {
    match spec_family(&spec.id) {
        "tissue.renal_cortex" | "tissue.renal_medulla" | "tissue.renal_papilla" => Some("kidney."),
        "tissue.liver_surface" | "tissue.bare_area" => Some("tissue.liver."),
        _ => None,
    }
}

fn small_channel(spec: &GenSpec) -> bool {
    if duct_fluid(spec).is_some() { return true; }
    matches!(spec_family(&spec.id), "tissue.lymph_vessel" | "tissue.prostatic_duct" | "tissue.utricle" |
        "tissue.biliary" | "tissue.renal_pelvis" | "tissue.renal_calyx" | "tissue.schlemms_canal" | "tissue.afferent_lymphatic" | "tissue.efferent_lymphatic" |
        "tissue.ampullary_sphincter" | "tissue.urethra" | "tissue.urethra_columnar")
}

const DRAW_CAP0: usize = 1024;

#[derive(Copy, Clone, PartialEq, Eq, Debug)]
enum Pk {
    Mesh,
    Tube,
    Spheres,
    Sheet,
}

#[derive(Clone, Debug, PartialEq)]
enum St {
    Loading,
    Ready,
    Failed(String),
    /// unloaded (far from the camera): fields, templates and tiles given back; loads again when the camera comes back
    Gone,
}

struct Cand {
    node: usize,
    pkg: String,
    lo: V3,
    hi: V3,
}

struct TmplGpu {
    vb: Option<wgpu::Buffer>,
    ib: Option<wgpu::Buffer>,
    n_idx: u32,
    beads: Option<(wgpu::Buffer, u32)>,
    /// finer copies of a mesh template (meshproc::refine_smooth once, twice): drawn where its instances are big on
    /// screen (`TMPL_LOD_PX`), so a cell seen up close keeps a round outline instead of showing its polygon
    lods: Vec<(wgpu::Buffer, wgpu::Buffer, u32)>,
}

/// Instance radius on screen (pixels) from which a mesh template is drawn with its first / second finer copy. The cell
/// templates go round in about 16 steps (a 10 x 16 ball): their flats stay within 0.8 px of the true outline up to a
/// radius of 40 px, the first refinement (32 steps) to 160 px, the second (64) to ~650 px. (24 / 96 px drew up to 50
/// million template triangles in the lung and halved its frame rate.)
const TMPL_LOD_PX: [f64; 2] = [40.0, 160.0];
/// Largest finer copy built: a template that would pass this many triangles is detailed enough at the level below
/// (the alveolar macrophage, 3 744 triangles, keeps its own; a 288-triangle ball gets both copies, the 576-triangle
/// squame one: its 32-step outline is within a pixel up to a 200 px radius; 9 216 triangles for each of the lung's
/// many flat cells were not worth their cost).
const TMPL_LOD_MAX_TRIS: usize = 5_000;
/// Screen width (device pixels) assumed for the template level choice until the viewer reports its own.
const TMPL_LOD_VIEW_PX: f64 = 1600.0;

// Fields are C-order grids. Adjacent slabs share one X plane so the
// existing body-core sampler can read all eight corners at every seam.
// Only completed fields are published to slots and their shared pool.
#[wasm_bindgen]
pub struct FieldUpload {
    header: body_core::field::FieldHeader,
    slabs: Vec<Field>,
    stride: usize,
    plane: usize,
}

impl FieldUpload {
    fn start(header: &str, bytes: usize) -> Result<Self, String> {
        let h: body_core::field::FieldHeader = serde_json::from_str(header).map_err(|e| e.to_string())?;
        let dims = h.shape.map(|x| usize::try_from(x).unwrap_or(0));
        let total = dims.iter().try_fold(4usize, |n, &x| n.checked_mul(x));
        if h.components != 1 || dims.contains(&0) || dims.contains(&1) || total != Some(bytes) {
            return Err("invalid scalar field shape or byte count".into());
        }
        let plane = dims[1] * dims[2] * 4;
        // At most 1 MiB per call, except when two complete planes are larger.
        let stride = ((1 << 20) / plane).max(2) - 1;
        Ok(Self { header: h, slabs: Vec::new(), stride, plane })
    }

    fn remaining(&self) -> usize {
        (self.header.shape[0] as usize).saturating_sub(self.stride * self.slabs.len())
    }

    fn append(&mut self, bytes: &[u8]) -> Result<(), String> {
        if self.remaining() < 2 || bytes.len() != self.next_len() {
            return Err("unexpected field slab".into());
        }
        let mut h = self.header.clone();
        h.shape[0] = (bytes.len() / self.plane) as i64;
        h.origin_m = [0.; 3];
        h.spacing_m = 1.;
        self.slabs.push(Field::new(h, bytes)?);
        Ok(())
    }

    fn sample1(&self, p: [f64; 3]) -> f64 {
        // Convert to global grid coordinates before subtracting the integer
        // slab index. Rebasing origin_m instead would change interpolation.
        let mut g: [f64; 3] = std::array::from_fn(|i| (p[i] - self.header.origin_m[i]) / self.header.spacing_m);
        let index = g[0] as usize / self.stride;
        let Some(slab) = self.slabs.get(index) else { return f64::NAN };
        g[0] -= (index * self.stride) as f64;
        slab.sample1(g)
    }

    fn minimum(&self) -> f64 {
        let n = self.header.shape[0] as usize * self.plane / 4;
        let step = (n / 16_384).max(1);
        let size = self.stride * (self.plane / 4);
        let mut min = 0.0f64;
        for i in (0..n).step_by(step) {
            let part = (i / size).min(self.slabs.len() - 1);
            let value = self.slabs[part].data[i - part * size] as f64;
            if value.is_finite() { min = min.min(value); }
        }
        min
    }
}

#[wasm_bindgen]
impl FieldUpload {
    #[wasm_bindgen(constructor)]
    pub fn new(header: &str, bytes: usize) -> Result<FieldUpload, JsValue> {
        Self::start(header, bytes).map_err(|e| JsValue::from_str(&e))
    }
    pub fn offset(&self) -> usize { self.slabs.len() * self.stride * self.plane }
    pub fn next_len(&self) -> usize {
        if self.remaining() < 2 { 0 } else { self.remaining().min(self.stride + 1) * self.plane }
    }
    pub fn push(&mut self, bytes: &[u8]) -> Result<(), JsValue> {
        self.append(bytes).map_err(|e| JsValue::from_str(&e))
    }
    pub fn commit(self, slot: u32, name: &str, key: &str) -> Result<(), JsValue> {
        if self.remaining() >= 2 { return Err(JsValue::from_str("incomplete field")); }
        crate::with_app(|a| {
            let detail = a.detail.as_mut().ok_or("no viewer")?;
            detail.install_inside(slot, name, key, InsideField::Paged(self))
        }).unwrap_or_else(|| Err("no app".into())).map_err(|e: String| JsValue::from_str(&e))
    }
}

enum InsideField {
    Whole(Field),
    Paged(FieldUpload),
}
impl InsideField {
    fn sample1(&self, p: [f64; 3]) -> f64 {
        match self { Self::Whole(f) => f.sample1(p), Self::Paged(f) => f.sample1(p) }
    }
    fn nearest(&self, p: [f64; 3]) -> Option<f32> {
        // Only coarse skin band maps use nearest-neighbour lookup.
        match self { Self::Whole(f) => f.nearest(p), Self::Paged(_) => None }
    }
    fn spacing(&self) -> f64 {
        match self { Self::Whole(f) => f.spacing(), Self::Paged(f) => f.header.spacing_m }
    }
    fn bounds(&self) -> ([f64; 3], [f64; 3]) {
        match self {
            Self::Whole(f) => f.bounds(),
            Self::Paged(f) => {
                let o = f.header.origin_m;
                (o, std::array::from_fn(|i| o[i] + (f.header.shape[i] - 1) as f64 * self.spacing()))
            }
        }
    }
    fn minimum(&self) -> f64 {
        match self {
            Self::Paged(f) => f.minimum(),
            Self::Whole(f) => f.data.iter().step_by((f.data.len() / 16_384).max(1))
                .filter(|v| v.is_finite()).fold(0., |m: f64, &v| m.min(v as f64)),
        }
    }
}

#[wasm_bindgen]
pub fn tissue_settled() -> bool {
    crate::with_app(|a| a.detail.as_ref().is_none_or(Detail::settled)).unwrap_or(true)
}

#[cfg(test)]
mod field_upload_tests {
    use super::*;

    #[test]
    fn field_slab_matches_contiguous_at_planes_corners_and_minimum() {
        // Test both an exactly filled terminal slab and a partial one.
        for nx in [15,17] {
            let header = serde_json::json!({"file":"distance.bin","shape":[nx,128,256],
                "components":1,"origin_m":[-0.031,1.1,0.125],"spacing_m":0.0005}).to_string();
            let mut values: Vec<f32> = (0..nx*128*256).map(|i| ((i%829) as f32-412.)/800.).collect();
            values[7*128*256+1] = f32::NAN;
            values[14*128*256+12] = -9.;
            let bytes = bytemuck::cast_slice(&values);
            let whole = InsideField::Whole(Field::from_parts(&header,bytes).unwrap());
            let mut u = FieldUpload::start(&header,bytes.len()).unwrap();
            assert!(u.append(&bytes[..3]).is_err());
            while u.next_len()!=0 {
                let start=u.offset();
                u.append(&bytes[start..start+u.next_len()]).unwrap();
            }
            assert!(u.append(&[]).is_err());
            let paged = InsideField::Paged(u);
            assert_eq!(whole.minimum(),paged.minimum());
            assert_eq!(whole.bounds(),paged.bounds());
            assert_eq!(whole.spacing(),paged.spacing());
            for i in -1..=(nx*10) {
                for (y,z) in [(0.,0.),(0.5,0.2),(74.19,151.06),(126.999,254.99),(127.,255.)] {
                    let p=[-0.031+i as f64*0.00005,1.1+y*0.0005,0.125+z*0.0005];
                    let (a,b)=(whole.sample1(p),paged.sample1(p));
                    assert!((a.is_nan() && b.is_nan()) || a.to_bits()==b.to_bits(), "{p:?} {a} {b}");
                }
            }
        }
    }
}

struct Slot {
    lv: Option<&'static body_core::chambers::Cavity>,
    retina: Option<Box<body_core::gen::recipe::RetinalFocus>>,
    spec: usize,
    node: usize,
    st: St,
    /// the field that says inside / outside (signed_distance when the package has it, else wall_depth)
    inside_field: Option<Rc<InsideField>>,
    inside_is_sd: bool,
    /// deepest negative value sampled in `signed_distance` (m); used to spot thin-shell organs like the retina
    min_sd: f64,
    /// a surface (skin) slot: `inside_field` is the coarse band map from the workers (the site id where there is skin)
    surface: bool,
    templates: HashMap<String, TmplGpu>,
    a_inside: f32,
    inside_now: bool,
    /// hysteresis latch & time-smoothed upper-edge alpha for a finer level under a coarser one (avoids permanent IGN dither at ~400 um)
    band_on: bool,
    a_band: f32,
    /// time-smoothed yield factor: drops 1 -> 0 once a finer non-overlay level on the same structure draws tiles
    a_yield: f32,
    weight: f32,
    /// non-empty tiles drawn by this slot in the current frame
    drawn_tiles: usize,
    /// the pooled-field key of this slot's signed_distance ("subject/pkg/signed_distance"), surface slots only
    sd_key: String,
}

struct CellLock {key:Key,parent:cell::Parent,crista:bool,selection:String,anchor:Option<V3>}

struct PartGpu {
    parent_frames:Vec<f32>,
    lineage:Vec<u64>,
    prim: Pk,
    template: Option<String>,
    tier: Tier,
    species: String,
    thin: Option<(f64, f64)>,
    count: u32,
    inst: (u64, u64),
    verts: (u64, u64),
    idx: (u64, u32),
    bind: Option<wgpu::BindGroup>,
    pick: Vec<f32>,
    label: String,
    kind_id: String,
    /// muscle that contracts: the direction it shortens along (unit, world), its rhythm (Hz; 0 = the heartbeat) and
    /// peak shortening (0 = the heart default)
    axis: Option<([f32; 3], f32, f32)>,
    /// the direction the part's fibres run (unit, world), contracting or not (guided-zoom landing side-on to them)
    fibre: Option<[f32; 3]>,
    /// true when vertices / instances carry solved `drugflow` clearance coordinates xi >= 0
    drug_xi: bool,
    /// true when vertices / instances carry solved `oxygen` coordinates [axial_s, radial_rho]
    has_o2: bool,
    /// mean flowing RBC speed (m/s) and count for this part (0 when not a flowing RBC batch)
    rbc_speed_mean: f32,
    rbc_flow_count: u32,
    /// mesh parts: a typical instance's bounding radius (m; 90th percentile of the pick spheres), for the template level
    inst_r: f64,
    wall: Option<Box<ArteryWall>>,
}

// Static artery smooth muscle is densely packed. Keep the worker stream
// immutable and compound the visible instances into a separate draw buffer.
// Only cells intersecting the section need fragment depth writes. The
// remaining whole cells can use early Z without changing the cut geometry.
struct ArteryWall {
    source: Vec<f32>,
    visible: wgpu::Buffer,
    last: std::cell::Cell<Option<([f64; 12], u32, u32)>>,
}
impl ArteryWall {
    fn update(&self, queue: &wgpu::Queue, cam: &CameraState, aspect: f64, off: [f32; 4]) -> (u32,u32) {
        let b = cam.basis();
        let f = b.forward;
        let r = b.right;
        let u = b.up;
        let key = [off[0] as f64, off[1] as f64, off[2] as f64, off[3] as f64,
                   f.x,f.y,f.z,r.x,r.y,r.z,aspect,cam.tan_half_y()];
        if let Some((prev,cut,total)) = self.last.get() {
            if prev == key { return (cut,total); }
        }
        let mut section = vec![];
        let mut whole = vec![];
        let corner = v3(key[0],key[1],key[2]);
        let ty = key[11];
        let tx = ty * aspect;
        const STRIDE:usize = body_core::gen::output::INST_STRIDE;
        for m in self.source.chunks_exact(STRIDE) {
            let col=|i| v3(m[i] as f64,m[i+4] as f64,m[i+8] as f64)*key[3];
            let centre=corner+col(3);
            let (a,c,d)=(col(0),col(1),col(2));
            // Support of the transformed template's complete unit box,
            // with a guard for refinement and f32 projection differences.
            let support=|n:V3| 0.51*(n.dot(a).abs()+n.dot(c).abs()+n.dot(d).abs())+0.0005;
            let z=centre.dot(f);
            let dz=support(f);
            let far=1.+z+dz;
            if z+dz < 0. || centre.dot(r).abs()>tx*far+support(r)
                || centre.dot(u).abs()>ty*far+support(u) {continue}
            if z>dz {whole.extend_from_slice(m)} else {section.extend_from_slice(m)}
        }
        let cut=(section.len()/STRIDE) as u32;
        section.append(&mut whole);
        let total=(section.len()/STRIDE) as u32;
        if total>0 { queue.write_buffer(&self.visible,0,bytemuck::cast_slice(&section)); }
        self.last.set(Some((key,cut,total)));
        (cut,total)
    }
}

struct TileGpu {
    anchors: crate::tissue_remodel::tier::Anchors,
    links: Vec<crate::tissue_remodel::Link>,
    warning: Option<String>,
    buf: wgpu::Buffer,
    parts: Vec<PartGpu>,
    instances: usize,
    born: f64,
    corner: [f64; 3],
    edge: f64,
}

type Key = (u32, [i64; 3]);

#[derive(Copy, Clone)]
struct DrawItem {
    kind: u8,
    key: Key,
    part: usize,
    uni: u32,
    /// mesh template level: 0 the template as loaded, 1 / 2 its finer copies
    lod: u8,
    wall_draw: Option<(u32,u32)>,
    opaque_media: bool,
}

// One reversed-Z depth per draw at a single cursor pixel. No full-frame ID
// texture, extra geometry pass or synchronous wait for the GPU.
struct ProbeRead {
    pixel: [u32; 2],
    draws: Vec<DrawItem>,
    buffer: wgpu::Buffer,
    state: Arc<AtomicU8>,
}

type CellHit = (f64, String, String);

struct Pipes {
    mesh: wgpu::RenderPipeline,
    lamina: wgpu::RenderPipeline,
    film: wgpu::RenderPipeline,
    media: wgpu::RenderPipeline,
    geom: wgpu::RenderPipeline,
    geom_idle: wgpu::RenderPipeline,
    /// hair shafts: blended over the skin by the share of the pixel the shaft covers
    hair: wgpu::RenderPipeline,
    sph: wgpu::RenderPipeline,
    /// dermis behind skin tissue: a full-screen pass that colours only pixels nothing else drew whose view ray goes into
    /// the skin (below the local skin surface plane)
    backdrop: wgpu::RenderPipeline,
    /// L4 skin occupies the section. Its collagen replaces distant atlas
    /// geometry before cells draw, keeping the existing below-surface mask.
    collagen: wgpu::RenderPipeline,
    sarc: wgpu::RenderPipeline,
    cell_bath: wgpu::RenderPipeline,
    cell_ellipsoids: wgpu::RenderPipeline,
    draw_bgl: wgpu::BindGroupLayout,
    sph_bgl: wgpu::BindGroupLayout,
}

#[derive(Default, Clone)]
pub struct DetailStats {
    pub wanted: usize,
    pub ready: usize,
    pub drawn_tiles: usize,
    /// Requested and generated, but outside the tissue or otherwise empty.
    pub empty_tiles: usize,
    pub fading_tiles: usize,
    pub budget_skipped_tiles: u64,
    pub instances: usize,
    pub spec_inst: Vec<usize>,
    pub draws: usize,
    pub requested_total: u64,
    pub cancelled_total: u64,
    pub received_total: u64,
    pub budget_violations: u64,
    pub upload_ms_frame: f64,
    pub upload_ms_max: f64,
    pub cache_tiles: usize,
    pub cache_mb: f64,
    pub evicted_total: u64,
    pub dropped_far: u64,
    pub weight: f32,
    /// structure slots unloaded (far from the camera) / loaded again
    pub unloaded: u64,
    pub reloaded: u64,
}

pub struct Detail {
    /// width of the drawing in device pixels (set by the viewer each frame; template levels by size on screen)
    pub view_px_w: f64,
    /// mesh template triangles drawn last frame, and how many mesh draws used each template level (0, 1, 2)
    pub tmpl_tris: u64,
    pub tmpl_lod_draws: [u32; 3],
    pub hair: crate::hair::Hair,
    pub flow: crate::flow::Flow,
    /// heart muscle fibre shortening now (0 = relaxed .. ~0.14 at peak systole), from the whole-body heartbeat; set per frame
    pub heart_strain: f32,
    device: wgpu::Device,
    queue: wgpu::Queue,
    samples: u32,
    format: wgpu::TextureFormat,
    frame_bgl: wgpu::BindGroupLayout,
    pipes: Option<Pipes>,
    uni_buf: wgpu::Buffer,
    depth_hits: wgpu::Buffer,
    probe: Option<ProbeRead>,
    request: Option<[u32; 2]>,
    last_probe: Option<([u32; 2], Option<CellHit>)>,
    uni_bg: wgpu::BindGroup,
    uni_cap: usize,
    uni_data: Vec<u8>,
    unit_bead: wgpu::Buffer,
    specs: Vec<GenSpec>,
    spec_json: Vec<String>,
    cands: Option<Vec<Vec<Cand>>>,
    slots: Vec<Slot>,
    /// per spec: (a finer level of the same tissue exists, a coarser one exists) - fixed by the specs, worked out once
    /// (comparing every spec's ids and ontology terms for every slot every frame was 150-270 ms of memcmp per zoom)
    spec_rel: Vec<(bool, bool)>,
    /// big tiles going up a few slices per frame, in arrival order
    uploads: std::collections::VecDeque<Upload>,
    /// inside fields shared by the slots of one structure (its L3 and L4 read the same signed_distance): key
    /// "subject/pkg/name" -> the field while a slot holds it, and its sampled minimum (min_sd)
    field_pool: HashMap<String, (Weak<InsideField>, f64)>,
    subject: String,
    tiles: Lru<Key, TileGpu>,
    reqs: HashMap<Key, f64>,
    by_token: HashMap<u64, Key>,
    next_token: u64,
    draws: Vec<DrawItem>,
    drawn: Vec<(Key, f32)>,
    frame_no: u64,
    last_trigger: u64,
    /// load every candidate at the next check whatever the distance (scripted runs and benchmarks)
    pub(crate) constrained: bool,
    current_width: f64,
    force_load: bool,
    /// per spec index: generation ms of every received tile (for median / p95 / max)
    gen_ms: HashMap<usize, Vec<f32>>,
    pub stats: DetailStats,
    /// last block (for the report)
    pub last_focus: [f64; 3],
    /// the readout line for what is drawn (None when nothing generated is on screen)
    pub readout: Option<String>,
    pub notes: Vec<String>,
    pub enabled: bool,
    /// the body is seated on the bike (body.posed()): cell zoom (L3 / L4) is built on the standing body, so it is off
    pub pose_block: bool,
    pub moving: Option<(usize, body_core::muscles::MaterialFrame)>,
    /// (solid, ghost) alpha of the Skin layer (on / ghost / off with its fade): scales every surface slot's tiles
    pub skin_alpha: (f32, f32),
    /// the point in focus lies on the generic head (not the donor's surface)
    pub generic_focus: bool,
    /// the skin is the selected structure (see `Body::skin_pinned`)
    pub skin_pinned: bool,
    /// the current wheel zoom started on the skin (lib.rs `wheel_skin`)
    pub skin_wheel: bool,
    pub site: crate::site::Site,
    /// the zoom lock's structure and everything under it (anatomy node indices): where the focus is inside one of these
    /// structures' tissue, the tissue of other structures there fades out (organs whose fields overlap: the omentum over
    /// the small intestine, the oesophagus against the aorta - the locked organ's cells showed under the other's)
    pub prefer_nodes: Option<std::collections::HashSet<usize>>,
    /// time-smoothed 0..1 body-interior interstitial fill alpha when the camera eye is inside the skin at tissue scale
    // During a direct section transfer keep the last presented image. We
    // still ingest fields, request tiles and advance their fades each tick.
    pub(super) liver_preview: Option<(V3, f64)>,
    section_jump: Option<(usize, usize, f64, Option<[f64; 3]>)>,
    pub frame_fill: f32,
    a_body_fill: f32,
    /// 0..1 dermis background under skin tissue (skin L3 / L4 showing and the focus under the skin surface)
    a_skin_fill: f32,
    /// the skin surface at the focus (point, outward unit normal; body space) from the skin's own distance field, while
    /// skin tissue is showing: the dermis backdrop is drawn below this plane only, so the air above the skin stays clear
    skin_plane: Option<(V3, V3)>,
    /// uniform slot of the dermis backdrop this frame
    backdrop_uni: Option<u32>,
    /// the muscle fibre (contraction) direction of the drawn tissue nearest the focus, of the heaviest slot that has one
    /// (body axes, unit): the guided zoom turns the view side-on to the fibres (end-on, heart muscle read as columns)
    pub focus_axis: Option<[f32; 3]>,
    pub section_weight: f32,
    pub section_origin: Option<(usize,V3)>,
    pub(crate) molecules:crate::molecular_view::Resident,
    cell_buffer:Option<wgpu::Buffer>,
    cell_lock:Option<CellLock>,
    cell_count:u32,
    cell_status:Option<serde_json::Value>,
    /// time-smoothed thin-layer slowdown factors (in [min_speed, 1.0]) for wheel/pinch zoom and guided flights
    zoom_speed_free: f64,
    zoom_speed_flight: f64,
    /// gene expression overlay (off by default): the colour level 0..1 of each drawn cell kind, keyed "family|kind" (family =
    /// the generator id without its trailing .l3 / .l4) or "kind"; a kind with no entry, or a negative one, is a kind the
    /// atlas does not resolve and is drawn grey (index.html builds the table from data/routes/expression/)
    pub expr_on: bool,
    pub expr_kinds: std::collections::HashMap<String, f32>,
    /// L1->L4 drug concentration overlay (off by default)
    pub drug_on: bool,
    pub drug_compound: DrugCompound,
    pub drug_time_s: f64,
    pub drug_playing: bool,
    pub drug_rate: f64,
    /// Optional custom compound / patient sandbox override (model only, not checked against people).
    pub drug_custom: Option<CustomDrugSpec>,
    /// L1->L4 oxygen (PO2) overlay (off by default)
    pub section_glomeruli: bool,
    pub microbiome: bool,
    pub commensals: u32,
    pub remodel: crate::tissue_remodel::Remodel,
    pub traffic: crate::tissue_remodel::Traffic,
    pub profile: Option<body_core::flora_profile::FloraProfile>,
    pub guild_counts: [u32;9],
    pub flora_tiles: HashMap<(Key,usize),crate::impact_flora::Sample>,
    pub oxygen_on: bool,
    pub oxygen_scenario: OxygenScenario,
    /// Full precomputed cache of `(organ, male, scenario) -> ViewerO2Eval` (8 organs x 2 sexes x 3 scenarios)
    /// so switching Normal <-> Reduced <-> Severe is a 0-cost O(1) lookup with zero single-frame FPS hitch.
    o2_table: std::cell::RefCell<[Option<ViewerO2Eval>; OxygenOrgan::COUNT * 6]>,
    /// An L1 scenario playing drives the organ in view: its flow and oxygen use as multiples of rest and the haematocrit,
    /// with a label for the legend. While set it replaces the fixed Normal / Reduced / Severe flows, and the red cells in
    /// the capillaries move at its flow.
    pub oxygen_live: Option<(O2Drive, String)>,
    o2_live_table: std::cell::RefCell<[Option<ViewerO2Eval>; OxygenOrgan::COUNT * 2]>,
    /// Labelled L4 slow-motion clock for capillary RBC animation (prevents 60 fps stroboscopic aliasing).
    rbc_time_s: f64,
    paused_retina: Option<usize>,
    /// True once patient death is declared: halts L4/L5 capillary RBC flow.
    pub patient_deceased: bool,
}

fn tier_rank(t: Tier) -> usize {
    t as usize
}

/// "data/routes/cells/cell_types.json#ventricular_cardiomyocyte" -> "Ventricular cardiomyocyte"
fn pretty(s: &str) -> String {
    let id = s.rsplit('#').next().unwrap_or(s);
    let id = id.rsplit('/').next().unwrap_or(id);
    let id = id.trim_end_matches(".glb");
    let t = id.replace(['_', '-'], " ");
    let mut c = t.chars();
    match c.next() {
        Some(f) => f.to_uppercase().collect::<String>() + c.as_str(),
        None => String::new(),
    }
}

/// Colour class (palette entry, see detail.wgsl) of each skin batch; the generators' own per-instance classes are ignored.
fn skin_class(kind: &str) -> Option<f32> {
    Some(match kind.to_lowercase().as_str() {
        "terminal hair shaft" => 16.0,
        "vellus hair shaft" => 17.0,
        "dej sheet" => 18.0,
        "hair follicle" => 13.0,
        "sebaceous gland" => 20.0,
        "arrector pili" => 21.0,
        "eccrine gland" => 22.0,
        "vascular plexus" | "papillary capillary" => 23.0,
        "subcutis lobule" => 24.0,
        "mechanoreceptor" => 25.0,
        "melanocyte" => 26.0,
        "langerhans cell" => 27.0,
        "keratinocyte basal" => 28.0,
        "keratinocyte spinous" => 29.0,
        "keratinocyte granular" => 30.0,
        "corneocyte" => 31.0,
        "dermal fibroblast" => 19.0,
        "dermal fibroblast nucleus" => 34.0,
        "basement membrane" => 8.0,
        "rbc bullet" => 9.0,
        _ => return None,
    })
}

/// What a generator draws, in words (generator.json `label` when it has one).
fn spec_label(spec: &GenSpec) -> String {
    if let Some(l) = &spec.label {
        return l.clone();
    }
    match spec.id.as_str() {
        "hair.l2.shafts" => return "Hair shafts".into(),
        "skin.l3.layers_and_appendages" => return "Skin layers and appendages".into(),
        "skin.l4.epidermis_cells" => return "Epidermal cells".into(),
        _ => {}
    }
    let organ = spec.id.split('.').next().unwrap_or("");
    if organ == "heart" {
        return "Heart muscle tissue".to_string();
    }
    let mut c = organ.chars();
    let o = c.next().map(|f| f.to_uppercase().collect::<String>() + c.as_str()).unwrap_or_default();
    format!("{o} tissue")
}

/// "trunk_anterior" -> "Trunk anterior"
fn site_name(site: usize) -> Option<String> {
    let n = body_core::gen::skin_tissue::SITE_NAMES.get(site)?;
    if site == 0 {
        return None;
    }
    let t = n.replace('_', " ");
    let mut c = t.chars();
    c.next().map(|f| f.to_uppercase().collect::<String>() + c.as_str())
}

impl Detail {
    fn rest_eye(&self, cam: &CameraState, aspect: f64) -> V3 {
        let eye = cam.position(aspect);
        let Some((_, motion)) = self.moving else { return eye; };
        let d = eye - cam.focus;
        let [x,y,z] = motion.rest_vector([d.x,d.y,d.z]);
        cam.focus + v3(x,y,z)
    }
    pub fn new(g: &Gpu, frame_bgl: &wgpu::BindGroupLayout) -> Detail {
        let device = g.device.clone();
        let queue = g.queue.clone();
        let (uni_buf, uni_bg, depth_hits) = Self::make_uni(&device, None, DRAW_CAP0);
        let unit_bead = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("unit-bead"),
            size: 32,
            usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        queue.write_buffer(&unit_bead, 0, bytemuck::cast_slice(&[0.0f32, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0]));
        Detail {
            hair: crate::hair::Hair::new(g, frame_bgl),
            flow: crate::flow::Flow::new(g, frame_bgl),
            heart_strain: 0.0,
            device,
            queue,
            samples: g.samples,
            format: g.config.format,
            frame_bgl: frame_bgl.clone(),
            pipes: None,
            uni_buf,
            depth_hits,
            probe: None,
            request: None,
            last_probe: None,
            uni_bg,
            uni_cap: DRAW_CAP0,
            uni_data: vec![],
            unit_bead,
            specs: vec![],
            spec_json: vec![],
            cands: None,
            slots: vec![],
            spec_rel: vec![],
            uploads: std::collections::VecDeque::new(),
            field_pool: HashMap::new(),
            subject: String::new(),
            tiles: Lru::new(CACHE_CAP),
            reqs: HashMap::new(),
            by_token: HashMap::new(),
            next_token: 1,
            draws: vec![],
            drawn: vec![],
            frame_no: 0,
            last_trigger: 0,
            constrained: false,
            current_width: f64::INFINITY,
            force_load: false,
            gen_ms: HashMap::new(),
            stats: DetailStats::default(),
            last_focus: [0.0; 3],
            view_px_w: TMPL_LOD_VIEW_PX,
            tmpl_tris: 0,
            tmpl_lod_draws: [0; 3],
            readout: None,
            notes: vec![],
            enabled: true,
            pose_block: false,
            moving: None,
            skin_alpha: (1.0, 0.0),
            generic_focus: false,
            skin_pinned: false,
            skin_wheel: false,
            site: Default::default(),
            prefer_nodes: None,
            liver_preview: None,
            section_jump: None,
            frame_fill: 0.,
            a_body_fill: 0.0,
            a_skin_fill: 0.0,
            skin_plane: None,
            backdrop_uni: None,
            focus_axis: None,
            section_weight: 0.,
            section_origin: None,
            molecules:Default::default(),cell_buffer:None,cell_lock:None,cell_count:0,cell_status:None,
            zoom_speed_free: 1.0,
            zoom_speed_flight: 1.0,
            expr_on: false,
            expr_kinds: std::collections::HashMap::new(),
            drug_on: false,
            drug_compound: DrugCompound::Propranolol,
            drug_time_s: 300.0,
            drug_playing: false,
            drug_rate: 900.0,
            drug_custom: None,
            section_glomeruli: false,
            microbiome: false,
            commensals: 0,
            profile: None,
            guild_counts: [0;9],
            remodel: Default::default(),
            traffic: Default::default(),
            flora_tiles: HashMap::new(),
            oxygen_on: false,
            oxygen_scenario: OxygenScenario::Normal,
            o2_table: std::cell::RefCell::new([None; OxygenOrgan::COUNT * 6]),
            oxygen_live: None,
            o2_live_table: std::cell::RefCell::new([None; OxygenOrgan::COUNT * 2]),
            rbc_time_s: 0.0,
            paused_retina: None,
            patient_deceased: false,
        }
    }

    pub fn advance_rbc_clock(
        rbc_time_s: f64,
        dt: f64,
        clock_scale: f64,
        flow_scale: f64,
        paused: bool,
        deceased: bool,
    ) -> f64 {
        if paused || deceased {
            rbc_time_s
        } else {
            (rbc_time_s + dt * clock_scale * flow_scale) % 10_000.0
        }
    }

    /// L4 red-cell display slow-motion factor applied on top of `flow.speed` (1/10 real speed at 1x Flow,
    /// 1/40 at 1/4 slow Flow) so single-file capillary RBCs stay well below the 30 Hz 60-fps Nyquist limit.
    pub const RBC_L4_SLOW: f64 = 0.10;

    pub fn rbc_time_s(&self) -> f64 {
        self.rbc_time_s
    }

    pub fn rbc_clock_scale(&self) -> f64 {
        (self.flow.speed as f64) * Self::RBC_L4_SLOW
    }

    /// Active physiological blood-flow fraction (1.0 normally; 0.25 or 0.10 in Oxygen ischaemia scenarios).
    #[inline]
    pub fn active_flow_scale(&self) -> f64 {
        if let Some((d, _)) = &self.oxygen_live {
            d.flow_scale
        } else if self.oxygen_on {
            self.oxygen_scenario.flow_scale()
        } else if self.drug_on {
            if let Some(c) = &self.drug_custom {
                let mut liv = 0usize;
                let mut kid = 0usize;
                for s in &self.slots {
                    if s.st == St::Ready && s.drawn_tiles > 0 {
                        match self.specs[s.spec].id.as_str() {
                            "tissue.liver.l4" => liv += s.drawn_tiles,
                            "kidney.l4.glomerulus_and_tubule_wall" => kid += s.drawn_tiles,
                            _ => {}
                        }
                    }
                }
                if liv > 0 && kid == 0 {
                    stenosis_flow_fraction(c.hepatic_stenosis_pct)
                } else if kid > 0 && liv == 0 {
                    stenosis_flow_fraction(c.renal_stenosis_pct)
                } else {
                    1.0
                }
            } else {
                1.0
            }
        } else {
            1.0
        }
    }

    /// Precompute all 3 scenarios (Normal, Reduced, Severe) for the active organ/subject so scenario switches cost 0 ms.
    pub fn warm_o2_organ(&self, org: OxygenOrgan, male: bool) {
        let mut tbl = self.o2_table.borrow_mut();
        let base = org.index() * 6 + (male as usize) * 3;
        for sc in OxygenScenario::ALL {
            let slot = base + sc.index();
            if tbl[slot].is_none() {
                tbl[slot] = Some(viewer_eval_o2(org, male, sc));
            }
        }
    }

    /// Set (or clear) the live L1 drive; the evaluations made for the previous one are dropped.
    pub fn set_oxygen_live(&mut self, live: Option<(O2Drive, String)>) {
        if self.oxygen_live.as_ref().map(|x| x.0) != live.as_ref().map(|x| x.0) {
            *self.o2_live_table.borrow_mut() = [None; OxygenOrgan::COUNT * 2];
        }
        self.oxygen_live = live;
    }

    /// The oxygen evaluation drawn for an organ: the live L1 drive when a scenario plays, else the chosen fixed scenario.
    fn eval_o2_now(&self, org: OxygenOrgan, male: bool) -> ViewerO2Eval {
        if let Some((d, _)) = &self.oxygen_live {
            let slot = org.index() * 2 + male as usize;
            if let Some(ev) = self.o2_live_table.borrow()[slot] {
                return ev;
            }
            let ev = viewer_eval_o2_drive(org, male, OxygenScenario::Normal, *d);
            self.o2_live_table.borrow_mut()[slot] = Some(ev);
            return ev;
        }
        self.eval_o2_cached(org, male, self.oxygen_scenario)
    }

    #[inline]
    fn eval_o2_cached(&self, org: OxygenOrgan, male: bool, sc: OxygenScenario) -> ViewerO2Eval {
        let slot = org.index() * 6 + (male as usize) * 3 + sc.index();
        if let Some(ev) = self.o2_table.borrow()[slot] {
            return ev;
        }
        // Populate all 3 scenarios for this (organ, sex) once so subsequent Normal/Reduced/Severe switches cost 0 ms.
        self.warm_o2_organ(org, male);
        self.o2_table.borrow()[slot].unwrap()
    }

    /// Dynamic-offset uniform buffer (one 256-byte slot per draw) and its bind group. The layout is created lazily with the
    /// pipelines; until then a placeholder layout of the same shape is used.
    fn make_uni(device: &wgpu::Device, bgl: Option<&wgpu::BindGroupLayout>, cap: usize) -> (wgpu::Buffer, wgpu::BindGroup, wgpu::Buffer) {
        let depths = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("cursor-depths"), size: 4 * cap as u64,
            usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let buf = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("detail-uniforms"),
            size: UNI_STRIDE * cap as u64,
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let own;
        let l = match bgl {
            Some(l) => l,
            None => {
                own = Self::draw_bgl(device);
                &own
            }
        };
        let bg = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("detail-uniforms"),
            layout: l,
            entries: &[wgpu::BindGroupEntry {
                binding: 0,
                resource: wgpu::BindingResource::Buffer(wgpu::BufferBinding { buffer: &buf, offset: 0, size: NonZeroU64::new(256) }),
            }, wgpu::BindGroupEntry {
                binding: 1, resource: depths.as_entire_binding(),
            }],
        });
        (buf, bg, depths)
    }

    fn draw_bgl(device: &wgpu::Device) -> wgpu::BindGroupLayout {
        device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("detail-draw"),
            entries: &[wgpu::BindGroupLayoutEntry {
                binding: 0,
                visibility: wgpu::ShaderStages::VERTEX | wgpu::ShaderStages::FRAGMENT,
                ty: wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Uniform, has_dynamic_offset: true, min_binding_size: NonZeroU64::new(256) },
                count: None,
            }, wgpu::BindGroupLayoutEntry {
                binding: 1, visibility: wgpu::ShaderStages::FRAGMENT,
                ty: wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Storage { read_only: false }, has_dynamic_offset: false, min_binding_size: NonZeroU64::new(4) },
                count: None,
            }],
        })
    }

    fn ensure_pipes(&mut self) {
        if self.pipes.is_some() {
            return;
        }
        let device = &self.device;
        let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("kc-body-detail"),
            source: wgpu::ShaderSource::Wgsl(traffic_shader().into()),
        });
        let draw_bgl = Self::draw_bgl(device);
        let sb = |binding: u32| wgpu::BindGroupLayoutEntry {
            binding,
            visibility: wgpu::ShaderStages::VERTEX,
            ty: wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Storage { read_only: true }, has_dynamic_offset: false, min_binding_size: None },
            count: None,
        };
        let sph_bgl = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor { label: Some("detail-spheres"), entries: &[sb(0), sb(1)] });
        let pl2 = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("detail-pl"),
            bind_group_layouts: &[Some(&self.frame_bgl), Some(&draw_bgl)],
            immediate_size: 0,
        });
        let pl3 = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("detail-pl-sph"),
            bind_group_layouts: &[Some(&self.frame_bgl), Some(&draw_bgl), Some(&sph_bgl)],
            immediate_size: 0,
        });
        let mesh_v = wgpu::VertexBufferLayout { array_stride: 24, step_mode: wgpu::VertexStepMode::Vertex, attributes: &wgpu::vertex_attr_array![0 => Float32x3, 1 => Float32x3] };
        let inst_v = wgpu::VertexBufferLayout {
            array_stride: 80,
            step_mode: wgpu::VertexStepMode::Instance,
            attributes: &wgpu::vertex_attr_array![2 => Float32x4, 3 => Float32x4, 4 => Float32x4, 5 => Float32x4, 6 => Float32x4],
        };
        let geom_v = wgpu::VertexBufferLayout {
            array_stride: 40,
            step_mode: wgpu::VertexStepMode::Vertex,
            attributes: &wgpu::vertex_attr_array![0 => Float32x3, 1 => Float32x3, 2 => Float32, 3 => Float32, 4 => Float32x2],
        };
        let (samples, format) = (self.samples, self.format);
        let mk = |label: &str, layout: &wgpu::PipelineLayout, vs: &str, fs: &str, bufs: &[Option<wgpu::VertexBufferLayout>], blend: Option<wgpu::BlendState>| {
            device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
                label: Some(label),
                layout: Some(layout),
                vertex: wgpu::VertexState { module: &shader, entry_point: Some(vs), compilation_options: Default::default(), buffers: bufs },
                primitive: wgpu::PrimitiveState { topology: wgpu::PrimitiveTopology::TriangleList, cull_mode: None, ..Default::default() },
                depth_stencil: Some(wgpu::DepthStencilState {
                    format: crate::gpu::DEPTH_FORMAT,
                    depth_write_enabled: Some(true),
                    depth_compare: Some(wgpu::CompareFunction::Greater),
                    stencil: Default::default(),
                    bias: Default::default(),
                }),
                multisample: wgpu::MultisampleState { count: samples, mask: !0, alpha_to_coverage_enabled: false },
                fragment: Some(wgpu::FragmentState {
                    module: &shader,
                    entry_point: Some(fs),
                    compilation_options: Default::default(),
                    targets: &[Some(wgpu::ColorTargetState { format, blend, write_mask: wgpu::ColorWrites::ALL })],
                }),
                multiview_mask: None,
                cache: None,
            })
        };
        // At L3 a ray can cross many sheets. Let the rasterizer reject
        // hidden fragments before the costly cross-striation shading.
        let film = mk("detail-film", &pl2, "vs_mesh", "fs_film", &[Some(mesh_v.clone()), Some(inst_v.clone())], None);
        let lamina = mk("detail-lamina", &pl2, "vs_mesh", "fs_lamina", &[Some(mesh_v.clone()), Some(inst_v.clone())], None);
        let media = mk("detail-media", &pl2, "vs_media", "fs_media", &[Some(mesh_v.clone()), Some(inst_v.clone())], None);
        let mesh = mk("detail-mesh", &pl2, "vs_mesh", "fs_mesh", &[Some(mesh_v.clone()), Some(inst_v.clone())], None);
        let geom_idle = mk("detail-geom-idle", &pl2, "vs_geom", "fs_geom_idle", &[Some(geom_v.clone())], None);
        let geom = mk("detail-geom", &pl2, "vs_geom", "fs_tri", &[Some(geom_v.clone())], None);
        let hair = mk("detail-hair", &pl2, "vs_geom", "fs_tri", &[Some(geom_v)], Some(wgpu::BlendState::PREMULTIPLIED_ALPHA_BLENDING));
        let sph = mk("detail-sph", &pl3, "vs_sphere", "fs_sphere", &[], None);
        // only where nothing has been drawn yet (depth still the clear value, 0 in reversed Z), writes no depth
        let section_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("VL-section"), bind_group_layouts: &[Some(&self.frame_bgl)], immediate_size: 0,
        });
        let section = |layout: &wgpu::PipelineLayout, fragment: &'static str, compare, reset_depth| device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
            label: Some(fragment),
            layout: Some(layout),
            vertex: wgpu::VertexState { module: &shader, entry_point: Some("vs_backdrop"), compilation_options: Default::default(), buffers: &[] },
            primitive: wgpu::PrimitiveState { topology: wgpu::PrimitiveTopology::TriangleList, cull_mode: None, ..Default::default() },
            depth_stencil: Some(wgpu::DepthStencilState {
                format: crate::gpu::DEPTH_FORMAT,
                depth_write_enabled: Some(reset_depth),
                depth_compare: Some(compare),
                stencil: Default::default(),
                bias: Default::default(),
            }),
            multisample: wgpu::MultisampleState { count: samples, mask: !0, alpha_to_coverage_enabled: false },
            fragment: Some(wgpu::FragmentState {
                module: &shader,
                entry_point: Some(fragment),
                compilation_options: Default::default(),
                targets: &[Some(wgpu::ColorTargetState { format, blend: Some(wgpu::BlendState::ALPHA_BLENDING), write_mask: wgpu::ColorWrites::ALL })],
            }),
            multiview_mask: None,
            cache: None,
        });
        let backdrop = section(&pl2,"fs_backdrop",wgpu::CompareFunction::Equal,false);
        let collagen = section(&pl2,"fs_backdrop",wgpu::CompareFunction::Always,true);
        let sarc = section(&section_layout,"fs_sarcomere",wgpu::CompareFunction::Always,false);
        let cell_bath=section(&section_layout,"fs_cell_bath",wgpu::CompareFunction::Always,true);
        let cell_ellipsoids=mk("anchored-cell",&section_layout,"vs_cell_ellipsoid","fs_cell_ellipsoid",
            &[Some(inst_v)],Some(wgpu::BlendState::ALPHA_BLENDING));
        // the dynamic-offset bind group must be made against this layout
        let (b, bg, depths) = Self::make_uni(device, Some(&draw_bgl), self.uni_cap);
        self.depth_hits = depths;
        self.uni_buf = b;
        self.uni_bg = bg;
        self.pipes = Some(Pipes { mesh, lamina, film, media, geom, geom_idle, hair, sph, backdrop, collagen, sarc, cell_bath, cell_ellipsoids, draw_bgl, sph_bgl });
    }

    // ------------------------------------------------------------------------------------------ registration / loading

    /// JS passes the generators index (`/generators/index.json`: an array of generator.json objects).
    pub fn register(&mut self, index_json: &str) -> Result<usize, String> {
        let v: serde_json::Value = serde_json::from_str(index_json).map_err(|e| format!("generators index: {e}"))?;
        let arr = v.as_array().ok_or("generators index is not an array")?;
        let mut n = 0;
        for g in arr {
            let js = g.to_string();
            match GenSpec::parse(&js) {
                Ok(s) => {
                    if self.specs.iter().any(|x| x.id == s.id) {
                        continue;
                    }
                    if body_core::gen::registry(&s.id).is_none() {
                        // a generator that exists in Python only (e.g. hair.l1.groom): nothing to run here yet, so do not load it
                        self.notes.push(format!("generator {} has no Rust port yet: not shown", s.id));
                        continue;
                    }
                    self.specs.push(s);
                    self.spec_json.push(js);
                    n += 1;
                }
                Err(e) => self.notes.push(format!("generator skipped: {e}")),
            }
        }
        self.cands = None;
        Ok(n)
    }

    pub fn add_template(&mut self, slot: u32, name: &str, bytes: &[u8]) -> Result<(), String> {
        self.ensure_pipes();
        let dev = self.device.clone();
        let q = self.queue.clone();
        let s = self.slots.get_mut(slot as usize).ok_or("no such slot")?;
        let t = if bytes.len() >= 4 && &bytes[0..4] == b"glTF" {
            let mut raw = decode_glb(bytes)?;
            // closed shells wound against the template's main shell (the old process rods) would shade inside out
            orient_shells(&raw.pos, &mut raw.idx);
            let nrm = smooth_normals(&raw.pos, &raw.idx);
            let mut inter: Vec<f32> = Vec::with_capacity(raw.pos.len() * 2);
            for i in 0..raw.pos.len() / 3 {
                inter.extend_from_slice(&raw.pos[i * 3..i * 3 + 3]);
                inter.extend_from_slice(&nrm[i * 3..i * 3 + 3]);
            }
            let vb = dev.create_buffer(&wgpu::BufferDescriptor { label: Some("tmpl-v"), size: (inter.len() * 4).max(4) as u64, usage: wgpu::BufferUsages::VERTEX | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
            q.write_buffer(&vb, 0, bytemuck::cast_slice(&inter));
            let mut idx = raw.idx.clone();
            let n_idx = idx.len() as u32;
            while idx.len() % 2 == 1 {
                idx.push(0);
            }
            let ib = dev.create_buffer(&wgpu::BufferDescriptor { label: Some("tmpl-i"), size: (idx.len() * 4).max(4) as u64, usage: wgpu::BufferUsages::INDEX | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
            q.write_buffer(&ib, 0, bytemuck::cast_slice(&idx));
            // up to two finer copies (x4, x16 triangles), rounded with the template's own normals (refine_smooth), each
            // at most TMPL_LOD_MAX_TRIS triangles
            let mut lods = vec![];
            let (mut lp, mut li) = (raw.pos.clone(), raw.idx.clone());
            for _ in 0..2 {
                if 4 * (li.len() / 3) > TMPL_LOD_MAX_TRIS {
                    break;
                }
                let (p2, i2) = refine_smooth(&lp, &li);
                let n2 = smooth_normals(&p2, &i2);
                let mut v2: Vec<f32> = Vec::with_capacity(p2.len() * 2);
                for i in 0..p2.len() / 3 {
                    v2.extend_from_slice(&p2[i * 3..i * 3 + 3]);
                    v2.extend_from_slice(&n2[i * 3..i * 3 + 3]);
                }
                let mut ix2 = i2.clone();
                let n_idx2 = ix2.len() as u32;
                while ix2.len() % 2 == 1 {
                    ix2.push(0);
                }
                let vb2 = dev.create_buffer(&wgpu::BufferDescriptor { label: Some("tmpl-v-fine"), size: (v2.len() * 4).max(4) as u64, usage: wgpu::BufferUsages::VERTEX | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
                q.write_buffer(&vb2, 0, bytemuck::cast_slice(&v2));
                let ib2 = dev.create_buffer(&wgpu::BufferDescriptor { label: Some("tmpl-i-fine"), size: (ix2.len() * 4).max(4) as u64, usage: wgpu::BufferUsages::INDEX | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
                q.write_buffer(&ib2, 0, bytemuck::cast_slice(&ix2));
                lods.push((vb2, ib2, n_idx2));
                lp = p2;
                li = i2;
            }
            TmplGpu { vb: Some(vb), ib: Some(ib), n_idx, beads: None, lods }
        } else {
            // `.spheres.bin`: little-endian f32 x, y, z, radius, class per bead
            let n = bytes.len() / 20;
            let mut d: Vec<f32> = Vec::with_capacity(n * 8);
            for i in 0..n {
                let f = |k: usize| f32::from_le_bytes([bytes[i * 20 + k * 4], bytes[i * 20 + k * 4 + 1], bytes[i * 20 + k * 4 + 2], bytes[i * 20 + k * 4 + 3]]);
                d.extend_from_slice(&[f(0), f(1), f(2), f(3), f(4), 0.0, 0.0, 0.0]);
            }
            if n == 0 {
                return Err(format!("template {name}: empty sphere set"));
            }
            let b = dev.create_buffer(&wgpu::BufferDescriptor { label: Some("tmpl-beads"), size: (d.len() * 4) as u64, usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
            q.write_buffer(&b, 0, bytemuck::cast_slice(&d));
            TmplGpu { vb: None, ib: None, n_idx: 0, beads: Some((b, n as u32)), lods: vec![] }
        };
        s.templates.insert(name.to_string(), t);
        Ok(())
    }

    /// Store a field of a slot; a non-empty `key` ("subject/pkg/name") also puts the field in the pool, so another slot of the
    /// same structure takes it with `use_field_keyed` instead of a second copy.
    pub fn add_field_keyed(&mut self, slot: u32, name: &str, key: &str, header: &str, bytes: &[u8]) -> Result<(), String> {
        if name != "signed_distance" && name != "wall_depth" { return Ok(()); }
        self.install_inside(slot, name, key, InsideField::Whole(Field::from_parts(header, bytes)?))
    }

    fn install_inside(&mut self, slot: u32, name: &str, key: &str, field: InsideField) -> Result<(), String> {
        let s = self.slots.get_mut(slot as usize).ok_or("no such slot")?;
        let is_sd = name == "signed_distance";
        if is_sd || (name == "wall_depth" && !s.inside_is_sd) {
            let f = Rc::new(field);
            s.min_sd = if is_sd { f.minimum() } else { 0. };
            s.inside_field = Some(f.clone());
            s.inside_is_sd = is_sd;
            if !key.is_empty() {
                let m = s.min_sd;
                self.field_pool.retain(|_, v| v.0.strong_count() > 0);
                self.field_pool.insert(key.to_string(), (Rc::downgrade(&f), m));
            }
        }
        Ok(())
    }

    /// Give a slot the pooled field `key` when another slot still holds it (true), so it is not fetched and copied again.
    pub fn use_field_keyed(&mut self, slot: u32, name: &str, key: &str) -> bool {
        let Some((f, m)) = self.field_pool.get(key).and_then(|(w, m)| w.upgrade().map(|f| (f, *m))) else { return false };
        let Some(s) = self.slots.get_mut(slot as usize) else { return false };
        let is_sd = name == "signed_distance";
        if is_sd || (name == "wall_depth" && !s.inside_is_sd) {
            s.inside_field = Some(f);
            s.inside_is_sd = is_sd;
            s.min_sd = if is_sd { m } else { 0.0 };
        }
        true
    }

    /// The coarse map of where the skin is (from a worker), the main thread's only copy of the skin field.
    pub fn add_band_map(&mut self, slot: u32, header: &str, bytes: &[u8]) -> Result<(), String> {
        let s = self.slots.get_mut(slot as usize).ok_or("no such slot")?;
        s.inside_field = Some(Rc::new(InsideField::Whole(Field::from_parts(header, bytes)?)));
        s.inside_is_sd = false;
        s.surface = true;
        Ok(())
    }

    /// Give back a structure slot's fields, templates, tiles and pending requests, here and in the workers.
    fn unload_slot(&mut self, i: usize) {
        if self.cell_lock.as_ref().is_some_and(|l|l.key.0 as usize==i){self.cell_lock=None;}
        self.remodel.layers.remove(&i);
        if self.traffic.slot==Some(i) {self.traffic=Default::default();}
        self.remodel.visible.retain(|(k,_)|*k!=i);
        self.uploads.retain(|u| u.key.0 as usize != i);
        let Some(s) = self.slots.get_mut(i) else { return };
        s.st = St::Gone;
        s.inside_field = None;
        s.templates.clear();
        s.weight = 0.0;
        s.a_inside = 0.0;
        s.inside_now = false;
        s.drawn_tiles = 0;
        let slot = i as u32;
        self.tiles.retain(&|k: &Key| k.0 != slot);
        let toks: Vec<u64> = self.by_token.iter().filter(|(_, k)| k.0 == slot).map(|(t, _)| *t).collect();
        for t in toks {
            if let Some(k) = self.by_token.remove(&t) {
                self.reqs.remove(&k);
            }
            kc_gen_cancel(t as f64);
        }
        self.stats.unloaded += 1;
        kc_gen_drop(slot);
    }

    pub fn set_ready(&mut self, slot: u32) {
        if let Some(s) = self.slots.get_mut(slot as usize) {
            if s.st == St::Loading {
                s.st = St::Ready;
            }
        }
    }

    pub fn set_failed(&mut self, slot: u32, msg: &str) {
        if let Some(s) = self.slots.get_mut(slot as usize) {
            s.st = St::Failed(msg.to_string());
        }
    }

    pub fn reset(&mut self) {
        self.molecules.cancel();
        self.cell_lock=None;self.cell_count=0;self.cell_status=None;
        self.flora_tiles.clear();
        self.remodel.layers.clear();
        self.traffic=Default::default();
        self.remodel.visible.clear();
        // Slot indices are reused after a subject change. A readback from the
        // previous body must never be interpreted against the new slot table.
        self.request = None;
        self.last_probe = None;
        self.probe = None;
        self.site.request(None);
        self.slots.clear();
        self.uploads.clear();
        self.field_pool.clear();
        self.tiles = Lru::new(CACHE_CAP);
        self.reqs.clear();
        self.by_token.clear();
        self.draws.clear();
        self.drawn.clear();
        self.cands = None;
        self.readout = None;
        self.section_jump = None;
        self.liver_preview = None;
        self.frame_fill = 0.;
        self.a_body_fill = 0.0;
        self.a_skin_fill = 0.0;
        self.skin_plane = None;
        self.backdrop_uni = None;
        self.zoom_speed_free = 1.0;
        self.zoom_speed_flight = 1.0;
        self.stats = DetailStats::default();
        kc_gen_reset();
    }

    // ------------------------------------------------------------------------------------------------------- per frame

    fn corner(spec: &GenSpec, t: [i64; 3]) -> [f64; 3] {
        let e = spec.tile_edge_m;
        [t[0] as f64 * e, t[1] as f64 * e, t[2] as f64 * e]
    }

    fn inside_at(s: &Slot, p: V3) -> bool {
        match &s.inside_field {
            Some(f) if s.surface => f.nearest([p.x, p.y, p.z]).map(|v| v.is_finite()).unwrap_or(false),
            Some(f) => {
                // Only registered retinal sections use their own shell for visibility.
                // The coarse field must still identify this atlas at its verified anchor.
                if let Some(eye) = &s.retina {
                    return s.inside_is_sd && f.sample1(eye.anchor()) < 0.0 && eye.contains([p.x, p.y, p.z]);
                }
                let v = f.sample1([p.x, p.y, p.z]);
                if s.inside_is_sd {
                    v < 0.0
                } else {
                    v.is_finite()
                }
            }
            None => false,
        }
    }

    /// In the hollow of a hollow organ (deeper than its wall): how far the wall is (m), else None.
    fn in_lumen(s: &Slot, int: &Interior, p: V3) -> Option<f64> {
        // LV signed distance is negative in muscle, positive in both
        // cavity and exterior. Never subtract a constant wall thickness.
        if let Some(cavity) = s.lv {
            let point = [p.x,p.y,p.z];
            if !s.inside_is_sd || !cavity.contains(point) {return None;}
            let d=s.inside_field.as_ref()?.sample1(point);
            return (d.is_finite() && d>0.).then_some(d);
        }
        let lum = int.lumen_depth_m?;
        if !s.inside_is_sd {
            return None;
        }
        let d = -s.inside_field.as_ref()?.sample1([p.x, p.y, p.z]);
        (d.is_finite() && d > lum).then(|| d - lum)
    }

    // An empty lumen legitimately draws no wall tiles. A retained signed
    // distance field alone does not mean its microscopic band is active.
    // LV uses the opposite sign inside its registered cavity, so the wall
    // has zero weight there. in_lumen still checks the exact cavity below.
    fn lumen_readout_active(level: u32, width: f64, hide: f64, inside: bool, weight: f32, lv: bool) -> bool {
        matches!(level, 4 | 5) && width < hide && (lv || (inside && weight > 0.05))
    }

    fn csf_lumen(&self, focus: V3, readout_width: Option<f64>) -> Option<(f32, f64)> {
        self.slots.iter().filter(|s| {
            let spec = &self.specs[s.spec];
            s.st == St::Ready && s.inside_now && s.weight > 0.05 && spec.id.starts_with("tissue.csf.")
                && readout_width.is_none_or(|w| Self::lumen_readout_active(spec.level, w, spec.w_hide_m, s.inside_now, s.weight, false))
        })
            .filter_map(|s| Self::in_lumen(s, self.specs[s.spec].interior.as_ref()?, focus)
                .map(|gap| (s.weight, gap)))
            .max_by(|a,b| a.0.total_cmp(&b.0))
    }

    /// Skin site (`skin_tissue::SITE_NAMES` index) at a point, from the band map of a surface slot; 0 when unknown.
    fn site_at(s: &Slot, p: V3) -> usize {
        match &s.inside_field {
            Some(f) if s.surface => f.nearest([p.x, p.y, p.z]).filter(|v| v.is_finite() && *v >= 1.0).map(|v| v.round() as usize).unwrap_or(0),
            _ => 0,
        }
    }

    pub fn update(&mut self, body: &Body, cam: &CameraState, aspect: f64, now: f64, dt: f64, flight_target: Option<V3>, destination_width: Option<f64>) {
        self.current_width = cam.w();
        self.frame_no += 1;
        self.remodel.visible.clear();
        self.traffic.uni=None;
        // A section readout belongs to this frame, never to the cached field.
        self.readout = None;
        let Some(sub) = body.cur.as_ref() else { return };
        if sub.name != self.subject {
            self.subject = sub.name.clone();
            self.reset();
        }
        if !self.enabled || self.pose_block || self.specs.is_empty() {
            self.section_jump = None;
            self.liver_preview = None;
            self.draws.clear();
            self.drawn.clear();
            return;
        }
        self.ensure_pipes();
        let t_ing = now_ms();
        self.ingest(t_ing);
        self.stats.upload_ms_frame = now_ms() - t_ing;
        self.stats.upload_ms_max = self.stats.upload_ms_max.max(self.stats.upload_ms_frame);

        self.commensals = 0;
        if self.profile.is_some() {
            self.guild_counts = [0;9];
            self.flora_tiles.retain(|(key,_),_| self.tiles.get(key).is_some());
        }
        let w = cam.w();
        let frame = cam.frame(aspect, None);
        let d = frame.d;
        let focus = cam.focus;
        self.last_focus = [focus.x, focus.y, focus.z];

        // --- trigger: the camera comes within 2 x w_hide of a structure a generator applies to
        if self.frame_no >= self.last_trigger + 6 || self.force_load {
            self.last_trigger = self.frame_no;
            if self.cands.is_none() {
                let c: Vec<Vec<Cand>> = self.specs
                    .iter()
                    .map(|s| {
                        body.detail_candidates(&s.ontology, &s.structure_ids)
                            .into_iter()
                            // the structure id (last part of the package path) must be one the generator applies to
                            .filter(|(_, pkg, _, _)| s.structure_ids.is_empty() || s.structure_ids.iter().any(|id| pkg.rsplit('/').next() == Some(id.as_str())))
                            .map(|(node, pkg, lo, hi)| Cand { node, pkg, lo, hi })
                            .collect()
                    })
                    .collect();
                self.cands = Some(c);
            }
            let pos = self.rest_eye(cam, aspect);
            let fpos = cam.focus;
            let mut to_load: Vec<(f64, f64, f64, usize, usize, String, bool)> = vec![];
            if let Some(cands) = &self.cands {
                for (si, list) in cands.iter().enumerate() {
                    // a pinch / wheel dive from the whole body must find the field before the camera is on top of it: 4 x
                    // w_hide, and the focus counts as well as the camera
                    let lead = if self.constrained { LOW_MEMORY_LEAD } else { LOAD_WIDE };
                    let horizon = lead * self.specs[si].w_hide_m;
                    let flight_target = flight_target.filter(|_| destination_width.is_some_and(|w| w <= horizon));
                    let reach_full = if self.force_load { f64::INFINITY } else { 4.0 * self.specs[si].w_hide_m };
                    // a forced load (bench / probes) reaches everything; otherwise only near the screen
                    let reach = if self.force_load { reach_full } else { reach_full.min(LOAD_SCREENS * w) };
                    // a surface (skin) generator is only worth loading (100 MB of fields) when the view is narrow enough to show
                    // it and the Skin layer is not off
                    if self.specs[si].surface && (w > reach_full || self.skin_alpha.0 + self.skin_alpha.1 < 0.01) {
                        continue;
                    }
                    if !self.force_load && !self.specs[si].surface && flight_target.is_none() && w > horizon {
                        continue;
                    }
                    for c in list {
                        if self.moving.is_some_and(|(node,_)| node != c.node) { continue; }
                        if self.slots.iter().any(|s| s.spec == si && s.node == c.node && s.st != St::Gone) {
                            continue;
                        }
                        let box_dist = |p: V3| {
                            let x = (c.lo.x - p.x).max(0.0).max(p.x - c.hi.x);
                            let y = (c.lo.y - p.y).max(0.0).max(p.y - c.hi.y);
                            let z = (c.lo.z - p.z).max(0.0).max(p.z - c.hi.z);
                            (x * x + y * y + z * z).sqrt()
                        };
                        let pd = box_dist(pos);
                        let fd = box_dist(fpos);
                        let td = flight_target.map(box_dist).unwrap_or(f64::INFINITY);
                        if !self.force_load && !self.specs[si].surface && td > 0.005 && w > horizon {
                            continue;
                        }
                        let dist = pd.min(fd).min(td);
                        if dist <= reach {
                            // ties (near the brain ~100 gyri boxes hold the focus at once): the structures holding the focus
                            // first, then the smallest box (the very part looked at, not every neighbour around it)
                            let vol = (c.hi.x - c.lo.x).max(0.0) * (c.hi.y - c.lo.y).max(0.0) * (c.hi.z - c.lo.z).max(0.0);
                            // the structure under the view centre, and its parts / whole, go first
                            let related = td <= 0.005
                                || match (body.centre_node.or(body.flight_pin), body.cur.as_ref()) {
                                    (Some(cn), Some(sub)) => sub.ana.is_ancestor_or_self(c.node, cn) || sub.ana.is_ancestor_or_self(cn, c.node),
                                    _ => false,
                                };
                            to_load.push((dist, fd.min(td), vol, si, c.node, c.pkg.clone(), related));
                        }
                    }
                }
            }
            // --- unload: a structure slot far from both the camera and the focus gives its memory back (skin slots stay:
            // their big fields are pooled once per worker and they are few)
            let mut gone = vec![];
            if !self.force_load {
                if let Some(cands) = &self.cands {
                    let far = |c: &Cand, p: &V3, reach: f64| {
                        let dx = (c.lo.x - p.x).max(0.0).max(p.x - c.hi.x);
                        let dy = (c.lo.y - p.y).max(0.0).max(p.y - c.hi.y);
                        let dz = (c.lo.z - p.z).max(0.0).max(p.z - c.hi.z);
                        (dx * dx + dy * dy + dz * dz).sqrt() > reach
                    };
                    for (i, s) in self.slots.iter().enumerate() {
                        if s.st != St::Ready || s.surface || s.weight > 0.004 {
                            continue;
                        }
                        let reach = UNLOAD_REACH * 4.0 * self.specs[s.spec].w_hide_m;
                        if let Some(c) = cands[s.spec].iter().find(|c| c.node == s.node) {
                            let wide = self.constrained && w > LOAD_WIDE * self.specs[s.spec].w_hide_m && flight_target.is_none();
                            if wide || (far(c, &pos, reach) && far(c, &fpos, reach)) {
                                gone.push(i);
                            }
                        }
                    }
                }
            }
            for i in gone {
                self.unload_slot(i);
            }
            let forced = self.force_load;
            self.force_load = false;
            // nearest first, and only a few new slots per check (every 6 frames): near the brain ~100 gyri come within reach
            // at once and starting them all together made the browser fail downloads
            // (not under the view centre, band not on screen, distance to the camera / focus, to the focus, box volume)
            let w_now = w;
            let key = |a: &(f64, f64, f64, usize, usize, String, bool)| {
                let sp = &self.specs[a.3];
                let band_off = w_now > 3.0 * sp.w_hide_m || w_now < 0.3 * sp.w_show_m;
                (!a.6 as u8, band_off as u8, a.0, a.1, a.2)
            };
            to_load.sort_by(|a, b| key(a).partial_cmp(&key(b)).unwrap_or(std::cmp::Ordering::Equal));
            let loading = self.slots.iter().filter(|s| s.st == St::Loading).count();
            let limit = if self.constrained { 2 } else { MAX_LOADING };
            let centre = if self.constrained { 0 } else { MAX_LOADING_CENTRE };
            let free = if forced { usize::MAX } else { limit.saturating_sub(loading) };
            let free_centre = if forced { usize::MAX } else { (limit + centre).saturating_sub(loading) };
            let mut started = 0usize;
            let to_load: Vec<_> = to_load
                .into_iter()
                .filter(|a| {
                    let ok = (forced || started < MAX_NEW_LOADS) && started < if a.6 { free_centre } else { free };
                    if ok {
                        started += 1;
                    }
                    ok
                })
                .collect();
            for (_, _, _, si, node, pkg, _) in to_load {
                let sd_key = format!("{}/{}/signed_distance", self.subject, pkg);
                let retina = body_core::gen::recipe::RetinalFocus::new(
                    &self.specs[si], &self.subject, pkg.rsplit('/').next().unwrap_or(""));
                let lv = if self.specs[si].id.starts_with("heart.") && matches!(pkg.rsplit('/').next(),Some("ventricle_l"|"heart_ventricle_l")) {
                    body_core::chambers::cycle(&self.subject).map(|c|&c.lv)
                } else { None };
                let fresh = Slot { lv, retina, spec: si, node, st: St::Loading, inside_field: None, inside_is_sd: false, min_sd: 0.0, surface: self.specs[si].surface, templates: HashMap::new(), a_inside: 0.0, inside_now: false, band_on: false, a_band: 0.0, a_yield: 1.0, weight: 0.0, drawn_tiles: 0, sd_key };
                let slot = match self.slots.iter().position(|s| s.spec == si && s.node == node && s.st == St::Gone) {
                    Some(i) => {
                        self.slots[i] = fresh;
                        self.stats.reloaded += 1;
                        i as u32
                    }
                    None => {
                        self.slots.push(fresh);
                        (self.slots.len() - 1) as u32
                    }
                };
                let shared = self.specs[si].shared_id.as_ref().and_then(|id| self.specs.iter().position(|x| &x.id == id)).map(|j| self.spec_json[j].as_str()).unwrap_or("");
                kc_gen_load(slot, &self.spec_json[si], &self.subject, &pkg, shared);
            }
        }

        // --- per slot weight
        // Evaluate real organ (non-surface) slots first: a surface (skin) slot's band map uses coarse 16 mm blocks, so
        // focus inside a superficial organ (iris, outer cortex, bladder, trachea) would otherwise look "inside" the skin.
        let mut in_organ = false;
        for s in self.slots.iter_mut() {
            if s.st == St::Ready && !s.surface {
                s.inside_now = self.moving.is_none_or(|(node,_)| node == s.node) && Self::inside_at(s, focus);
                if s.inside_now {
                    in_organ = true;
                }
            }
        }
        // CSF packages sit within the coarse fields of adjacent brain
        // structures. A deliberate lock on a neighbour still takes priority.
        let is_csf = |s: &Slot| self.specs[s.spec].id.starts_with("tissue.csf.");
        // The two atlas halves overlap at the midline. Take the deeper
        // interior there, so one half cannot draw a false wall inside the other.
        let csf_node = self.slots.iter().filter(|s| s.st == St::Ready && s.inside_now && is_csf(s)
            && self.prefer_nodes.as_ref().is_none_or(|nodes| nodes.contains(&s.node)))
            .filter_map(|s| Some((s.node, s.inside_field.as_ref()?.sample1([focus.x, focus.y, focus.z]))))
            .min_by(|a,b| a.1.total_cmp(&b.1)).map(|(node, _)| node);
        if let Some(node) = csf_node {
            for s in &mut self.slots {
                if !s.surface && s.node != node && !self.specs[s.spec].overlay {
                    s.inside_now = false;
                }
            }
        }
        let skin_focus = self.skin_pinned || self.skin_wheel;
        let k = (dt / 0.15).min(1.0) as f32;
        // Smooth interstitial connective-tissue background when the camera eye is strictly inside the body (skin) at
        // close zoom (fading in between 60 mm and 15 mm screen width) so inter-organ gaps never show a black void.
        let skin_showing = self.slots.iter().any(|s| s.st == St::Ready && s.surface && s.weight > 0.004 && self.specs[s.spec].id.starts_with("skin."));
        // The skin anchor (a skin zoom: pinned or wheel) keeps the body fill off only while skin tissue is drawn - there the
        // dermis backdrop / skin fill is the background. A dive that has gone through the skin (or a guided flight after a
        // wheel zoom on the skin, the wheel flag outlives the gesture) still has the anchor set with no skin tissue left in
        // view, and the background between the tiles was the bare clear colour (black behind the muscle on the way to the brain).
        let body_t = if !(skin_showing && self.skin_anchor_active()) && w < 0.060 && (self.moving.is_some() || body.inside_skin(cam.position(aspect))) {
            let t = ((0.060 - w) / (0.060 - 0.015)).clamp(0.0, 1.0) as f32;
            t * t * (3.0 - 2.0 * t)
        } else {
            0.0
        };
        // Skin tissue is a surface generator and has no interior fill of its own: between the cells of the epidermis and
        // round the dermal papillae the background was black (wheel zoom into the chest skin). When skin tissue is showing
        // and the focus is under the skin surface, what lies behind the cut is dermis: draw the dermis colour there.
        // The local skin surface plane from the skin's own distance field (the same surface the tissue is generated on;
        // the anatomy mesh `inside_skin` uses differs from it by up to ~0.9 mm, more than the whole epidermis, so a side
        // view or a shallow focus read as "outside" and the dermis showed black). With the plane the dermis is drawn per
        // pixel below the surface only (side views: dermis below, open space above).
        self.skin_plane = if skin_showing { self.skin_surface_plane(focus) } else { None };
        let skin_t = if skin_showing && (self.skin_plane.is_some() || body.inside_skin(focus)) { 1.0f32 } else { 0.0 };
        self.a_skin_fill += (skin_t - self.a_skin_fill) * k;
        if (self.a_skin_fill - skin_t).abs() < 0.002 {
            self.a_skin_fill = skin_t;
        }
        self.a_body_fill += (body_t - self.a_body_fill) * k;
        if (self.a_body_fill - body_t).abs() < 0.002 {
            self.a_body_fill = body_t;
        }
        if self.spec_rel.len() != self.specs.len() {
            let specs = &self.specs;
            self.spec_rel = specs
                .iter()
                .map(|spec| {
                    let has_finer = specs.iter().any(|o| {
                        o.id != spec.id && !o.overlay && o.surface == spec.surface && o.w_show_m < spec.w_show_m && o.w_hide_m > spec.w_show_m
                            && o.ontology.iter().any(|t| spec.ontology.contains(t))
                    });
                    let has_coarser = !spec.surface && !spec.overlay && specs.iter().any(|o| {
                        o.id != spec.id && !o.overlay && !o.surface && o.w_hide_m > spec.w_hide_m && o.w_show_m < spec.w_hide_m
                            && o.ontology.iter().any(|t| spec.ontology.contains(t))
                    });
                    (has_finer, has_coarser)
                })
                .collect();
        }
        let site = self.site.resolve(|node| self.slots.iter().any(|s|
            s.node == node && s.st == St::Ready && !s.surface && s.inside_now));
        let prefer = self.prefer_nodes.as_ref();
        let preferred = |node: usize| site == Some(node) || prefer.is_some_and(|p| p.contains(&node));
        let prefer_inside = site.is_some() || prefer.is_some_and(|p| self.slots.iter().any(|s| s.st == St::Ready && !s.surface && s.inside_now && p.contains(&s.node)));
        // A registered retinal section is thinner than the neighbouring eye
        // distance fields. Do not interleave sclera, vitreous or choroid
        // tiles with its cells. An explicit lock on another layer still wins.
        let retinal_focus = !skin_focus && self.slots.iter().any(|s|
            s.st == St::Ready && s.inside_now && s.retina.is_some()
            && (!prefer_inside || preferred(s.node)));
        let active = |prefix: &str| !prefer_inside && self.slots.iter().any(|s|
            s.st == St::Ready && s.inside_now && self.specs[s.spec].id.starts_with(prefix));
        let kidney = active("kidney.");
        let liver = active("tissue.liver.");
        // A narrow channel can sit wholly inside the coarser envelope
        // of a neighbouring organ. An explicit lock still takes precedence.
        // Segments of an open atlas tree can overlap at a confluence.
        // In free zoom use the lumen with greatest clearance. Never draw a
        // neighbouring epithelium across that lumen. An explicit lock wins.
        let duct_owner = if skin_focus || retinal_focus { None } else {
            self.slots.iter().filter_map(|s| {
                if s.st != St::Ready || !s.inside_now ||
                    (prefer_inside && !prefer.is_some_and(|p| p.contains(&s.node))) {
                    return None;
                }
                let spec = &self.specs[s.spec];
                duct_fluid(spec)?;
                let gap = Self::in_lumen(s, spec.interior.as_ref()?, focus)?;
                Some((gap, s.node))
            }).max_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1))).map(|(_, n)| n)
        };
        let in_channel = !skin_focus && !retinal_focus && self.slots.iter().any(|s|
            s.st == St::Ready && s.inside_now &&
            (small_channel(&self.specs[s.spec]) || vessel_wall(&self.specs[s.spec]))
            && (!prefer_inside || preferred(s.node)));
        for s in self.slots.iter_mut() {
            if self.moving.is_some_and(|(node,_)| node != s.node) {
                s.inside_now = false;
                s.weight = 0.;
                s.a_inside = 0.;
                continue;
            }
            if s.st != St::Ready {
                s.weight = 0.0;
                continue;
            }
            let spec = &self.specs[s.spec];
            if s.surface {
                s.inside_now = if in_organ && !skin_focus { false } else { Self::inside_at(s, focus) };
            } else if matches!(regional_label(spec), Some("kidney.") if kidney)
                || matches!(regional_label(spec), Some("tissue.liver.") if liver) {
                s.inside_now = false;
            } else if !spec.overlay && ((retinal_focus && s.retina.is_none()) || (in_channel && !small_channel(spec) && !vessel_wall(spec))
                || duct_owner.is_some_and(|node| node != s.node)) {
                s.inside_now = false;
            }
            // a zoom lock: inside its structure, another structure's tissue here yields
            let yields = prefer_inside && !s.surface && !preferred(s.node);
            let target = if s.inside_now && !yields { 1.0 } else { 0.0 };
            s.a_inside += (target - s.a_inside) * k;
            if (s.a_inside - target).abs() < 0.002 {
                s.a_inside = target;
            }
            // the finest generator built for a structure holds its cells below its band instead of fading to nothing: a
            // finer level, once built, takes over through the normal cross-fade
            let (has_finer, has_coarser) = self.spec_rel[s.spec];
            let w_eff = if has_finer { w } else { w.max(spec.w_show_m * 10f64.powf(0.2 * (spec.w_hide_m / spec.w_show_m).log10())) };
            let bw = if has_coarser {
                if w >= spec.w_hide_m {
                    s.band_on = false;
                    s.a_band = 0.0;
                    0.0
                } else {
                    s.band_on = finer_band_on(w, spec.w_hide_m, s.band_on);
                    let bt = if s.band_on { 1.0f32 } else { 0.0f32 };
                    s.a_band += (bt - s.a_band) * k;
                    if (s.a_band - bt).abs() < 0.002 {
                        s.a_band = bt;
                    }
                    let w_lo = w_eff.min(spec.w_hide_m * 10f64.powf(-0.2 * (spec.w_hide_m / spec.w_show_m).log10()));
                    (band_weight(w_lo, spec.w_show_m, spec.w_hide_m) as f32) * s.a_band
                }
            } else {
                band_weight(w_eff, spec.w_show_m, spec.w_hide_m) as f32
            };
            s.weight = bw * s.a_inside;
            if spec.surface {
                // the Skin layer switch: on = 1, ghost = 0.3 (dithered), off = 0
                s.weight *= (self.skin_alpha.0 + 0.3 * self.skin_alpha.1).clamp(0.0, 1.0);
            }
        }
        // A coarser non-surface level (e.g. L3) yields smoothly once a finer non-overlay level (e.g. L4) on the same
        // structure is active and actually drawing tiles. L3 stays as a fallback while L4 tiles generate, without
        // leaving L3 slabs or plates dithered over (or in front of) crisp L4 cells.
        let mut slot_finer_active = vec![false; self.slots.len()];
        let mut slot_finer_ready = vec![false; self.slots.len()];
        for (si, s) in self.slots.iter().enumerate() {
            if s.st != St::Ready || s.surface || self.specs[s.spec].overlay {
                continue;
            }
            let slvl = self.specs[s.spec].level;
            for (fi, f) in self.slots.iter().enumerate() {
                if fi == si || f.st != St::Ready || f.surface || f.node != s.node {
                    continue;
                }
                let fsp = &self.specs[f.spec];
                if fsp.overlay || fsp.level <= slvl {
                    continue;
                }
                if f.inside_now && f.weight > 0.05 {
                    slot_finer_active[si] = true;
                    let fluid = duct_fluid(fsp).is_some()
                        && fsp.interior.as_ref().and_then(|i| Self::in_lumen(f, i, focus)).is_some();
                    if replaces_coarse_wall(f.weight, f.drawn_tiles, fluid) {
                        slot_finer_ready[si] = true;
                    }
                }
            }
        }
        for (si, s) in self.slots.iter_mut().enumerate() {
            if s.st != St::Ready || s.surface {
                s.a_yield = 1.0;
                continue;
            }
            let yt = if slot_finer_ready[si] { 0.0f32 } else { 1.0f32 };
            s.a_yield += (yt - s.a_yield) * k;
            if (s.a_yield - yt).abs() < 0.002 {
                s.a_yield = yt;
            }
            s.weight *= s.a_yield;
        }

        // --- wanted tiles
        let b = cam.basis();
        let mut wanted: Vec<(f64, u32, [i64; 3])> = vec![];
        for (si, s) in self.slots.iter().enumerate() {
            if s.st != St::Ready || s.weight < 0.004 {
                continue;
            }
            let spec = &self.specs[s.spec];
            // The aqueous chamber is a field-backed fluid volume with no cell geometry.
            if spec.id == "tissue.aqueous_humor.l3" {
                continue;
            }
            let blk = Block::new([focus.x, focus.y, focus.z], [b.right.x, b.right.y, b.right.z], [b.up.x, b.up.y, b.up.z], [b.forward.x, b.forward.y, b.forward.z], w, aspect, DEPTH_FRAC);
            let reach = match spec.id.as_str() {
                // The apex owns both descending/ascending legs of a
                // papillary loop. A cut on the dermal leg can lie a whole
                // 160 µm tile below that apex. Only ask for this halo when
                // tracking an active wound or an incoming skin route.
                "skin.l4.epidermis_cells" if self.remodel.profile.get(&spec.id)
                    .unwrap_or_default().drive(&spec.id,&self.flow.plan).is_some() ||
                    self.remodel.profile.get(&spec.id).is_some_and(|r| r.tier.vascular()) =>
                    spec.overhang_m.max(1.65e-4),
                "tissue.renal_medulla.l4" => spec.overhang_m.max(4.5e-5),
                "tissue.testis.l4" => spec.overhang_m.max(1.65e-4),
                "tissue.uterine_wall.l4" => spec.overhang_m.max(1.15e-4),
                _ => spec.overhang_m,
            };
            let blk = self.moving.map_or(blk, |(_, motion)| motion.rest_block(blk, d)).grown(reach);
            let mut addresses = blk.tiles(spec.tile_edge_m, MAX_TILES);
            // An L4 finger owns its entire vascular loop at the core centre,
            // up to 325 µm from a point under the cursor. A tiny optical box
            // alone would evict the parent on a zoom towards the tip.
            if spec.id == "tissue.small_intestine.l4" {
                if let Some(f) = &s.inside_field {
                    let q = blk.centre;
                    let grad = std::array::from_fn::<_,3,_>(|i|{
                        let mut a=q;
                        let mut b=q;
                        a[i]+=0.00025;
                        b[i]-=0.00025;
                        f.sample1(a)-f.sample1(b)
                    });
                    let length=grad[0].hypot(grad[1]).hypot(grad[2]);
                    if length>1e-8 && length.is_finite() {
                        let axis=grad.map(|x|x/length);
                        let reach=spec.tile_edge_m*0.55;
                        for step in -4..=4 {
                            let mut anchor=blk;
                            anchor.centre=std::array::from_fn(|i| q[i]+axis[i]*reach*step as f64);
                            anchor.half=[reach;3];
                            addresses.extend(anchor.tiles(spec.tile_edge_m, MAX_TILES));
                        }
                        addresses.sort_unstable();
                        addresses.dedup();
                    }
                }
            }
            // A transported fibre, axon or sarcomere can extend outside its
            // tile of origin. Keep that resident owner in the draw set.
            if let Some(l)=self.cell_lock.as_ref().filter(|l| l.key.0 as usize==si && w<=0.0008){
                if !addresses.contains(&l.key.1){addresses.push(l.key.1);}
            }
            if self.traffic.slot==Some(si) {
                if let Some(e)=&self.traffic.event {
                    if (0..3).all(|i|(self.last_focus[i]-e.origin[i]).abs()<w*0.48) {
                        for owner in &e.owners {
                            if !addresses.contains(owner) {addresses.push(*owner);}
                        }
                    }
                }
            }
            for t in addresses {
                let c = Self::corner(spec, t);
                let e = spec.tile_edge_m;
                let dd = ((c[0] + e * 0.5 - focus.x).powi(2) + (c[1] + e * 0.5 - focus.y).powi(2) + (c[2] + e * 0.5 - focus.z).powi(2)).sqrt();
                wanted.push((dd, si as u32, t));
            }
        }
        wanted.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
        wanted.truncate(MAX_TILES);
        let want_set: HashSet<Key> = wanted.iter().map(|x| (x.1, x.2)).collect();

        // cancel requests that left the block
        let stale: Vec<Key> = self.reqs.keys().filter(|k| !want_set.contains(k)).cloned().collect();
        for k in stale {
            if let Some(tok) = self.reqs.remove(&k) {
                self.by_token.remove(&(tok as u64));
                kc_gen_cancel(tok);
                self.stats.cancelled_total += 1;
            }
        }
        // request missing tiles, nearest first
        let mut ready = 0usize;
        let mut drawn_list: Vec<(Key, f64)> = vec![];
        for &(dd, si, t) in &wanted {
            let key = (si, t);
            if self.tiles.touch(&key).is_some() {
                ready += 1;
                drawn_list.push((key, dd));
            } else if !self.reqs.contains_key(&key) && self.reqs.len() < MAX_OUT && !self.uploads.iter().any(|u| u.key == key) {
                let tok = self.next_token as f64;
                self.next_token += 1;
                self.reqs.insert(key, tok);
                self.by_token.insert(tok as u64, key);
                kc_gen_req(tok, si, t[0] as f64, t[1] as f64, t[2] as f64);
                self.stats.requested_total += 1;
            }
        }
        // cache
        let ev = self.tiles.evict(&|k| want_set.contains(k));
        self.stats.evicted_total += ev as u64;
        self.stats.cache_tiles = self.tiles.len();
        self.stats.cache_mb = self.tiles.bytes as f64 / 1048576.0;
        self.stats.wanted = wanted.len();
        self.stats.ready = ready;

        // --- draw list: nearest first until the instance cap, the farthest are dropped
        self.draws.clear();
        self.drawn.clear();
        self.uni_data.clear();
        self.backdrop_uni = None;
        if let Some((_, n)) = self.skin_plane.filter(|_| self.a_skin_fill > 0.002) {
            let ty = cam.tan_half_y();
            let tx = ty * aspect;
            const DERMIS_RGB: [f32; 3] = [0.66, 0.44, 0.42];
            let vals: [f32; 16] = [
                n.x as f32, n.y as f32, n.z as f32, 0.0,
                self.a_skin_fill, 0.0, 0.0, 0.0,
                tx as f32, ty as f32, 0.0, 0.0,
                DERMIS_RGB[0], DERMIS_RGB[1], DERMIS_RGB[2], 0.0,
            ];
            let mut u = [0u8; UNI_STRIDE as usize];
            u[..64].copy_from_slice(bytemuck::cast_slice(&vals));
            self.backdrop_uni = Some(0);
            self.uni_data.extend_from_slice(&u);
        }
        let mut inst_total = 0usize;
        // 0 meshes, 1 tubes and sheets, 2 spheres, 3 hair shafts (blended, so drawn after everything they lie on)
        let mut kinds: [Vec<DrawItem>; 4] = Default::default();
        let mut dropped = 0u64;
        let mut slot_drawn = vec![0usize; self.slots.len()];
        // muscle contracts round the focus (heart muscle with the heartbeat, gut circular muscle in peristaltic waves): pe
        // slot, the direction and rhythm of its drawn tile nearest the focus (every tile of the slot then moves the same way,
        // so they stay joined)
        let mut slot_axis: Vec<Option<(([f32; 3], f32, f32), f64)>> = vec![None; self.slots.len()];
        {
            for (key, _) in &drawn_list {
                let Some(tile) = self.tiles.get(key) else { continue };
                let Some(ax) = tile.parts.iter().find_map(|p| p.axis) else { continue };
                let c = [tile.corner[0] + 0.5 * tile.edge - focus.x, tile.corner[1] + 0.5 * tile.edge - focus.y, tile.corner[2] + 0.5 * tile.edge - focus.z];
                let dd = c[0] * c[0] + c[1] * c[1] + c[2] * c[2];
                let si = key.0 as usize;
                if slot_axis[si].is_none_or(|(_, best)| dd < best) {
                    slot_axis[si] = Some((ax, dd));
                }
            }
        }
        // the fibre direction near the focus: of the drawn tile nearest the focus with fibres (or a contraction axis), in
        // the heaviest slot
        {
            let mut best: Option<(f32, f64, [f32; 3])> = None;
            for (key, _) in &drawn_list {
                let Some(tile) = self.tiles.get(key) else { continue };
                let Some(ax) = tile.parts.iter().find_map(|p| p.fibre.or(p.axis.map(|a| a.0))) else { continue };
                let c = [tile.corner[0] + 0.5 * tile.edge - focus.x, tile.corner[1] + 0.5 * tile.edge - focus.y, tile.corner[2] + 0.5 * tile.edge - focus.z];
                let dd = c[0] * c[0] + c[1] * c[1] + c[2] * c[2];
                let wt = self.slots[key.0 as usize].weight;
                if best.is_none_or(|(bw, bd, _)| wt > bw + 1e-3 || (wt >= bw - 1e-3 && dd < bd)) {
                    best = Some((wt, dd, ax));
                }
            }
            self.focus_axis = best.map(|b| b.2);
        }
        let mut slot_max_alpha = vec![0.0f32; self.slots.len()];
        // A local display pause is scoped to this eye's L4 section. The
        // scenario clock and physiological calculations remain independent.
        if self.paused_retina.is_some() && self.paused_retina != self.active_retinal_node() {
            self.paused_retina = None;
        }
        self.rbc_time_s = Self::advance_rbc_clock(
            self.rbc_time_s,
            dt,
            self.rbc_clock_scale(),
            self.active_flow_scale(),
            self.paused_retina.is_some(),
            self.patient_deceased,
        );
        if self.drug_on && self.drug_playing {
            self.drug_time_s += dt * self.drug_rate;
            if self.drug_time_s >= 43_200.0 {
                self.drug_time_s = 0.0;
            }
        }
        let drug_male = self.subject.starts_with("male");
        let drug_ev_liv = if self.drug_on {
            Some(match &self.drug_custom {
                Some(spec) => viewer_eval_custom(spec, true, drug_male, self.drug_time_s).eval,
                None => viewer_eval(self.drug_compound, true, drug_male, self.drug_time_s),
            })
        } else {
            None
        };
        let drug_ev_kid = if self.drug_on {
            Some(match &self.drug_custom {
                Some(spec) => viewer_eval_custom(spec, false, drug_male, self.drug_time_s).eval,
                None => viewer_eval(self.drug_compound, false, drug_male, self.drug_time_s),
            })
        } else {
            None
        };
        self.stats.spec_inst.clear();
        self.stats.spec_inst.resize(self.specs.len(), 0);
        // camera position and the size of one pixel at the focus (template levels)
        let cam_pos = self.rest_eye(cam, aspect);
        let px_focus = w / self.view_px_w.max(1.0);
        let mut tmpl_tris = 0u64;
        let mut lod_draws = [0u32; 3];
        self.stats.empty_tiles = 0;
        self.stats.fading_tiles = 0;
        // One immutable, material-space patch per affected slot. Choose from
        // actual worker geometry only when this tissue becomes inspectable.
        if self.remodel.profile.count() > 0 {
            // The node capsule field is a filled envelope over the medulla,
            // follicles and T-cell domain. Don't prime or fill it a second
            // time over a resident interior. Preserve all healthy draw calls.
            let node_interior = self.remodel.profile.get("tissue.lymphoid.l4").is_some() &&
                self.slots.iter().any(|s| s.inside_now && s.weight >= 0.999 &&
                    self.specs[s.spec].id == "tissue.lymphoid.l4" &&
                    !sub.ana.nodes[s.node].id.ends_with("capsule_of_lymph_node"));
            for (si, slot) in self.slots.iter().enumerate() {
                if !slot.inside_now || slot.weight < 0.5 { continue; }
                let id = &self.specs[slot.spec].id;
                let Some(r) = self.remodel.profile.get(id) else {continue};
                if r.injury_structure.is_some_and(|target| target != sub.ana.nodes[slot.node].id) {
                    self.remodel.layers.remove(&si);
                    continue;
                }
                if let Some(center)=r.injury_site {
                    let distance2=(0..3).map(|i|(center[i]-self.last_focus[i]).powi(2)).sum::<f64>();
                    if distance2 > r.injury_radius.max(0.002).powi(2) {
                        self.remodel.layers.remove(&si);
                        continue;
                    }
                }
                if node_interior && id == "tissue.lymphoid.l4" &&
                    sub.ana.nodes[slot.node].id.ends_with("capsule_of_lymph_node") {
                    self.remodel.layers.remove(&si);
                    continue;
                }
                // Build once on entry and refresh provisional landmarks once all
                // tiles arrive. A partial load may contain no central vein yet.
                let complete = ready == wanted.len();
                if let Some(old) = self.remodel.layers.get(&si) {
                    let follow = r.injury_site.is_some() || r.tier.active() || r.edema + r.shunt + r.plaque + r.z3 + r.myelin + r.amyloid + r.neovasc + r.dropout > 0.;
                    let moved = (0..3).any(|i| (self.last_focus[i] - old.center[i]).abs() > 160e-6);
                    if !follow || !(moved || (old.provisional && complete)) { continue; }
                }
                let mut landmarks=crate::tissue_remodel::Sites::default();
                if id=="skin.l4.epidermis_cells" {
                    if let Some((p,n))=self.skin_plane {
                        landmarks.normal=Some([n.x as f32,n.y as f32,n.z as f32]);
                        let [x,y,z]=self.last_focus;
                        landmarks.depth_um=(((p.x-x)*n.x+(p.y-y)*n.y+(p.z-z)*n.z)*1e6) as f32;
                    }
                }
                let mut sites = Vec::new();
                let mut vessels = Vec::new();
                let airway = id.contains("airway");
                let mut nearby:Vec<_>=drawn_list.iter().filter(|(k,_)|k.0 as usize==si).collect();
                nearby.sort_by(|a,b|a.1.total_cmp(&b.1));
                for (key, _) in nearby.into_iter().take(16) {
                    let Some(tile)=self.tiles.get(key) else {continue};
                    if r.tier.active(){
                        let off=std::array::from_fn(|i|((tile.corner[i]-self.last_focus[i])*1e6) as f32);
                        landmarks.local.gather(r.tier,off,&tile.links,&tile.anchors);
                    }
                    for part in &tile.parts {
                        let t = part.template.as_deref().unwrap_or("");
                        let k = part.kind_id.as_str();
                        let vascular = k.contains("capillar") || k.contains("sinusoid") || k.contains("endothel");
                        if r.tier.active() && matches!(k,"erythroblast"|"myelocyte"|"adipocyte"|"lymphocyte"|"osteocyte"|"bone_lining_cell"|"osteoclast"){
                            for pick in part.pick.chunks_exact(4) {
                                let rel=std::array::from_fn(|i|((tile.corner[i]+pick[i] as f64-self.last_focus[i])*1e6)as f32);
                                if rel.iter().all(|x|x.abs()<125.) {landmarks.local.push(k,rel);}
                            }
                        }
                        if k.contains("erythro") || k.contains("nucleus") {continue}
                        if !vascular && airway && t!="cilia_tuft" {continue}
                        if !vascular && id=="tissue.lung.l4" && !(k.contains("pneumocyte")||k.contains("alveolar")) {continue}
                        let dst = if vascular {&mut vessels} else {&mut sites};
                        for pick in part.pick.chunks_exact(4) {
                            let rel:[f32;3] = std::array::from_fn(|i|((tile.corner[i] + pick[i] as f64 - self.last_focus[i])*1e6) as f32);
                            let dist=rel[0]*rel[0]+rel[1]*rel[1]+rel[2]*rel[2];
                            if dist<if id.contains(".l3"){1e6}else{40000.} {
                                landmarks.push(k,t,rel);
                                if k=="capillary" && r.neovasc+r.dropout>0. {
                                    let point=std::array::from_fn(|i|tile.corner[i]+pick[i] as f64);
                                    if let Some(section)=slot.retina.as_ref().and_then(|eye|eye.section(point)) {
                                        landmarks.retinal(rel,&section);
                                    }
                                }
                                dst.push((dist,rel));
                            }
                        }
                    }
                }
                if sites.is_empty() && (airway || id=="tissue.lung.l4") {continue}
                if sites.is_empty() && vessels.is_empty() {continue}
                if (r.plaque > 0. || r.tier.clot()) && slot.inside_is_sd {
                    if let (Some(p),Some(sd)) = (landmarks.lumen_anchor(),slot.inside_field.as_ref()) {
                        let q:[f64;3]=std::array::from_fn(|i|self.last_focus[i]+p[i] as f64*1e-6);
                        // Signed distance becomes more negative toward the lumen.
                        let g:[f64;3]=std::array::from_fn(|i|{
                            let mut a=q; let mut b=q;
                            a[i]-=20e-6; b[i]+=20e-6;
                            sd.sample1(a)-sd.sample1(b)
                        });
                        let length=g.iter().map(|x|x*x).sum::<f64>().sqrt();
                        if length.is_finite() && length>1e-6 {
                            landmarks.lumen=Some(g.map(|x|(x/length)as f32));
                        }
                    }
                }
                sites.sort_unstable_by(|a,b|a.0.total_cmp(&b.0));
                let blood=vessels.iter().min_by(|a,b|a.0.total_cmp(&b.0)).map(|a|a.1);
                let local:Vec<_>=sites.into_iter().take(64).map(|v|v.1).collect();
                let axis=slot_axis[si].map_or([1.,0.,0.],|v|v.0.0);
                let mut layer = crate::tissue_remodel::Layer::new(&self.device, &self.queue, r, id, self.last_focus, axis, &local, blood, &landmarks);
                layer.provisional = !complete;
                self.remodel.layers.insert(si, layer);
            }
        }
        // One material-space event. Preserve its clock while profile weights
        // change, and retire on owner eviction, subject or route withdrawal.
        let mut live=None;
        if self.flow.has_cell_routes() || self.remodel.profile.count()>0 {
            for (si,slot) in self.slots.iter().enumerate() {
                if !slot.inside_now || slot.weight<0.75 {continue}
                let id=&self.specs[slot.spec].id;
                let r=self.remodel.profile.get(id).unwrap_or_default();
                let retained=self.traffic.event.as_ref()
                    .filter(|e|self.traffic.slot==Some(si)&&e.name==*id)
                    .and_then(|e|e.retained(r));
                if let Some(drive)=r.drive(id,&self.flow.plan).filter(|d|d.flux>=0.01).or(retained) {
                    live=Some((si,id,drive));break
                }
            }
        }
        if let Some((si,id,drive))=live{
            let eye=(cam_pos-focus).norm().arr().map(|x|x as f32);
            let valid=self.traffic.slot==Some(si) && self.traffic.event.as_ref().is_some_and(|ev|
                ev.name==*id && ev.drive.ctc==drive.ctc && ev.owners.iter().all(|owner|self.tiles.get(&(si as u32,*owner)).is_some()) &&
                (0..3).all(|i|(self.last_focus[i]-ev.origin[i]).abs()<w*0.48));
            if !valid && drive.flux==0. {
                self.traffic=Default::default();
            }else if !valid && (self.traffic.event.is_some() || self.frame_no%12==0 || self.traffic.slot!=Some(si)){
                let mut links=Vec::new();
                let mut nearby:Vec<_>=drawn_list.iter().filter(|(k,_)|k.0 as usize==si).collect();
                nearby.sort_by(|a,b|a.1.total_cmp(&b.1).then(a.0.cmp(&b.0)));
                for (key,_) in nearby.into_iter().take(16){
                    let Some(tile)=self.tiles.get(key)else{continue};
                    let offset:[f32;3]=std::array::from_fn(|k|((tile.corner[k]-self.last_focus[k])*1e6)as f32);
                    for (ix,&l) in tile.links.iter().enumerate(){
                        let mut x=l;
                        for k in 0..3{x.a[k]+=offset[k];x.b[k]+=offset[k];}
                        if (0..3).all(|k|x.a[k].abs().min(x.b[k].abs())<145.){links.push((key.1,ix,x))}
                    }
                }
                self.traffic.event=crate::tissue_remodel::Event::select(id,drive,self.last_focus,eye,&links)
                    .filter(|ev|(0..3).all(|i|(self.last_focus[i]-ev.origin[i]).abs()<w*0.48));
                self.traffic.slot=Some(si);
                self.traffic.note="no supported directed lumen";
            }
            let scale=self.active_flow_scale();
            if let Some(e)=&mut self.traffic.event{
                let delta=dt.clamp(0.,0.25)*self.flow.speed as f64*Self::RBC_L4_SLOW;
                e.advance(drive,delta*scale);
                if drive.ctc {
                    if let Some(layer)=self.remodel.layers.get_mut(&si){layer.center=e.margin(layer.radius);}
                }
                self.traffic.upload(&self.device,&self.queue);
            }
        }else if self.traffic.slot.is_some(){self.traffic=Default::default();}
        // Same filled-skull overlap as the circulating-cell inspection.
        // Require a ready cortical capillary before suppressing its shell.
        let cortical_clot = self.remodel.layers.iter().any(|(&si,l)|
            l.name == "tissue.cortex.l4" && l.response.tier.clot() && l.section.is_some()
            && self.slots[si].inside_now && self.slots[si].weight >= 0.999
            && drawn_list.iter().any(|(key,_)|key.0 as usize == si));
        for (key, _) in &drawn_list {
            let Some(tile) = self.tiles.get(key) else { continue };
            // a tile with nothing in it (the focus is on the organ surface, above the layer the recipe puts cells in) is not
            // "drawn": the stats then say nothing is shown, and the wheel zoom slides the focus into the tissue
            if tile.instances == 0 {
                self.stats.empty_tiles += 1;
                continue;
            }
            if inst_total + tile.instances > MAX_INSTANCES {
                dropped += 1;
                continue;
            }
            let si = key.0 as usize;
            let s = &self.slots[si];
            let spec = &self.specs[s.spec];
            if cortical_clot && spec.id=="tissue.bone.l4" && sub.ana.nodes[s.node].id=="skull" {
                continue;
            }
            // A filled skull field also classifies the intracranial volume
            // as "bone". Do not draw a second bone metastasis or its
            // enclosing shell inside an inspected cortex or marrow bed.
            if let (Some(owner),Some(e))=(self.traffic.slot,&self.traffic.event) {
                if owner!=si && e.drive.ctc && self.slots[owner].inside_now &&
                    self.slots[owner].weight>=0.999 {
                    let host=&sub.ana.nodes[self.slots[owner].node].id;
                    let other=&sub.ana.nodes[s.node].id;
                    if (e.name=="tissue.cortex.l4" && spec.id=="tissue.bone.l4" && other=="skull") ||
                        (e.name=="tissue.bone_spongy.l4" && spec.id=="tissue.bone_shell.l4" &&
                        host.replace("_spongy_bone","_compact_bone")==*other) {
                        continue;
                    }
                }
            }
            let fade = (((now - tile.born) / FADE_IN_S).clamp(0.0, 1.0)) as f32;
            let alpha = s.weight * fade;
            if alpha < 0.01 {
                self.stats.fading_tiles += 1;
                continue;
            }
            inst_total += tile.instances;
            self.stats.spec_inst[s.spec] += tile.instances;
            slot_drawn[si] += 1;
            slot_max_alpha[si] = slot_max_alpha[si].max(alpha);
            let off = [((tile.corner[0] - focus.x) / d) as f32, ((tile.corner[1] - focus.y) / d) as f32, ((tile.corner[2] - focus.z) / d) as f32, (1.0 / d) as f32];
            self.drawn.push((*key, alpha));
            for (pi, p) in tile.parts.iter().enumerate() {
                if p.kind_id == crate::tissue_finish::FLORA {
                    if !self.microbiome || !(4..=5).contains(&body_core::scales::level_of_width(w)) {continue}
                    if let Some((profile,niche)) = self.profile.as_ref().and_then(|profile|body_core::flora_profile::niche(&spec.id).map(|n|(profile,n))) {
                        let sample=self.flora_tiles.entry((*key,pi)).or_insert_with(||crate::impact_flora::Sample::new(&self.device,profile,niche,key.1,&p.pick));
                        for (n,c) in self.guild_counts.iter_mut().zip(sample.counts){ *n+=c; }
                        self.commensals += (sample.picks.len()/4) as u32;
                        if sample.buffers.is_none(){continue;}
                    } else {
                        self.commensals += (p.pick.len()/4) as u32;
                    }
                }
                let tname = p.template.as_deref().unwrap_or("");
                // L3 and finer: the tissue in front of the focal plane is cut away, so the cells, capillaries and red cells at the focus
                // are not hidden by the layers of cells between them and the camera. The dense organs (kidney, liver) fill the whole
                // organ with tubules / lobules, and uncut heart L3 laminae filled the screen with one flat sheet (98 % one colour).
                // A coarser level is also cut while a finer one on the same structure is showing (no slab in front of the cells).
                let cut_front = spec.level >= 3 || slot_finer_active[si];
                let uncut = spec.interior.as_ref().map(|int| int.uncut_kinds.iter().any(|k| k == &p.kind_id)).unwrap_or(false) || p.kind_id == "glomerular_erythrocyte";
                let cut_z = if !cut_front { -10.0f32 } else if uncut && !(self.section_glomeruli && spec.id == body_core::gen::kidney_tissue::L4_ID) { -0.65f32 } else { 0.0f32 };
                let wall_draw = p.wall.as_ref()
                    .filter(|_| self.moving.is_none() && cut_z == 0.)
                    .map(|a| a.update(&self.queue, cam, aspect, off));
                if wall_draw == Some((0,0)) { continue; }
                let forced = if spec.surface { skin_class(&p.label) } else { None };
                let dflt = if let Some(c) = forced { -c } else { match p.prim {
                    Pk::Tube if spec.id.starts_with("heart.l3.") => 2.0f32,
                    Pk::Tube => 3.0f32,
                    Pk::Sheet => 8.0,
                    // heart muscle: forced over the generator's column / lamina parity class (two colours read as stacked boards);
                    // the shader draws the cells' own shades, cross-striation and borders
                    _ if tname.starts_with("cardiomyocyte") => -56.0,
                    _ if tname == "lamina_slab" => -57.0,
                    _ if tname.starts_with("rbc") || tname.contains("erythro") => 9.0,
                    _ => {
                        let h = p.template.as_deref().unwrap_or("").bytes().fold(7u32, |a, c| a.wrapping_mul(31).wrapping_add(c as u32));
                        [1.0, 2.0, 5.0, 6.0, 7.0, 4.0][(h % 6) as usize]
                    }
                } };
                let slot_i = (self.uni_data.len() / UNI_STRIDE as usize) as u32;
                let mut u = [0u8; UNI_STRIDE as usize];
                // only where the tissue in front of the focal plane is cut away: squeezing about the focus would otherwise pull
                // tissue from behind the camera into view
                let defo = match slot_axis[si].filter(|_| cut_front) {
                    Some(((ax, hz, peak), _)) => {
                        let e = if hz <= 0.0 {
                            // the heartbeat (heart_strain peaks at FIBRE_SHORTENING_PEAK; a batch may ask for another peak)
                            if peak > 0.0 { self.heart_strain * peak / crate::heart::FIBRE_SHORTENING_PEAK } else { self.heart_strain }
                        } else {
                            // a peristaltic contraction passing: smooth rise and fall over the first third of each cycle
                            let ph = (now * hz as f64).fract() as f32;
                            if ph < 0.35 { peak * (std::f32::consts::PI * ph / 0.35).sin().powi(2) } else { 0.0 }
                        };
                        [ax[0], ax[1], ax[2], e.clamp(0.0, 0.5)]
                    }
                    None => [0.0; 4],
                };
                let is_rbc_kind = p.kind_id == "erythrocyte" || p.kind_id == "glomerular_erythrocyte";
                // The cortical solver has no medullary domain. A tube's
                // legacy display coordinate cannot establish an exposure.
                let unresolved = spec.id == "kidney.l4.glomerulus_and_tubule_wall" &&
                    (matches!(p.kind_id.as_str(), "thin_descending_limb_cell" | "thick_ascending_limb_cell"
                     | "collecting_duct_principal_cell" | "descending_vasa_recta_endothelial_cell"
                     | "ascending_vasa_recta_endothelial_cell")
                     || (self.drug_on && !p.drug_xi)
                     || (self.oxygen_on && !p.has_o2));
                let drug_u: [f32; 4] = if !unresolved && self.drug_on && (p.drug_xi || is_rbc_kind) {
                    if spec.id == "tissue.liver.l4" || spec.id == "tissue.liver.l3" {
                        let ev = drug_ev_liv.unwrap();
                        let c_ref = ev.c_ref_mg_l as f32;
                        if p.kind_id == "hepatocyte" {
                            [ev.cell_scale_mg_l as f32, ev.lambda_cell as f32, c_ref, 2.0]
                        } else {
                            [ev.c_p_in_mg_l as f32, ev.lambda_cap as f32, c_ref, 1.0]
                        }
                    } else if spec.id == "kidney.l4.glomerulus_and_tubule_wall" {
                        let ev = drug_ev_kid.unwrap();
                        let c_ref = ev.c_ref_mg_l as f32;
                        if tname == "brush_border" {
                            // Apical proximal luminal filtrate (concentrated GFR filtrate for Iohexol, secreted Metformin)
                            [ev.lumen_scale_mg_l as f32, ev.lambda_cell as f32, c_ref, 3.0]
                        } else if p.kind_id == "proximal_tubule_epithelial_cell" {
                            // OCT2/MATE1 uptake strictly in proximal convoluted tubule cells
                            [ev.cell_scale_mg_l as f32, ev.lambda_cell as f32, c_ref, 2.0]
                        } else if p.kind_id == "distal_convoluted_tubule_cell" {
                            // Passive cortical distal compartment.
                            [ev.distal_scale_mg_l as f32, 0.0, c_ref, 2.0]
                        } else if p.kind_id == "glomerular_erythrocyte" {
                            // Arterial glomerular plasma concentration (matches glomerular_endothelial_cell & arteriole)
                            [ev.c_p_in_mg_l as f32, 0.0, c_ref, 1.0]
                        } else {
                            [ev.c_p_in_mg_l as f32, ev.lambda_cap as f32, c_ref, 1.0]
                        }
                    } else {
                        [0.0; 4]
                    }
                } else {
                    [0.0; 4]
                };
                let o2_u: ([f32; 4], [f32; 4], [f32; 4]) = if !unresolved && self.oxygen_on && p.has_o2 {
                    if let Some(org) = OxygenOrgan::from_generator_id(&spec.id) {
                        let ev = self.eval_o2_now(org, drug_male);
                        (
                            ev.blood_knots_mmhg,
                            [ev.dp_wall_mmhg, ev.k_krogh_mmhg, ev.p_max_mmhg, ev.rc_over_rk],
                            [ev.mb_p_fac_mmhg, MB_P50 as f32, 0.0, 0.0],
                        )
                    } else {
                        ([0.0; 4], [0.0; 4], [0.0; 4])
                    }
                } else {
                    ([0.0; 4], [0.0; 4], [0.0; 4])
                };
                // gene expression: x on, y colour level 0..1, z 1 = the atlas resolves this kind (else grey)
                let expr_u: [f32; 4] = if unresolved && (self.oxygen_on || self.drug_on) {
                    [1.,0.,0.,0.] // shared neutral grey, before oxygen and drug shading
                } else if self.expr_on {
                    let fam = spec_family(&spec.id);
                    let lv = self.expr_kinds.get(&format!("{fam}|{}", p.kind_id)).or_else(|| self.expr_kinds.get(&p.kind_id)).copied().unwrap_or(-1.0);
                    if lv >= 0.0 { [1.0, lv.min(1.0), 1.0, 0.0] } else { [1.0, 0.0, 0.0, 0.0] }
                } else {
                    [0.0; 4]
                };
                let vals: [f32; 32] = [
                    off[0], off[1], off[2], off[3],
                    alpha, dflt, 1.0, cut_z,
                    defo[0], defo[1], defo[2], defo[3],
                    drug_u[0], drug_u[1], drug_u[2], drug_u[3],
                    o2_u.0[0], o2_u.0[1], o2_u.0[2], o2_u.0[3],
                    o2_u.1[0], o2_u.1[1], o2_u.1[2], o2_u.1[3],
                    o2_u.2[0], o2_u.2[1], o2_u.2[2], o2_u.2[3],
                    expr_u[0], expr_u[1], expr_u[2], expr_u[3],
                ];
                u[..128].copy_from_slice(bytemuck::cast_slice(&vals));
                // Only normalized sphere/disc batches in these dense sections
                // support the conservative swept-slice rejection in vs_mesh.
                if matches!(spec.id.as_str(), "tissue.liver.l4" | "tissue.lymphoid.l4")
                    && matches!(tname, "ball" | "rbc") && self.moving.is_none() {
                    u[160..164].copy_from_slice(&(-1.0_f32).to_le_bytes());
                }
                if self.remodel.profile.count()>0 {
                    if let Some(layer)=self.remodel.layers.get(&si) {
                        let field=layer.uniforms(self.last_focus,d);
                        let r=layer.response;
                        let alveolar=spec.id.starts_with("tissue.lung.") && (p.kind_id.contains("pneumocyte") ||
                            p.kind_id.contains("alveol") || p.kind_id.contains("capillary") ||
                            matches!(p.kind_id.as_str(),"erythrocyte" | "leukocyte" | "platelet"));
                        let mask=[r.scar, if tname=="cilia_tuft" {r.cilia_loss} else {0.},
                            if alveolar {r.damage} else {0.},r.clearance()];
                        u[128..144].copy_from_slice(bytemuck::cast_slice(&field));
                        u[144..160].copy_from_slice(bytemuck::cast_slice(&mask));
                        // Preserve original picks and reagent channels. Only the
                        // appropriate L4 material sees each response field.
                        let kind=p.kind_id.as_str();
                        let mut path=[0_f32;4];
                        if matches!(kind,"pyramidal_neuron"|"betz_like_pyramidal_neuron"|"cortical_interneuron"|"spiny_stellate_neuron"|"dendrite"|"axon"){
                            path[0]=r.atrophy;
                        }
                        if matches!(kind,"myelinated_axon"|"axon"){path[1]=r.myelin;}
                        if matches!(kind,"hepatocyte"|"nucleus") {
                            if let Some((c,a))=layer.vein {
                                path[2]=r.z3;
                                u[192..204].copy_from_slice(bytemuck::cast_slice(&c));
                                u[208..220].copy_from_slice(bytemuck::cast_slice(&a));
                            }
                        }
                        if r.plaque>0. && matches!(kind,"endothelial_cell"|"nucleus") {
                            if let Some((p,n))=layer.intima {
                                u[192..204].copy_from_slice(bytemuck::cast_slice(&p));
                                u[204..208].copy_from_slice(&r.plaque.to_le_bytes());
                                u[208..220].copy_from_slice(bytemuck::cast_slice(&n));
                                u[220..224].copy_from_slice(&r.instability.to_le_bytes());
                            }
                        }
                        path[3] = match kind {
                            "myelocyte" | "myelocyte_nucleus" | "neutrophil" | "neutrophil_nucleus" => r.marrow,
                            "adipocyte" => -r.marrow,
                            "erythroblast" | "erythroblast_nucleus" => 0.72*r.tier.pallor,
                            _ => 0.,
                        };
                        u[176..192].copy_from_slice(bytemuck::cast_slice(&path));
                        if r.sclerosis > 0. {
                            let mut renal=[0_f32;4];
                            match p.kind_id.as_str() {
                                "glomerular_endothelial_cell" => renal[0]=r.sclerosis,
                                "podocyte" => renal[1]=r.sclerosis,
                                "glomerular_erythrocyte" => renal[2]=r.sclerosis,
                                _ => {}
                            }
                            u[160..176].copy_from_slice(bytemuck::cast_slice(&renal));
                        }
                        if r.tier.active(){
                            r.tier.host(&mut u,kind,tname,layer.section,field,d,self.traffic.slot==Some(si)&&self.traffic.event.is_some());
                        }
                        if spec.id=="skin.l4.epidermis_cells" && (kind.contains("keratinocyte") || kind.contains("nucleus") || kind.contains("corneocyte")) {
                            u[208..224].copy_from_slice(bytemuck::cast_slice(&r.aperture()));
                        }
                    }
                }
                if self.traffic.slot==Some(si){
                    if let Some(e)=&self.traffic.event{
                        let mode=if crate::tissue_remodel::wall(&p.kind_id){1.}
                            else if crate::tissue_remodel::blood(&p.kind_id){2.}else{3.};
                        u[224..256].copy_from_slice(bytemuck::cast_slice(&e.mask(self.last_focus,d,mode)));
                    }
                }
                self.uni_data.extend_from_slice(&u);
                let kind = match p.prim {
                    Pk::Mesh => 0,
                    Pk::Tube if matches!(forced, Some(c) if c == 16.0 || c == 17.0) => 3,
                    Pk::Tube | Pk::Sheet => 1,
                    Pk::Spheres => 2,
                };
                // mesh template level by the size of the part's instances on screen at the tile's nearest point (not nearer
                // than the focal plane where the tissue in front of it is cut away)
                let lod = if p.prim == Pk::Mesh && p.inst_r > 0.0 {
                    let near = [
                        cam_pos.x.clamp(tile.corner[0], tile.corner[0] + tile.edge),
                        cam_pos.y.clamp(tile.corner[1], tile.corner[1] + tile.edge),
                        cam_pos.z.clamp(tile.corner[2], tile.corner[2] + tile.edge),
                    ];
                    let dist = ((near[0] - cam_pos.x).powi(2) + (near[1] - cam_pos.y).powi(2) + (near[2] - cam_pos.z).powi(2)).sqrt();
                    let dist = if cut_front { dist.max(d) } else { dist.max(1e-3 * d) };
                    let r_px = p.inst_r / (px_focus * dist / d);
                    let n_l = p.template.as_ref().and_then(|n| s.templates.get(n)).map(|t| t.lods.len()).unwrap_or(0);
                    (if r_px > TMPL_LOD_PX[1] { 2 } else if r_px > TMPL_LOD_PX[0] { 1 } else { 0 }).min(n_l) as u8
                } else {
                    0
                };
                if p.prim == Pk::Mesh {
                    if let Some(t) = p.template.as_ref().and_then(|n| s.templates.get(n)) {
                        let n_idx = if lod == 0 { t.n_idx } else { t.lods.get(lod as usize - 1).map(|l| l.2).unwrap_or(t.n_idx) };
                        tmpl_tris += (n_idx / 3) as u64 * wall_draw.map_or(p.count, |(_,n)| n) as u64;
                        lod_draws[lod as usize] += 1;
                    }
                }
                let opaque_media = wall_draw.is_some() && alpha == 1. && defo[3] == 0.
                    && !self.oxygen_on && !self.drug_on && !self.expr_on;
                kinds[kind as usize].push(DrawItem { kind, key: *key, part: pi, uni: slot_i, lod, wall_draw, opaque_media });
            }
        }
        for (s, n) in self.slots.iter_mut().zip(slot_drawn) {
            s.drawn_tiles = n;
        }
        if let Some((goal, deadline)) = self.liver_preview {
            // An overview may overlap another organ. Once in the liver
            // require its own layer, otherwise release on the actual L4.
            let near = (cam.focus - goal).len() < 0.006;
            let hepatic = self.slots.iter().any(|s| s.inside_now
                && self.specs[s.spec].id == "tissue.liver.l4");
            let arrived = near && w < 0.004 && self.slots.iter().enumerate().any(|(i,s)| {
                let id = self.specs[s.spec].id.as_str();
                s.inside_now && s.drawn_tiles > 0 && slot_max_alpha[i] >= 0.85
                    && if hepatic { id == "tissue.liver.l4" } else { id.ends_with(".l4") }
            });
            if arrived || now_ms() >= deadline {
                self.liver_preview = None;
            }
        }
        if let Some((spec, node, deadline, origin)) = self.section_jump {
            let lv = self.specs[spec].id == "heart.l3.myocardial_architecture";
            // A neighbouring slot can already be ready at this point. Check
            // the actual destination, including its tile alpha and laterality.
            let visible = self.slots.iter().enumerate().any(|(i, s)| {
                s.spec == spec && s.node == node && s.st == St::Ready && s.inside_now
                    && s.drawn_tiles > 0 && slot_max_alpha[i] >= 0.85
                    // On an opaque wall the atlas finishes fading one or
                    // more ticks after the first bundle arrives.
                    && (!lv || s.weight < 0.995 || body.stats.drawn_nodes == 0)
            });
            // The LV overview can register a different point several mm
            // from the initial search hit on the next tick. Accept that
            // immediate refinement only, then cancel on user navigation.
            let registering = lv && now_ms() - (deadline - SECTION_TIMEOUT_MS) < 100.;
            let departed = !registering && origin.is_some_and(|p| p.iter().zip(self.last_focus)
                .any(|(a, b)| (a - b).abs() > 0.0005));
            let limit = if lv { 0.012 } else { 0.004 };
            self.section_jump = if visible || now_ms() >= deadline || w > limit || departed
            {
                None
            } else {
                Some((spec, node, deadline, Some(self.last_focus)))
            };
        }
        self.tmpl_tris = tmpl_tris;
        self.tmpl_lod_draws = lod_draws;
        self.stats.dropped_far += dropped;
        self.stats.budget_skipped_tiles = dropped;
        // Independent uniforms with no hover, expression, drug or oxygen tags.
        // Never reuse a baseline pick index for an illustrative cell.
        if self.remodel.profile.count()>0 {
            for (&si,layer) in &self.remodel.layers {
                if self.slots[si].drawn_tiles == 0 {continue}
                let uni=(self.uni_data.len()/UNI_STRIDE as usize) as u32;
                self.remodel.visible.push((si,uni));
                if layer.buffers.is_none(){continue}
                let mut u=[0.;64];
                let center=layer.uniforms(self.last_focus,d);
                u[..3].copy_from_slice(&center[..3]);
                u[3]=(1./d) as f32;
                u[4]=slot_max_alpha[si];u[5]=1.;u[6]=1.;
                // The tuft and its mucus share the same luminal cut depth.
                if layer.name.contains("airway") || layer.response.tier.clot() || layer.response.tier.pits>0. ||
                    (layer.response.sclerosis>0. && !self.section_glomeruli) {
                    u[7] = -0.65;
                }
                if let Some(((axis,hz,_),_))=slot_axis[si] {
                    if hz<=0.0 {
                        u[8..11].copy_from_slice(&axis);
                        u[11]=self.heart_strain*(1.-layer.response.scar);
                    }
                }
                if self.traffic.slot==Some(si){
                    if let Some(e)=&self.traffic.event{u[56..64].copy_from_slice(&e.mask(self.last_focus,d,3.));}
                }
                self.uni_data.extend_from_slice(bytemuck::cast_slice(&u));
            }
        }
        if let (Some(si),Some(e))=(self.traffic.slot,&self.traffic.event){
            if self.slots[si].drawn_tiles>0 && e.owners.iter().all(|owner|self.drawn.iter().any(|(k,_)|*k==(si as u32,*owner))){
                let mut u=[0f32;64];
                for i in 0..3{u[i]=((e.origin[i]-self.last_focus[i])/d)as f32;}
                u[3]=(1./d)as f32;u[4]=slot_max_alpha[si];u[5]=1.;u[6]=1.;u[7]=-0.65;
                if let Some(((axis,hz,peak),_))=slot_axis[si]{
                    if hz<=0.{
                        u[8..11].copy_from_slice(&axis);
                        u[11]=if peak>0.{self.heart_strain*peak/crate::heart::FIBRE_SHORTENING_PEAK}else{self.heart_strain};
                        if let Some(layer)=self.remodel.layers.get(&si){
                            u[32..36].copy_from_slice(&layer.uniforms(self.last_focus,d));
                            u[36]=layer.response.scar;
                        }
                    }
                }
                self.traffic.uni=Some((self.uni_data.len()/UNI_STRIDE as usize)as u32);
                self.uni_data.extend_from_slice(bytemuck::cast_slice(&u));
            }
        }
        let n_draws = self.uni_data.len() / UNI_STRIDE as usize;
        if n_draws > self.uni_cap {
            self.uni_cap = n_draws.next_power_of_two();
            let layout = self.pipes.as_ref().map(|p| p.draw_bgl.clone());
            let (b, bg, depths) = Self::make_uni(&self.device, layout.as_ref(), self.uni_cap);
            self.depth_hits = depths;
            self.uni_buf = b;
            self.uni_bg = bg;
        }
        for k in kinds {
            self.draws.extend(k);
        }
        self.stats.draws = n_draws;
        self.stats.drawn_tiles = self.drawn.len();
        self.stats.instances = inst_total;
        self.stats.weight = self.slots.iter().filter(|s| !s.surface || s.drawn_tiles > 0 || skin_focus).map(|s| s.weight).fold(0.0, f32::max);
        // --- the readout line: pick the winning drawn slot with the exact same priority and tie-breaker as trail()
        let mut readout_slot: Option<usize> = None;
        for (si, s) in self.slots.iter().enumerate() {
            if s.st != St::Ready || s.drawn_tiles == 0 || slot_max_alpha[si] <= 0.3 {
                continue;
            }
            let rk = Self::slot_rank(s.surface, true, true, self.specs[s.spec].level, s.weight);
            let better = match readout_slot {
                None => true,
                Some(bi) => {
                    let b = &self.slots[bi];
                    let brk = Self::slot_rank(b.surface, true, true, self.specs[b.spec].level, b.weight);
                    rk > brk || (rk == brk && s.drawn_tiles > b.drawn_tiles)
                }
            };
            if better {
                readout_slot = Some(si);
            }
        }
        // At a small lumen's centre, the opposite wall can still be
        // visible. Report the focus location even when wall tiles draw.
        let channel_label = self.trail_slot().and_then(|s| {
            let spec = &self.specs[s.spec];
            if spec.id == "tissue.aqueous_humor.l3" {
                return Some(format!("{} · cell-free fluid · illustrative", spec_label(spec)));
            }
            if !small_channel(spec) && !vessel_wall(spec) { return None; }
            if !Self::lumen_readout_active(spec.level,w,spec.w_hide_m,s.inside_now,s.weight,false) {return None;}
            let gap = Self::in_lumen(s, spec.interior.as_ref()?, focus)?;
            if let Some((name, _)) = duct_fluid(spec) {
                return Some(format!("{} · {} · cell-free lumen · illustrative · {:.0} µm from wall", spec_label(spec), name, gap * 1e6));
            }
            Some(format!("{} · lumen · {:.0} µm from the wall", spec_label(spec), gap * 1e6))
        });
        self.readout = if channel_label.is_some() {
            self.generic_focus = false;
            channel_label
        } else if let Some(rsi) = readout_slot {
            let s = &self.slots[rsi];
            let spec = &self.specs[s.spec];
            let base = spec_label(spec);
            let generic = spec.surface && body.region_at(focus).map(|r| r.1).unwrap_or(false);
            self.generic_focus = generic;
            let label = match site_name(Self::site_at(s, focus)) {
                Some(n) if spec.surface && generic => format!("{base} \u{b7} {n} skin \u{b7} generic head, not the donor's"),
                Some(n) if spec.surface => format!("{base} \u{b7} {n} skin"),
                _ => base,
            };
            // The atlas location and microscopic arrangements in these
            // families are reconstructions, even when an organ mass is cited.
            let from_rules = spec.surface || matches!(spec_family(&spec.id),
                "tissue.pituitary" | "tissue.parathyroid" | "tissue.adrenal" |
                "tissue.spleen" | "tissue.rectum" | "tissue.sclera");
            let mut worst_tier: Option<Tier> = None;
            let mut species: Option<String> = None;
            let mut thin: Option<(f64, f64, String)> = None;
            let mut warning=None;
            for (key, alpha) in &self.drawn {
                if key.0 as usize != rsi || *alpha <= 0.3 {
                    continue;
                }
                let Some(tile) = self.tiles.get(key) else { continue };
                warning=warning.or(tile.warning.as_deref());
                for p in &tile.parts {
                    if p.kind_id == crate::tissue_finish::FLORA {continue}
                    if worst_tier.map(|t| tier_rank(p.tier) > tier_rank(t)).unwrap_or(true) {
                        worst_tier = Some(p.tier);
                    }
                    if p.species != "human" && species.is_none() {
                        species = Some(p.species.clone());
                    }
                    if let Some((f, n)) = p.thin {
                        if thin.as_ref().map(|t| f < t.0).unwrap_or(true) {
                            thin = Some((f, n, p.label.clone()));
                        }
                    }
                }
            }
            let mut line = format!("{label} \u{b7} generated from {} \u{b7} {}", if from_rules { "rules" } else { "measured rules" }, worst_tier.map(|t| t.name()).unwrap_or("illustrative"));
            if let Some(sp) = species {
                line.push_str(&format!(" ({sp} data)"));
            }
            if let Some((f, n, what)) = thin {
                line.push_str(&format!(" \u{b7} thinned: {:.0} % of {} {} shown", f * 100.0, fmt_count(n), what.to_lowercase()));
            }
            if let Some(message)=warning {line.push_str(" · ");line.push_str(message);}
            Some(line)
        } else {
            self.generic_focus = false;
            // nothing drawn because the focus is in the hollow of a hollow organ: say so instead of an empty screen
            self.slots.iter().filter(|s| s.st == St::Ready && !s.surface).find_map(|s| {
                let spec = &self.specs[s.spec];
                if !Self::lumen_readout_active(spec.level,w,spec.w_hide_m,s.inside_now,s.weight,s.lv.is_some())
                    || (prefer_inside && !preferred(s.node)) { return None; }
                let gap = Self::in_lumen(s, spec.interior.as_ref()?, focus)?;
                if s.lv.is_some() {
                    let prefix = if gap>=0.003999 { "at least " } else { "about " };
                    return Some(format!("Left ventricle · lumen · {prefix}{:.1} mm from myocardium · model estimate",gap*1e3));
                }
                Some(format!("{} \u{b7} you are in the hollow inside it (lumen), {:.1} mm from the wall \u{b7} the cells are in the wall", spec_label(spec), gap * 1e3))
            })
        };

        // Wall tiles can remain visible on the other side of the CSF.
        // The readout describes the focus, not the nearest drawn cell.
        if let Some((_, gap)) = self.csf_lumen(focus, Some(w)) {
            let plexus = gap < 0.00016 && self.drawn.iter().any(|(key, alpha)|
                *alpha > 0.3 && self.tiles.get(key).is_some_and(|tile| tile.parts.iter().any(|part|
                    matches!(part.kind_id.as_str(), "choroid_plexus_villus" | "choroid_plexus_epithelial_cell"))));
            let cue = if plexus { "Choroid plexus at the CSF lumen" } else { "Clear cerebrospinal fluid (CSF) · lumen" };
            self.readout = Some(format!("{cue} · {:.2} mm from the wall · illustrative", gap * 1e3));
        }

        // --- smooth thin-layer camera slowdown (0 = full speed 1.0x, 1 = minimum speed floor)
        let peak = self.thin_layer_peak(body, cam, aspect, flight_target);
        let k_spd = 1.0 - (-dt / LAYER_SPEED_TAU_S).exp();
        let tgt_free = thin_layer_speed_factor(peak, LAYER_MIN_SPEED_FREE);
        let tgt_flight = thin_layer_speed_factor(peak, LAYER_MIN_SPEED_FLIGHT);
        self.zoom_speed_free += (tgt_free - self.zoom_speed_free) * k_spd;
        self.zoom_speed_flight += (tgt_flight - self.zoom_speed_flight) * k_spd;
    }

    /// Smoothed zoom-step multiplier in `[LAYER_MIN_SPEED_FREE, 1.0]` for wheel/pinch zoom-in.
    pub fn zoom_speed_free(&self) -> f64 {
        self.zoom_speed_free
    }

    /// Smoothed flight advance rate in `[LAYER_MIN_SPEED_FLIGHT, 1.0]` for inward guided flights.
    pub fn zoom_speed_flight(&self) -> f64 {
        self.zoom_speed_flight
    }

    /// Peak thin-layer slowdown weight (0..1) at the current view `(focus, eye, w)`.
    /// Slows smoothly only when a thin anatomical layer (epidermis/dermis, gut/vessel wall layers, organ capsules,
    /// endocardium/epicardium, thin shells like retina) is near the focus or crossed by the camera eye at a readable
    /// size (~0.1x..1x screen width); thick uniform tissue stays 0 (full 1.0x speed).
    fn thin_layer_peak(&self, body: &Body, cam: &CameraState, aspect: f64, flight_target: Option<V3>) -> f64 {
        let w = cam.w();
        if !(w.is_finite() && w >= 1.5e-5 && w <= 0.045) {
            return 0.0;
        }
        let focus = cam.focus;
        let eye = self.rest_eye(cam, aspect);
        let mut peak = 0.0f64;
        let mut any_ready_organ = false;

        // 1. Ready non-surface organ slots (exact depth from signed_distance or wall_depth)
        for s in &self.slots {
            if s.st != St::Ready || s.surface {
                continue;
            }
            let Some(f) = s.inside_field.as_ref() else { continue };
            let spec = &self.specs[s.spec];
            if s.inside_is_sd {
                let sd_f = f.sample1([focus.x, focus.y, focus.z]);
                let sd_e = f.sample1([eye.x, eye.y, eye.z]);
                let f_near = sd_f.is_finite() && sd_f < 0.5 * w;
                let e_near = sd_e.is_finite() && sd_e < 0.25 * w;
                if !f_near && !e_near {
                    continue;
                }
                if sd_f.is_finite() && sd_f < 0.0 {
                    any_ready_organ = true;
                }
                let mut eval_at = |d: f64| {
                    for band in &spec.layer_bands {
                        peak = peak.max(layer_slowdown_weight(w, d, *band));
                    }
                    // Thin-shell organ detected automatically from its own signed_distance (e.g. retina: min_sd = -0.37 mm)
                    if s.min_sd < -1e-5 && -s.min_sd < 0.0022 {
                        let shell_t = (-s.min_sd * 0.75).clamp(6e-5, 2.0e-3);
                        let b = LayerBand { d_lo: 0.0, d_hi: -s.min_sd, thick_m: shell_t };
                        peak = peak.max(layer_slowdown_weight(w, d, b));
                    }
                };
                if f_near {
                    eval_at((-sd_f).max(0.0));
                }
                if e_near {
                    eval_at((-sd_e).max(0.0));
                }
            } else {
                // Normalized wall_depth (0 = epicardium .. 1 = endocardium across ~10 mm LV myocardium):
                // slow near the thin epicardium and endocardium; thick mid-myocardium stays 1.0x fast.
                let epi = LayerBand { d_lo: 0.0, d_hi: 3.0e-4, thick_m: 2.5e-4 };
                let endo = LayerBand { d_lo: 9.6e-3, d_hi: 1.0e-2, thick_m: 2.0e-4 };
                for pt in [focus, eye] {
                    let wd = f.sample1([pt.x, pt.y, pt.z]);
                    if wd.is_finite() {
                        any_ready_organ = true;
                        let d = wd.clamp(0.0, 1.0) * 0.010;
                        peak = peak.max(layer_slowdown_weight(w, d, epi));
                        peak = peak.max(layer_slowdown_weight(w, d, endo));
                    }
                }
            }
        }

        // 2. Skin surface layers (epidermis + dermis from the exact body-site table) when zooming on skin
        let on_skin = self.skin_anchor_active()
            || (flight_target.is_some() && body.skin_pinned())
            || (!any_ready_organ
                && self.slots.iter().any(|s| s.st == St::Ready && s.surface && s.inside_now && s.drawn_tiles > 0 && s.weight > 0.2));
        if on_skin {
            let mut site = body.focus_site as usize;
            if site == 0 {
                for s in &self.slots {
                    if s.st == St::Ready && s.surface {
                        let st = Self::site_at(s, focus);
                        if st > 0 {
                            site = st;
                            break;
                        }
                    }
                }
            }
            if site == 0 || site >= skin_tissue::SITES.len() {
                site = 9; // trunk_anterior fallback
            }
            let st = skin_tissue::SITES[site];
            let epi_m = ((st.epi_um + st.sc_um) * 1e-6).max(5.0e-5);
            let dermis_m = (st.dermis_um * 1e-6).max(5.0e-4);
            let epi = LayerBand { d_lo: 0.0, d_hi: epi_m, thick_m: epi_m };
            let derm = LayerBand { d_lo: epi_m, d_hi: epi_m + dermis_m, thick_m: dermis_m };
            peak = peak.max(layer_slowdown_weight(w, 0.5 * epi_m, epi));
            peak = peak.max(layer_slowdown_weight(w, epi_m, derm));
        }

        // 3. Guided-flight pre-load fallback: if the destination slot is still downloading its field over HTTP,
        // honour its declared thin layer bands / thin bbox so the flight does not flash past before the field lands.
        if !any_ready_organ {
            if let Some(ft) = flight_target {
                if let Some(cands) = &self.cands {
                    for s in &self.slots {
                        if s.st != St::Loading || s.surface {
                            continue;
                        }
                        let Some(c) = cands[s.spec].iter().find(|c| c.node == s.node) else { continue };
                        let inside_box = |p: V3| {
                            p.x >= c.lo.x - 0.002 && p.x <= c.hi.x + 0.002
                                && p.y >= c.lo.y - 0.002 && p.y <= c.hi.y + 0.002
                                && p.z >= c.lo.z - 0.002 && p.z <= c.hi.z + 0.002
                        };
                        if !inside_box(ft) && !inside_box(focus) {
                            continue;
                        }
                        let spec = &self.specs[s.spec];
                        for band in &spec.layer_bands {
                            // Only pre-load slow on multi-layer walls or bands thicker than a mere capsule
                            if spec.layer_bands.len() > 1 || band.thick_m >= 1.5e-4 {
                                peak = peak.max(layer_slowdown_weight(w, band.d_lo, *band));
                            }
                        }
                        let min_span = (c.hi.x - c.lo.x).min(c.hi.y - c.lo.y).min(c.hi.z - c.lo.z);
                        if min_span > 0.0 && min_span < 0.015 {
                            let shell_t = (min_span * 0.15).clamp(2.0e-4, 5.0e-4);
                            peak = peak.max(layer_slowdown_weight(w, 0.0, LayerBand { d_lo: 0.0, d_hi: shell_t, thick_m: shell_t }));
                        }
                    }
                }
            }
        }

        peak.clamp(0.0, 1.0)
    }

    /// Interior background fill and fog when the camera eye is inside an organ with an active non-surface generato
    /// declaring `interior` in its generator.json. Returns `(linear_rgb, fog_frac, alpha)`.
    /// (fill colour, fog fraction, background alpha, fog alpha). The background takes the organ colour when the eye, the
    /// focus or a point beyond it is inside; the fog only when the eye is (fogging from outside would hide the organ's own
    /// surface on the way in).
    pub fn interior_fill(&self, cam: &CameraState, aspect: f64) -> Option<([f32; 3], f32, f32, f32)> {
        if !self.enabled || self.pose_block {
            return None;
        }
        let eye = self.rest_eye(cam, aspect);
        // what shows behind the tiles is what lies beyond them: test the eye, the focus and a point half a screen beyond
        // it. At 1-3 mm widths the eye is millimetres in front of the focus and often outside the organ one is looking
        // into, and testing the eye alone left the background black (the "black void" round the tissue).
        let f = cam.focus;
        let (dx, dy, dz) = (f.x - eye.x, f.y - eye.y, f.z - eye.z);
        let dl = (dx * dx + dy * dy + dz * dz).sqrt().max(1e-12);
        let k = 0.5 * cam.w() / dl;
        // Cool depth cue varies with clearance. No cells or particles in free CSF.
        if let Some((weight, gap)) = self.csf_lumen(f, None) {
            let depth = (gap / cam.w()).clamp(0.0, 1.0) as f32;
            return Some(([0.56 - 0.25 * depth, 0.78 - 0.18 * depth, 0.88 - 0.09 * depth], 1.2, weight, weight));
        }
        let probes = [eye, f, v3(f.x + dx * k, f.y + dy * k, f.z + dz * k)];
        let mut rgb = [0.0f32; 3];
        let mut ff = 0.0f32;
        let mut sum_w = 0.0f32;
        let mut eye_w = 0.0f32;
        for s in &self.slots {
            if s.st != St::Ready || s.surface || s.weight <= 0.004 {
                continue;
            }
            let Some(int) = self.specs[s.spec].interior.as_ref() else { continue };
            let inside = |p: V3| Self::inside_at(s, p) && Self::in_lumen(s, int, p).is_none();
            if !probes.iter().any(|p| inside(*p)) {
                continue;
            }
            if inside(eye) {
                eye_w += s.weight;
            }
            let w = s.weight;
            rgb[0] += int.fill_rgb[0] * w;
            rgb[1] += int.fill_rgb[1] * w;
            rgb[2] += int.fill_rgb[2] * w;
            ff += int.fog_frac * w;
            sum_w += w;
        }
        // Loose connective-tissue / interstitial fallback when the camera eye is inside the body skin at close zoom
        // but in a gap between generated organs: prevents a black void without overriding any organ's own fill colour.
        const BODY_FILL_RGB: [f32; 3] = [0.42, 0.29, 0.21];
        const BODY_FOG_FRAC: f32 = 0.65;
        let org_a = sum_w.clamp(0.0, 1.0);
        let org_eye = eye_w.clamp(0.0, 1.0);
        // dermis (pale collagen pink, H&E-like) behind skin tissue
        const SKIN_FILL_RGB: [f32; 3] = [0.66, 0.44, 0.42];
        const SKIN_FOG_FRAC: f32 = 0.5;
        if let Some(s) = self.trail_slot() {
            let spec = &self.specs[s.spec];
            if let Some((_, rgb)) = duct_fluid(spec) {
                if spec.interior.as_ref().and_then(|i| Self::in_lumen(s, i, f)).is_some() {
                    return Some((rgb, 1.5, s.weight, s.weight));
                }
            }
        }
        if sum_w <= 0.0 {
            // Deep in a small channel there may be no wall inside the
            // view. Use a clear fluid backdrop instead of connective tissue.
            if let Some(s) = self.trail_slot().filter(|s| vessel_wall(&self.specs[s.spec])) {
                if self.specs[s.spec].interior.as_ref().and_then(|i| Self::in_lumen(s, i, f)).is_some() {
                    return Some(([0.40, 0.10, 0.12], 1.5, s.weight, s.weight));
                }
            }
            if let Some(s) = self.trail_slot().filter(|s| small_channel(&self.specs[s.spec])) {
                if self.specs[s.spec].interior.as_ref().and_then(|i| Self::in_lumen(s, i, f)).is_some() {
                    return Some(([0.71, 0.84, 0.88], 1.5, s.weight, s.weight));
                }
            }
            if self.a_skin_fill > 0.002 && self.skin_plane.is_none() {
                // the dermis fill over the body fill, not instead of it: a skin fill fading out (a flight leaving a skin zoom,
                // the camera already inside the body) returned 1 % dermis and nothing under it - a black frame at full body fill
                if self.a_body_fill > 0.002 {
                    let (sa, rem) = (self.a_skin_fill, (1.0 - self.a_skin_fill) * self.a_body_fill);
                    let tot = sa + rem;
                    let rgb = [
                        (SKIN_FILL_RGB[0] * sa + BODY_FILL_RGB[0] * rem) / tot,
                        (SKIN_FILL_RGB[1] * sa + BODY_FILL_RGB[1] * rem) / tot,
                        (SKIN_FILL_RGB[2] * sa + BODY_FILL_RGB[2] * rem) / tot,
                    ];
                    return Some((rgb, ((SKIN_FOG_FRAC * sa + BODY_FOG_FRAC * rem) / tot).max(1e-3), tot.clamp(0.0, 1.0), rem.clamp(0.0, 1.0)));
                }
                return Some((SKIN_FILL_RGB, SKIN_FOG_FRAC, self.a_skin_fill, 0.0));
            }
            if self.a_body_fill > 0.002 {
                return Some((BODY_FILL_RGB, BODY_FOG_FRAC, self.a_body_fill, self.a_body_fill));
            }
            return None;
        }
        let inv = 1.0 / sum_w;
        let mut out_rgb = [rgb[0] * inv, rgb[1] * inv, rgb[2] * inv];
        let mut out_ff = (ff * inv).max(1e-3);
        let mut out_a = org_a;
        let mut out_fog = org_eye;
        // what the organ fill does not cover (its tiles fading in or out) takes the body fill, or else the dermis fill (skin
        // tissue fading out round the dive): the bare clear colour showed black for a frame between levels
        let (back_a, back_rgb, back_ff) = if self.a_body_fill > 0.002 {
            (self.a_body_fill, BODY_FILL_RGB, BODY_FOG_FRAC)
        } else if self.a_skin_fill > 0.002 && self.skin_plane.is_none() {
            (self.a_skin_fill, SKIN_FILL_RGB, SKIN_FOG_FRAC)
        } else {
            (0.0, BODY_FILL_RGB, BODY_FOG_FRAC)
        };
        if back_a > 0.0 && org_a < 1.0 {
            let rem = (1.0 - org_a) * back_a;
            let tot = org_a + rem;
            if tot > 0.0 {
                out_rgb = [
                    (out_rgb[0] * org_a + back_rgb[0] * rem) / tot,
                    (out_rgb[1] * org_a + back_rgb[1] * rem) / tot,
                    (out_rgb[2] * org_a + back_rgb[2] * rem) / tot,
                ];
                out_ff = ((out_ff * org_a + back_ff * rem) / tot).max(1e-3);
                out_a = tot.clamp(0.0, 1.0);
                out_fog = org_eye.max(self.a_body_fill).clamp(0.0, 1.0);
            }
        }
        Some((out_rgb, out_ff, out_a, out_fog))
    }

    /// Ask for every generator's structures to be loaded at the next frame, near or not.
    pub fn preload(&mut self) {
        self.force_load = true;
    }

    /// Invisible speculative fields are not presentation dependencies. Visible tiles still gate readiness.
    pub fn settled(&self) -> bool {
        !self.hold_section_frame() && !self.force_load && self.reqs.is_empty() && self.uploads.is_empty() && !self.slots.iter().any(|s| {
            s.st == St::Loading && self.current_width <= 1.5 * self.specs[s.spec].w_hide_m
        }) && self.stats.ready >= self.stats.wanted
    }

    /// A point well inside the structure of the first loaded slot (for the scripted run): the deepest part of the wall,
    /// i.e. the middle of its thickest region, nearest to the centroid of such points. None until a field is loaded.
    /// Parameter t of the zoom anchor on the ray `o + t dir` for a cursor over a generated structure, or None. Needs the
    /// inside field of a ready slot. The camera inside the structure: the focal plane (`t_focus`). Else the ray is
    /// followed from the surface hit (`t_hit`) into the structure to where it leaves again, and the anchor is the middle.
    /// A zoom on the selected skin: the anchor stays on the skin surface under the cursor while generated skin tissue is
    /// around the focus (the skin mesh fades out there and the ordinary pick would go on into the body).
    /// The skin surface the generated tissue stands on (signed_distance = 0, from a worker) nearest to `p`, a point on
    /// the anatomy mesh of the skin: the two differ by up to a millimetre where the skin is curved (the field is a
    /// 4 mm grid), which at 0.1 mm per screen would leave the focus in empty space. `p` when no answer is in yet.
    pub fn skin_surface_plane(&self, p: V3) -> Option<(V3, V3)> {
        let s = self.slots.iter().find(|s| s.surface && s.st == St::Ready)?;
        let r = kc_snap_focus(&s.sd_key, p.x, p.y, p.z);
        if !r.is_instance_of::<js_sys::Float64Array>() {
            return None;
        }
        let a = r.unchecked_into::<js_sys::Float64Array>().to_vec();
        if a.len() < 10 {
            return None;
        }
        let q0 = v3(a[0], a[1], a[2]);
        let q1 = v3(a[3], a[4], a[5]);
        let n = v3(a[7], a[8], a[9]);
        // the answer is for a recent query near this point; the field is clamped beyond ~4 mm from the skin
        if (q0 - p).len() > 2e-3 || (q1 - q0).len() > 4e-3 || !(n.len() > 0.5) {
            return None;
        }
        Some((p + (q1 - q0), n))
    }

    pub fn snap_point(&self, p: V3) -> V3 {
        let Some(s) = self.slots.iter().find(|s| s.surface && s.st == St::Ready) else { return p };
        let r = kc_snap(&s.sd_key, p.x, p.y, p.z);
        if !r.is_instance_of::<js_sys::Float64Array>() {
            return p;
        }
        let a = r.unchecked_into::<js_sys::Float64Array>().to_vec();
        if a.len() < 7 {
            return p;
        }
        let q0 = v3(a[0], a[1], a[2]);
        let q1 = v3(a[3], a[4], a[5]);
        if (q0 - p).len() > 0.02 || (q1 - q0).len() > 0.016 {
            return p;
        }
        p + (q1 - q0)
    }

    pub fn skin_anchor_active(&self) -> bool {
        (self.skin_pinned || self.skin_wheel) && self.skin_alpha.0 > 0.5 && self.slots.iter().any(|s| s.surface)
    }

    /// Is `p` inside the tissue wall (not lumen) of any ready non-surface generator slot?
    pub fn in_ready_tissue(&self, p: V3) -> bool {
        self.slots.iter().any(|s| {
            if s.st != St::Ready || s.surface || !Self::inside_at(s, p) {
                return false;
            }
            self.specs[s.spec].interior.as_ref().map(|i| Self::in_lumen(s, i, p).is_none()).unwrap_or(true)
        })
    }

    /// When a close wheel zoom threads a narrow inter-organ gap (ray missed every mesh and ready organ), search
    /// concentric on-screen rings around the focus (`r <= 0.50 * w`) for the nearest visible point strictly inside
    /// a ready non-surface organ's tissue wall so the camera glides smoothly into real tissue instead of a gap.
    pub fn nearest_tissue_point(&self, p: V3, right: V3, up: V3, fwd: V3, w: f64) -> Option<V3> {
        let ready: Vec<&Slot> = self.slots.iter().filter(|s| s.st == St::Ready && !s.surface && s.inside_field.is_some()).collect();
        if ready.is_empty() {
            return None;
        }
        let in_wall = |s: &Slot, q: V3| -> bool {
            Self::inside_at(s, q) && self.specs[s.spec].interior.as_ref().map(|i| Self::in_lumen(s, i, q).is_none()).unwrap_or(true)
        };
        if ready.iter().any(|s| in_wall(s, p)) {
            return Some(p);
        }
        let rings = [0.12 * w, 0.25 * w, 0.38 * w, 0.50 * w];
        let dzs = [0.0, 0.25 * w, -0.25 * w];
        const N_ANG: usize = 12;
        for &r in &rings {
            for &dz in &dzs {
                for ai in 0..N_ANG {
                    let ang = (ai as f64) * std::f64::consts::TAU / (N_ANG as f64);
                    let q = p + right * (r * ang.cos()) + up * (r * ang.sin()) + fwd * dz;
                    if ready.iter().any(|s| in_wall(s, q)) {
                        return Some(q);
                    }
                }
            }
        }
        None
    }

    /// With a zoom lock on `node`: None when `q` lies in the wall of the generated tissue of that node or a part of it (or
    /// no ready field of them is loaded), else a point in that wall further along the ray, searched from `t0` for 3 cm:
    /// entered, then half the wall thickness in, at most 1.5 mm. Some organ meshes are thin shells while their tissue
    /// field fills the organ from its parts: the male liver capsule's mesh lies 1.7 mm outside the field, and the locked
    /// zoom (half way into the mesh) stopped outside the tissue, flat orange with no cells until the settle hop (Neon).
    pub fn into_node_tissue(&self, node: usize, o: V3, dir: V3, t0: f64, q: V3) -> Option<V3> {
        // the node or anything under it (`prefer_nodes`, set with the lock): an organ chosen from the list is locked as the
        // whole organ (Liver, Larynx) while its tissue fills a part (Capsule of the liver, Thyroid cartilage)
        let mine = |n: usize| n == node || self.prefer_nodes.as_ref().is_some_and(|p| p.contains(&n));
        let slots: Vec<&Slot> =
            self.slots.iter().filter(|s| mine(s.node) && s.st == St::Ready && !s.surface && s.inside_is_sd && s.inside_field.is_some()).collect();
        if slots.is_empty() {
            return None;
        }
        let in_wall = |p: V3| {
            slots.iter().any(|s| Self::inside_at(s, p) && self.specs[s.spec].interior.as_ref().map(|i| Self::in_lumen(s, i, p).is_none()).unwrap_or(true))
        };
        if in_wall(q) {
            return None;
        }
        let len = dir.len().max(1e-30);
        let h = slots.iter().filter_map(|s| s.inside_field.as_ref().map(|f| f.spacing())).fold(f64::INFINITY, f64::min).max(5e-5);
        let step = 0.25 * h / len;
        let t_end = t0 + 0.03 / len;
        let mut t = t0;
        while t <= t_end && !in_wall(o + dir * t) {
            t += step;
        }
        if t > t_end {
            return None;
        }
        let t_e = t;
        let t_max = t_e + 3.0e-3 / len;
        while t < t_max && in_wall(o + dir * t) {
            t += step;
        }
        Some(o + dir * (t_e + (0.5 * (t - t_e)).min(1.5e-3 / len)))
    }

    pub fn dive_t(&self, o: V3, dir: V3, t_hit: f64, t_focus: f64, hit_node: Option<usize>) -> Option<f64> {
        let len = dir.len().max(1e-30);
        // metres along the ray -> t
        let tm = |m: f64| m / len;
        // The focal plane can be inside a thin calyx even when the eye
        // and the anatomy ray hit both belong to the surrounding kidney.
        // Preserve the point under the cursor, including deliberate fluid
        // views. Panning off the duct or an explicit lock still takes priority.
        let at_focus = o + dir * t_focus;
        if self.slots.iter().any(|s| {
            s.st == St::Ready && s.inside_now && s.weight > 0.5
                && duct_fluid(&self.specs[s.spec]).is_some() && Self::inside_at(s, at_focus)
                && self.prefer_nodes.as_ref().is_none_or(|nodes| nodes.contains(&s.node))
        }) {
            return Some(t_focus);
        }
        // Two passes when a visible anatomy surface was picked (`hit_node`): first prefer the exact picked organ so
        // invisible cut-away muscles/ribs in front of it can never hijack the zoom; otherwise search around `t_hit`
        // (or from `t = 0` for slots whose generated tissue is already active on screen).
        let mut best: Option<(bool, f64, f64)> = None; // (is_hit_node, t_in, t_anchor)
        for s in &self.slots {
            if s.st != St::Ready {
                continue;
            }
            let Some(f) = s.inside_field.as_ref() else { continue };
            if s.surface {
                continue; // the skin does not change where a zoom lands: the skin surface under the cursor stays the anchor
            }
            let int = self.specs[s.spec].interior.as_ref();
            let in_wall = |q: V3| Self::inside_at(s, q) && int.map(|i| Self::in_lumen(s, i, q).is_none()).unwrap_or(true);
            let active = s.weight > 0.05;
            let is_hit = hit_node == Some(s.node);
            if (active || is_hit) && in_wall(o) {
                return Some(t_focus);
            }
            let h = f.spacing().max(5e-5);
            let (t_start, t_end) = if active {
                // Active generated tissue has faded its own anatomy mesh out: search from the camera to behind t_hit.
                (0.0, t_hit.max(0.0) + tm(6.0 * h))
            } else if is_hit {
                // Exact picked anatomy surface: start just in front of the picked surface.
                ((t_hit - tm(4.0 * h)).max(0.0), t_hit.max(0.0) + tm(6.0 * h))
            } else if hit_node.is_some() {
                // Another visible anatomy surface was picked: ignore invisible cut-away organs far in front of t_hit.
                ((t_hit - tm(2.0 * h)).max(0.0), t_hit.max(0.0) + tm(6.0 * h))
            } else {
                // Ray missed every anatomy mesh (inter-organ gap): search around and slightly ahead of the focal plane.
                ((t_focus - tm(0.005)).max(0.0), t_focus.max(0.0) + tm(0.025))
            };
            if t_end < t_start {
                continue;
            }
            let step = tm(0.5 * h).max((t_end - t_start) / 2000.0);
            let mut t = t_start;
            let mut t_in = None;
            while t <= t_end {
                if Self::inside_at(s, o + dir * t) {
                    t_in = Some(t);
                    break;
                }
                t += step;
            }
            let Some(t_in) = t_in else { continue };
            let better = match best {
                None => true,
                Some((bh, bt, _)) => (is_hit && !bh) || (is_hit == bh && t_in < bt),
            };
            if !better {
                continue;
            }
            // a hollow organ (stomach, bladder, gut, vessels): the tissue is only the wall, so the anchor is the middle of
            // the part of the ray inside the wall, not of the whole chord through the hollow (which put the focus
            // centimetres from any tissue: black screen for the last tenfold of the zoom, then the wall popped in)
            let step_in = if int.and_then(|i| i.lumen_depth_m).is_some() { tm(0.25 * h) } else { tm(h) };
            let mut t = t_in;
            let t_max = t_in + tm(0.08);
            while t < t_max && in_wall(o + dir * t) {
                t += step_in;
            }
            let t_out = if t >= t_max { t_in + tm(0.005) } else { t };
            best = Some((is_hit, t_in, 0.5 * (t_in + t_out)));
        }
        best.map(|(_, _, ta)| ta)
    }

    fn trail_eligible(ready: bool, inside_now: bool, surface: bool, drawn_tiles: usize, weight: f32) -> bool {
        ready && inside_now && weight > 0.05 && (!surface || drawn_tiles > 0)
    }

    fn slot_rank(surface: bool, has_drawn: bool, strong: bool, level: u32, weight: f32) -> (bool, bool, bool, u32, f32) {
        (!surface, has_drawn, strong, level, weight)
    }

    fn trail_slot(&self) -> Option<&Slot> {
        let mut best: Option<&Slot> = None;
        for s in &self.slots {
            if !Self::trail_eligible(s.st == St::Ready, s.inside_now, s.surface, s.drawn_tiles, s.weight) {
                continue;
            }
            let rk = Self::slot_rank(s.surface, s.drawn_tiles > 0, s.weight > 0.3, self.specs[s.spec].level, s.weight);
            let better = match best {
                None => true,
                Some(b) => {
                    let brk = Self::slot_rank(b.surface, b.drawn_tiles > 0, b.weight > 0.3, self.specs[b.spec].level, b.weight);
                    rk > brk || (rk == brk && s.drawn_tiles > b.drawn_tiles)
                }
            };
            if better {
                best = Some(s);
            }
        }
        best
    }

    /// A blank pixel in a modelled lumen must not pick a distant liver or kidney.
    pub fn fluid_hover(&self, p: V3) -> Option<String> {
        let s = self.trail_slot()?;
        let spec = &self.specs[s.spec];
        let (fluid, _) = duct_fluid(spec)?;
        Self::in_lumen(s, spec.interior.as_ref()?, p)?;
        Some(format!("{} · {} lumen · illustrative", spec_label(spec), fluid))
    }

    /// Identify tissue in the outgoing anatomy before its node table is retired.
    pub fn transfer_target(&self) -> Option<(usize, &str)> {
        let s = self.trail_slot()?;
        let spec = &self.specs[s.spec];
        (s.drawn_tiles > 0 && s.weight > 0.5 && spec.level >= 3)
            .then_some((s.node, spec.id.as_str()))
    }

    pub fn corresponding_retina(&self, subject: &str, id: &str) -> Option<[f64; 3]> {
        let s = self.trail_slot()?;
        let eye = s.retina.as_ref()?;
        let other = body_core::gen::recipe::RetinalFocus::new(&self.specs[s.spec], subject, id)?;
        eye.corresponding_point(&other, self.last_focus)
    }

    /// Where the focus is, when it is inside a structure that generated tissue fills: (the anatomy node, extra trail
    /// names below it). The L3 generator adds the tissue level, the L4 generator the tissue level and the cell level.
    pub fn trail(&self) -> Option<(usize, Vec<String>)> {
        let s = self.trail_slot()?;
        let spec = &self.specs[s.spec];
        let organ = spec.id.split('.').next().unwrap_or("");
        let heart = organ == "heart";
        if s.surface {
            // Body > Skin > [site] > Hair shafts  /  Skin layers and appendages  /  Skin layers and appendages > Epidermal cells
            let mut v = vec![];
            if let Some(n) = site_name(Self::site_at(s, self.last_focus_v3())) {
                v.push(if self.generic_focus { format!("{n} (generic head)") } else { n });
            }
            v.push(if spec.level == 2 { "Hair shafts".to_string() } else { "Skin layers and appendages".to_string() });
            if spec.level >= 4 {
                v.push("Epidermal cells".to_string());
            }
            return Some((s.node, v));
        }
        // Heart muscle tissue > Cardiomyocytes and capillaries > Inside the heart muscle cell
        // other organs (kidney, liver): the tissue is the label of the same organ's generator one level up, the cells this
        // generator's own label (Kidney tissue: nephrons and tubules > Glomerulus and tubule cells)
        let up = if heart || spec.level < 4 {
            None
        } else {
            self.specs.iter().find(|o| o.level + 1 == spec.level && !o.surface && !o.overlay && o.ontology.iter().any(|t| spec.ontology.contains(t)))
        };
        let tissue = if spec.level >= 5 && heart {
            "Heart muscle tissue".to_string()
        } else if let Some(o) = up {
            spec_label(o)
        } else {
            spec_label(spec)
        };
        let mut v = vec![tissue];
        if spec.level >= 4 {
            v.push(if heart { "Cardiomyocytes and capillaries".into() } else if up.is_some() { spec_label(spec) } else { "Cells".into() });
        }
        if spec.level >= 5 && up.is_none() {
            v.push(spec_label(spec));
        }
        Some((s.node, v))
    }

    fn last_focus_v3(&self) -> V3 {
        v3(self.last_focus[0], self.last_focus[1], self.last_focus[2])
    }

    /// A visible L4 retinal section eligible for a local motion pause.
    fn active_retinal_node(&self) -> Option<usize> {
        self.slots.iter().find(|s| s.retina.is_some() && s.inside_now && s.weight >= 0.95
            && self.specs[s.spec].level == 4).map(|s|s.node)
    }

    pub fn pause_retinal_cells(&mut self, pause: bool) {
        self.paused_retina = if pause { self.active_retinal_node() } else { None };
    }

    pub fn retinal_section(&self) -> Option<serde_json::Value> {
        let slot = self.trail_slot()?;
        if slot.weight < 0.95 || slot.drawn_tiles == 0 { return None; }
        let mut info = slot.retina.as_ref()?.section(self.last_focus)?;
        info["node"] = serde_json::json!(slot.node);
        info["level"] = serde_json::json!(self.specs[slot.spec].level);
        info["cell_time_s"] = serde_json::json!(self.rbc_time_s);
        info["cells_paused"] = serde_json::json!(self.paused_retina == Some(slot.node) || self.patient_deceased);
        Some(info)
    }

    pub fn subject(&self) -> &str {
        &self.subject
    }

    pub fn wall_point(&self) -> Option<[f64; 3]> {
        for s in &self.slots {
            if s.st != St::Ready {
                continue;
            }
            let Some(f) = s.inside_field.as_ref() else { continue };
            if s.surface {
                continue;
            }
            let (lo, hi) = f.bounds();
            let h = f.spacing();
            let mut pts: Vec<[f64; 3]> = vec![];
            let n = [((hi[0] - lo[0]) / h) as usize, ((hi[1] - lo[1]) / h) as usize, ((hi[2] - lo[2]) / h) as usize];
            for pass in 0..2 {
                for i in 0..=n[0] {
                    for j in 0..=n[1] {
                        for k in 0..=n[2] {
                            let p = [lo[0] + i as f64 * h, lo[1] + j as f64 * h, lo[2] + k as f64 * h];
                            let v = f.sample1(p);
                            let ok = if s.inside_is_sd {
                                v < if pass == 0 { -0.004 } else { -0.002 }
                            } else {
                                // wall_depth: 0 outer surface, 1 inner surface; the middle of the wall
                                v.is_finite() && (v - 0.5).abs() < 0.05
                            };
                            if ok {
                                pts.push(p);
                            }
                        }
                    }
                }
                if !pts.is_empty() || !s.inside_is_sd {
                    break;
                }
            }
            if pts.is_empty() {
                continue;
            }
            let c = pts.iter().fold([0.0; 3], |a, p| [a[0] + p[0], a[1] + p[1], a[2] + p[2]]);
            let c = [c[0] / pts.len() as f64, c[1] / pts.len() as f64, c[2] / pts.len() as f64];
            let d2 = |p: &[f64; 3]| (p[0] - c[0]).powi(2) + (p[1] - c[1]).powi(2) + (p[2] - c[2]).powi(2);
            return pts.into_iter().min_by(|a, b| d2(a).partial_cmp(&d2(b)).unwrap_or(std::cmp::Ordering::Equal));
        }
        None
    }

    /// (structure node, weight) of every generator slot that is on screen: the organ meshes around it fade.
    /// Only an occupied section with a defined backdrop can replace the
    /// distant atlas. Skin and clear fluid keep their own envelope policy.
    pub fn fade_nodes(&self) -> Vec<(usize, f32, crate::body::FadeScope)> {
        use crate::body::FadeScope;
        self.slots
            .iter()
            .filter(|s| s.st == St::Ready && s.weight > 0.004 && !(s.surface && self.specs[s.spec].level < 3))
            .map(|s| {
                let sp = &self.specs[s.spec];
                let scope = if s.surface || sp.id == "tissue.aqueous_humor.l3" {
                    FadeScope::Envelope
                } else if s.inside_now && s.drawn_tiles > 0 && sp.interior.is_some()
                    && (sp.id == "heart.l3.myocardial_architecture"
                        || sp.id.rsplit_once('.').is_some_and(|(family, _)| body_core::gen::recipe::sections::is_section(family)))
                {
                    FadeScope::Section
                } else {
                    FadeScope::Nearby
                };
                (s.node, s.weight, scope)
            })
            .collect()
    }

    /// Anything generated is clearly on screen (so the "no measured detail" notice is not true any more).
    pub fn showing(&self) -> bool {
        self.readout.is_some()
    }

    /// Effective rendered alpha (0..1) of `hair.l2.shafts` tiles currently drawn on screen, used to
    /// cross-fade body groom groups (4..7) cleanly with zero double-hair or bald gap.
    pub fn hair_shafts_alpha(&self) -> f32 {
        if !self.enabled || self.pose_block {
            return 0.0;
        }
        let mut a = 0.0f32;
        for (key, alpha) in &self.drawn {
            if let Some(s) = self.slots.get(key.0 as usize) {
                if self.specs.get(s.spec).map(|sp| sp.id.as_str()) == Some("hair.l2.shafts") {
                    a = a.max(*alpha);
                }
            }
        }
        a.clamp(0.0, 1.0)
    }

    /// A deterministic target for a closer look at a colony, without
    /// letting an illustrative microbe intercept a cell pick.
    pub fn nearest_commensal(&self) -> Vec<f64> {
        if !self.microbiome || self.commensals == 0 { return Vec::new(); }
        let mut result = Vec::new();
        let mut best = f64::INFINITY;
        for (key, alpha) in &self.drawn {
            if *alpha < 0.5 { continue; }
            let Some(tile) = self.tiles.get(key) else { continue };
            for (pi,part) in tile.parts.iter().enumerate() {
                if part.kind_id != crate::tissue_finish::FLORA { continue; }
                let sites=self.flora_tiles.get(&(*key,pi)).map_or(&part.pick,|p|&p.picks);
                for q in sites.chunks_exact(4) {
                    let p: [f64; 3] = std::array::from_fn(|j| tile.corner[j] + q[j] as f64);
                    let r = (0..3).map(|j| (p[j] - self.last_focus[j]).powi(2)).sum::<f64>();
                    if r < best {
                        result = p.to_vec();
                        best = r;
                    }
                }
            }
        }
        result
    }

    /// Bytes arrive from the workers; upload under the per-frame budget.
    fn ingest(&mut self, t0: f64) {
        // big tiles still going up: a few slices (UPLOAD_BUDGET_MS), then the small tiles under their own budget
        self.upload_step(t0);
        let t0 = now_ms();
        loop {
            if now_ms() - t0 >= INGEST_BUDGET_MS {
                break;
            }
            let o = kc_gen_take();
            if o.is_undefined() || o.is_null() {
                break;
            }
            let get = |k: &str| js_sys::Reflect::get(&o, &JsValue::from_str(k)).unwrap_or(JsValue::UNDEFINED);
            let token = get("token").as_f64().unwrap_or(0.0) as u64;
            let Some(key) = self.by_token.remove(&token) else { continue };
            self.reqs.remove(&key);
            if let Some(e) = get("err").as_string() {
                if self.notes.len() < MAX_NOTES {
                    self.notes.push(format!("tile {:?}: {e}", key));
                }
                continue;
            }
            let ms = get("ms").as_f64().unwrap_or(0.0);
            let meta = get("meta").as_string().unwrap_or_default();
            let src = get("blob").unchecked_into::<js_sys::Uint8Array>();
            self.stats.received_total += 1;
            let spec_i = self.slots.get(key.0 as usize).map(|s| s.spec).unwrap_or(0);
            let v = self.gen_ms.entry(spec_i).or_default();
            if v.len() < 20000 {
                v.push(ms as f32);
            }
            let len = src.length() as usize;
            if len > UPLOAD_SLICE {
                self.ensure_pipes();
                let buf = self.device.create_buffer(&wgpu::BufferDescriptor {
                    label: Some("tile"),
                    size: ((len + 3) / 4 * 4).max(16) as u64,
                    usage: wgpu::BufferUsages::VERTEX | wgpu::BufferUsages::INDEX | wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST,
                    mapped_at_creation: false,
                });
                self.uploads.push_back(Upload { key, meta, src, blob: Vec::with_capacity(len), buf, ms });
                continue;
            }
            let blob = src.to_vec();
            if let Err(e) = self.add_tile(key, &meta, &blob, ms) {
                if self.notes.len() < MAX_NOTES {
                    self.notes.push(format!("tile {:?}: {e}", key));
                }
            }
        }
    }

    /// Send slices of the big tiles up (at least one per call, then while UPLOAD_BUDGET_MS lasts); a tile all of whose
    /// bytes are up is added. True when no big tile is (left) going up.
    fn upload_step(&mut self, t0: f64) -> bool {
        let mut sent = 0;
        loop {
            let Some(u) = self.uploads.front_mut() else { return true };
            let len = u.src.length() as usize;
            let off = u.blob.len();
            if off >= len {
                let u = self.uploads.pop_front().unwrap();
                if let Err(e) = self.add_tile_with(u.key, &u.meta, &u.blob, u.ms, Some(u.buf)) {
                    if self.notes.len() < MAX_NOTES {
                        self.notes.push(format!("tile {:?}: {e}", u.key));
                    }
                }
                continue;
            }
            if sent > 0 && now_ms() - t0 >= UPLOAD_BUDGET_MS {
                return false;
            }
            let n = UPLOAD_SLICE.min(len - off);
            u.blob.resize(off + n, 0);
            u.src.subarray(off as u32, (off + n) as u32).copy_to(&mut u.blob[off..]);
            if n % 4 == 0 {
                self.queue.write_buffer(&u.buf, off as u64, &u.blob[off..]);
            } else {
                let mut p = u.blob[off..].to_vec();
                p.resize((n + 3) / 4 * 4, 0);
                self.queue.write_buffer(&u.buf, off as u64, &p);
            }
            sent += 1;
        }
    }

    fn add_tile(&mut self, key: Key, meta: &str, blob: &[u8], ms: f64) -> Result<(), String> {
        self.add_tile_with(key, meta, blob, ms, None)
    }

    /// `pre`: the GPU buffer with the blob already in it (a big tile sent up in slices).
    fn add_tile_with(&mut self, key: Key, meta: &str, blob: &[u8], _ms: f64, pre: Option<wgpu::Buffer>) -> Result<(), String> {
        self.ensure_pipes();
        let slot = self.slots.get(key.0 as usize).ok_or("slot gone")?;
        let spec = &self.specs[slot.spec];
        let v: serde_json::Value = serde_json::from_str(meta).map_err(|e| e.to_string())?;
        let size = ((blob.len() + 3) / 4 * 4).max(16) as u64;
        let buf = match pre {
            Some(b) => b,
            None => {
                let buf = self.device.create_buffer(&wgpu::BufferDescriptor {
                    label: Some("tile"),
                    size,
                    usage: wgpu::BufferUsages::VERTEX | wgpu::BufferUsages::INDEX | wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST,
                    mapped_at_creation: false,
                });
                if blob.len() % 4 == 0 {
                    if !blob.is_empty() {
                        self.queue.write_buffer(&buf, 0, blob);
                    }
                } else {
                    let mut p = blob.to_vec();
                    p.resize(size as usize, 0);
                    self.queue.write_buffer(&buf, 0, &p);
                }
                buf
            }
        };
        let pair = |p: &serde_json::Value, k: &str| -> (u64, u64) {
            let a = p.get(k).and_then(|x| x.as_array());
            match a {
                Some(a) if a.len() == 2 => (a[0].as_u64().unwrap_or(0), a[1].as_u64().unwrap_or(0)),
                _ => (0, 0),
            }
        };
        let mut parts = vec![];
        let mut instances = 0usize;
        for p in v.get("parts").and_then(|x| x.as_array()).ok_or("no parts")? {
            let prim = match p.get("prim").and_then(|x| x.as_str()).unwrap_or("") {
                "mesh" => Pk::Mesh,
                "tube" => Pk::Tube,
                "spheres" => Pk::Spheres,
                "sheet" => Pk::Sheet,
                o => return Err(format!("unknown primitive {o}")),
            };
            let template = p.get("template").and_then(|x| x.as_str()).map(|s| s.to_string());
            let kind = p.get("kind").and_then(|x| x.as_str()).map(|s| s.to_string());
            let tier = Tier::parse(p.get("tier").and_then(|x| x.as_str()).unwrap_or("illustrative"));
            let species = p.get("species").and_then(|x| x.as_str()).unwrap_or("human").to_string();
            let count = p.get("count").and_then(|x| x.as_u64()).unwrap_or(0) as u32;
            if count as usize > spec.budget.max_instances {
                self.stats.budget_violations += 1;
            }
            let thin = p.get("thinning").filter(|t| !t.is_null()).map(|t| (t.get("drawn_fraction").and_then(|x| x.as_f64()).unwrap_or(1.0), t.get("true_count").and_then(|x| x.as_f64()).unwrap_or(0.0)));
            let inst = pair(p, "inst");
            let verts = pair(p, "verts");
            let idx = pair(p, "idx");
            let pk = pair(p, "pick");
            let pick: Vec<f32> = blob[pk.0 as usize..(pk.0 + pk.1 * 4) as usize].chunks_exact(4).map(|c| f32::from_le_bytes([c[0], c[1], c[2], c[3]])).collect();
            let label = match (&kind, &template) {
                (_, Some(t)) if t == "brush_border" => "Brush border · proximal tubule surface".to_string(),
                (Some(k), _) if matches!(prim, Pk::Tube) => match k.rsplit('#').next().unwrap_or(k) {
                    "glomerular_endothelial_cell" => "Glomerular capillary · vessel model".to_string(),
                    "proximal_tubule_epithelial_cell" => "Proximal tubule · tube model".to_string(),
                    "distal_convoluted_tubule_cell" => "Distal convoluted tubule · tube model".to_string(),
                    "thin_descending_limb_cell" => "Thin limb · tube model".to_string(),
                    "thick_ascending_limb_cell" => "Thick ascending limb · tube model".to_string(),
                    "collecting_duct_principal_cell" => "Collecting duct · tube model".to_string(),
                    "descending_vasa_recta_endothelial_cell" => "Descending vasa recta · vessel model".to_string(),
                    "ascending_vasa_recta_endothelial_cell" => "Ascending vasa recta · vessel model".to_string(),
                    _ => pretty(k),
                },
                (Some(k), _) => pretty(k),
                (None, Some(t)) => pretty(t),
                _ => match prim {
                    Pk::Tube => "Generated tube".into(),
                    Pk::Sheet => "Generated membrane sheet".into(),
                    Pk::Spheres => "Generated spheres".into(),
                    Pk::Mesh => "Generated shape".into(),
                },
            };
            let (n_inst, inst_bytes) = match prim {
                Pk::Mesh | Pk::Spheres => (count, inst.1 * 4),
                _ => (0, 0),
            };
            let bind = if prim == Pk::Spheres && inst_bytes > 0 {
                let pipes = self.pipes.as_ref().unwrap();
                let beads = template.as_ref().and_then(|t| slot.templates.get(t)).and_then(|t| t.beads.as_ref()).map(|b| &b.0).unwrap_or(&self.unit_bead);
                Some(self.device.create_bind_group(&wgpu::BindGroupDescriptor {
                    label: Some("tile-spheres"),
                    layout: &pipes.sph_bgl,
                    entries: &[
                        wgpu::BindGroupEntry { binding: 0, resource: wgpu::BindingResource::Buffer(wgpu::BufferBinding { buffer: &buf, offset: inst.0, size: NonZeroU64::new(inst_bytes) }) },
                        wgpu::BindGroupEntry { binding: 1, resource: beads.as_entire_binding() },
                    ],
                }))
            } else {
                None
            };
            let kind_id = kind.as_deref().map(|k| k.rsplit('#').next().unwrap_or(k).to_string()).unwrap_or_default();
            // An opt-in annotation must never evict a human batch.
            if kind_id != crate::tissue_finish::FLORA {instances += count as usize;}
            let num = |k: &str| p.get(k).and_then(|x| x.as_f64()).unwrap_or(0.0) as f32;
            let axis = p.get("axis").and_then(|x| x.as_array()).filter(|a| a.len() == 3).map(|a| {
                ([a[0].as_f64().unwrap_or(0.0) as f32, a[1].as_f64().unwrap_or(0.0) as f32, a[2].as_f64().unwrap_or(0.0) as f32], num("rhythm_hz"), num("peak"))
            });
            let fibre = p.get("fibre").and_then(|x| x.as_array()).filter(|a| a.len() == 3).map(|a| [a[0].as_f64().unwrap_or(0.0) as f32, a[1].as_f64().unwrap_or(0.0) as f32, a[2].as_f64().unwrap_or(0.0) as f32]);
            let drug_xi = p.get("drug_xi").and_then(|x| x.as_bool()).unwrap_or(false);
            let has_o2 = p.get("has_o2").and_then(|x| x.as_bool()).unwrap_or(false);
            let rbc_speed_mean = num("rbc_speed_mean");
            let rbc_flow_count = p.get("rbc_flow_count").and_then(|x| x.as_u64()).unwrap_or(0) as u32;
            // the size that picks a mesh template's level (TMPL_LOD_PX): each instance's middle half-axis, not its longest.
            // How round a cell looks is set by its thickness: a 150 x 6 um smooth muscle spindle needs the roundness of a
            // 6 um rod, not of a 150 um ball (picking by the long axis drew every spindle, nucleus and fibroblast of an
            // artery wall at the x16 level: 36 million template triangles, 28 fps). Balls and flat cells (squames, red
            // cells) keep their size: their middle axis is their width.
            let inst_r = if prim == Pk::Mesh && pick.len() >= 4 {
                let n = pick.len() / 4;
                let stride = body_core::gen::output::INST_STRIDE;
                let have = inst.1 as usize >= n * stride && inst.0 as usize + n * stride * 4 <= blob.len();
                let fl = |i: usize, j: usize| -> f64 {
                    let o = inst.0 as usize + (i * stride + j) * 4;
                    f32::from_le_bytes([blob[o], blob[o + 1], blob[o + 2], blob[o + 3]]) as f64
                };
                let mut rr: Vec<f32> = (0..n)
                    .map(|i| {
                        let r = pick[i * 4 + 3];
                        if !have {
                            return r;
                        }
                        let col = |c: usize| (fl(i, c).powi(2) + fl(i, 4 + c).powi(2) + fl(i, 8 + c).powi(2)).sqrt();
                        let mut sc = [col(0), col(1), col(2)];
                        sc.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                        if sc[2] > 0.0 { (r as f64 * sc[1] / sc[2]) as f32 } else { r }
                    })
                    .collect();
                rr.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                rr[((rr.len() - 1) as f64 * 0.9).round() as usize] as f64
            } else {
                0.0
            };
            let wall = if spec.id == "tissue.artery.l4" && prim == Pk::Mesh
                && matches!(kind_id.as_str(), "smooth_muscle_cell" | "smooth_muscle_cell_nucleus")
                && axis.is_none() && count > 0
                && inst.1 as usize == count as usize * body_core::gen::output::INST_STRIDE {
                let raw = blob.get(inst.0 as usize..(inst.0 + inst_bytes) as usize)
                    .ok_or("invalid artery mesh range")?;
                let source = raw.chunks_exact(4).map(|v|f32::from_le_bytes(v.try_into().unwrap())).collect();
                let visible = self.device.create_buffer(&wgpu::BufferDescriptor {
                    label: Some("visible arterial wall"), size: inst_bytes,
                    usage: wgpu::BufferUsages::VERTEX | wgpu::BufferUsages::COPY_DST, mapped_at_creation:false,
                });
                Some(Box::new(ArteryWall { source,visible,last:std::cell::Cell::new(None) }))
            } else {None};
            let (offset,length)=pair(p,"parent_frames");
            let parent_frames=if length==0 {Vec::new()}else{
                if length!=count as u64*10{return Err("bad cell frame stride".into())}
                let stop=offset.checked_add(length*4).ok_or("bad cell frame range")?;
                blob.get(offset as usize..stop as usize).ok_or("truncated cell frames")?
                    .chunks_exact(4).map(|b|f32::from_le_bytes(b.try_into().unwrap())).collect()
            };
            let (offset,len)=pair(p,"cell_lineage");
            let lineage=if len==0 {Vec::new()}else{
                if len!=count as u64{return Err("invalid cell lineage".into())}
                let end=offset.checked_add(len*8).ok_or("cell lineage overflow")?;
                blob.get(offset as usize..end as usize).ok_or("truncated cell lineage")?
                    .chunks_exact(8).map(|b|u64::from_le_bytes(b.try_into().unwrap())).collect()
            };
            parts.push(PartGpu { parent_frames, lineage, wall, prim, template, tier, species, thin, count: n_inst, inst: (inst.0, inst_bytes), verts: (verts.0, verts.1 * 4), idx: (idx.0, idx.1 as u32), bind, pick, label, kind_id, axis, fibre, drug_xi, has_o2, rbc_speed_mean, rbc_flow_count, inst_r });
        }
        let corner = Self::corner(spec, key.1);
        let edge = spec.tile_edge_m;
        let warning=v.get("warning").and_then(|s|s.as_str()).map(str::to_owned);
        // Use the exact rendered tube rings and directed RBC slot witnesses;
        // the worker blob, readouts and generator checksums stay unchanged.
        let mut links=Vec::new();
        if crate::tissue_remodel::bed(&spec.id).is_some() || spec.id == "tissue.lymphoid.l4" {
            if let Some(rbc)=parts.iter().find(|p| matches!(p.kind_id.as_str(),"erythrocyte"|"rbc_bullet")) {
                let slice=|(off,len):(u64,u64)|blob.get(off as usize..(off+len) as usize).unwrap_or_default();
                for p in parts.iter().filter(|p|crate::tissue_remodel::wall(&p.kind_id)){
                    links.extend(crate::tissue_remodel::links(slice(p.verts),slice((p.idx.0,p.idx.1 as u64*4)),slice(rbc.inst)));
                }
            }
        }
        let mut anchors=crate::tissue_remodel::tier::Anchors::default();
        if matches!(spec.id.as_str(),"tissue.liver.l4"|"tissue.airway.l4"|"tissue.airway_small.l4"){
            let slice=|(off,len):(u64,u64)|blob.get(off as usize..(off+len) as usize).unwrap_or_default();
            for p in &parts {
                if p.template.as_deref()==Some("cilia_tuft"){anchors.cilia(slice(p.inst));}
                if p.kind_id=="hepatocyte" && p.prim==Pk::Sheet {
                    anchors.liver(slice(p.verts),slice((p.idx.0,p.idx.1 as u64*4)));
                }
            }
        }
        let tile = TileGpu { anchors, links, buf, parts, instances, born: now_ms() / 1000.0, corner, edge, warning };
        let extra: usize = tile.parts.iter().map(|p|p.parent_frames.capacity()*4+p.lineage.capacity()*8).sum::<usize>() + tile.anchors.bytes() + tile.links.capacity()*std::mem::size_of::<crate::tissue_remodel::Link>() + tile.parts.iter().filter_map(|p| p.wall.as_ref()).map(|w| w.source.len()*8).sum::<usize>();
        self.tiles.insert(key, tile, blob.len()+extra);
        Ok(())
    }

    /// Re-probe when the capillary section changes under a stationary pointer.
    pub fn section_glomeruli(&mut self, active: bool) {
        self.section_glomeruli = active;
        self.last_probe = None;
        self.probe = None;
    }

    /// A coarse pick can hit Bowman's capsule in front of an already cut
    /// surface. Keep kidney labels on the same visible fragment in all modes.
    pub fn needs_surface_pick(&self) -> bool {
        self.expr_on || self.slots.iter().any(|s| {
            s.drawn_tiles > 0 && s.weight > 0.05 &&
            self.specs[s.spec].id == body_core::gen::kidney_tissue::L4_ID
        })
    }

    pub fn track_pixel(&mut self, pixel: Option<[u32; 2]>, refresh: bool) -> bool {
        self.request = None;
        if self.last_probe.as_ref().map(|p| p.0) != pixel { self.last_probe = None; }
        let mut updated = false;
        if let Some(read) = self.probe.take() {
            let state = read.state.load(Ordering::Acquire);
            if state == 0 {
                if Some(read.pixel) == pixel { self.probe = Some(read); }
                return false;
            }
            if state == 1 {
                if Some(read.pixel) == pixel {
                    let Ok(view) = read.buffer.slice(..).get_mapped_range() else {
                        read.buffer.unmap();
                        self.last_probe = None;
                        return true;
                    };
                    let mut best = None;
                    let mut z = 0.0;
                    for it in &read.draws {
                        let i = it.uni as usize * 4;
                        let depth = f32::from_le_bytes(view[i..i+4].try_into().unwrap());
                        // Strict Greater in the renderer keeps the first draw on ties.
                        if depth <= z { continue; }
                        z = depth;
                        best = Some(it);
                    }
                    let hit = best.and_then(|it| {
                        let part = self.tiles.get(&it.key)?.parts.get(it.part)?;
                        let slot = self.slots.get(it.key.0 as usize)?;
                        let family = spec_family(&self.specs[slot.spec].id);
                        Some((z as f64, format!("{} · {}",part.label,part.tier.name()), format!("{family}|{}",part.kind_id)))
                    });
                    self.last_probe = Some((read.pixel, hit));
                    updated = true;
                }
                read.buffer.unmap();
            }
        }
        if refresh || self.last_probe.is_none() { self.request = pixel; }
        updated
    }

    pub fn pixel_hit(&self) -> Option<CellHit> {
        self.last_probe.as_ref()?.1.clone()
    }

    pub fn clear_depths(&self, enc: &mut wgpu::CommandEncoder) {
        if self.request.is_some() { enc.clear_buffer(&self.depth_hits, 0, None); }
    }

    pub fn copy_depths(&mut self, enc: &mut wgpu::CommandEncoder) {
        let Some(pixel) = self.request.take() else { return };
        let size = 4 * (self.uni_data.len() / UNI_STRIDE as usize) as u64;
        if size == 0 || self.draws.is_empty() { self.last_probe = None; return; }
        let buffer = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("cursor-read"), size,
            usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false,
        });
        enc.copy_buffer_to_buffer(&self.depth_hits, 0, &buffer, 0, size);
        let state = Arc::new(AtomicU8::new(0));
        let flag = state.clone();
        enc.map_buffer_on_submit(&buffer, wgpu::MapMode::Read, .., move |result| {
            flag.store(if result.is_ok() {1} else {2}, Ordering::Release);
        });
        self.probe = Some(ProbeRead { pixel, buffer, state, draws: self.draws.clone() });
    }

    /// Called once per frame before the render pass: writes the uniform slots.
    /// Restrict focal-plane zoom to the 26 µm luminal sheet of the
    /// rectal recipe (2 mm wall). A neighbouring tile alone is insufficient.
    pub fn on_rectal_lining(&self, focus: V3) -> bool {
        self.slots.iter().any(|s| {
            s.inside_now && s.st == St::Ready && s.inside_is_sd
                && self.specs[s.spec].id == "tissue.rectum.l4"
                && s.inside_field.as_ref().is_some_and(|sd| {
                    let depth = -sd.sample1([focus.x, focus.y, focus.z]);
                    (0.001974..=0.002).contains(&depth)
                })
        })
    }

    pub fn cardiac_section_node(&self) -> Option<usize> {
        self.slots.iter().find(|s| s.st == St::Ready && s.inside_now && s.weight > 0.5
            && s.drawn_tiles > 0 && self.specs[s.spec].id == "heart.l5.organelles_and_capillary_lumen")
            .map(|s| s.node)
    }

    pub fn inside_vl(&self,node:usize) -> bool {
        self.slots.iter().any(|s| s.node==node && s.inside_now && s.st==St::Ready
            && self.specs[s.spec].id=="tissue.skeletal_muscle.l4")
    }

    // Stable tie break by tile, batch and instance. Only resident batches
    // count. Do not choose a winner from a partially delivered tile set.
    fn cell_parent(&self, row:&str, kind:&str, guide:bool)->Option<CellLock>{
        if !self.reqs.is_empty() || !self.uploads.is_empty() {return None}
        let focus=cell::vec(self.last_focus);
        let mut best:Option<(f64,CellLock)>=None;
        let current=self.trail_slot()?;
        for &(key,alpha) in &self.drawn {
            let slot=self.slots.get(key.0 as usize)?;
            if slot.node!=current.node || !slot.inside_now || slot.st!=St::Ready {continue}
            let spec=&self.specs[slot.spec];
            if spec.level<4 {continue}
            let tile=self.tiles.get(&key)?;
            if tile.warning.is_some(){continue}
            for (batch,part) in tile.parts.iter().enumerate(){
                if part.parent_frames.is_empty(){continue}
                let k=if part.template.as_deref()==Some("sarcomere_prism"){"sarcomere_prism"}else{&part.kind_id};
                let Some(profile)=cell::profile(&spec.id,k) else {continue};
                if (!row.is_empty() && profile.row!=row)||(!kind.is_empty() && k!=kind){continue}
                if alpha<0.95 {return None}
                let structure=slot.sd_key.rsplit('/').nth(1)?;
                for (instance,frame) in part.parent_frames.chunks_exact(10).enumerate(){
                    if frame[9]<=0. {continue}
                    let at=|i:usize|v3(frame[i]as f64,frame[i+1]as f64,frame[i+2]as f64);
                    let origin=cell::vec(tile.corner)+at(0);
                    let d=(focus-origin).len();
                    let radius=frame[9]as f64;
                    if !guide && d>radius.max(1.3e-6)*1.25 {continue}
                    if best.as_ref().is_some_and(|(dst,_)|d>*dst){continue}
                    let h=cell::Handle{subject:self.subject.clone(),structure:structure.to_owned(),generator:spec.id.clone(),
                      version:spec.version,tile:key.1,batch:batch as u32,instance:instance as u32,kind:k.to_owned(),
                      owner_seed:part.lineage.get(instance).map(|seed|seed.to_string())};
                    if best.as_ref().is_some_and(|(dst,old)|d==*dst&&h>=old.parent.handle){continue}
                    if let Some(mut parent)=cell::Parent::new(h,origin,at(3),at(6),radius*1e9){
                        parent.specialised=true;
                        best=Some((d,CellLock{key,parent,crista:false,selection:String::new(),anchor:None}));
                    }
                }
            }
        }
        best.map(|(_,a)|a)
    }

    pub fn molecular_bind(&mut self,ticket:u32,manifest:&[u8],profiles:&[u8])->Result<String,String>{
        let lock=self.cell_lock.as_ref().ok_or("cell unloaded")?;
        self.molecules.bind(ticket,&lock.parent,manifest,profiles)
    }

    pub fn anchored_view(&self)->bool {self.cell_lock.is_some()}

    pub fn assembly_target(&mut self,row:&str,kind:&str,level:u8,crista:bool,selection:&str)->Option<serde_json::Value>{
        if !matches!(level,5|6){self.cell_lock=None;return None}
        let mut lock=self.cell_parent(row,kind,true)?;
        let p=&lock.parent;
        let target=if level==6 || crista {
            let site=molecular::target(p,selection,crista)?;
            lock.selection=selection.to_owned();
            lock.anchor=Some(site);
            site
        }else{p.site(level)};
        // View across the fixed parent plane with a modest elevation.
        let n=if selection=="nuclear_pore"{p.direction(v3(0.72,0.,0.694)).norm()}
          else {(p.axes[2]+p.axes[1]*0.24).norm()};
        let val=serde_json::json!({"handle":p.handle,"focus":p.world(target).arr(),
          "yaw":n.x.atan2(n.z),"pitch":n.y.clamp(-1.,1.).asin(),
          "cell_origin_m":p.origin.arr(),"basis":p.axes.map(|a|a.arr()),"radius_nm":p.radius,
          "overview_m":p.world(if crista{target}else{p.site(5)}).arr()});
        lock.crista=crista;
        self.cell_lock=Some(lock);
        Some(val)
    }

    /// Called after the heart and VL solvers have supplied this frame's
    /// period, activation and lever stroke. The earlier optical section
    /// stays in place until at least one child can actually draw.
    pub fn assemble(&mut self,fu:&mut crate::gpu::BodyFrame,cam:&CameraState,aspect:f64,phase:f32){
        self.molecules.begin();
        self.assemble_inner(fu,cam,aspect,phase);
        self.molecules.end();
    }
    fn assemble_inner(&mut self,fu:&mut crate::gpu::BodyFrame,cam:&CameraState,aspect:f64,phase:f32){
        self.cell_count=0;
        self.cell_status=None;
        let width=cam.w()*1e9;
        if width>800_000. || self.expr_on || !self.enabled || self.pose_block{self.cell_lock=None;return}
        if width>9500. {return}
        if self.cell_lock.as_ref().is_some_and(|l|(l.parent.origin-cam.focus).len()>0.00005+l.parent.radius*1e-9){
            self.cell_lock=None;
        }
        if self.cell_lock.as_ref().is_some_and(|l| self.tiles.get(&l.key).is_none()){
            self.cell_lock=None;
        }
        if self.cell_lock.is_none(){self.cell_lock=self.cell_parent("","",false)}
        if let Some(lock)=self.cell_lock.as_mut().filter(|l|l.anchor.is_none() && width<700.){
            let p=&lock.parent;
            if let Some(at)=molecular::target(p,&lock.selection,lock.crista){
                lock.anchor=Some(at);
            }
        }
        let Some(lock)=self.cell_lock.as_ref() else{return};
        let p=&lock.parent;
        let Some(slot)=self.slots.get(lock.key.0 as usize) else{return};
        if p.handle.subject!=self.subject || !slot.inside_now || slot.st!=St::Ready ||
           !self.drawn.iter().any(|(k,a)|*k==lock.key && *a>=0.95) {return}
        let mut m=sar::Motion::rest(p.profile);
        if p.profile.muscle(){
            if fu.sarc[0][3]>0. {
                m.period=fu.sarc[0][3] as f64;m.phase=fu.sarc[1][0] as f64;
                m.duty=fu.sarc[1][1] as f64;m.stroke=fu.sarc[4][0] as f64;
                m.half=fu.sarc[2][0] as f64;m.thin=fu.sarc[2][1] as f64;m.bare=fu.sarc[2][2] as f64;
                m.pitch=fu.sarc[2][3] as f64;
            }else if p.profile.surface=="cardiac_myocyte"{
                m.period=crate::heart::period_nm(self.heart_strain)as f64;
                m.phase=phase as f64*4.;m.duty=(self.heart_strain as f64*1.5).clamp(0.,0.31);
            }
        }
        let pose=self.moving.filter(|(n,_)|slot.node==*n).map(|(_,f)|f.columns);
        // Wait for a complete authenticated set before swapping out the
        // envelopes. Packed instance rows already include the sole pose.
        let site=if width<700. || lock.crista{lock.anchor.unwrap_or(p.site(6))}else{p.site(5)};
        let cam_axis=|v:V3| {
            let dot=|a:[f32;4]| v.x*a[0]as f64+v.y*a[1]as f64+v.z*a[2]as f64;
            v3(dot(fu.right),dot(fu.up),-dot(fu.fwd))/width
        };
        let focus=cam.focus;
        let centre=cam_axis(spatial::relative(p,site,focus,pose));
        let rim=cam_axis(spatial::relative(p,p.site(6),focus,pose));
        if centre.len().min(rim.len())>if width<700.{0.85}else{2.2}{return}
        let camera=|a:[f32;4]|v3(a[0]as f64,a[1]as f64,a[2]as f64);
        let row=|v:V3| [v.x as f32,v.y as f32,v.z as f32,0.];
        let loaded=if width<=300.00001 && lock.anchor.is_some() && centre.len()<=0.85{
            self.molecules.frame(p,site,lock.crista,&lock.selection,m,&molecular::View{
                focus,width,aspect,pose,axes:[camera(fu.right),camera(fu.up),-camera(fu.fwd)]
            })
        }else{None};
        let (mut data,emitted,molecular_info)=if let Some(frame)=loaded{
            let count=frame.rows.len()/5;
            (frame.rows,count,Some(frame.info))
        }else{
        let (scene,original)=spatial::generate(p,width,m,lock.crista);
        if scene.clipped || scene.shapes.is_empty(){return}
        let offset=if width<700. && centre.len()<=0.85{site-original}else{V3::ZERO};
        let mut data=Vec::<[f32;4]>::with_capacity(scene.shapes.len()*5);
        for shape in &scene.shapes{
            let at=cam_axis(spatial::relative(p,shape.at+offset,focus,pose));
            let radii=shape.radii.arr();
            let axes:[V3;3]=std::array::from_fn(|i|cam_axis(spatial::transport(p.direction(shape.axes[i])*radii[i],pose)));
            let ex=axes.iter().map(|a|a.x*a.x).sum::<f64>().sqrt();
            let ey=axes.iter().map(|a|a.y*a.y).sum::<f64>().sqrt();
            if at.x.abs()>0.5+ex || at.y.abs()>0.5/aspect+ey || at.z.abs()>1.5 {continue}
            data.extend([row(at),row(axes[0]),row(axes[1]),row(axes[2]),[shape.rgb[0],shape.rgb[1],shape.rgb[2],1.]]);
        }
        (data,scene.shapes.len(),None)
        };
        if data.is_empty(){return}
        self.cell_count=(data.len()/5)as u32;
        // A coplanar pair of calibration ticks at a known physical separation,
        // projected by the same vertex pipeline. Excluded from specimen counts.
        let scale=if width<175.{20.}else if width<700.{50.}else if width<4000.{500.}else{1000.};
        let line=scale/width;
        let px=1./self.view_px_w.max(320.);
        for (x,rx,ry) in [(-0.45,1.5*px,6.*px),(-0.45+line,1.5*px,6.*px),(-0.45+line/2.,line/2.,1.25*px)]{
            data.extend([row(v3(x,-0.40/aspect,2.)),row(v3(rx,0.,0.)),row(v3(0.,ry,0.)),row(v3(0.,0.,px)),[3.,0.,0.,1.]]);
        }
        let buffer=self.cell_buffer.get_or_insert_with(||self.device.create_buffer(&wgpu::BufferDescriptor{
            label:Some("anchored cell impostors"),size:(molecular::MAX as u64+3)*80,
            usage:wgpu::BufferUsages::VERTEX|wgpu::BufferUsages::COPY_DST,mapped_at_creation:false
        }));
        self.queue.write_buffer(buffer,0,bytemuck::cast_slice(&data));
        let level=if width<700.{6}else{5};
        let id=spatial::route(p.profile,level,lock.crista);
        // Do not credit a frame before submission. A separate review
        // receipt is required by the Progress matrix even after submission.
        let weight=((9500.-width)/3800.).clamp(0.,1.) as f32;
        fu.sarc[0][0]=width as f32;fu.sarc[0][1]=aspect as f32;fu.sarc[0][2]=weight;
        self.section_weight=weight;
        let label=if lock.crista{"Crista · ATP synthase"}else if p.profile.muscle(){
            if p.profile.surface=="cardiac_myocyte"{"Cardiac actomyosin"}else{"Skeletal actomyosin"}
        }else if level==5{"Organelle cutaway"}else{match p.profile.surface{
           "hepatic_er"=>"Smooth ER enzymes","lamellar"=>"Surfactant layers",
           "active_zone"=>"Presynaptic membrane","slit_diaphragm"=>"Slit diaphragm",
           "brush_border"=>"Apical membrane",_=>"Membrane section"}};
        let label=if level==6 {
            match (lock.selection.as_str(),p.profile.kind) {
                ("muscle_nachr",_) => "Muscle endplate receptor",
                ("collagen_ii_segment",_) => "Type II collagen fragment",
                ("aggrecan_g1"|"","chondrocyte") => "Aggrecan G1 domain",
                ("klk3"|"","prostatic_secretory_cell") => "KLK3 cargo",
                ("rhodopsin"|"","rod_photoreceptor") => "Rod disc rhodopsin",
                ("nav17"|"","myelinated_axon") => "Sensory axon NaV1.7 proxy",
                _ => label
            }
        }else{label};
        self.readout=Some(format!("{label} · {} · generated 3D · illustrative",p.profile.kind.replace('_'," ")));
        let real=molecular_info.is_some();
        if let Some(info)=&molecular_info{
            self.readout=Some(format!("{} · KCMA0001 · PDB-derived · illustrative",info["cell"].as_str().unwrap_or("").replace('_'," ")));
        }
        self.cell_status=Some(serde_json::json!({
          "id":id,"version":cell::VERSION,"level":level,"mode":"anchored","row":p.profile.row,"handle":p.handle,
          "identity":p.seed.to_string(),"rest_site_m":p.world(site).arr(),"node":slot.node,"profile":p.profile.surface,
          "crista":lock.crista,"isoform":sar::isoform(p.profile),"width_m":cam.w(),"weight":weight,
          "inside":true,"emitted_instances":emitted,"drawn_instances":self.cell_count,
          "tier":"illustrative","representation":if real{"KCMA0001"}else{"procedural_envelopes"},"pixel_reviewed":false,"manifest_verified":real,
          "molecular":molecular_info,"molecular_error":self.molecules.error,
          "period_nm":if p.profile.muscle(){Some(m.period)}else{None},
          "parent_generator":p.handle.generator,"parent_version":p.handle.version,
          "display_policy":if real{"whole assemblies, focus first, projected union capped by profile"}else{"one meridional slab; inner membrane only on cristae; lipids 1/16, 1/64, 1/256"},
          "patch":[0,0,0],"method":"instanced_quadrics","primitive_budget":if real{molecular::MAX}else{cell::LIMIT},
          "pose_count":pose.is_some() as u8,"label":label,"scale_nm":scale,
          "site_offset_nm":(centre*width).arr(),"cell_origin_m":p.origin.arr(),
          "cell_kind":match p.profile.surface{"active_zone"=>"pyramidal_neuron","cardiac_myocyte" if p.profile.row=="heart_lv"=>"ventricular_cardiomyocyte",_=>p.profile.kind},
          "compartment":if let Some(comp)=molecular_info.as_ref().and_then(|m|m["templates"][0]["compartment"].as_str()){
              comp
          }else if lock.crista{"cristae"}else{match p.profile.surface{
            "cardiac_myocyte"|"skeletal_myocyte"=>"myofibril","brush_border"=>"apical_brush_border",
            "active_zone"=>"synaptic_terminal","lamellar"=>"lamellar_body","hepatic_er"=>"smooth_er",
            "slit_diaphragm"=>"podocyte_foot_process",_=>if level==5{"cytosol"}else{"plasma_membrane"}}}
        }));
    }

    pub fn assembly_trail(&self)->Option<(usize,Vec<String>)>{
        let s=self.cell_status.as_ref()?;
        Some((s["node"].as_u64()? as usize,vec![s["label"].as_str()?.to_owned()]))
    }

    pub fn draw_sarcomere(&self, pass:&mut wgpu::RenderPass<'_>, frame:&wgpu::BindGroup) -> u32 {
        let Some(pipes)=self.pipes.as_ref() else {return 0};
        if let Some(buf)=self.cell_buffer.as_ref().filter(|_|self.cell_count>0){
            pass.set_pipeline(&pipes.cell_bath);
            pass.set_bind_group(0,frame,&[]);
            pass.draw(0..3,0..1);
            pass.set_pipeline(&pipes.cell_ellipsoids);
            pass.set_vertex_buffer(0,buf.slice(..));
            pass.draw(0..6,0..self.cell_count+3);
            return 2
        }
        pass.set_pipeline(&pipes.sarc);
        pass.set_bind_group(0,frame,&[]);
        pass.draw(0..3,0..1);
        1
    }

    pub fn prepare(&mut self, queue: &wgpu::Queue) {
        if !self.uni_data.is_empty() {
            // Unused z/w of the myoglobin uniform carry cursor pixels during atlas display.
            if let Some([x,y]) = self.request {
                for it in &self.draws {
                    let i = it.uni as usize * UNI_STRIDE as usize;
                    self.uni_data[i+104..i+112].copy_from_slice(bytemuck::cast_slice(&[x as f32, y as f32]));
                    self.uni_data[i+124..i+128].copy_from_slice(&((it.uni + 1) as f32).to_le_bytes());
                }
            }
            queue.write_buffer(&self.uni_buf, 0, &self.uni_data);
        }
    }

    pub fn draw(&self, pass: &mut wgpu::RenderPass<'_>, frame_bg: &wgpu::BindGroup) -> u32 {
        let Some(pipes) = self.pipes.as_ref() else { return 0 };
        // The dermis backdrop is drawn even when no tile is. On the frame where the last skin tiles fade out (a guided zoom
        // leaving skin L4, or one coming into the skin before its tiles are in) the skin plane is still set, so the clear
        // colour is not given the dermis fill (interior_fill leaves it to this backdrop); returning here left one frame of
        // the bare clear colour - black behind the organs.
        if self.draws.is_empty() && self.backdrop_uni.is_none() {
            return 0;
        }
        let mut calls = 0u32;
        let mut cur_kind = 255u8;
        pass.set_bind_group(0, frame_bg, &[]);
        if let Some(u) = self.backdrop_uni {
            // The solid macro pass runs first. Empty-depth-only fill left
            // its muscle visible between fibroblasts on thin skin. Restore
            // reverse-Z far depth only on covered L4 dermal pixels. The
            // shader still discards rays into air. Keep the original path
            // for L3, transitions, adjacent organs and unloaded tiles.
            let occupied = self.slots.iter().any(|s| {
                s.surface && s.st == St::Ready && s.inside_now && s.drawn_tiles > 0
                    && s.weight >= 0.99 && self.specs[s.spec].id == "skin.l4.epidermis_cells"
            });
            pass.set_pipeline(if occupied { &pipes.collagen } else { &pipes.backdrop });
            pass.set_bind_group(1, &self.uni_bg, &[u * UNI_STRIDE as u32]);
            pass.draw(0..3, 0..1);
            calls += 1;
        }
        for it in &self.draws {
            let Some(tile) = self.tiles.get(&it.key) else { continue };
            let part = &tile.parts[it.part];
            let slot = &self.slots[it.key.0 as usize];
            // Keep the normal atomic depth picker for hover probes.
            // A bending tuft is not an ellipsoid. Keep its real surface depth
            // during clearance instead of computing a per-fragment sphere cap.
            let moving_tuft = part.template.as_deref() == Some("cilia_tuft");
            let pipeline = if self.request.is_none() && it.kind == 1 &&
                matches!(self.specs[slot.spec].id.as_str(),"tissue.liver.l4"|"tissue.lymphoid.l4"|"tissue.airway.l4"|"tissue.airway_small.l4") {
                5
            } else if self.request.is_none() && (moving_tuft || part.template.as_deref() == Some("lamina_slab")) {
                4
            } else {
                it.kind
            };
            if pipeline != cur_kind {
                cur_kind = pipeline;
                pass.set_pipeline(match pipeline {
                    5 => &pipes.geom_idle,
                    4 => &pipes.lamina,
                    0 => &pipes.mesh,
                    1 => &pipes.geom,
                    3 => &pipes.hair,
                    _ => &pipes.sph,
                });
            }
            pass.set_bind_group(1, &self.uni_bg, &[it.uni * UNI_STRIDE as u32]);
            match part.prim {
                Pk::Mesh => {
                    let Some(t) = part.template.as_ref().and_then(|n| slot.templates.get(n)) else { continue };
                    let (Some(vb0), Some(ib0)) = (t.vb.as_ref(), t.ib.as_ref()) else { continue };
                    let (vb, ib, n_idx) = match (it.lod as usize).checked_sub(1).and_then(|l| t.lods.get(l)) {
                        Some((v, i, n)) => (v, i, *n),
                        None => (vb0, ib0, t.n_idx),
                    };
                    pass.set_vertex_buffer(0, vb.slice(..));
                    pass.set_index_buffer(ib.slice(..), wgpu::IndexFormat::Uint32);
                    if let (Some(wall),Some((cut,total)))=(&part.wall,it.wall_draw) {
                        pass.set_vertex_buffer(1,wall.visible.slice(..));
                        let split = if self.request.is_none() {cut} else {total};
                        if split>0 {
                            pass.draw_indexed(0..n_idx,0,0..split);
                            calls+=1;
                        }
                        if split<total {
                            if it.opaque_media {
                                pass.set_pipeline(&pipes.media);
                                cur_kind = 5;
                            } else {
                                pass.set_pipeline(&pipes.lamina);
                                cur_kind = 4;
                            }
                            pass.draw_indexed(0..n_idx,0,split..total);
                            calls+=1;
                        }
                    } else {
                        pass.set_vertex_buffer(1, tile.buf.slice(part.inst.0..part.inst.0 + part.inst.1));
                        pass.draw_indexed(0..n_idx, 0, 0..part.count);
                        calls += 1;
                    }
                }
                Pk::Tube | Pk::Sheet => {
                    if part.idx.1 == 0 {
                        continue;
                    }
                    if self.profile.is_some() && part.kind_id == crate::tissue_finish::FLORA {
                        if let Some(sample)=self.flora_tiles.get(&(it.key,it.part)){
                            if let Some((v,i,n))=&sample.buffers {
                                pass.set_vertex_buffer(0,v.slice(..));
                                pass.set_index_buffer(i.slice(..),wgpu::IndexFormat::Uint32);
                                pass.draw_indexed(0..*n,0,0..1);
                                calls+=1;
                            }
                            continue;
                        }
                    }
                    pass.set_vertex_buffer(0, tile.buf.slice(part.verts.0..part.verts.0 + part.verts.1));
                    pass.set_index_buffer(tile.buf.slice(part.idx.0..part.idx.0 + part.idx.1 as u64 * 4), wgpu::IndexFormat::Uint32);
                    pass.draw_indexed(0..part.idx.1, 0, 0..1);
                    calls += 1;
                }
                Pk::Spheres => {
                    let Some(bg) = part.bind.as_ref() else { continue };
                    let beads = part.template.as_ref().and_then(|n| slot.templates.get(n)).and_then(|t| t.beads.as_ref()).map(|b| b.1).unwrap_or(1);
                    pass.set_bind_group(2, bg, &[]);
                    pass.draw(0..6 * beads, 0..part.count);
                    calls += 1;
                }
            }
        }
        for &(si,uni) in &self.remodel.visible {
            let layer = &self.remodel.layers[&si];
            if let Some((instances,v,i,n,count))=&layer.buffers {
                pass.set_pipeline(if layer.film_only { &pipes.film } else { &pipes.mesh });
                pass.set_bind_group(1,&self.uni_bg,&[uni*UNI_STRIDE as u32]);
                pass.set_vertex_buffer(0,v.slice(..));
                pass.set_vertex_buffer(1,instances.slice(..));
                pass.set_index_buffer(i.slice(..),wgpu::IndexFormat::Uint32);
                pass.draw_indexed(0..*n,0,0..*count);
                calls+=1;
            }
        }
        if let (Some(uni),Some((instances,v,i,n,count)))=(self.traffic.uni,&self.traffic.gpu){
            pass.set_pipeline(&pipes.mesh);
            pass.set_bind_group(1,&self.uni_bg,&[uni*UNI_STRIDE as u32]);
            pass.set_vertex_buffer(0,v.slice(..));
            pass.set_vertex_buffer(1,instances.slice(..));
            pass.set_index_buffer(i.slice(..),wgpu::IndexFormat::Uint32);
            pass.draw_indexed(0..*n,0,0..*count);
            calls+=1;
        }
        calls
    }

    // ----------------------------------------------------------------------------------------------------------- picking

    /// Nearest generated thing along a world ray (f64): (t, label with tier). Bounding spheres per instance / polyline /
    /// sheet piece, after a slab test of the tile box.
    pub fn pick(&self, o: V3, dir: V3) -> Option<(f64, String, String)> {
        let (o, dir, distance_scale) = if let Some((_, motion)) = self.moving {
            let [x,y,z] = self.last_focus;
            let translated = motion.rest_vector([o.x-x,o.y-y,o.z-z]);
            let ray = motion.rest_vector([dir.x,dir.y,dir.z]);
            let ray = v3(ray[0],ray[1],ray[2]);
            let scale = ray.len().max(1e-15);
            (v3(x+translated[0],y+translated[1],z+translated[2]),ray*(1./scale),scale)
        } else { (o,dir,1.) };
        if let Some((distance,label,kind))=self.traffic.pick(o.arr(),dir.arr()){
            return Some((distance/distance_scale,label,kind));
        }
        let mut best: Option<(f64, &PartGpu, usize)> = None;
        for (key, alpha) in &self.drawn {
            if *alpha < 0.5 {
                continue;
            }
            let Some(tile) = self.tiles.get(key) else { continue };
            // slab test
            let (mut t0, mut t1) = (0.0f64, f64::INFINITY);
            let oo = [o.x, o.y, o.z];
            let dd = [dir.x, dir.y, dir.z];
            let mut miss = false;
            for a in 0..3 {
                let (lo, hi) = (tile.corner[a], tile.corner[a] + tile.edge);
                if dd[a].abs() < 1e-30 {
                    if oo[a] < lo || oo[a] > hi {
                        miss = true;
                        break;
                    }
                } else {
                    let (mut a0, mut a1) = ((lo - oo[a]) / dd[a], (hi - oo[a]) / dd[a]);
                    if a0 > a1 {
                        std::mem::swap(&mut a0, &mut a1);
                    }
                    t0 = t0.max(a0);
                    t1 = t1.min(a1);
                }
            }
            if miss || t0 > t1 {
                continue;
            }
            if let Some(b) = &best {
                if t0 > b.0 {
                    continue;
                }
            }
            let oc = [o.x - tile.corner[0], o.y - tile.corner[1], o.z - tile.corner[2]];
            for part in &tile.parts {
                // These bounds generate a cut surface only. Ray tests
                // must still resolve the actual cells and tubes inside.
                if matches!(part.kind_id.as_str(), crate::tissue_finish::FLORA |
                    "capsule_basement_membrane" | "interstitial_bone_matrix" |
                    "seminiferous_epithelium" | "myofibril_section" | "perimysial_section" |
                    "interterritorial_matrix" | "perimysial_matrix") { continue; }
                for s in part.pick.chunks_exact(4) {
                    let c = [s[0] as f64, s[1] as f64, s[2] as f64];
                    let r = s[3] as f64;
                    let l = [c[0] - oc[0], c[1] - oc[1], c[2] - oc[2]];
                    let tca = l[0] * dd[0] + l[1] * dd[1] + l[2] * dd[2];
                    let d2 = l[0] * l[0] + l[1] * l[1] + l[2] * l[2] - tca * tca;
                    if d2 > r * r {
                        continue;
                    }
                    let thc = (r * r - d2).sqrt();
                    let t = tca - thc;
                    let t = if t > 0.0 { t } else { tca + thc };
                    if t > 0.0 && best.as_ref().map(|b| t < b.0).unwrap_or(true) {
                        best = Some((t, part, key.0 as usize));
                    }
                }
            }
        }
        // Deep in the fluid the anatomical pick can be centimetres
        // behind the view. Label only rays that also pass through free CSF
        // at the focal plane, away from the longest illustrative fronds.
        if self.csf_lumen(self.last_focus_v3(), None).is_some_and(|(_, gap)| gap > 1.6e-4) {
            let t = (self.last_focus_v3() - o).dot(dir);
            if t > 0.0 && self.csf_lumen(o + dir * t, None).is_some_and(|(_, gap)| gap > 1.6e-4) {
                return Some((t, "Cerebrospinal fluid · illustrative".into(), "tissue.csf|csf_lumen".into()));
            }
        }
        best.map(|(distance,part,slot)| {
            // Keep the generator family with the picked kind. The same kind can
            // mean different cells in two organs, even within the same frame.
            let family = spec_family(&self.specs[self.slots[slot].spec].id);
            (distance / distance_scale, format!("{} \u{b7} {}", part.label, part.tier.name()),
             format!("{family}|{}", part.kind_id))
        })
    }

    // ------------------------------------------------------------------------------------------------------------ stats

    /// A direct landing can skip the entire macro envelope. Retain the
    /// last presentation until this generator and node draw, even when a
    /// neighbouring slot is already resident. Subject changes call reset().
    pub fn begin_detail_jump(&mut self, target: &str, node: usize) -> bool {
        self.section_jump = None;
        if !self.enabled || self.pose_block {
            return false;
        }
        // L5 overlays (e.g. sarcomeres) must wait for their own tiles,
        // even if the underlying L4 slot is already visible.
        let Some(spec) = self.specs.iter().position(|s| s.id == target && s.level >= 3) else {
            return false;
        };
        // Start the destination search next tick instead of waiting for
        // the six-frame background scan. Keep the existing timeout.
        self.last_trigger = self.frame_no.saturating_sub(6);
        self.section_jump = Some((spec, node, now_ms() + SECTION_TIMEOUT_MS, None));
        true
    }

    /// Only an occupied eye section may supply a previous frame. Never
    /// retain it over a free dive or a different subject.
    pub fn begin_eye_jump(&mut self, target: &str, node: usize) -> bool {
        self.section_jump = None;
        let eye = |id: &str| matches!(spec_family(id), "tissue.retina" | "tissue.central_retina"
            | "tissue.optic_disc" | "tissue.trabecular_meshwork");
        if !eye(target) || !self.slots.iter().any(|s| s.inside_now && s.weight > 0.8
            && s.drawn_tiles != 0 && eye(&self.specs[s.spec].id)) {
            return false;
        }
        if let Some(spec) = self.specs.iter().position(|s| s.id == target) {
            self.section_jump = Some((spec, node, now_ms() + SECTION_TIMEOUT_MS, None));
        }
        self.hold_section_frame()
    }

    // The liver probe runs *before* begin_detail_jump. Retain an existing
    // cell view during a targeted 12 cm overview and the subsequent dive.
    pub fn guide_preview(&self, goal: V3, width: f64) -> Option<(V3, f64)> {
        if let Some((old, deadline)) = self.liver_preview {
            return (width < 0.004 && (goal - old).len() < 0.02).then_some((goal, deadline));
        }
        if (width - 0.12).abs() > 1e-6 || !self.enabled || self.pose_block
            || !self.slots.iter().any(|s| s.inside_now && s.weight > 0.8
                && s.drawn_tiles > 0 && self.specs[s.spec].id.ends_with(".l4")) {
            return None;
        }
        let cands = self.cands.as_ref()?;
        let i = self.specs.iter().position(|s| s.id == "tissue.liver.l4")?;
        let target = cands[i].iter().any(|c| goal.x >= c.lo.x && goal.x <= c.hi.x
            && goal.y >= c.lo.y && goal.y <= c.hi.y && goal.z >= c.lo.z && goal.z <= c.hi.z);
        target.then(|| (goal, now_ms() + 20_000.))
    }

    pub fn hold_section_frame(&self) -> bool {
        self.liver_preview.is_some() || self.section_jump.is_some()
    }

    pub fn stats_json(&self) -> String {
        let q = |v: &Vec<f32>| -> (f64, f64, f64, usize) {
            if v.is_empty() {
                return (0.0, 0.0, 0.0, 0);
            }
            let mut s = v.clone();
            s.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            let at = |p: f64| s[((s.len() - 1) as f64 * p).round() as usize] as f64;
            (at(0.5), at(0.95), *s.last().unwrap() as f64, s.len())
        };
        let mut gens = vec![];
        for (i, sp) in self.specs.iter().enumerate() {
            let (med, p95, max, n) = self.gen_ms.get(&i).map(&q).unwrap_or((0.0, 0.0, 0.0, 0));
            let slots: Vec<String> = self
                .slots
                .iter()
                .enumerate()
                .filter(|(_, s)| s.spec == i)
                .map(|(si, s)| {
                    let st = match &s.st {
                        St::Loading => "loading".to_string(),
                        St::Ready => "ready".to_string(),
                        St::Failed(m) => format!("failed: {m}"),
                        St::Gone => "unloaded".to_string(),
                    };
                    format!("{{\"slot\":{},\"node\":{},\"state\":{},\"weight\":{:.3},\"inside\":{},\"inside_field\":{}}}", si, s.node, crate::body::js(&st), s.weight, s.inside_now, crate::body::js(if s.inside_is_sd { "signed_distance" } else { "wall_depth" }))
                })
                .collect();
            gens.push(format!(
                "{{\"id\":{},\"version\":{},\"tile_edge_m\":{},\"gen_ms_median\":{:.3},\"gen_ms_p95\":{:.3},\"gen_ms_max\":{:.3},\"tiles_generated\":{},\"drawn_instances\":{},\"slots\":[{}]}}",
                crate::body::js(&sp.id), sp.version, sp.tile_edge_m, med, p95, max, n, self.stats.spec_inst.get(i).copied().unwrap_or(0), slots.join(",")
            ));
        }
        let mut rbc_v_sum = 0.0f64;
        let mut rbc_n = 0u64;
        for (key, alpha) in &self.drawn {
            if *alpha <= 0.1 {
                continue;
            }
            if let Some(tile) = self.tiles.get(key) {
                for p in &tile.parts {
                    if p.rbc_flow_count > 0 && p.rbc_speed_mean > 0.0 {
                        rbc_v_sum += p.rbc_speed_mean as f64 * p.rbc_flow_count as f64;
                        rbc_n += p.rbc_flow_count as u64;
                    }
                }
            }
        }
        let flow_scale = self.active_flow_scale();
        let rbc_v_mean = if rbc_n > 0 { (rbc_v_sum / rbc_n as f64) * flow_scale } else { 0.0 };
        let rbc_scen = if let Some((_, label)) = &self.oxygen_live {
            label.as_str()
        } else if self.oxygen_on && self.oxygen_scenario != OxygenScenario::Normal {
            match self.oxygen_scenario {
                OxygenScenario::Reduced => "Reduced flow",
                OxygenScenario::Severe => "Severe ischaemia",
                OxygenScenario::Normal => "",
            }
        } else {
            ""
        };
        let st = &self.stats;
        format!(
            "{{\"assembly\":{},\"eye_hold\":{},\"section_hold\":{},\"frame_fill\":{:.3},\"wanted\":{},\"ready\":{},\"drawn_tiles\":{},\"empty_tiles\":{},\"fading_tiles\":{},\"budget_skipped_tiles\":{},\"instances\":{},\"draws\":{},\"requested_total\":{},\"cancelled_total\":{},\"received_total\":{},\"outstanding\":{},\"budget_violations\":{},\"upload_ms\":{:.3},\"upload_ms_max\":{:.3},\"cache_tiles\":{},\"cache_mb\":{:.2},\"evicted\":{},\"dropped_far\":{},\"unloaded\":{},\"reloaded\":{},\"live_slots\":{},\"weight\":{:.3},\"rbc_speed_mean_m_s\":{:.6},\"rbc_flow_instances\":{},\"rbc_clock_scale\":{:.4},\"rbc_flow_scale\":{:.2},\"rbc_scenario\":{},\"tmpl_tris\":{},\"tmpl_lod_draws\":[{},{},{}],\"readout\":{},\"notes\":[{}],\"gens\":[{}]}}",
            self.cell_status.as_ref().map_or_else(||"null".to_owned(),|s|s.to_string()),
            self.section_jump.is_some_and(|(spec, ..)| matches!(spec_family(&self.specs[spec].id),
                "tissue.retina" | "tissue.central_retina" | "tissue.optic_disc" | "tissue.trabecular_meshwork")),
            self.hold_section_frame(), self.frame_fill, st.wanted, st.ready, st.drawn_tiles, st.empty_tiles, st.fading_tiles, st.budget_skipped_tiles,
            st.instances, st.draws, st.requested_total, st.cancelled_total, st.received_total, self.reqs.len() + self.uploads.len(), st.budget_violations,
            st.upload_ms_frame, st.upload_ms_max, st.cache_tiles, st.cache_mb, st.evicted_total, st.dropped_far, st.unloaded, st.reloaded, self.slots.iter().filter(|x| x.st != St::Gone).count(), st.weight,
            rbc_v_mean, rbc_n, self.rbc_clock_scale(), flow_scale, crate::body::js(rbc_scen),
            self.tmpl_tris, self.tmpl_lod_draws[0], self.tmpl_lod_draws[1], self.tmpl_lod_draws[2],
            self.readout.as_ref().map(|s| crate::body::js(s)).unwrap_or_else(|| "null".into()),
            self.notes.iter().rev().take(5).map(|s| crate::body::js(s)).collect::<Vec<_>>().join(","),
            gens.join(",")
        )
    }

    pub fn reset_stats(&mut self) {
        self.stats.upload_ms_max = 0.0;
    }

    /// Current L1->L4 drug overlay state + active organ legend numbers as JSON.
    pub fn drug_state_json(&self) -> String {
        let mut liv_drawn = 0usize;
        let mut kid_drawn = 0usize;
        for s in &self.slots {
            if s.st == St::Ready && s.drawn_tiles > 0 {
                match self.specs[s.spec].id.as_str() {
                    "tissue.liver.l4" => liv_drawn += s.drawn_tiles,
                    "kidney.l4.glomerulus_and_tubule_wall" => kid_drawn += s.drawn_tiles,
                    _ => {}
                }
            }
        }
        let is_liver = if liv_drawn > 0 && kid_drawn == 0 {
            true
        } else if kid_drawn > 0 && liv_drawn == 0 {
            false
        } else {
            self.drug_compound == DrugCompound::Propranolol
        };
        let organ = if is_liver { "liver" } else { "kidney" };
        let male = self.subject.starts_with("male");
        let fmt_vec = |v: &[f64]| -> String {
            let mut s = String::from("[");
            for (i, x) in v.iter().enumerate() {
                if i > 0 { s.push(','); }
                s.push_str(&format!("{:.4}", x));
            }
            s.push(']');
            s
        };
        if let Some(spec) = &self.drug_custom {
            let cev = viewer_eval_custom(spec, is_liver, male, self.drug_time_s);
            let ev = cev.eval;
            let (st_h, sp, sl, sk) = sample_custom_curves_12h(spec, male);
            let warns: Vec<String> = cev.warnings.iter().map(|w| crate::body::js(w)).collect();
            let route_tag = if spec.route == "oral" { "PO" } else { "IV" };
            let lbl = format!("{} ({:.0} mg {})", spec.name, spec.dose_mg, route_tag);
            format!(
                "{{\"on\":{},\"custom\":true,\"validation_status\":{},\"validation_label\":{},\"compound\":\"custom\",\"label\":{},\"time_s\":{:.1},\"playing\":{},\"rate\":{:.1},\"subject\":{},\"organ\":{},\"liver_tiles\":{},\"kidney_tiles\":{},\"c_p_in\":{:.5},\"cell_scale\":{:.5},\"lambda_cap\":{:.4},\"lambda_cell\":{:.4},\"c_ref\":{:.5},\"c_max_plasma\":{:.4},\"c_max_cell\":{:.4},\"organ_extraction\":{:.4},\"t_half_h\":{:.3},\"cl_tot_mL_min\":{:.2},\"cl_h_mL_min\":{:.2},\"cl_r_mL_min\":{:.2},\"f_oral\":{:.3},\"cmax_mg_l\":{:.4},\"tmax_h\":{:.3},\"auc_inf_mg_h_l\":{:.3},\"flow_scale\":{:.3},\"flow_scale_hepatic\":{:.3},\"flow_scale_renal\":{:.3},\"gfr_mL_min\":{:.1},\"warnings\":[{}],\"spark_t_h\":{},\"spark_p\":{},\"spark_liv\":{},\"spark_kid\":{}}}",
                self.drug_on,
                crate::body::js(cev.validation_status),
                crate::body::js(&cev.validation_label),
                crate::body::js(&lbl),
                self.drug_time_s,
                self.drug_playing,
                self.drug_rate,
                crate::body::js(&self.subject),
                crate::body::js(organ),
                liv_drawn,
                kid_drawn,
                ev.c_p_in_mg_l,
                ev.cell_scale_mg_l,
                ev.lambda_cap,
                ev.lambda_cell,
                ev.c_ref_mg_l,
                ev.c_max_plasma_mg_l,
                ev.c_max_cell_mg_l,
                ev.organ_extraction,
                ev.t_half_h,
                cev.cl_tot_mL_min,
                cev.cl_h_mL_min,
                cev.cl_r_mL_min,
                cev.f_oral,
                cev.cmax_mg_l,
                cev.tmax_h,
                cev.auc_inf_mg_h_l,
                cev.flow_scale,
                cev.flow_scale_hepatic,
                cev.flow_scale_renal,
                cev.gfr_mL_min,
                warns.join(","),
                fmt_vec(&st_h),
                fmt_vec(&sp),
                fmt_vec(&sl),
                fmt_vec(&sk),
            )
        } else {
            let ev = viewer_eval(self.drug_compound, is_liver, male, self.drug_time_s);
            let mut sp = Vec::with_capacity(25);
            let mut sl = Vec::with_capacity(25);
            let mut sk = Vec::with_capacity(25);
            let mut st_h = Vec::with_capacity(25);
            for k in 0..=24 {
                let th = 0.5 * (k as f64);
                let ts = th * 3600.0;
                let el = viewer_eval(self.drug_compound, true, male, ts);
                let ek = viewer_eval(self.drug_compound, false, male, ts);
                st_h.push(th);
                sp.push(el.c_p_in_mg_l);
                sl.push(el.cell_scale_mg_l);
                sk.push(ek.cell_scale_mg_l);
            }
            format!(
                "{{\"on\":{},\"custom\":false,\"validation_label\":\"\",\"compound\":{},\"label\":{},\"time_s\":{:.1},\"playing\":{},\"rate\":{:.1},\"subject\":{},\"organ\":{},\"liver_tiles\":{},\"kidney_tiles\":{},\"c_p_in\":{:.5},\"cell_scale\":{:.5},\"lambda_cap\":{:.4},\"lambda_cell\":{:.4},\"c_ref\":{:.5},\"c_max_plasma\":{:.4},\"c_max_cell\":{:.4},\"organ_extraction\":{:.4},\"t_half_h\":{:.3},\"flow_scale\":1.0,\"warnings\":[],\"spark_t_h\":{},\"spark_p\":{},\"spark_liv\":{},\"spark_kid\":{}}}",
                self.drug_on,
                crate::body::js(self.drug_compound.id()),
                crate::body::js(self.drug_compound.label()),
                self.drug_time_s,
                self.drug_playing,
                self.drug_rate,
                crate::body::js(&self.subject),
                crate::body::js(organ),
                liv_drawn,
                kid_drawn,
                ev.c_p_in_mg_l,
                ev.cell_scale_mg_l,
                ev.lambda_cap,
                ev.lambda_cell,
                ev.c_ref_mg_l,
                ev.c_max_plasma_mg_l,
                ev.c_max_cell_mg_l,
                ev.organ_extraction,
                ev.t_half_h,
                fmt_vec(&st_h),
                fmt_vec(&sp),
                fmt_vec(&sl),
                fmt_vec(&sk),
            )
        }
    }

    /// Current L1->L4 oxygen layer state + active organ PO2/SvO2/hypoxia numbers as JSON.
    pub fn oxygen_state_json(&self) -> String {
        let mut active_org: Option<(OxygenOrgan, usize)> = None;
        let mut o2_tiles = 0usize;
        let mut active_sid = String::new();
        for s in &self.slots {
            if s.st == St::Ready && s.drawn_tiles > 0 {
                if let Some(org) = OxygenOrgan::from_generator_id(&self.specs[s.spec].id) {
                    o2_tiles += s.drawn_tiles;
                    if active_org.map_or(true, |(_, n)| s.drawn_tiles > n) {
                        active_org = Some((org, s.drawn_tiles));
                        // the structure id (last part of the package path in "subject/pkg/signed_distance")
                        active_sid = s.sd_key.rsplit('/').nth(1).unwrap_or("").to_string();
                    }
                }
            }
        }
        let org = active_org.map(|(o, _)| o).unwrap_or(OxygenOrgan::Liver);
        let male = self.subject.starts_with("male");
        let ev = self.eval_o2_now(org, male);
        let (sc_id, sc_label, demand, hct) = match &self.oxygen_live {
            Some((d, label)) => ("live".to_string(), label.clone(), ev.demand_scale, d.hct.unwrap_or(if male { 0.43 } else { 0.38 })),
            None => (self.oxygen_scenario.id().to_string(), self.oxygen_scenario.label().to_string(), 1.0, if male { 0.43 } else { 0.38 }),
        };
        format!(
            "{{\"on\":{},\"scenario\":{},\"scenario_label\":{},\"live\":{},\"structure\":{},\"demand_scale\":{:.2},\"hct\":{:.3},\"flow_scale\":{:.2},\"subject\":{},\"organ\":{},\"organ_label\":{},\"o2_tiles\":{},\"p_cap_in\":{:.2},\"p_cap_out\":{:.2},\"so2_in_pct\":{:.1},\"so2_venous_pct\":{:.1},\"tissue_po2_mean\":{:.2},\"tissue_po2_inlet\":{:.2},\"tissue_po2_outlet\":{:.2},\"hypoxic_frac_10\":{:.4},\"severe_frac_5\":{:.4},\"aerobic_viable_frac\":{:.4},\"mb_p_fac\":{:.2},\"mb_sat_mean_pct\":{:.1}}}",
            self.oxygen_on,
            crate::body::js(&sc_id),
            crate::body::js(&sc_label),
            self.oxygen_live.is_some(),
            crate::body::js(&active_sid),
            demand,
            hct,
            ev.flow_scale,
            crate::body::js(&self.subject),
            crate::body::js(org.id()),
            crate::body::js(org.label()),
            o2_tiles,
            ev.p_cap_in_mmhg,
            ev.p_cap_out_mmhg,
            ev.so2_in_pct,
            ev.so2_venous_pct,
            ev.tissue_po2_mean_mmhg,
            ev.tissue_po2_inlet_mmhg,
            ev.tissue_po2_outlet_mmhg,
            ev.hypoxic_frac_10,
            ev.severe_frac_5,
            ev.aerobic_viable_frac,
            ev.mb_p_fac_mmhg,
            ev.mb_sat_mean_pct,
        )
    }
}

fn fmt_count(n: f64) -> String {
    if n >= 1e9 {
        format!("{:.1} billion", n / 1e9)
    } else if n >= 1e6 {
        format!("{:.1} million", n / 1e6)
    } else if n >= 1e3 {
        format!("{:.0} thousand", n / 1e3)
    } else {
        format!("{n:.0}")
    }
}

#[cfg(test)]
mod tests {
    use super::Detail;

    #[test]
    fn retained_lumen_field_does_not_follow_camera_home() {
        let active = Detail::lumen_readout_active;
        // The probe may still be in a cached uterine field when the camera
        // widens. Even a stale nonzero fade must not win over current width.
        for level in [4, 5] {
            assert!(active(level, 30e-6, 6e-4, true, 1., false));
            assert!(!active(level, 30e-6, 6e-4, false, 1., false));
            assert!(!active(level, 30e-6, 6e-4, true, 0., false));
            for w in [6e-4, 0.03, 0.3, 3.8] {
                assert!(!active(level, w, 6e-4, true, 1., false));
                assert!(!active(level, w, 6e-4, false, 0., true));
            }
        }
        assert!(!active(3, 3.8, 0.012, true, 0., false));
        assert!(active(4, 1e-4, 6e-4, false, 0., true));
    }

    #[test]
    fn rbc_clock_freezes_when_patient_deceased_and_resumes_on_revive() {
        let t0 = 12.5;
        let t_alive = Detail::advance_rbc_clock(t0, 0.5, 0.10, 1.0, false, false);
        assert!(t_alive > t0 + 0.04, "alive capillary RBC clock must advance");
        let t_dead = Detail::advance_rbc_clock(t_alive, 10.0, 0.10, 1.0, false, true);
        assert_eq!(t_dead, t_alive, "deceased capillary RBC clock must freeze exactly");
        let t_revived = Detail::advance_rbc_clock(t_dead, 0.5, 0.10, 1.0, false, false);
        assert!(t_revived > t_dead + 0.04, "revived capillary RBC clock must resume");
    }

    #[test]
    fn empty_duct_lumen_replaces_coarse_wall_but_waiting_for_cells_does_not() {
        use super::replaces_coarse_wall;
        assert!(replaces_coarse_wall(1.0, 0, true));
        assert!(!replaces_coarse_wall(1.0, 0, false));
        assert!(!replaces_coarse_wall(0.5, 0, true));
        assert!(replaces_coarse_wall(1.0, 1, false));
    }

    #[test]
    fn surface_needs_drawn_tiles_for_trail() {
        // Coarse 16 mm band_map marks skin inside near iris/cortex, but skin draws 0 tiles there.
        assert!(!Detail::trail_eligible(true, true, true, 0, 1.0));
        assert!(Detail::trail_eligible(true, true, true, 4, 1.0));
        // Real organ (non-surface) slots remain eligible while tiles fade in.
        assert!(Detail::trail_eligible(true, true, false, 0, 0.8));
    }

    #[test]
    fn organ_beats_skin_in_trail_and_readout_ranking() {
        let organ_l4 = Detail::slot_rank(false, true, true, 4, 0.96);
        let skin_l4 = Detail::slot_rank(true, true, true, 4, 1.0);
        assert!(organ_l4 > skin_l4);

        let organ_drawn = Detail::slot_rank(false, true, true, 4, 0.5);
        let organ_empty = Detail::slot_rank(false, false, true, 4, 1.0);
        assert!(organ_drawn > organ_empty);
    }
}

// Reuse the last 32 bytes of the existing 256-byte draw record. This
// local dissection uses the same depth, deformation and hit path as the
// host tissue. Zeroed lanes leave every healthy part untouched.
fn traffic_shader() -> String {
    let source=concat!(include_str!("common.wgsl"),include_str!("detail.wgsl"),include_str!("sarcomere.wgsl"));
    source.replace("vein_axis: vec4f,", "vein_axis: vec4f, window: vec4f, track: vec4f,")
        .replace("// a hidden instance collapses",r#"
    // Reserve a display interval in the resident blood file. Never
    // change flow, field values, tracer phases or the immutable slots.
    if du.track.w==2. {
        let delta=du.off.xyz + (anchor+shift)*du.off.w-du.window.xyz;
        let h=length(du.track.xyz);
        let t=du.track.xyz/h;
        let z=dot(delta,t);
        if abs(z)<h && length(delta-z*t)<du.window.w*1.2 {hide=true;}
    }
    // a hidden instance collapses"#)
        .replace("if (du.damage.z>0.) {",r#"
    // A local longitudinal section around the tracked parent lumen.
    // Mode 1: expose lumen. Mode 2: moving blood. Mode 3: cut a small
    // inspection window into the overlying stroma, not a biological void.
    var patent=false;
    if du.track.w>0. {
        let q=in.wpos-contract(du.window.xyz);
        let t=normalize(du.track.xyz);
        let axial=dot(q,t);
        let h=length(du.track.xyz);
        let dr=q-t*clamp(axial,-h,h);
        let rho=length(dr);
        if du.track.w==3. {
            if rho<du.window.w+1.1e-6*du.off.w || length(q)<12.e-6*du.off.w {discard;}
        }else if du.track.w==4. {
            if rho<du.window.w*1.06 {discard;}
        }else if du.track.w==5. {
            if rho<du.window.w {discard;}
        }else if du.track.w==1. || du.track.w==2. {
            patent=rho<du.window.w*1.5;
            if du.track.w==1. && patent && dot(dr,fr.fwd.xyz)<0. {discard;}
        }
    }
    if (du.damage.z>0.) {"#)
        .replace("if (du.damage.w>0. && distance", "if (!patent && du.damage.w>0. && distance")
}
