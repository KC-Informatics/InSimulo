//! The anatomy runtime: subjects, worker-fed LOD streaming, GPU residency, layers, automatic cutaway, picking,
//! selection / hover / breadcrumb / search, subject switching, and the per-frame draw list.
//!
//! Threading: the main (wasm) thread owns all state. Workers (web-src/worker.js, same wasm) fetch + decode + build
//! normals and BVHs; finished meshes arrive as JS objects that this module drains with `kcTake()` under a per-frame
//! time budget, uploads to the arena pages (`BodyGpu::upload`) and keeps a CPU copy (positions, indices, BVH) for
//! picking and the cutaway.

use crate::gpu::{BodyFrame, BodyGpu, Draw, Gpu, InstBody};
use body_core::anatomy::{Anatomy, Layer, LAYER_COUNT, MAT_AREOLA, MAT_CLEAR, MAT_IRIS, MAT_LIMBUS, MAT_PUPIL, MAT_SCLERA, MAT_UVEA};
use body_core::appearance::{Appearance, BodyAgeAppearance};
use body_core::arena::Alloc;
use body_core::camera::{CameraState, FOV_Y};
use body_core::cutaway::{evaluate_ray, merge, plan_reveal, CutState, HitInfo, RayCut, Reveal, DEFAULT_K, REVEAL_MIN};
use body_core::ranges::{self, Want};
use std::collections::{HashMap, HashSet};
use body_core::lod::{choose_lod, dist_to_box, pixel_size};
use body_core::math::{v3, V3};
use body_core::meshproc::MeshCpu;
use body_core::pose::{self as bpose, Affine, BodyPose, N_SEG};
use body_core::pose::pick::PosedMesh;
use body_core::muscles::{BodyMuscles, MaterialFrame, MuscleEntry, MuscleSample};
use std::cell::{Cell, RefCell};
use body_core::subject::BodyBox;
use wasm_bindgen::prelude::*;
use wasm_bindgen::JsCast;

#[wasm_bindgen]
extern "C" {
    /// Ask a worker to fetch + process one LOD glb.
    #[wasm_bindgen(js_name = kcReq)]
    fn kc_req(epoch: u32, node: u32, lod: u32, url: &str);
    /// Pop one finished worker message (object) or undefined.
    #[wasm_bindgen(js_name = kcTake)]
    fn kc_take() -> JsValue;
    /// Range-fetch blocks of lods.bin: bytes [start, end) of `url` hold the blocks listed in `items_json`
    /// ([[node, lod, offset_in_request, vertices, triangles], ...]); `total` is the expected size of lods.bin.
    #[wasm_bindgen(js_name = kcRange)]
    fn kc_range(epoch: u32, gid: u32, url: &str, start: f64, end: f64, items_json: &str, total: f64);
    /// Abort a range request (its undelivered blocks come back as cancelled messages).
    #[wasm_bindgen(js_name = kcCancel)]
    fn kc_cancel(gid: u32);
    /// Start loading another subject (JS fetches index.json + base.bin and calls begin_subject).
    #[wasm_bindgen(js_name = kcLoadSubject)]
    fn kc_load_subject(name: &str);
}

pub const FADE_S: f64 = 0.15;
pub const MAX_INFLIGHT: usize = 8;
pub const CUT_HZ: f64 = 10.0;
pub const BELOW_ANATOMY_W: f64 = 1e-3;

#[derive(Copy, Clone, PartialEq, Eq, Debug)]
pub enum Mode {
    On,
    Ghost,
    Off,
}
impl Mode {
    pub fn name(self) -> &'static str {
        match self {
            Mode::On => "on",
            Mode::Ghost => "ghost",
            Mode::Off => "off",
        }
    }
    pub fn next(self) -> Mode {
        match self {
            Mode::On => Mode::Ghost,
            Mode::Ghost => Mode::Off,
            Mode::Off => Mode::On,
        }
    }
    pub fn parse(s: &str) -> Option<Mode> {
        match s {
            "on" => Some(Mode::On),
            "ghost" => Some(Mode::Ghost),
            "off" => Some(Mode::Off),
            _ => None,
        }
    }
}

struct Res {
    lod: usize,
    v: Alloc,
    i: Alloc,
    n_idx: u32,
    cpu: MeshCpu,
    last_seen: f64,
}

/// generated detail on screen: organ meshes within this box distance of the block fade
const GEN_FADE_RADIUS_M: f64 = 0.03;

#[derive(Clone, Copy, PartialEq)]
pub enum FadeScope {
    Envelope,
    Nearby,
    Section,
}

struct NodeRt {
    res: Vec<Res>,
    /// LOD currently drawn
    cur: Option<usize>,
    /// (LOD fading out, start time)
    fade: Option<(usize, f64)>,
    inflight: Vec<usize>,
    failed: Vec<usize>,
    a_cut: f32,
    wanted: usize,
    px: f64,
    visible: bool,
    /// a detail generator is drawing in place of this mesh (faded for that reason, not cut): still the surface for picking
    gen_cover: bool,
}

impl NodeRt {
    fn new() -> NodeRt {
        NodeRt { res: vec![], cur: None, fade: None, inflight: vec![], failed: vec![], a_cut: 1.0, wanted: 0, px: 0.0, visible: false, gen_cover: false }
    }
    fn res_of(&self, lod: usize) -> Option<&Res> {
        self.res.iter().find(|r| r.lod == lod)
    }
}

/// Body sites per vertex of every skin LOD, from skin_site_lods.bin/json (pipeline/fields/skin_vertex_attrs.py): u16 LE
/// = site_a | site_b << 5 | q << 10 | generic << 15 (strongest site, second site, 32 x its share, 0..16; format_version 1
/// files had 16 x the share, 0..8, and are scaled up on load).
#[derive(Clone, Default)]
pub struct SkinSites {
    /// (lod, vertices, byte offset into data)
    pub blocks: Vec<(usize, usize, usize)>,
    pub data: Vec<u8>,
    /// multiplier that brings q to 32 x the share (2 for format_version 1 files)
    pub q_mul: u32,
}

impl SkinSites {
    pub fn parse(header: &str, data: Vec<u8>) -> Result<SkinSites, String> {
        let v: serde_json::Value = serde_json::from_str(header).map_err(|e| format!("skin_site_lods.json: {e}"))?;
        let lods = v.get("lods").and_then(|x| x.as_array()).ok_or("skin_site_lods.json: no lods list")?;
        let q_mul = if v.get("format_version").and_then(|x| x.as_u64()).unwrap_or(1) >= 2 { 1 } else { 2 };
        let mut blocks = vec![];
        for e in lods {
            let lod = e.get("lod").and_then(|x| x.as_u64()).ok_or("lod entry without lod")? as usize;
            let n = e.get("vertices").and_then(|x| x.as_u64()).ok_or("lod entry without vertices")? as usize;
            let off = e.get("offset").and_then(|x| x.as_u64()).ok_or("lod entry without offset")? as usize;
            if off + 2 * n > data.len() {
                return Err(format!("skin_site_lods.bin is shorter than its header says (lod {lod})"));
            }
            blocks.push((lod, n, off));
        }
        Ok(SkinSites { blocks, data, q_mul })
    }
    fn block(&self, lod: usize, vertices: usize) -> Option<&[u8]> {
        let b = self.blocks.iter().find(|b| b.0 == lod)?;
        if b.1 != vertices {
            return None;
        }
        Some(&self.data[b.2..b.2 + 2 * b.1])
    }
}

pub struct Subject {
    pub sites: Option<SkinSites>,
    /// face landmarks (name -> point, body frame m) for the face colour zones; empty = no zones
    pub landmarks: std::collections::HashMap<String, [f64; 3]>,
    /// skin LODs that got their per-vertex site / skin LODs that did not (count mismatch: uniform tone)
    pub sites_ok: u32,
    pub sites_bad: u32,
    /// at least one skin vertex has a body site (a generic-only site file marks the generic head but leaves the tone uniform)
    pub sites_assigned: bool,
    /// per skin LOD: (lod, per vertex: site index | 0x80 when the vertex belongs to a generic part such as the generic head)
    pub site_cpu: Vec<(usize, Vec<u8>)>,
    pub name: String,
    pub ana: Anatomy,
    rt: Vec<NodeRt>,
    pub epoch: u32,
    pub base_total: usize,
    pub base_done: usize,
    skin: Option<usize>,
    pub t_begin: f64,
    pub t_first_draw: f64,
    pub t_skin: f64,
    pub t_base: f64,
    sel_mask: Vec<bool>,
}

impl Subject {
    fn new(name: &str, ana: Anatomy, epoch: u32, t_begin: f64) -> Subject {
        let n = ana.nodes.len();
        let mut skin: Option<(usize, f64)> = None;
        for i in ana.mesh_nodes() {
            if ana.nodes[i].layer == Layer::Skin {
                let ext = ana.nodes[i].extent();
                let v = ext.x * ext.y * ext.z;
                if skin.map(|s| v > s.1).unwrap_or(true) {
                    skin = Some((i, v));
                }
            }
        }
        let base_total = ana.mesh_nodes().filter(|&i| ana.nodes[i].base.is_some()).count();
        Subject {
            name: name.to_string(),
            rt: (0..n).map(|_| NodeRt::new()).collect(),
            ana,
            epoch,
            base_total,
            base_done: 0,
            skin: skin.map(|s| s.0),
            t_begin,
            t_first_draw: 0.0,
            t_skin: 0.0,
            t_base: 0.0,
            sel_mask: vec![false; n],
            sites: None,
            landmarks: Default::default(),
            sites_ok: 0,
            sites_assigned: false,
            sites_bad: 0,
            site_cpu: vec![],
        }
    }
    pub fn bbox(&self) -> BodyBox {
        BodyBox { min: self.ana.body_min, max: self.ana.body_max }
    }
    fn base_complete(&self) -> bool {
        self.base_total > 0 && self.base_done >= self.base_total
    }
    fn release_all(&mut self, gpu: &mut BodyGpu) {
        for r in self.rt.iter_mut() {
            for x in r.res.drain(..) {
                gpu.release(x.v, x.i);
            }
        }
    }
    /// Bounding box of what is currently resident for a node (own mesh), absolute f64.
    fn own_box(&self, i: usize) -> Option<(V3, V3)> {
        let r = self.rt[i].res.first()?;
        Some((r.cpu.bmin, r.cpu.bmax))
    }
}

struct Msg {
    epoch: u32,
    /// range request this block belongs to (0 = a single .glb request)
    gid: u32,
    cancelled: bool,
    node: usize,
    lod: usize,
    base: bool,
    err: Option<String>,
    pos: Vec<f32>,
    nrm: Vec<f32>,
    idx: Vec<u32>,
    bvh: Vec<u32>,
    meta: Vec<f64>,
}

fn get(o: &JsValue, k: &str) -> JsValue {
    js_sys::Reflect::get(o, &JsValue::from_str(k)).unwrap_or(JsValue::UNDEFINED)
}

fn take_msg() -> Option<Msg> {
    let o = kc_take();
    if o.is_undefined() || o.is_null() {
        return None;
    }
    let num = |k: &str| get(&o, k).as_f64().unwrap_or(0.0);
    let epoch = num("epoch") as u32;
    let node = num("node") as usize;
    let lod = num("lod") as usize;
    let base = get(&o, "base").as_bool().unwrap_or(false);
    let gid = num("gid") as u32;
    let cancelled = get(&o, "cancelled").as_bool().unwrap_or(false);
    let e = get(&o, "err");
    if cancelled {
        return Some(Msg { epoch, gid, cancelled, node, lod, base, err: None, pos: vec![], nrm: vec![], idx: vec![], bvh: vec![], meta: vec![] });
    }
    if let Some(s) = e.as_string() {
        return Some(Msg { epoch, gid, cancelled, node, lod, base, err: Some(s), pos: vec![], nrm: vec![], idx: vec![], bvh: vec![], meta: vec![] });
    }
    let f32s = |k: &str| get(&o, k).unchecked_into::<js_sys::Float32Array>().to_vec();
    let u32s = |k: &str| get(&o, k).unchecked_into::<js_sys::Uint32Array>().to_vec();
    Some(Msg {
        epoch,
        gid,
        cancelled,
        node,
        lod,
        base,
        err: None,
        pos: f32s("pos"),
        nrm: f32s("nrm"),
        idx: u32s("idx"),
        bvh: u32s("bvh"),
        meta: get(&o, "meta").unchecked_into::<js_sys::Float64Array>().to_vec(),
    })
}

#[derive(Default, Clone, Debug)]
pub struct BodyStats {
    pub drawn_nodes: u32,
    pub draw_calls: u32,
    pub tris_drawn: u64,
    pub visible_nodes: u32,
    pub holes: u32,
    pub lagging: u32,
    pub cut_nodes: u32,
    pub resident_lods: u32,
    pub inflight: u32,
    pub queued: u32,
    pub uploaded_total: u64,
    pub evicted_total: u64,
    pub upload_ms_frame: f64,
    pub upload_ms_max: f64,
    pub msgs_total: u64,
    pub errors: u32,
}

/// One range request on lods.bin that is in flight.
struct GroupRt {
    epoch: u32,
    /// blocks not delivered yet
    pending: Vec<(usize, usize)>,
    t0: f64,
    /// since when nothing in it is wanted (None while something is)
    unwanted_since: Option<f64>,
    cancelled: bool,
}

/// Counters for the streaming path (reported by `__kcbody`).
#[derive(Default, Clone, Debug)]
pub struct NetStats {
    pub range_reqs: u64,
    pub range_req_bytes: u64,
    pub range_cancelled: u64,
    pub range_blocks: u64,
    pub glb_reqs: u64,
    pub range_fallbacks: u64,
}

/// Result of the last reveal measurement for the pinned target (ENGINE_E3 item 2).
#[derive(Default, Clone, Debug)]
pub struct RevealInfo {
    pub target: Option<usize>,
    pub r: Reveal,
    pub rounds: usize,
    pub extra_cut: usize,
    pub t: f64,
    /// the target's screen rectangle (ndc x0, y0, x1, y1) the samples were laid over
    pub rect: [f64; 4],
}

pub struct Hover {
    pub node: usize,
}

/// Blended (soft-tissue) meshes are ray-tested on a posed copy of their finest resident LOD with at most this many
/// triangles (else the coarsest): posing and refitting it on the CPU stays under ~1 ms while the crank turns. Up to a
/// few mm off the drawn LOD 0 at close zoom (cell zoom is off while posed anyway).
const PICK_BLEND_TRIS: usize = 30_000;
/// a posed pick copy older than this crank angle (deg) is re-posed before use
const PICK_POSE_TOL_DEG: f64 = 1.0;

#[path = "daily_stage.rs"]
mod daily_stage;

struct BikeRes {
    tread: bool,
    v: Alloc,
    i: Alloc,
    n_idx: u32,
    origin: V3,
    mode: u32,
    colour: [f32; 3],
    /// rest box (in the part's own pose coordinates)
    lo: [f64; 3],
    hi: [f64; 3],
}

/// The pose at this moment: segment transforms in the trunk frame and the bike's (world -> trunk frame).
pub struct PoseNow<'a> {
    pub p: &'a BodyPose,
    pub rel: [Affine; N_SEG],
    pub bike: Affine,
    pub theta: f64,
}

/// The body seated on the exercise bike (docs/MOTION.md step 3): pose data per subject, on / off, crank angle, the
/// pose mode of every node, posed pick copies of blended meshes and the bike's meshes.
#[derive(Default)]
pub struct PoseRt {
    daily: Option<daily_stage::Stage>,
    pub muscles: HashMap<String, BodyMuscles>,
    pub following: Option<usize>,
    pub cycles: HashMap<(String,usize),body_core::sarcomere::Cycle>,
    pub effort: body_core::sarcomere::Effort,
    thighs: [Option<usize>; 2],
    pub contracting: bool,
    revision: u32,
    /// data/routes/motion/<subject>_pose.json per subject name
    pub data: HashMap<String, BodyPose>,
    /// seated (true) or standing
    pub on: bool,
    /// left crank angle (deg, 0 = left crank up), set by the page from the scenario clock
    pub crank_deg: f64,
    /// (subject epoch, subject, per node (pose mode, segment mask)): mode 0 = not posed (static with the trunk)
    modes: (u32, String, Vec<(u8, u16)>),
    cache: RefCell<HashMap<(u32, usize, usize), PosedMesh>>,
    bike: Vec<BikeRes>,
    bike_for: String,
    /// pick copies re-posed and the time it took (ms), for pose_state()
    pub reposed: Cell<u64>,
    pub repose_ms: Cell<f64>,
    /// the view's turn-back for the trunk lean, eased in and out over TILT_S (amount 0..1, the lean's rows, last time)
    tilt: (f64, Option<[[f64; 3]; 3]>, f64),
    release_tilt: Option<(Affine, f64)>,
}

/// Seconds the view takes to turn to (or back from) the seated trunk's lean: standing up on a deep zoom must not jump.
const TILT_S: f64 = 0.6;

/// Rotation `m` scaled to `f` of its angle (about the same axis): 0 = identity, 1 = `m`.
fn rot_part(m: &[[f64; 3]; 3], f: f64) -> [[f64; 3]; 3] {
    let tr = m[0][0] + m[1][1] + m[2][2];
    let ang = ((tr - 1.0) * 0.5).clamp(-1.0, 1.0).acos();
    let ax = [m[2][1] - m[1][2], m[0][2] - m[2][0], m[1][0] - m[0][1]];
    let n = (ax[0] * ax[0] + ax[1] * ax[1] + ax[2] * ax[2]).sqrt();
    if f >= 1.0 {
        return *m;
    }
    if n < 1e-12 {
        return [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]; // no turn (the lean is never a half turn)
    }
    let (k, a) = ([ax[0] / n, ax[1] / n, ax[2] / n], ang * f.max(0.0));
    let (c, s, t) = (a.cos(), a.sin(), 1.0 - a.cos());
    [
        [t * k[0] * k[0] + c, t * k[0] * k[1] - s * k[2], t * k[0] * k[2] + s * k[1]],
        [t * k[0] * k[1] + s * k[2], t * k[1] * k[1] + c, t * k[1] * k[2] - s * k[0]],
        [t * k[0] * k[2] - s * k[1], t * k[1] * k[2] + s * k[0], t * k[2] * k[2] + c],
    ]
}

impl PoseRt {
    pub fn invalidate_picks(&mut self) {
        self.cache.get_mut().clear();
    }

    fn thigh_turn(&self, subject: &Subject, width: f64) -> Option<Affine> {
        let node = self.following?;
        // Keep a world-facing camera during free articulation. The tissue
        // itself rotates about the exact material point on screen.
        if width >= 0.32 || self.articulating() { return None; }
        let pose = self.now(subject)?;
        let amount = ((0.32 - width) / 0.27).clamp(0., 1.);
        let world = pose.bike.inverse().compose(&pose.rel[self.mode(node).0 as usize]);
        Some(Affine { r: rot_part(&world.r, amount * amount * (3. - 2. * amount)), t: [0.; 3] })
    }

    pub fn release(&mut self, subject: &Subject, width: f64, time: f64) {
        self.release_tilt = self.thigh_turn(subject,width).map(|r| (r,time));
        self.following = None;
    }

    /// Invert the local deformation at an off-axis point. Use the full map
    /// for organ-scale cursor motion, where one linear step is inadequate.
    pub fn rest_offset(&self, s: &Subject, start: V3, delta: V3, width: f64) -> Option<V3> {
        let (_, initial) = self.material(s,start)?;
        let [x,y,z] = initial.cursor_vector(width,[delta.x,delta.y,delta.z]);
        let mut p = start + v3(x,y,z);
        if width > 1.1 || delta.len() < 0.0001 { return Some(p); }
        let [cx,cy,cz] = initial.centre;
        let target = v3(cx,cy,cz) + delta;
        for _ in 0..4 {
            let (_, f) = self.material(s,p)?;
            let [a,b,c] = f.centre;
            let error = target-v3(a,b,c);
            if error.len() < 1e-9 { break; }
            let [x,y,z] = f.rest_vector([error.x,error.y,error.z]);
            p = p + v3(x,y,z);
        }
        Some(p)
    }
    pub fn zoom_focus(&self, s: &Subject, cam: CameraState, aspect: f64,
                      (point,nx,ny): (V3,f64,f64)) -> Option<V3> {
        if self.following.is_none() || cam.w() > 1.1 { return None; }
        let bike = self.now(s)?.bike;
        let tilt = self.thigh_turn(s,cam.w()).map_or(bike, |t| bike.compose(&t));
        let basis = body_core::math::basis_from_angles(cam.yaw,cam.pitch);
        let shift = (basis.right*nx + basis.up*(ny/aspect))*(-0.5*cam.w());
        let [x,y,z] = tilt.rotate([shift.x,shift.y,shift.z]);
        self.rest_offset(s,point,v3(x,y,z),cam.w())
    }
    pub fn fibre_axis(&self, node: usize, local: Option<[f32;3]>) -> [f64;3] {
        local.map(|a| a.map(f64::from))
            .filter(|a| a.iter().map(|v| v*v).sum::<f64>() > 1e-10)
            .or_else(|| self.muscle(node).map(|(entry,_,_)| entry.axis))
            .unwrap_or([0.,1.,0.])
    }
    fn muscle(&self, node: usize) -> Option<(&MuscleEntry, MuscleSample, usize)> {
        if !self.contracting || !self.on { return None; }
        let side = self.thighs.iter().position(|id| *id == Some(node))?;
        let muscles = self.muscles.get(&self.modes.1)?;
        let slot = muscles.slot_of(["vastus_lateralis_l", "vastus_lateralis_r"][side])?;
        Some((&muscles.list[slot].1, muscles.sample_slot(slot, self.crank_deg)?, slot))
    }

    pub fn cell(&self, node:usize, frame:&MaterialFrame) -> Option<body_core::sarcomere::Cell> {
        let (_,_,slot) = self.muscle(node)?;
        let profile = self.cycles.get(&(self.modes.1.clone(),slot))?;
        Some(profile.sample(frame.state,self.crank_deg,self.effort))
    }

    pub fn articulating(&self) -> bool {
        self.data.get(&self.modes.1).is_some_and(|p| p.live.is_some())
    }
    pub fn capture(&mut self, subject: &Subject, node: usize, world: V3) -> Option<V3> {
        let p = self.data.get(&subject.name)?;
        let mode = self.mode(node).0;
        let xyz = [world.x,world.y,world.z];
        let seed = Self::pick_resource(&subject.rt[node]).and_then(|res| {
            self.cache.borrow().get(&(subject.epoch,node,res.lod))?.rest_seed(world)
        });
        let [x,y,z] = seed.and_then(|x| p.unpose_near(xyz,mode,x)).or_else(|| p.unpose(xyz,mode))?;
        self.following = Some(node);
        Some(v3(x,y,z))
    }
    pub fn track(&mut self, package: &str) -> bool {
        self.following = None;
        let Some(side) = ["vastus_lateralis_l", "vastus_lateralis_r"].iter().position(|id| *id == package) else { return false };
        self.following = self.thighs[side].filter(|&node| self.muscle(node).is_some());
        if self.following.is_some() { self.release_tilt = None; }
        self.following.is_some()
    }

    pub fn material(&self, subject: &Subject, focus: V3) -> Option<(usize, MaterialFrame)> {
        let node = self.following?;
        let now = self.now(subject)?;
        if now.p.live.is_some() {
            let frame = now.p.material_at([focus.x,focus.y,focus.z], self.mode(node).0)?;
            return Some((node,frame));
        }
        let (entry, sample, _) = self.muscle(node)?;
        let segment = self.mode(node).0 as usize;
        Some((node, MaterialFrame::at(entry, sample, &now.rel[segment], [focus.x,focus.y,focus.z])?))
    }
    /// Posing applies to subject `s` now: on, data for it, and its node modes worked out.
    pub fn now(&self, s: &Subject) -> Option<PoseNow<'_>> {
        if (!self.on && !self.articulating()) || self.modes.0 != s.epoch || self.modes.1 != s.name {
            return None;
        }
        let p = self.data.get(&s.name)?;
        let (rel, bike) = p.rel(self.crank_deg);
        let theta = if p.live.is_some() { self.revision as f64 } else { self.crank_deg };
        Some(PoseNow { p, rel, bike, theta })
    }
    fn mode(&self, i: usize) -> (u32, u16) {
        self.modes.2.get(i).map(|m| (m.0 as u32, m.1)).unwrap_or((0, 0))
    }
    /// Work out every node's pose mode for subject `s` (once per subject load).
    fn sync(&mut self, s: &Subject) {
        if self.modes.0 == s.epoch && self.modes.1 == s.name {
            return;
        }
        let Some(p) = self.data.get(&s.name) else { return };
        let v = s
            .ana
            .nodes
            .iter()
            .map(|n| {
                let m = n.pkg.as_deref().and_then(|k| p.mode_of(k.rsplit('/').next().unwrap_or(k))).unwrap_or(0);
                let m = if p.run.is_some() && p.live.is_none() && m == 0 { 11 } else { m };
                let mask = p.seg_mask(m, [n.bmin.x, n.bmin.y, n.bmin.z], [n.bmax.x, n.bmax.y, n.bmax.z]);
                (m as u8, mask)
            })
            .collect();
        self.following = None;
        self.release_tilt = None;
        self.modes = (s.epoch, s.name.clone(), v);
        self.thighs = ["vastus_lateralis_l", "vastus_lateralis_r"].map(|name| {
            let segment = if name.ends_with("_l") { 1 } else { 2 };
            s.ana.mesh_nodes().find(|&node| self.mode(node).0 == segment &&
                s.ana.nodes[node].pkg.as_deref().and_then(|pkg| pkg.rsplit('/').next()) == Some(name))
        });
        self.cache.borrow_mut().clear();
    }
    /// Box of rest box `lo`..`hi` of node `i` once posed (the rest box when node `i` does not move).
    fn node_box(&self, now: Option<&PoseNow>, i: usize, lo: V3, hi: V3) -> (V3, V3) {
        let Some(now) = now else { return (lo, hi) };
        let (m, mask) = self.mode(i);
        if m == 0 {
            return (lo, hi);
        }
        if now.p.live.is_some() && matches!(m, bpose::MODE_BLEND | 9 | 10) {
            // Bound the spatially varying transform using all local supports.
            let x = [(lo.x+hi.x)*0.5,(lo.y+hi.y)*0.5,(lo.z+hi.z)*0.5];
            let r = 0.5*(hi-lo).len();
            let w = now.p.warp(x,m).apply(x);
            let mut a = w;
            let mut b = w;
            for (k,t) in now.p.live.as_ref().unwrap().frames.iter().enumerate() {
                let include = if k == 11 { hi.y >= now.p.articulation.as_ref().unwrap().lower[1]-0.10 }
                    else if k >= 12 { mask & (1<<(9+(k%2))) != 0 } else { mask & (1<<k) != 0 };
                if include {
                    let y = t.apply(x);
                    for i in 0..3 { a[i]=a[i].min(y[i]); b[i]=b[i].max(y[i]); }
                }
            }
            let pad = v3(r,r,r)*1.25;
            // Include the maximum vertical support on blended upper-body meshes.
            if m == bpose::MODE_BLEND && mask & ((1<<7)|(1<<8)) != 0 {
                b[1] += 0.106;
            }
            return (v3(a[0],a[1],a[2])-pad,v3(b[0],b[1],b[2])+pad);
        }
        let pad = self.muscle(i).map(|(entry, sample, _)| {
            let delta = (sample.lam_long - 1.).abs();
            let radial = (1. - delta).max(0.01).sqrt().recip() - 1.;
            let anchor = v3(entry.p0[0], entry.p0[1], entry.p0[2]);
            let radius = ((lo + hi) * 0.5 - anchor).len() + (hi-lo).len()*0.5;
            radius * radial + entry.length_m * delta * 0.12
        }).unwrap_or(0.);
        let (a, b) = now.p.posed_box(&now.rel, &now.bike, m, mask, [lo.x-pad, lo.y-pad, lo.z-pad], [hi.x+pad, hi.y+pad, hi.z+pad]);
        (v3(a[0], a[1], a[2]), v3(b[0], b[1], b[2]))
    }
    fn pick_resource(runtime: &NodeRt) -> Option<&Res> {
        runtime.res.iter().filter(|res| res.cpu.tris() <= PICK_BLEND_TRIS).min_by_key(|res| res.lod)
            .or_else(|| runtime.res.iter().max_by_key(|res| res.lod))
    }
    fn prepare_pick(&self, subject: &Subject, node: usize, lod: usize) {
        let mode = self.mode(node).0;
        if (!self.on && !self.articulating()) || self.modes.0 != subject.epoch || self.modes.1 != subject.name
            || !matches!(mode, bpose::MODE_BLEND | 9 | 10) {
            return;
        }
        let Some(pose) = self.data.get(&subject.name) else { return };
        let Some(resource) = Self::pick_resource(&subject.rt[node]).filter(|res| res.lod == lod) else { return };
        self.cache.borrow_mut().entry((subject.epoch, node, lod))
            .or_insert_with(|| PosedMesh::new(pose, &resource.cpu, mode));
    }
    /// Run `f` on the posed pick copy of blended node `i` (re-posed when the crank has moved on).
    fn with_posed<R>(&self, now: &PoseNow, s: &Subject, i: usize, ray: Option<(V3, V3, f64)>, f: impl FnOnce(&MeshCpu) -> R) -> Option<R> {
        let res = Self::pick_resource(&s.rt[i])?;
        let mut c = self.cache.borrow_mut();
        let e = c.entry((s.epoch, i, res.lod)).or_insert_with(|| PosedMesh::new(now.p, &res.cpu, self.mode(i).0));
        let d = if now.p.live.is_some() { (e.theta-now.theta).abs() }
            else { ((e.theta - now.theta + 540.0).rem_euclid(360.0) - 180.0).abs() };
        let muscle = self.muscle(i).map(|(entry,sample,_)| (entry,sample.lam_long));
        if !(d <= if muscle.is_some() || now.p.live.is_some() { 0.0 } else { PICK_POSE_TOL_DEG }) {
            if let Some((origin, direction, limit)) = ray.filter(|_| muscle.is_none() && now.p.live.is_none()) {
                if !e.might_hit(&now.rel, origin, direction, limit) {
                    return None;
                }
            }
            let t0 = crate::now_ms();
            e.pose_with_muscle(now.p, &now.rel, now.theta, muscle);
            self.reposed.set(self.reposed.get() + 1);
            self.repose_ms.set(self.repose_ms.get() + crate::now_ms() - t0);
        }
        Some(f(&e.cpu))
    }
    /// Nearest hit of the ray on node `i` as drawn (posed when `now` is Some); `res` is the LOD to test when it does not move.
    fn ray(&self, now: Option<&PoseNow>, s: &Subject, i: usize, res: &Res, o: V3, d: V3, tmax: f64) -> Option<f64> {
        let Some(now) = now else { return res.cpu.ray(o, d, tmax) };
        if self.muscle(i).is_some() {
            return self.with_posed(now, s, i, None, |mesh| mesh.ray(o,d,tmax)).flatten();
        }
        match self.mode(i).0 {
            0 => res.cpu.ray(o, d, tmax),
            // blended, and the forearms (rigid, but the grip bends the fingers and twists the forearm): the posed copy
            bpose::MODE_BLEND | 9 | 10 => {
                let (lo, hi) = self.node_box(Some(now), i, res.cpu.bmin, res.cpu.bmax);
                let probe = MeshCpu { origin: lo, bmin: lo, bmax: hi, pos: vec![], idx: vec![], bvh: vec![] };
                match probe.box_span(o, d) {
                    Some((t0, _)) if t0 <= tmax => self.with_posed(now, s, i, Some((o, d, tmax)), |m| m.ray(o, d, tmax)).flatten(),
                    _ => None,
                }
            }
            m if (m as usize) < N_SEG => {
                // rigid: the ray taken back into the segment's rest frame (an isometry: same t)
                let inv = now.rel[m as usize].inverse();
                let (o2, d2) = (inv.apply([o.x, o.y, o.z]), inv.rotate([d.x, d.y, d.z]));
                res.cpu.ray(v3(o2[0], o2[1], o2[2]), v3(d2[0], d2[1], d2[2]), tmax)
            }
            _ => res.cpu.ray(o, d, tmax),
        }
    }
    /// Is point `p` inside node `i`'s closed mesh as drawn?
    fn contains(&self, now: Option<&PoseNow>, s: &Subject, i: usize, res: &Res, p: V3) -> bool {
        let Some(now) = now else { return res.cpu.contains(p) };
        if self.muscle(i).is_some() {
            return self.with_posed(now, s, i, None, |mesh| mesh.contains(p)).unwrap_or(false);
        }
        match self.mode(i).0 {
            0 => res.cpu.contains(p),
            bpose::MODE_BLEND | 9 | 10 => self.with_posed(now, s, i, None, |m| m.contains(p)).unwrap_or(false),
            m if (m as usize) < N_SEG => {
                let q = now.rel[m as usize].inverse().apply([p.x, p.y, p.z]);
                res.cpu.contains(v3(q[0], q[1], q[2]))
            }
            _ => res.cpu.contains(p),
        }
    }
}

pub struct Body {
    pub gpu: BodyGpu,
    pub cur: Option<Subject>,
    pub next: Option<Subject>,
    pub subjects: Vec<String>,
    pub cap_bytes: u64,
    pub err_px: f64,
    pub upload_budget_ms: f64,
    /// camera at rest (no flight, no drag/zoom in progress): the frame has slack, so ingest more per frame
    pub at_rest: bool,
    layers: [Mode; LAYER_COUNT],
    /// gene expression overlay on the anatomy meshes (off by default): per node of the subject `expr_subject`, the colour
    /// level 0..1 of the organ's tissue; < 0 = the atlas has no tissue for that node (grey). index.html builds it from
    /// data/routes/expression/ (organ table) and the subject's index.json.
    pub expr_on: bool,
    pub expr_subject: String,
    pub expr_nodes: Vec<f32>,
    /// L1 regional flow ratios by anatomy index. A negative entry means unmapped.
    pub perfusion: (String, Vec<f32>),
    // Linear RGB by anatomical index. Empty when disabled. Do not change
    // anatomical layer, oxygen, selection or scenario state to show a map.
    pub impacts: Vec<[f32; 3]>,
    // Separate parcel map so zooming out can recover the whole-body overview.
    pub regional_brain: Vec<[f32; 3]>,
    pub brain_live: bool,
    impact_live: bool,
    la: [[f32; 2]; LAYER_COUNT],
    cut: CutState,
    last_cut_eval: f64,
    pub cut_enabled: bool,
    /// (structure node, weight 0..1) of generated detail on screen: the organ meshes around it fade (set by the viewer
    /// every frame from the detail manager)
    pub gen_fade: Vec<(usize, f32, FadeScope)>,
    pub pinned: Option<usize>,
    /// the target of the last flight to a node: pinned and shown as the trail until the user moves the camera by hand
    pub flight_pin: Option<usize>,
    pub selected: Option<usize>,
    pub hover: Option<Hover>,
    pub centre_node: Option<usize>,
    pub stats: BodyStats,
    in_flight: usize,
    groups: HashMap<u32, GroupRt>,
    next_gid: u32,
    /// false after a range request failed: everything falls back to the per-node .glb files
    pub range_ok: bool,
    pub net: NetStats,
    pub reveal: RevealInfo,
    pub reveal_ms: f64,
    /// debugging: CPU time of the cutaway evaluation in this frame's update (0 on frames without one)
    pub cut_ms: f64,
    /// structures the reveal rule cut on top of the ordinary cutaway (re-measured every evaluation)
    reveal_extra: Vec<usize>,
    /// signature of everything the last reveal evaluation depended on; when it is unchanged the result is reused
    reveal_sig: u64,
    last_reveal_eval: f64,
    next_epoch: u32,
    pub badge: bool,
    inst: Vec<InstBody>,
    solid: Vec<Draw>,
    ghost: Vec<(f64, Draw)>,
    ghost_sorted: Vec<Draw>,
    pub pending_swap: Option<(BodyBox, BodyBox)>,
    pub pending_name: Option<String>,
    pub time_s: f64,
    pub frames_with_holes: u64,
    pub frames_counted: u64,
    /// skin tone / hair / iris choices and the data behind them (data/routes/skin/appearance.json or the built-in copy)
    pub appearance: Appearance,
    ageing: BodyAgeAppearance,
    pub tone: usize,
    pub iris: Option<usize>,
    /// hair colour (linear) for generated shafts, set with the hair colour
    pub hair_colour: [f32; 3],
    /// 0..1: how far the scalp skin is tinted toward the hair colour while a hair style is shown (real-width strands leave
    /// gaps; at head and body scale a full head of hair reads as hair, not as bare scalp between strands)
    pub scalp_hair: f32,
    /// 0..1: the same for the lower face (beard zone) while a beard style is shown
    pub beard_shadow: f32,
    /// scenario playback (display rule, set from the model's skin blood flow): 0 = resting skin, 1 = fully heat-flushed.
    /// Adds up to FLUSH_MAX of blood redness, weighted by site (face, ears and neck most; soles least)
    pub flush: f32,
    /// scenario playback (display rule, set from the model's sweat rate): 0 = dry, 1 = wet skin (glossier, smoother)
    pub wet: f32,
    /// body site at the camera focus when the view is close (0 = unknown / far): the colour of generated epidermis
    pub focus_site: usize,
    /// how much of the skin the cutaway has left (1 = whole): hair and generated skin follow it, unlike `rt.a_cut` which generated tissue also lowers
    skin_cut: f32,
    /// the current wheel zoom started on the skin (set by lib.rs): it keeps the skin shell closed below 1 cm, as a pin on
    /// the skin does, so that the zoom ends in the skin's generated tissue and not in whatever the open shell shows
    pub skin_zoom: bool,
    pending_sites: Option<SkinSites>,
    pending_landmarks: Option<std::collections::HashMap<String, [f64; 3]>>,
    /// heart beat display data (heart_l1.json) of a subject; plays when that subject is current
    pub heart: Option<crate::heart::HeartBeat>,
    /// Requested clothing persists through subject changes. No pick geometry.
    pub clothing: bool,
    pub cloth_alpha: f32,
    pub xray: bool,
    pub diagram: bool,
    /// Heart beat shown (Layers > Heart beat).
    pub heart_on: bool,
    pub breath: body_core::breath::Clock,
    diaphragm: Option<(String, Alloc, Alloc, u32)>,
    /// beat phase 0..1 of the flow clock, set by lib.rs every frame
    pub heart_phase: f32,
    /// motion amplitude used in the last frame (0..1: fades out at tissue zoom, 0 when off or no data)
    pub heart_amp: f32,
    valve_mask: [f32;4],
    heart_width: f64,
    /// (subject epoch, per node instance flag: 0, 2 = heart mesh, 3 = other cardiovascular near the heart)
    heart_flags: (u32, Vec<u8>),
    /// seated on the exercise bike (docs/MOTION.md step 3)
    pub pose: PoseRt,
}

impl Body {
    pub fn new(gpu: BodyGpu, subjects: Vec<String>, cap_mb: f64, err_px: f64) -> Body {
        Body {
            gpu,
            cur: None,
            next: None,
            subjects,
            cap_bytes: (cap_mb * 1024.0 * 1024.0) as u64,
            err_px,
            upload_budget_ms: 2.0,
            at_rest: false,
            layers: [Mode::On; LAYER_COUNT],
            expr_on: false,
            expr_subject: String::new(),
            expr_nodes: Vec::new(),
            perfusion: Default::default(),
            impacts: Vec::new(),
            regional_brain: Vec::new(),
            brain_live: false,
            impact_live: false,
            la: [[1.0, 0.0]; LAYER_COUNT],
            cut: CutState::new(0.4),
            last_cut_eval: -10.0,
            cut_enabled: true,
            gen_fade: vec![],
            pinned: None,
            flight_pin: None,
            selected: None,
            hover: None,
            centre_node: None,
            stats: BodyStats::default(),
            in_flight: 0,
            groups: HashMap::new(),
            next_gid: 1,
            range_ok: true,
            net: NetStats::default(),
            reveal: RevealInfo::default(),
            reveal_ms: 0.0,
            cut_ms: 0.0,
            reveal_extra: vec![],
            reveal_sig: 0,
            last_reveal_eval: -10.0,
            next_epoch: 1,
            badge: false,
            inst: Vec::with_capacity(4096),
            solid: Vec::with_capacity(4096),
            ghost: Vec::with_capacity(1024),
            ghost_sorted: Vec::with_capacity(1024),
            pending_swap: None,
            pending_name: None,
            time_s: 0.0,
            frames_with_holes: 0,
            frames_counted: 0,
            appearance: Appearance::builtin(),
            ageing: BodyAgeAppearance::default(),
            tone: Appearance::builtin().default_tone_index(),
            iris: None,
            hair_colour: [0.03, 0.02, 0.015],
            scalp_hair: 0.0,
            beard_shadow: 0.0,
            flush: 0.0,
            wet: 0.0,
            focus_site: 0,
            skin_cut: 1.0,
            skin_zoom: false,
            pending_sites: None,
            pending_landmarks: None,
            heart: None,
            clothing: false,
            cloth_alpha: 0.,
            xray: false,
            diagram: false,
            heart_on: true,
            breath: Default::default(),
            diaphragm: None,
            heart_phase: 0.0,
            heart_amp: 0.0,
            valve_mask: [0.;4],
            heart_width: 0.,
            heart_flags: (u32::MAX, vec![]),
            pose: PoseRt::default(),
        }
    }

    /// Replace the appearance data (parsed from appearance.json). Keeps the chosen tone when its id still exists.
    pub fn set_appearance(&mut self, json: &str) -> Result<(), String> {
        let a = Appearance::parse(json)?;
        let keep = self.appearance.tones.get(self.tone).map(|t| t.id.clone());
        self.appearance = a;
        self.tone = keep.and_then(|id| self.appearance.tone_index(&id)).unwrap_or_else(|| self.appearance.default_tone_index());
        Ok(())
    }

    /// Choose the display tone by id; false if there is no such tone.
    pub fn set_tone(&mut self, id: &str) -> bool {
        match self.appearance.tone_index(id) {
            Some(i) => {
                self.tone = i;
                true
            }
            None => false,
        }
    }

    /// Choose the iris colour by id (empty or unknown id: back to the default for the tone). True when the id was found.
    pub fn set_iris(&mut self, id: &str) -> bool {
        match self.appearance.iris_index(id) {
            Some(i) => {
                self.iris = Some(i);
                true
            }
            None => {
                self.iris = None;
                id.is_empty()
            }
        }
    }

    pub fn iris_now(&self) -> usize {
        self.iris.unwrap_or_else(|| self.appearance.default_iris_index(self.tone))
    }

    /// The choices the UI offers: {"source","default_tone","tone","tones":[{id,name,srgb}],"hair":[...],"iris":[...],...}
    pub fn appearance_json(&self) -> String {
        let a = &self.appearance;
        let rgb = |c: [f32; 3]| format!("[{:.4},{:.4},{:.4}]", c[0], c[1], c[2]);
        let tones: Vec<String> = a.tones.iter().map(|t| format!("{{\"id\":{},\"name\":{},\"srgb\":{}}}", js(&t.id), js(&t.name), rgb(t.srgb))).collect();
        let hair: Vec<String> = a.hair.iter().map(|t| format!("{{\"id\":{},\"name\":{},\"srgb\":{}}}", js(&t.id), js(&t.name), rgb(t.srgb))).collect();
        let iris: Vec<String> = a.iris.iter().map(|t| format!("{{\"id\":{},\"name\":{},\"srgb\":{}}}", js(&t.id), js(&t.name), rgb(t.srgb))).collect();
        let dh: Vec<String> = a.tones.iter().enumerate().map(|(i, t)| format!("{}:{}", js(&t.id), js(&a.hair[a.default_hair_index(i)].id))).collect();
        format!(
            "{{\"source\":{},\"default_tone\":{},\"tone\":{},\"tones\":[{}],\"hair\":[{}],\"iris\":[{}],\"default_hair_by_tone\":{{{}}},\"iris_sel\":{}}}",
            js(a.source), js(&a.tones[a.default_tone_index()].id), js(&a.tones[self.tone].id), tones.join(","), hair.join(","), iris.join(","), dh.join(","), js(&a.iris[self.iris_now().min(a.iris.len() - 1)].id)
        )
    }

    /// Which per-vertex site data the current subject's skin got: "none" (not loaded), "ok", "partial", "mismatch".
    pub fn sites_status(&self) -> &'static str {
        match self.cur.as_ref() {
            Some(s) if s.sites.is_none() => "none",
            Some(s) if s.sites_bad == 0 && s.sites_ok > 0 && !s.sites_assigned => "generic_only",
            Some(s) if s.sites_bad == 0 && s.sites_ok > 0 => "ok",
            Some(s) if s.sites_ok > 0 => "partial",
            Some(s) if s.sites_bad > 0 => "mismatch",
            _ => "pending",
        }
    }

    /// Hand over the per-vertex sites of the NEXT subject that begin_subject registers (call before it).
    pub fn set_skin_sites(&mut self, header: &str, data: Vec<u8>) -> Result<(), String> {
        self.pending_sites = Some(SkinSites::parse(header, data)?);
        Ok(())
    }

    /// Face landmarks of the next begin_subject (face_landmarks.json text), for the face colour zones.
    pub fn set_face_landmarks(&mut self, json: &str) -> Result<(), String> {
        self.pending_landmarks = Some(body_core::appearance::parse_face_landmarks(json)?);
        Ok(())
    }

    // ------------------------------------------------------------------------------------------------- subjects

    /// Parse an index and register the subject (as the current one if none, else as the incoming one). Returns the
    /// epoch and the base-bundle read list (priority order: skin first, then big structures first).
    pub fn begin_subject(&mut self, name: &str, index_json: &str, now_ms: f64) -> Result<(u32, Vec<[f64; 5]>), String> {
        self.clear_daily();
        self.impacts.clear(); self.impact_live = false;
        self.regional_brain.clear(); self.brain_live = false;
        let ana = Anatomy::parse(index_json)?;
        self.clear_body_ageing();
        let epoch = self.next_epoch;
        self.next_epoch += 1;
        let mut s = Subject::new(name, ana, epoch, now_ms);
        s.sites = self.pending_sites.take();
        s.landmarks = self.pending_landmarks.take().unwrap_or_default();
        let mut order: Vec<usize> = s.ana.mesh_nodes().filter(|&i| s.ana.nodes[i].base.is_some()).collect();
        order.sort_by(|&a, &b| {
            let (na, nb) = (&s.ana.nodes[a], &s.ana.nodes[b]);
            let ka = (na.layer != Layer::Skin) as u8;
            let kb = (nb.layer != Layer::Skin) as u8;
            ka.cmp(&kb).then(nb.diameter().partial_cmp(&na.diameter()).unwrap_or(std::cmp::Ordering::Equal))
        });
        let list = order
            .iter()
            .map(|&i| {
                let b = s.ana.nodes[i].base.as_ref().unwrap();
                [i as f64, b.offset as f64, b.vertices as f64, b.triangles as f64, b.lod as f64]
            })
            .collect();
        if self.cur.is_none() {
            self.cur = Some(s);
        } else {
            if let Some(mut old) = self.next.take() {
                old.release_all(&mut self.gpu);
            }
            self.next = Some(s);
        }
        Ok((epoch, list))
    }

    pub fn set_body_ageing(&mut self, value: BodyAgeAppearance) -> Result<(), String> {
        if self.cur.is_none() || self.next.is_some() || self.pending_name.is_some() {
            return Err("body ageing requires an active subject outside a switch".into());
        }
        self.ageing = value;
        Ok(())
    }

    pub fn clear_body_ageing(&mut self) {
        self.ageing = BodyAgeAppearance::default();
    }

    pub fn body_ageing_state(&self) -> String {
        serde_json::json!({
            "subject": self.cur.as_ref().map(|s| &s.name),
            "epoch": self.cur.as_ref().map(|s| s.epoch),
            "effective": self.ageing.effective(), "appearance": self.ageing,
        }).to_string()
    }

    pub fn subject_name(&self) -> &str {
        self.cur.as_ref().map(|s| s.name.as_str()).unwrap_or("")
    }

    pub fn switch_to(&mut self, name: &str) {
        if self.next.is_some() || name == self.subject_name() {
            return;
        }
        self.clear_body_ageing();
        self.pending_name = Some(name.to_string());
        kc_load_subject(name);
    }

    pub fn next_subject_name(&self) -> String {
        let cur = self.subject_name();
        let i = self.subjects.iter().position(|s| s == cur).unwrap_or(0);
        self.subjects[(i + 1) % self.subjects.len().max(1)].clone()
    }

    // ------------------------------------------------------------------------------------------------- loading

    /// Drain worker results within the time budget. Returns true if anything was ingested.
    pub fn ingest(&mut self, now_ms: f64, now_s: f64) -> bool {
        let loading = self.cur.as_ref().map(|s| !s.base_complete()).unwrap_or(true) || self.next.is_some();
        let budget = if loading { self.upload_budget_ms * 3.0 } else if self.at_rest && !self.posed() { self.upload_budget_ms * 8.0 } else { self.upload_budget_ms };
        let t0 = crate::now_ms();
        let mut any = false;
        let mut spent_total = 0.0;
        loop {
            if any && crate::now_ms() - t0 > budget {
                break;
            }
            let Some(m) = take_msg() else { break };
            any = true;
            self.stats.msgs_total += 1;
            if !m.base {
                if m.gid == 0 {
                    self.in_flight = self.in_flight.saturating_sub(1);
                } else if let Some(g) = self.groups.get_mut(&m.gid) {
                    g.pending.retain(|&x| x != (m.node, m.lod));
                    if g.pending.is_empty() {
                        self.groups.remove(&m.gid);
                    }
                }
            }
            let s = if self.cur.as_ref().map(|s| s.epoch) == Some(m.epoch) {
                self.cur.as_mut()
            } else if self.next.as_ref().map(|s| s.epoch) == Some(m.epoch) {
                self.next.as_mut()
            } else {
                None
            };
            let Some(s) = s else { continue };
            if m.node >= s.rt.len() {
                continue;
            }
            if !m.base {
                s.rt[m.node].inflight.retain(|&l| l != m.lod);
            }
            if m.cancelled {
                continue; // we asked for it to be dropped: not an error, and it may be wanted again later
            }
            if m.err.is_some() {
                if m.gid != 0 {
                    // a range request failed (server without Range support, stale lods.bin, network): from now on every
                    // block comes from its own .glb file; this block is simply asked for again that way
                    self.range_ok = false;
                    self.net.range_fallbacks += 1;
                    continue;
                }
                self.stats.errors += 1;
                if !m.base {
                    s.rt[m.node].failed.push(m.lod);
                }
                if m.base {
                    // a missing base mesh must not stall readiness forever
                    s.base_done += 1;
                }
                continue;
            }
            if s.rt[m.node].res_of(m.lod).is_some() {
                continue;
            }
            let mut m = m;
            if s.skin == Some(m.node) {
                // the skin mesh carries its body sites in the length of the normal (1 + a + 21 b + 441 q); see mesh.wgsl
                let nv = m.pos.len() / 3;
                let q_mul = s.sites.as_ref().map_or(1, |t| t.q_mul);
                match s.sites.as_ref().and_then(|t| t.block(m.lod, nv)) {
                    Some(blk) if m.nrm.len() == nv * 3 => {
                        let mut sc = vec![0u8; nv];
                        for k in 0..nv {
                            let v = u16::from_le_bytes([blk[2 * k], blk[2 * k + 1]]) as u32;
                            sc[k] = (v & 31).min(20) as u8 | if v & 0x8000 != 0 { 0x80 } else { 0 };
                            let (sa, sb, q) = (v & 31, (v >> 5) & 31, ((v >> 10) & 31) * q_mul);
                            let code = sa.min(20) + 21 * sb.min(20) + 441 * q.min(16);
                            let (x, y, z) = (m.nrm[3 * k], m.nrm[3 * k + 1], m.nrm[3 * k + 2]);
                            let l = (x * x + y * y + z * z).sqrt().max(1e-12);
                            let f = (1.0 + code as f32) / l;
                            m.nrm[3 * k] = x * f;
                            m.nrm[3 * k + 1] = y * f;
                            m.nrm[3 * k + 2] = z * f;
                        }
                        if sc.iter().any(|x| x & 31 != 0) {
                            s.sites_assigned = true;
                        }
                        s.site_cpu.push((m.lod, sc));
                        s.sites_ok += 1;
                    }
                    _ => s.sites_bad += 1,
                }
            }
            let (alloc_v, alloc_i) = self.gpu.upload(&m.pos, &m.nrm, &m.idx);
            let n_idx = m.idx.len() as u32;
            let bytes = (m.pos.len() / 3) as u64 * 24 + m.idx.len() as u64 * 4;
            let cpu = MeshCpu {
                origin: v3(m.meta[0], m.meta[1], m.meta[2]),
                bmin: v3(m.meta[3], m.meta[4], m.meta[5]),
                bmax: v3(m.meta[6], m.meta[7], m.meta[8]),
                pos: m.pos,
                idx: m.idx,
                bvh: m.bvh,
            };
            s.rt[m.node].res.push(Res { lod: m.lod, v: alloc_v, i: alloc_i, n_idx, cpu, last_seen: now_s });
            if !m.base {
                self.pose.prepare_pick(s, m.node, m.lod);
            }
            self.stats.uploaded_total += bytes;
            if m.base {
                s.base_done += 1;
                if s.base_complete() {
                    s.t_base = now_ms;
                }
            }
            spent_total = crate::now_ms() - t0;
        }
        self.stats.upload_ms_frame = spent_total;
        if spent_total > self.stats.upload_ms_max {
            self.stats.upload_ms_max = spent_total;
        }
        // swap in a fully loaded incoming subject
        if self.next.as_ref().map(|s| s.base_complete()).unwrap_or(false) {
            let mut nx = self.next.take().unwrap();
            crate::skin_impact::clear_skin_impacts();
            if let Some(mut old) = self.cur.take() {
                let a = old.bbox();
                let b = nx.bbox();
                // keep selection by id
                let sel_id = self.selected.map(|i| old.ana.nodes[i].id.clone());
                let pin_id = self.pinned.map(|i| old.ana.nodes[i].id.clone());
                old.release_all(&mut self.gpu);
                self.selected = sel_id.and_then(|id| nx.ana.by_id.get(&id).copied());
                self.pinned = pin_id.and_then(|id| nx.ana.by_id.get(&id).copied());
                self.flight_pin = None;
                self.pending_swap = Some((a, b));
            }
            nx.t_first_draw = 0.0;
            let new_epoch = nx.epoch;
            for (gid, g) in self.groups.iter_mut() {
                if g.epoch != new_epoch && !g.cancelled {
                    g.cancelled = true;
                    kc_cancel(*gid);
                    self.net.range_cancelled += 1;
                }
            }
            self.groups.retain(|_, g| g.epoch == new_epoch);
            self.clear_body_ageing();
            self.cur = Some(nx);
            self.hover = None;
            self.centre_node = None;
            self.cut.clear();
            self.pending_name = None;
            self.refresh_sel_mask();
        }
        any
    }

    fn refresh_sel_mask(&mut self) {
        if let Some(s) = self.cur.as_mut() {
            let sel = self.selected;
            let n = s.ana.nodes.len();
            let mut m = vec![false; n];
            if let Some(sel) = sel {
                for (i, slot) in m.iter_mut().enumerate() {
                    *slot = s.ana.is_ancestor_or_self(sel, i);
                }
            }
            s.sel_mask = m;
        }
    }

    pub fn loading_summary(&self) -> (usize, usize, usize, usize) {
        let (d, t) = self.cur.as_ref().map(|s| (s.base_done, s.base_total)).unwrap_or((0, 0));
        (d, t, self.in_flight + self.groups.len(), self.next.as_ref().map(|s| s.base_done * 1000 / s.base_total.max(1)).unwrap_or(0))
    }

    /// Everything loaded that the current view asks for, no fades running.
    pub fn groups_live(&self) -> usize {
        self.groups.values().filter(|g| !g.cancelled).count()
    }
    /// The last reveal measurement as JSON: the target, how much of its footprint / rectangle shows it, the peeling done.
    pub fn reveal_json(&self) -> String {
        let r = &self.reveal;
        match (r.target, self.cur.as_ref()) {
            (Some(t), Some(s)) if t < s.ana.nodes.len() => format!(
                "{{\"target\":{},\"frac\":{:.4},\"rect\":{:.4},\"footprint\":{},\"samples\":{},\"shown\":{},\"rounds\":{},\"extra_cut\":{},\"met\":{},\"ms\":{:.2},\"t\":{:.3},\"rect_ndc\":[{:.4},{:.4},{:.4},{:.4}]}}",
                js(&self.node_name(t)),
                r.r.frac,
                r.r.rect,
                r.r.footprint,
                r.r.total,
                r.r.shown,
                r.rounds,
                r.extra_cut,
                r.r.frac >= REVEAL_MIN,
                self.reveal_ms,
                r.t,
                r.rect[0],
                r.rect[1],
                r.rect[2],
                r.rect[3]
            ),
            _ => "null".into(),
        }
    }
    pub fn is_ready(&self, now: f64) -> bool {
        let Some(s) = self.cur.as_ref() else { return false };
        if !s.base_complete() || self.next.is_some() || self.pending_name.is_some() || self.in_flight > 0 || !self.groups.is_empty() || self.stats.queued > 0 {
            return false;
        }
        for r in &s.rt {
            if let Some((_, t0)) = r.fade {
                if now - t0 < FADE_S + 0.05 {
                    return false;
                }
            }
        }
        true
    }

    // ------------------------------------------------------------------------------------------------- layers

    /// (solid, ghost) alpha of the Skin layer as drawn right now (fades with the switch).
    pub fn skin_alpha(&self) -> (f32, f32) {
        if self.impact_live { return (0., 0.); }
        let a = self.la[Layer::Skin as usize];
        // the hair goes with the skin: a cutaway that opens the skin (a_cut -> 0) takes the strands with it
        (a[0] * self.skin_cut, a[1] * self.skin_cut)
    }

    // ------------------------------------------------------------------------------------------------- seated on the bike

    /// Load a subject's pose (data/routes/motion/<subject>_pose.json text). Returns the subject name it is for.
    pub fn set_pose_data(&mut self, json: &str) -> Result<String, String> {
        let p = BodyPose::parse(json)?;
        let name = p.subject.clone();
        self.pose.data.insert(name.clone(), p);
        // node modes and the bike are rebuilt for the new data
        self.pose.modes = (u32::MAX, String::new(), vec![]);
        self.pose.bike_for.clear();
        self.sync_pose();
        Ok(name)
    }

    /// A manual pose never borrows the crank clock or the cycling muscle state.
    pub fn articulate(&mut self, values: &[f64]) -> bool {
        self.clear_daily();
        self.apply_angles(values)
    }

    fn apply_angles(&mut self, values: &[f64]) -> bool {
        let Some(subject) = self.cur.as_ref() else {return false};
        let Some(p) = self.pose.data.get_mut(&subject.name) else {return false};
        let was = p.live.is_some();
        if values.is_empty() {
            p.live = None;
        } else {
            if !p.set_angles(values) {return false}
            self.pose.on = false;
            self.pose.contracting = false;
        }
        if was != p.live.is_some() {
            self.pose.modes.0 = u32::MAX;
            self.pose.sync(subject);
        }
        self.pose.revision = self.pose.revision.wrapping_add(1);
        true
    }

    /// Seated (true) or standing.
    pub fn set_posed(&mut self, on: bool) {
        self.clear_daily();
        if !on {
            self.pose.following = None;
            self.pose.release_tilt = None;
        }
        self.pose.on = on;
        self.sync_pose();
    }

    /// Left crank angle (deg, 0 = left crank up).
    pub fn set_crank(&mut self, deg: f64) {
        if deg.is_finite() {
            self.pose.crank_deg = deg.rem_euclid(360.0);
        }
    }

    /// The pose applies to the subject on screen now (asked for, and data for this subject).
    pub fn posed(&self) -> bool {
        self.cur.as_ref().map(|s| self.pose.now(s).is_some()).unwrap_or(false)
    }

    /// Bring the pose up to date with the subject on screen: node modes, the bike's meshes, the camera's tilt.
    fn sync_pose(&mut self) {
        if let Some(s) = self.cur.as_ref() {
            self.pose.sync(s);
        }
        let active = self.cur.as_ref().filter(|_| self.pose.on).and_then(|s| self.pose.now(s).map(|z| (s.name.clone(), z.p.trunk.r_lean)));
        // the trunk frame leans with the trunk; turn the view back by the lean so the floor and the bike stay level,
        // eased over TILT_S so sitting down / standing up (the deep-zoom stand) turns the view instead of jumping
        if let Some((_, r)) = active.as_ref() {
            self.pose.tilt.1 = Some([[r[0][0], r[1][0], r[2][0]], [r[0][1], r[1][1], r[2][1]], [r[0][2], r[1][2], r[2][2]]]);
        }
        let step = ((self.time_s - self.pose.tilt.2).max(0.0) / TILT_S).min(1.0);
        self.pose.tilt.2 = self.time_s;
        let goal = if active.is_some() { 1.0 } else { 0.0 };
        let f = &mut self.pose.tilt.0;
        *f = if *f < goal { (*f + step).min(goal) } else { (*f - step).max(goal) };
        let f = *f;
        body_core::camera::set_view_tilt(if let Some(stage) = &self.pose.daily {
            Some(stage.inverse.r)
        } else { match self.pose.tilt.1 {
            Some(m) if f > 0.0 => Some(rot_part(&m, f)),
            _ => None,
        }});
        if let Some((name, _)) = active {
            if self.pose.bike_for != name {
                for b in self.pose.bike.drain(..) {
                    self.gpu.release(b.v, b.i);
                }
                let parts = body_core::bike::parts(&self.pose.data[&name]);
                for part in parts {
                    let (v, i) = self.gpu.upload(&part.pos, &part.nrm, &part.idx);
                    let (mut lo, mut hi) = ([f64::MAX; 3], [f64::MIN; 3]);
                    for q in part.pos.chunks_exact(3) {
                        for k in 0..3 {
                            lo[k] = lo[k].min(part.origin[k] + q[k] as f64);
                            hi[k] = hi[k].max(part.origin[k] + q[k] as f64);
                        }
                    }
                    self.pose.bike.push(BikeRes { tread: part.name=="tread", v, i, n_idx: part.idx.len() as u32, origin: v3(part.origin[0], part.origin[1], part.origin[2]), mode: part.mode, colour: part.colour, lo, hi });
                }
                self.pose.bike_for = name;
            }
        }
    }

    /// Box of node `i` and its meshes where they are drawn now (seated), or None when standing.
    pub fn node_box_now(&self, i: usize) -> Option<(V3, V3)> {
        let s = self.cur.as_ref()?;
        let pz = self.pose.now(s)?;
        node_tree_box(s, &self.pose, &pz, i)
    }

    /// Box of everything drawn while seated (posed meshes and the bike), or None when standing.
    pub fn view_box(&self) -> Option<BodyBox> {
        let s = self.cur.as_ref()?;
        let pz = self.pose.now(s)?;
        let (mut lo, mut hi) = (v3(f64::MAX, f64::MAX, f64::MAX), v3(f64::MIN, f64::MIN, f64::MIN));
        let mut take = |a: V3, b: V3| {
            lo = v3(lo.x.min(a.x), lo.y.min(a.y), lo.z.min(a.z));
            hi = v3(hi.x.max(b.x), hi.y.max(b.y), hi.z.max(b.z));
        };
        // blended (soft-tissue) boxes are conservative unions over every segment that may move them, far bigger than the
        // tissue: frame by everything else (trunk anatomy, rigid limb parts, the bike) plus a margin for the skin
        for i in s.ana.mesh_nodes() {
            if self.pose.mode(i).0 == bpose::MODE_BLEND {
                continue;
            }
            let n = &s.ana.nodes[i];
            let (a, b) = self.pose.node_box(Some(&pz), i, n.bmin, n.bmax);
            take(a, b);
        }
        for b in self.pose.bike.iter().filter(|_| self.pose.on) {
            let mask = if (b.mode as usize) < N_SEG { 1u16 << b.mode } else { 0 };
            let (a, c) = pz.p.posed_box(&pz.rel, &pz.bike, b.mode, mask, b.lo, b.hi);
            take(v3(a[0], a[1], a[2]), v3(c[0], c[1], c[2]));
        }
        let m = v3(0.04, 0.04, 0.04);
        (lo.x <= hi.x).then_some(BodyBox { min: lo - m, max: hi + m })
    }

    /// Pose state for the page and the tests (JSON).
    pub fn pose_json(&self) -> String {
        let subj = self.cur.as_ref().map(|s| s.name.clone()).unwrap_or_default();
        let p = self.pose.data.get(&subj);
        let posed_nodes = if self.pose.modes.1 == subj { self.pose.modes.2.iter().filter(|m| m.0 > 0).count() } else { 0 };
        let blended = if self.pose.modes.1 == subj { self.pose.modes.2.iter().filter(|m| m.0 as u32 == bpose::MODE_BLEND).count() } else { 0 };
        format!(
            "{{\"on\":{},\"active\":{},\"subject\":{},\"loaded\":[{}],\"crank_deg\":{:.2},\"cadence_rpm\":{},\"crank_m\":{},\"posed_nodes\":{},\"blended_nodes\":{},\"bike_parts\":{},\"reposed\":{},\"repose_ms\":{:.2},\"labels\":{}}}",
            self.pose.on,
            self.posed(),
            js(&subj),
            self.pose.data.keys().map(|k| js(k)).collect::<Vec<_>>().join(","),
            self.pose.crank_deg,
            p.map(|p| p.crank.cadence_rpm).unwrap_or(0.0),
            p.map(|p| p.crank.length_m).unwrap_or(0.0),
            posed_nodes,
            blended,
            self.pose.bike.len(),
            self.pose.reposed.get(),
            self.pose.repose_ms.get(),
            p.map(|p| format!("{{\"arms\":{},\"angles\":{},\"cells\":{}}}", js(&p.labels.arms), js(&p.labels.angles), js(&p.labels.cells))).unwrap_or_else(|| "null".into())
        )
    }

    /// Body site (index into the site table, 0 = unknown) and generic-part flag at a world point, from the nearest vertex of the
    /// coarsest resident skin LOD that has site data.
    pub fn region_at(&self, p: V3) -> Option<(usize, bool)> {
        let s = self.cur.as_ref()?;
        let sk = s.skin?;
        let mut best: Option<(&Res, &Vec<u8>)> = None;
        for r in &s.rt[sk].res {
            if let Some((_, sc)) = s.site_cpu.iter().find(|(l, sc)| *l == r.lod && sc.len() * 3 == r.cpu.pos.len()) {
                if best.map(|b| sc.len() < b.1.len()).unwrap_or(true) {
                    best = Some((r, sc));
                }
            }
        }
        let (r, sc) = best?;
        let q = p - r.cpu.origin;
        let (qx, qy, qz) = (q.x as f32, q.y as f32, q.z as f32);
        let mut bi = 0usize;
        let mut bd = f32::MAX;
        for (k, v) in r.cpu.pos.chunks_exact(3).enumerate() {
            let d = (v[0] - qx).powi(2) + (v[1] - qy).powi(2) + (v[2] - qz).powi(2);
            if d < bd {
                bd = d;
                bi = k;
            }
        }
        // a point far from the skin (further than a few cm) is not a skin point
        if bd > 0.06f32.powi(2) {
            return None;
        }
        Some(((sc[bi] & 0x7f) as usize, sc[bi] & 0x80 != 0))
    }

    /// Is the skin what the user is examining (it is the selected / pinned structure)?
    pub fn skin_pinned(&self) -> bool {
        match (self.cur.as_ref(), self.pinned) {
            (Some(s), Some(p)) => s.skin.map(|sk| s.ana.is_ancestor_or_self(sk, p) || s.ana.is_ancestor_or_self(p, sk)).unwrap_or(false),
            _ => false,
        }
    }

    /// The skin node of the current subject.
    pub fn skin_node(&self) -> Option<usize> {
        self.cur.as_ref().and_then(|s| s.skin)
    }

    /// Is node `i` the skin or a part of it?
    pub fn is_skin_node(&self, i: usize) -> bool {
        self.cur.as_ref().and_then(|s| s.skin.map(|sk| s.ana.is_ancestor_or_self(sk, i))).unwrap_or(false)
    }

    /// Distance (ray parameter) to the skin mesh along a ray, whatever its fade: a zoom on the skin stays on the skin
    /// even while generated tissue has faded the mesh out (the ordinary pick only meets what is drawn).
    pub fn skin_ray(&self, o: V3, d: V3) -> Option<f64> {
        let s = self.cur.as_ref()?;
        let sk = s.skin?;
        let r = &s.rt[sk];
        let res = r.cur.and_then(|l| r.res_of(l))?;
        let pz = self.pose.now(s);
        self.pose.ray(pz.as_ref(), s, sk, res, o, d, f64::INFINITY).filter(|t| *t > 0.0)
    }

    /// Is world point `p` strictly inside the closed skin mesh? Uses the coarsest resident skin LOD (fast BVH parity test).
    pub fn inside_skin(&self, p: V3) -> bool {
        let Some(s) = self.cur.as_ref() else { return false };
        let Some(sk) = s.skin else { return false };
        let Some(res) = s.rt[sk].res.iter().min_by_key(|r| r.cpu.idx.len()) else { return false };
        let pz = self.pose.now(s);
        self.pose.contains(pz.as_ref(), s, sk, res, p)
    }

    pub fn set_layer(&mut self, l: usize, m: Mode) {
        if l < LAYER_COUNT {
            self.layers[l] = m;
        }
    }
    pub fn cycle_layer(&mut self, l: usize) {
        if l < LAYER_COUNT {
            self.layers[l] = self.layers[l].next();
        }
    }
    pub fn set_all_layers(&mut self, m: Mode) {
        self.layers = [m; LAYER_COUNT];
    }
    pub fn layers_json(&self) -> String {
        let v: Vec<String> = (0..LAYER_COUNT)
            .map(|i| format!("{{\"name\":\"{}\",\"key\":\"{}\",\"mode\":\"{}\"}}", body_core::anatomy::LAYER_NAMES[i], body_core::anatomy::LAYER_KEYS[i], self.layers[i].name()))
            .collect();
        format!("[{}]", v.join(","))
    }

    // ------------------------------------------------------------------------------------------------- selection

    pub fn select(&mut self, n: Option<usize>) {
        self.selected = n;
        self.pinned = n;
        if self.flight_pin != n {
            self.flight_pin = None; // selecting the node we just flew to keeps its trail; anything else drops it
        }
        self.refresh_sel_mask();
    }

    /// Names of the structures currently faded by the cutaway (debug / info), at most 24.
    pub fn cut_names_json(&self, now: f64) -> String {
        let v: Vec<String> = self.cut.any(now).into_iter().take(24).map(|n| js(&self.node_name(n))).collect();
        format!("[{}]", v.join(","))
    }

    pub fn node_json(&self, i: usize) -> String {
        let Some(s) = self.cur.as_ref() else { return "null".into() };
        let n = &s.ana.nodes[i];
        let onto: Vec<String> = n.ontology.iter().map(|(k, v)| format!("[{},{}]", js(k), js(v))).collect();
        let vol = match (n.volume_m3, n.open) {
            (Some(v), false) => format!("{:e}", v),
            _ => "null".into(),
        };
        let kids = n.children.len();
        let tris = n.lods.first().map(|l| l.triangles).unwrap_or(0);
        let cur_lod = s.rt[i].cur.map(|l| l.to_string()).unwrap_or_else(|| "-".into());
        format!(
            "{{\"i\":{},\"id\":{},\"name\":{},\"system\":{},\"layer\":{},\"side\":{},\"ontology\":[{}],\"tier\":{},\"pkg\":{},\"volume_m3\":{},\"open\":{},\"children\":{},\"tris_lod0\":{},\"lod\":\"{}\",\"subject\":{}}}",
            i,
            js(&n.id),
            js(&n.name),
            js(&n.system),
            js(body_core::anatomy::LAYER_NAMES[n.layer as usize]),
            js(n.side.as_deref().unwrap_or("")),
            onto.join(","),
            js(n.tier.as_deref().unwrap_or("")),
            n.pkg.as_ref().map(|p| js(p)).unwrap_or_else(|| "null".into()),
            vol,
            if n.open { "true" } else { "false" },
            kids,
            tris,
            cur_lod,
            js(&s.name)
        )
    }

    pub fn search_json(&self, q: &str) -> String {
        let Some(s) = self.cur.as_ref() else { return "[]".into() };
        let v: Vec<String> = s
            .ana
            .search(q, 9)
            .into_iter()
            .map(|i| {
                let n = &s.ana.nodes[i];
                format!("{{\"i\":{},\"name\":{},\"system\":{},\"mesh\":{}}}", i, js(&n.name), js(&n.system), n.is_mesh)
            })
            .collect();
        format!("[{}]", v.join(","))
    }

    pub fn find(&self, queries: &[&str]) -> Option<usize> {
        self.cur.as_ref().and_then(|s| s.ana.find(queries))
    }

    pub fn node_name(&self, i: usize) -> String {
        self.cur.as_ref().and_then(|s| s.ana.nodes.get(i)).map(|n| n.name.clone()).unwrap_or_default()
    }

    /// Camera state that frames node `i` (keeping the view direction).
    pub fn frame_node(&self, i: usize, c: &CameraState, aspect: f64, min_w: f64) -> Option<CameraState> {
        let s = self.cur.as_ref()?;
        let n = s.ana.nodes.get(i)?;
        // seated on the bike: the box of the node's meshes where they are drawn now
        let (lo, hi) = match self.pose.now(s) {
            Some(pz) => node_tree_box(s, &self.pose, &pz, i).unwrap_or((n.bmin, n.bmax)),
            None => (n.bmin, n.bmax),
        };
        let centre = (lo + hi) * 0.5;
        let r = ((hi - lo).len() * 0.5).max(1e-6);
        Some(CameraState::new(centre, c.yaw, c.pitch, (2.2 * r * aspect.clamp(1., 2.2)).max(min_w)))
    }

    /// The breadcrumb for node `i` as names, root first. Index 0 of the displayed trail is always "Body" (home).
    pub fn crumb_path(&self, i: usize) -> Vec<usize> {
        self.cur.as_ref().map(|s| s.ana.path_to(i)).unwrap_or_default()
    }
    pub fn crumb_names_of(&self, path: &[usize]) -> Vec<String> {
        let Some(s) = self.cur.as_ref() else { return vec![] };
        path.iter().map(|&k| s.ana.nodes[k].name.clone()).collect()
    }

    // ------------------------------------------------------------------------------------------------- picking

    fn pickable(&self, s: &Subject, i: usize) -> bool {
        let n = &s.ana.nodes[i];
        let r = &s.rt[i];
        if self.impact_live {
            return r.cur.is_some() && r.visible && r.a_cut >= 0.5 &&
                (if self.brain_live { &self.regional_brain } else { &self.impacts }).get(i).is_some_and(|c| c[0].is_finite());
        }
        self.layers[n.layer as usize] == Mode::On && r.cur.is_some() && ((r.a_cut >= 0.5 && r.visible) || r.gen_cover)
    }

    /// Mesh navigation can still use a replaced organ, but it cannot obscure
    /// the cells that have taken its place in a rendered atlas inspection.
    pub fn covered_by_detail(&self, node: usize) -> bool {
        self.cur.as_ref().and_then(|s| s.rt.get(node)).is_some_and(|r| r.gen_cover)
    }

    /// First visible, non-ghost surface along the ray: (t, node).
    pub fn pick_ray(&self, o: V3, d: V3) -> Option<(f64, usize)> {
        let s = self.cur.as_ref()?;
        let pz = self.pose.now(s);
        let mut best: Option<(f64, usize)> = None;
        // Skin may be an impacted but translucent envelope. Prefer an
        // impacted interior when the cursor crosses both.
        let mut envelope = None;
        for i in s.ana.mesh_nodes() {
            if !self.pickable(s, i) {
                continue;
            }
            let r = &s.rt[i];
            let Some(res) = r.cur.and_then(|l| r.res_of(l)) else { continue };
            let tmax = best.map(|b| b.0).unwrap_or(f64::INFINITY);
            if let Some(t) = self.pose.ray(pz.as_ref(), s, i, res, o, d, tmax) {
                if t > 0.0 && best.map(|b| t < b.0).unwrap_or(true) {
                    if self.impact_live && s.skin == Some(i) {
                        envelope = Some((t, i));
                    } else {
                        best = Some((t, i));
                    }
                }
            }
        }
        best.or(envelope)
    }

    /// The nearest hit of the ray on structure `root` or its parts only, whatever lies in front of it (zoom lock: a bone
    /// clicked through the cutaway; the plain pick met the muscle over it and the zoom dived into the muscle).
    pub fn pick_ray_in(&self, o: V3, d: V3, root: usize) -> Option<(f64, usize)> {
        let s = self.cur.as_ref()?;
        if root >= s.rt.len() {
            return None;
        }
        let pz = self.pose.now(s);
        let mut best: Option<(f64, usize)> = None;
        for i in s.ana.mesh_nodes() {
            if !s.ana.is_ancestor_or_self(root, i) {
                continue;
            }
            let r = &s.rt[i];
            let Some(res) = r.cur.and_then(|l| r.res_of(l)).or_else(|| r.res.iter().min_by_key(|x| x.lod)) else { continue };
            let tmax = best.map(|b| b.0).unwrap_or(f64::INFINITY);
            if let Some(t) = self.pose.ray(pz.as_ref(), s, i, res, o, d, tmax) {
                if t > 0.0 && best.map(|b| t < b.0).unwrap_or(true) {
                    best = Some((t, i));
                }
            }
        }
        best
    }

    // ------------------------------------------------------------------------------------------------- cutaway

    fn posed_exterior(&self, cam: &CameraState, aspect: f64) -> bool {
        let Some(subject) = self.cur.as_ref() else { return false };
        let Some(skin) = subject.skin else { return false };
        if self.pinned.is_some() || cam.w() <= 0.01 || !self.gen_fade.is_empty() {
            return false;
        }
        let Some(pose) = self.pose.now(subject) else { return false };
        let runtime = &subject.rt[skin];
        let Some(surface) = runtime.cur.and_then(|lod| runtime.res_of(lod)) else { return false };
        let eye = cam.position(aspect);
        let (lo, hi) = self.pose.node_box(Some(&pose), skin, surface.cpu.bmin, surface.cpu.bmax);
        if eye.x < lo.x || eye.x > hi.x || eye.y < lo.y || eye.y > hi.y || eye.z < lo.z || eye.z > hi.z {
            return true;
        }
        !self.pose.contains(Some(&pose), subject, skin, surface, eye)
    }

    fn eval_cut(&mut self, cam: &CameraState, aspect: f64, cursor_ndc: (f64, f64), now: f64) {
        let Some(s) = self.cur.as_ref() else { return };
        if !self.cut_enabled {
            self.cut.clear();
            return;
        }
        let w = cam.w();
        let pos = cam.position(aspect);
        let pz = self.pose.now(s);
        // centre, cursor, and a 7 x 5 grid over the middle of the screen (a blocker anywhere near the focus must be seen)
        let mut rays_ndc: Vec<(f64, f64)> = vec![(0.0, 0.0), cursor_ndc];
        for gx in -3..=3 {
            for gy in -2..=2 {
                rays_ndc.push((gx as f64 * 0.28, gy as f64 * 0.36));
            }
        }
        // candidates: structures that are drawn solid
        let cands: Vec<usize> = s
            .ana
            .mesh_nodes()
            .filter(|&i| {
                let r = &s.rt[i];
                self.layers[s.ana.nodes[i].layer as usize] == Mode::On && !r.res.is_empty()
            })
            .collect();
        let pin = self.pinned;
        let mut rays: Vec<RayCut> = vec![];
        for &(nx, ny) in &rays_ndc {
            let (o, d) = cam.ray(aspect, nx, ny);
            let mut hits: Vec<HitInfo> = vec![];
            for &i in &cands {
                let r = &s.rt[i];
                // use the finest resident (most accurate) mesh for the test
                let Some(res) = r.cur.and_then(|l| r.res_of(l)).or_else(|| r.res.iter().min_by_key(|x| x.lod)) else { continue };
                if let Some(t) = self.pose.ray(pz.as_ref(), s, i, res, o, d, f64::INFINITY) {
                    if t > 0.0 {
                        hits.push(HitInfo { node: i, t, diam: s.ana.nodes[i].max_dim() });
                    }
                }
            }
            // pinned: the nearest hit that belongs to the pinned structure (itself or a descendant)
            let pin_hit = pin.and_then(|p| {
                hits.iter().filter(|h| s.ana.is_ancestor_or_self(p, h.node)).min_by(|a, b| a.t.total_cmp(&b.t)).map(|h| h.node)
            });
            rays.push(evaluate_ray(&hits, w, DEFAULT_K, pin_hit));
        }
        if let Some(r) = rays.first_mut() {
            r.primary = true;
        }
        // structures containing the camera
        let mut inside: Vec<usize> = vec![];
        for &i in &cands {
            let n = &s.ana.nodes[i];
            let r = &s.rt[i];
            let (lo, hi) = self.pose.node_box(pz.as_ref(), i, n.bmin, n.bmax);
            if pos.x < lo.x || pos.y < lo.y || pos.z < lo.z || pos.x > hi.x || pos.y > hi.y || pos.z > hi.z {
                continue;
            }
            if let Some(res) = r.cur.and_then(|l| r.res_of(l)).or_else(|| r.res.iter().min_by_key(|x| x.lod)) {
                if self.pose.contains(pz.as_ref(), s, i, res, pos) {
                    inside.push(i);
                }
            }
        }
        let mut blockers = merge(&rays, &inside);
        // never fade the structure being looked at (pinned / selected) or anything inside it
        if let Some(p) = pin {
            blockers.retain(|&b| !s.ana.is_ancestor_or_self(p, b));
        }
        // the skin layer is only cut away on request: by picking / flying to a structure under it (pin) or with the camera inside the body.
        // Zooming onto the head or any other part of the surface never peels the skin by itself, down to a 1 cm wide view;
        // below that the camera is diving into the skin (epidermal cells, hair follicles) and the shell must open as before.
        if let Some(sk) = s.skin {
            // a wheel zoom that started on the skin keeps it even once the camera is in the epidermis: its cells are the view
            if pin.is_none() && (self.skin_zoom || (w > 0.01 && !inside.contains(&sk))) {
                blockers.retain(|&b| b != sk);
            }
        }
        // E3 reveal rule: a dense grid over the target's screen rectangle; peel layers until >= 60 % of its footprint shows it
        // (every evaluation, i.e. 10 Hz, so the cut is ready well inside 300 ms of a camera arrival)
        let t_rev = crate::now_ms();
        let sig = {
            use std::hash::{Hash, Hasher};
            let mut h = std::collections::hash_map::DefaultHasher::new();
            pin.hash(&mut h);
            for v in [cam.focus.x, cam.focus.y, cam.focus.z, cam.yaw, cam.pitch, cam.log_w, aspect] {
                v.to_bits().hash(&mut h);
            }
            for l in &self.layers {
                (*l as u8).hash(&mut h);
            }
            blockers.hash(&mut h);
            pz.as_ref().map(|z| z.theta.to_bits()).hash(&mut h);
            // resident meshes: count and finest LOD per drawn node (a better mesh can change what a ray hits)
            for &i in &cands {
                let r = &s.rt[i];
                (i, r.res.len(), r.cur).hash(&mut h);
            }
            h.finish()
        };
        if pin.is_some() && sig == self.reveal_sig && self.reveal.target == pin {
            // nothing changed since the last evaluation: same answer, no ray casting
            self.reveal.t = now;
            for e in &self.reveal_extra {
                if !blockers.contains(e) {
                    blockers.push(*e);
                }
            }
            self.last_reveal_eval = now;
            self.cut.update(now, &blockers);
            return;
        }
        self.reveal_sig = sig;
        // the whole skin is the target and the camera is outside the body: nothing can stand between the camera and the skin
        // (every other structure is inside it), so there is nothing to peel and the dense ray grid is skipped. Without this
        // the grid costs 50-160 ms per evaluation on the head while diving into the skin.
        let skin_outside = s.skin.is_some() && s.skin == pin && self.layers[Layer::Skin as usize] == Mode::On && !s.skin.map(|sk| inside.contains(&sk)).unwrap_or(true);
        if skin_outside {
            self.reveal = RevealInfo { target: pin, r: Reveal { frac: 1.0, rect: 0.0, ..Default::default() }, rounds: 0, extra_cut: 0, t: now, rect: [0.0; 4] };
            self.reveal_extra.clear();
        } else if let Some(p) = pin {
            let layers = self.layers;
            if let Some((extra, r, rounds, rect)) = reveal_for(s, &self.pose, pz.as_ref(), &layers, cam, aspect, p, &blockers) {
                for e in &extra {
                    if !blockers.contains(e) {
                        blockers.push(*e);
                    }
                }
                self.reveal = RevealInfo { target: Some(p), r, rounds, extra_cut: extra.len(), t: now, rect };
                self.reveal_extra = extra;
            } else {
                self.reveal = RevealInfo { target: Some(p), r: Reveal { frac: 1.0, rect: 0.0, ..Default::default() }, rounds: 0, extra_cut: 0, t: now, rect: [0.0; 4] };
                self.reveal_extra.clear();
            }
        } else {
            self.reveal = RevealInfo::default();
            self.reveal_extra.clear();
        }
        self.reveal_ms = crate::now_ms() - t_rev;
        self.last_reveal_eval = now;
        self.cut.update(now, &blockers);
    }

    // ------------------------------------------------------------------------------------------------- per frame

    /// Evaluate visibility / LODs / cutaway for the camera and build the draw lists. Call `render` afterwards.
    #[allow(clippy::too_many_arguments)]
    pub fn update(&mut self, cam: &CameraState, aspect: f64, px_h: f64, now: f64, dt: f64, cursor_ndc: (f64, f64), srgb: bool) -> Option<(BodyFrame, usize)> {
        self.time_s = now;
        if self.cur.is_none() {
            return None;
        }
        self.sync_pose();
        let subject = &self.cur.as_ref().unwrap().name;
        if self.diaphragm.as_ref().is_none_or(|v| &v.0 != subject) {
            if let Some((_,v,i,_))=self.diaphragm.take(){self.gpu.release(v,i);}
            if let Some(profile)=body_core::breath::profile(subject) {
                let m=&profile.diaphragm;
                let (v,i)=self.gpu.upload(&m.pos,&m.nrm,&m.idx);
                self.diaphragm=Some((subject.clone(),v,i,m.idx.len() as u32));
            }
        }
        // layer alphas, 150 ms
        let k = (dt / FADE_S) as f32;
        for l in 0..LAYER_COUNT {
            let t = match self.layers[l] {
                Mode::On => [1.0, 0.0],
                Mode::Ghost => [0.0, 1.0],
                Mode::Off => [0.0, 0.0],
            };
            for j in 0..2 {
                let a = &mut self.la[l][j];
                if *a < t[j] {
                    *a = (*a + k).min(t[j]);
                } else if *a > t[j] {
                    *a = (*a - k).max(t[j]);
                }
            }
        }
        let tracked = self.pose.following.filter(|_| self.posed() && cam.w() < 0.32);
        if let Some(subject) = self.cur.as_ref() {
            let follow = self.pose.thigh_turn(subject, cam.w()).or_else(|| {
                let (r,start) = self.pose.release_tilt?;
                let u = (1. - (self.time_s - start) / TILT_S).clamp(0.,1.);
                (u > 0.).then(|| Affine { r: rot_part(&r.r, u*u*(3.-2.*u)), t:[0.;3] })
            });
            if let (Some(turn), Some(pose)) = (follow, self.pose.now(subject)) {
                body_core::camera::set_view_tilt(Some(pose.bike.compose(&turn).r));
            }
        }
        let outside = tracked.is_none() && self.posed_exterior(cam, aspect);
        let skin_layer = Layer::Skin as usize;
        let exterior = outside && self.layers[skin_layer] == Mode::On && self.la[skin_layer][0] == 1.0;
        let no_large_blockers = outside && !exterior && self.cur.as_ref().is_some_and(|subject| {
            subject.ana.mesh_nodes().all(|node| {
                let mesh = &subject.ana.nodes[node];
                self.layers[mesh.layer as usize] != Mode::On || mesh.max_dim() <= DEFAULT_K * cam.w()
            })
        });
        if exterior || no_large_blockers || tracked.is_some() {
            self.cut.clear();
            self.reveal = RevealInfo::default();
            self.reveal_extra.clear();
            self.last_cut_eval = f64::NEG_INFINITY;
            self.last_reveal_eval = f64::NEG_INFINITY;
            self.cut_ms = 0.0;
            self.reveal_ms = 0.0;
        } else if now - self.last_cut_eval >= 1.0 / CUT_HZ {
            self.last_cut_eval = now;
            let tc = crate::now_ms();
            self.eval_cut(cam, aspect, cursor_ndc, now);
            self.cut_ms = crate::now_ms() - tc;
        } else {
            self.cut_ms = 0.0;
        }
        self.badge = cam.w() < BELOW_ANATOMY_W;

        let frame = cam.frame(aspect, None);
        let d = frame.d;
        let basis = cam.basis();
        let pos = cam.position(aspect);
        // far plane: the whole body behind the focus must stay inside
        let (bb_min, bb_max) = match self.view_box() {
            Some(b) => (b.min, b.max),
            None => {
                let s = self.cur.as_ref().unwrap();
                (s.ana.body_min, s.ana.body_max)
            }
        };
        let far_bound = (pos - bb_min).len().max((pos - bb_max).len()) + (bb_max - bb_min).len();
        let frame = cam.frame(aspect, Some(far_bound));
        let tan_h = (FOV_Y * 0.5).tan();
        let tan_w = tan_h * aspect;
        let err_px = self.err_px;
        let cap = self.cap_bytes;
        let focus_p = cam.focus;
        let cut_now: Vec<bool> = {
            let s = self.cur.as_ref().unwrap();
            let mut v = vec![false; s.rt.len()];
            if let Some(node) = tracked {
                for mesh in s.ana.mesh_nodes() { v[mesh] = mesh != node; }
            }
            for n in self.cut.any(now) {
                if n < v.len() {
                    v[n] = true;
                }
            }
            v
        };

        // generated detail on screen: fade the structure it replaces, its parents and children, and every mesh whose box holds the focus
        let gen_nodes: Vec<usize> = self.gen_fade.iter().filter(|g| g.1 > 0.0).map(|g| g.0).collect();
        let gen_w: Vec<f32> = {
            let s = self.cur.as_ref().unwrap();
            let mut v = vec![0.0f32; s.rt.len()];
            for &(gn, gw, scope) in &self.gen_fade {
                if gw <= 0.0 || gn >= v.len() {
                    continue;
                }
                // A full-weight histology section already supplies its own
                // interior fill. Distant whole-organ meshes behind the section
                // would otherwise show through the lumen. Reuse the usual
                // opacity ramp and picking rules, including on zoom-out.
                if scope == FadeScope::Section {
                    if gw >= 1.0 {
                        v.fill(1.0);
                        break;
                    }
                    for a in &mut v {
                        *a = a.max(gw);
                    }
                    continue;
                }
                for i in 0..v.len() {
                    if !s.ana.nodes[i].is_mesh {
                        continue;
                    }
                    let n = &s.ana.nodes[i];
                    // organs around the block: every mesh whose box is within GEN_FADE_RADIUS_M of the focus
                    let dx = (n.bmin.x - focus_p.x).max(0.0).max(focus_p.x - n.bmax.x);
                    let dy = (n.bmin.y - focus_p.y).max(0.0).max(focus_p.y - n.bmax.y);
                    let dz = (n.bmin.z - focus_p.z).max(0.0).max(focus_p.z - n.bmax.z);
                    let near = scope == FadeScope::Nearby && dx * dx + dy * dy + dz * dz <= GEN_FADE_RADIUS_M * GEN_FADE_RADIUS_M;
                    if near || s.ana.is_ancestor_or_self(gn, i) || s.ana.is_ancestor_or_self(i, gn) {
                        v[i] = v[i].max(gw);
                    }
                }
            }
            v
        };

        // seated on the bike: every posed node is culled, LOD-chosen and drawn where the pose puts it
        let pz = self.pose.now(self.cur.as_ref().unwrap());
        // skin envelope: with an opaque skin and an outside camera nothing inside it can be seen
        // Return to ordinary tissue rendering before the L3 band.
        // A regional dissection follows the head, not merely the zoom
        // level. Jumping to another organ must not mask the entire scene.
        self.brain_live = !self.regional_brain.is_empty() && cam.w() > 0.022 && cam.w() <= 0.65
            && self.cur.as_ref().is_some_and(|s| {
                let Some(&i) = s.ana.by_id.get("brain").or_else(|| s.ana.by_id.get("allen_brain")) else {
                    return false;
                };
                let root = &s.ana.nodes[i];
                let (lo, hi) = pz.as_ref().and_then(|pose| node_tree_box(s, &self.pose, pose, i))
                    .unwrap_or((root.bmin, root.bmax));
                (cam.focus - (lo + hi) * 0.5).len() <= 0.5 * (hi - lo).len()
            });
        self.impact_live = self.brain_live || (!self.impacts.is_empty() && cam.w() > 0.022);
        let mapped = self.impact_live;
        let (env_on, skin_box) = {
            let s = self.cur.as_ref().unwrap();
            match s.skin {
                Some(sk) if self.la[Layer::Skin as usize][0] >= 0.99 && s.rt[sk].a_cut >= 0.99 && s.rt[sk].cur.is_some() => {
                    let (lo, hi) = s.own_box(sk).unwrap_or((s.ana.nodes[sk].bmin, s.ana.nodes[sk].bmax));
                    let (lo, hi) = self.pose.node_box(pz.as_ref(), sk, lo, hi);
                    let inside = pos.x > lo.x && pos.x < hi.x && pos.y > lo.y && pos.y < hi.y && pos.z > lo.z && pos.z < hi.z;
                    (!inside, (lo, hi))
                }
                _ => (false, (v3(0.0, 0.0, 0.0), v3(0.0, 0.0, 0.0))),
            }
        };

        self.inst.clear();
        self.solid.clear();
        self.ghost.clear();
        let mut requests: Vec<(f64, usize, usize, f64)> = vec![];
        let mut want_all: HashSet<(usize, usize)> = HashSet::new();
        let focus = cam.focus;
        let mut st = BodyStats { uploaded_total: self.stats.uploaded_total, evicted_total: self.stats.evicted_total, msgs_total: self.stats.msgs_total, upload_ms_max: self.stats.upload_ms_max, upload_ms_frame: self.stats.upload_ms_frame, errors: self.stats.errors, inflight: (self.in_flight + self.groups.len()) as u32, ..Default::default() };
        let base_done = self.cur.as_ref().unwrap().base_complete();
        let mut any_skin_drawn = false;
        let mut any_drawn = false;
        let mut skin_cut = self.skin_cut;
        // Skip the fade-in on first enable. No exposed start frame in a
        // clothing URL. The skin's screen-door fade is authoritative on cuts.
        let inspecting = self.pinned.is_some() && self.pinned != self.cur.as_ref()?.skin;
        // A live impact already masks the skin and garment together via
        // skin_alpha. Fading the underlying garment separately would expose
        // bare skin for the first frames after the impact clears.
        let target = if self.clothing && !self.xray && !inspecting { 1.0 } else { 0.0 };
        self.cloth_alpha += (target - self.cloth_alpha).clamp(-k, k);
        let surface_alpha = self.skin_alpha().0;
        let cover = self.cloth_alpha * surface_alpha;
        let portrait = surface_alpha > 0.999 && !self.xray && !inspecting;
        let iris_i = self.iris_now();
        // heart beat: flags per node (heart meshes move fully, other cardiovascular meshes near the heart follow)
        {
            let s = self.cur.as_ref().unwrap();
            let ok = self.heart.as_ref().map(|h| h.subject == s.name).unwrap_or(false);
            if self.heart_flags.0 != s.epoch || self.heart_flags.1.len() != s.ana.nodes.len() || !ok {
                let hb = if ok { self.heart.as_ref() } else { None };
                self.heart_flags = (
                    if ok { s.epoch } else { u32::MAX },
                    s.ana
                        .nodes
                        .iter()
                        .map(|n| match hb {
                            Some(h) if h.parts.iter().any(|p| *p == n.id) => 2u8,
                            Some(_) if n.system == "cardiovascular" => 3u8,
                            _ => 0u8,
                        })
                        .collect(),
                );
            }
        }
        self.valve_mask = [0.;4];
        self.heart_width = cam.w();
        let pump = self.cardiac_cycle();
        // Fade the colour in the shader's linear space before L3 appears.
        let gain = ((cam.w() as f32 - 0.03) / 0.09).clamp(0.,1.);
        let gain = gain * gain * (3. - 2. * gain);
        let heart_flags = std::mem::take(&mut self.heart_flags.1);
        {
            let layers = self.layers;
            let la = self.la;
            let s = self.cur.as_mut().unwrap();
            let fwd = basis.forward;
            // On returning from a thigh cutaway the skin fades back over
            // the moving mesh. Compute its coverage before iterating so
            // that ordering the skin before/after the thigh is immaterial.
            let recovering = if exterior && self.pose.following.is_some() {
                s.skin.filter(|&i| !cut_now[i] && gen_w[i] <= 0.).map_or(0., |i| (s.rt[i].a_cut+k).min(1.))
            } else { 0. };
            for i in 0..s.ana.nodes.len() {
                if !s.ana.nodes[i].is_mesh {
                    continue;
                }
                let layer = s.ana.nodes[i].layer as usize;
                // smooth the per-node cut alpha
                {
                    let r = &mut s.rt[i];
                    let t = if cut_now[i] { 0.0 } else { 1.0 };
                    if s.skin == Some(i) {
                        skin_cut = if skin_cut < t { (skin_cut + k).min(t) } else { (skin_cut - k).max(t) };
                    }
                    r.gen_cover = !cut_now[i] && gen_w[i] > 0.5 && (s.skin == Some(i) || gen_nodes.contains(&i));
                    let t = f32::min(t, 1.0 - gen_w[i]);
                    if r.a_cut < t {
                        r.a_cut = (r.a_cut + k).min(t);
                    } else if r.a_cut > t {
                        r.a_cut = (r.a_cut - k).max(t);
                    }
                }
                let (lo, hi) = match s.own_box(i) {
                    Some(b) => b,
                    None => {
                        s.rt[i].visible = false;
                        if base_done && layers[layer] != Mode::Off {
                            // nothing resident at all although the base finished: a hole (only if it could be seen)
                            let n = &s.ana.nodes[i];
                            let c = (n.bmin + n.bmax) * 0.5;
                            if (c - pos).dot(fwd) > 0.0 {
                                st.holes += 1;
                            }
                        }
                        continue;
                    }
                };
                let (lo, hi) = self.pose.node_box(pz.as_ref(), i, lo, hi);
                let pmode = if pz.is_some() { self.pose.mode(i).0 as f32 } else { 0.0 };
                let (mut a_solid, mut a_ghost) = (la[layer][0] * s.rt[i].a_cut, la[layer][1] * s.rt[i].a_cut);
                let colours = if self.brain_live { &self.regional_brain } else { &self.impacts };
                let impact = if mapped { colours.get(i).filter(|x| x[0].is_finite()) } else { None };
                if mapped {
                    let cut = s.rt[i].a_cut;
                    // The skin supplies the silhouette. Hide unselected
                    // interiors so overlapping organs don't saturate it.
                    let skin = s.skin == Some(i);
                    let multi = skin && impact.is_some() && self.impacts.iter().enumerate().any(|(j,c)| j!=i && c[0].is_finite());
                    a_solid = if impact.is_some() && !multi { cut } else { 0. };
                    a_ghost = if multi { 0.86*cut } else if skin && impact.is_none() && !self.brain_live { 0.52*cut } else { 0. };
                }
                if s.ana.nodes[i].material == MAT_CLEAR {
                    // glass: never solid, so the iris / sclera behind a cornea or lens stay visible from outside
                    a_ghost = (a_solid * 0.16).max(a_ghost * 0.10);
                    a_solid = 0.0;
                }
                if a_solid < 0.004 && a_ghost < 0.004 {
                    s.rt[i].visible = false;
                    continue;
                }
                // frustum (bounding sphere)
                let c = (lo + hi) * 0.5;
                let rad = (hi - lo).len() * 0.5;
                let rel = c - pos;
                let z = rel.dot(fwd);
                let rr = rad * 1.5;
                let in_view = z + rad > 0.0 && rel.dot(basis.right).abs() <= z.max(0.0) * tan_w + rr && rel.dot(basis.up).abs() <= z.max(0.0) * tan_h + rr;
                // envelope: hidden by the opaque skin
                let eye_part = matches!(s.ana.nodes[i].material, MAT_IRIS | MAT_SCLERA | MAT_CLEAR | MAT_PUPIL | MAT_UVEA | MAT_LIMBUS);
                let enveloped = tracked.is_none() && env_on && !eye_part && layer != Layer::Skin as usize && lo.x > skin_box.0.x && lo.y > skin_box.0.y && lo.z > skin_box.0.z && hi.x < skin_box.1.x && hi.y < skin_box.1.y && hi.z < skin_box.1.z;
                // Mammary structures share the Skin layer with the outer surface.
                // They are internal, unlike areolae and nipples. Leave cutaway,
                // translucent and internal views available for inspection.
                let subdermal = layer == Layer::Skin as usize && matches!(s.ana.nodes[i].id.as_str(),
                    "fat_l" | "fat_r" | "mammary_lobes_l" | "mammary_lobes_r" |
                    "main_lactiferous_ducts_l" | "main_lactiferous_ducts_r" |
                    "main_lactiferous_sinuses_l" | "main_lactiferous_sinuses_r" |
                    "suspensory_ligaments_l" | "suspensory_ligaments_r");
                // Areolae and nipples are separate meshes. Their depth
                // would otherwise overwrite the material on the skin.
                let chest_detail = s.name == "female_ref" && matches!(s.ana.nodes[i].id.as_str(),
                    "areola_l" | "areola_r" | "areolar_tubercles_l" | "areolar_tubercles_r" |
                    "nipple_l" | "nipple_r");
                if cover > 0. && (chest_detail || subdermal) {
                    a_solid *= 1. - cover;
                    a_ghost *= 1. - cover;
                    if a_solid < 0.004 && a_ghost < 0.004 {
                        s.rt[i].visible = false;
                        continue;
                    }
                }
                let behind_skin = exterior && skin_cut >= 1.0 && !eye_part && (layer != Layer::Skin as usize || subdermal)
                    && a_ghost < 0.004;
                if !in_view || (!mapped && (enveloped || behind_skin)) {
                    s.rt[i].visible = false;
                    continue;
                }
                s.rt[i].visible = true;
                st.visible_nodes += 1;
                let zd = dist_to_box(pos, lo, hi);
                let px = (hi - lo).len() / pixel_size(zd.max(1e-9), tan_h, px_h).max(1e-12);
                let lods = &s.ana.nodes[i].lods;
                let wanted = choose_lod(lods, zd.max(1e-9), tan_h, px_h, err_px);
                {
                    let r = &mut s.rt[i];
                    r.wanted = wanted;
                    r.px = px;
                    // choose what to draw: the cheapest resident LOD that is at least as fine as wanted, else the finest resident
                    let best = r.res.iter().filter(|x| x.lod <= wanted).map(|x| x.lod).max().or_else(|| r.res.iter().map(|x| x.lod).min());
                    if let Some(b) = best {
                        if r.cur != Some(b) {
                            if let Some(old) = r.cur {
                                if r.res_of(old).is_some() {
                                    r.fade = Some((old, now));
                                }
                            }
                            r.cur = Some(b);
                        }
                    }
                    if let Some((_, t0)) = r.fade {
                        if now - t0 >= FADE_S {
                            r.fade = None;
                        }
                    }
                    if let Some(l) = r.cur {
                        if let Some(x) = r.res.iter_mut().find(|x| x.lod == l) {
                            x.last_seen = now;
                        }
                    }
                    if r.cur.map(|c| c > wanted).unwrap_or(false) {
                        st.lagging += 1;
                        if px >= 2.0 && r.res_of(wanted).is_none() {
                            want_all.insert((i, wanted));
                            if !r.inflight.contains(&wanted) && !r.failed.contains(&wanted) {
                                requests.push((px, i, wanted, dist_to_box(focus, lo, hi)));
                            }
                        }
                    }
                }
                // draw
                let r = &s.rt[i];
                let Some(cur) = r.cur else {
                    if base_done {
                        st.holes += 1;
                    }
                    continue;
                };
                let n = &s.ana.nodes[i];
                // Replace the static proxy, never stack a second surface over it.
                // Retain its original LOD and picking, layer, and cutaway decisions.
                if self.heart_width >= 0.015 && heart_flags.get(i) == Some(&2) {
                    if let Some(j) = pump.and_then(|h|h.valves.iter().position(|v|v.id==n.id)) {
                        self.valve_mask[j] = a_solid.max(a_ghost);
                        continue;
                    }
                }
                let is_skin = s.skin == Some(i);
                let col = match n.material {
                    MAT_AREOLA => self.appearance.areola_linear(self.tone),
                    MAT_IRIS => self.appearance.iris_linear(iris_i),
                    MAT_PUPIL => [0.004, 0.004, 0.005],
                    MAT_CLEAR => [0.80, 0.88, 1.0],
                    MAT_SCLERA => self.appearance.sclera_linear(),
                    MAT_LIMBUS => self.appearance.limbus_linear(),
                    MAT_UVEA => self.appearance.uvea_linear(iris_i),
                    _ => {
                        let c = n.colour;
                        [c[0], c[1], c[2]]
                    }
                };
                // gene expression: the organ's tissue level on the ramp, grey where the atlas has no tissue; the skin then takes
                // the instance colour (flag -1) instead of its site tones
                let expr_lv = if self.expr_on && self.expr_subject == s.name { Some(self.expr_nodes.get(i).copied().unwrap_or(-1.0)) } else { None };
                let col = match expr_lv {
                    Some(v) if v >= 0.0 => expr_ramp(v),
                    Some(_) => [0.30, 0.30, 0.30],
                    None => col,
                };
                let flow = if gain > 0. && expr_lv.is_none() && self.perfusion.0 == s.name {
                    self.perfusion.1.get(i).copied().filter(|q| q.is_finite() && *q >= 0.)
                } else { None };
                let col = if let Some(ratio) = flow {
                    let ramp = flow_colour(ratio);
                    std::array::from_fn(|j| col[j] + gain * (ramp[j] - col[j]))
                } else { col };
                // Keep expression maps, selection and perfusion colours intact.
                let col = if mapped { impact.copied().unwrap_or([0.28,0.42,0.57]) } else { col };
                let eye = if mapped || expr_lv.is_some() || s.sel_mask[i] || flow.is_some() { 0. } else {
                    match n.material {
                        _ if portrait && n.id == "buccal_mucosa" => 5.,
                        MAT_IRIS => 1.,
                        MAT_PUPIL => 2.,
                        MAT_SCLERA => 3.,
                        // Use the continuous scleral falloff across the atlas
                        // limbus only in a surface portrait. Preserve inspection.
                        MAT_LIMBUS if portrait => 3.,
                        MAT_CLEAR if n.id.starts_with("cornea_") => 4.,
                        _ => 0.,
                    }
                };
                let skin_flag = if is_skin { if mapped || expr_lv.is_some() { -1.0f32 } else { 1.0f32 } } else { heart_flags.get(i).copied().unwrap_or(0) as f32 };
                let hl = if !mapped && s.sel_mask[i] { 1.0f32 } else { 0.0 };
                let push = |res: &Res, lo_b: f32, hi_b: f32, alpha: f32, ghost: bool, inst: &mut Vec<InstBody>, solid: &mut Vec<Draw>, ghostv: &mut Vec<(f64, Draw)>| {
                    let off = (res.cpu.origin - frame.focus) / d;
                    let idx = inst.len() as u32;
                    let muscle = self.pose.muscle(i).map_or(0., |(_,_,slot)| (slot+1) as f32);
                    // Complement the skin's screen-door coverage. Even if
                    // the geometric surfaces intersect, a skin pixel cannot
                    // be overwritten by a solid muscle during this fade.
                    let lo_b = if !ghost && muscle > 0. { lo_b.max(recovering) } else { lo_b };
                    if lo_b >= hi_b { return; }
                    inst.push(InstBody([off.x as f32, off.y as f32, off.z as f32, (1.0 / d) as f32, col[0], col[1], col[2], alpha, lo_b, hi_b, hl, skin_flag, pmode, muscle, 1.0, eye]));
                    let dr = Draw { vpage: res.v.page, ipage: res.i.page, first_index: res.i.start, n_idx: res.n_idx, base_vertex: res.v.start as i32, inst: idx };
                    if ghost {
                        ghostv.push((-(z), dr));
                    } else {
                        solid.push(dr);
                    }
                };
                let ro = r.res_of(cur).unwrap();
                st.tris_drawn += (ro.n_idx / 3) as u64;
                if a_solid >= 0.004 {
                    match r.fade.and_then(|(f, t0)| r.res_of(f).map(|x| (x, ((now - t0) / FADE_S).clamp(0.0, 1.0) as f32))) {
                        Some((old, t)) => {
                            push(ro, 0.0, a_solid * t, 1.0, false, &mut self.inst, &mut self.solid, &mut self.ghost);
                            push(old, a_solid * t, a_solid, 1.0, false, &mut self.inst, &mut self.solid, &mut self.ghost);
                        }
                        None => push(ro, 0.0, a_solid, 1.0, false, &mut self.inst, &mut self.solid, &mut self.ghost),
                    }
                    any_drawn = true;
                    if layer == Layer::Skin as usize {
                        any_skin_drawn = true;
                    }
                }
                if a_ghost >= 0.004 {
                    push(ro, 0.0, 1.0, a_ghost, true, &mut self.inst, &mut self.solid, &mut self.ghost);
                    any_drawn = true;
                }
                st.drawn_nodes += 1;
            }
        }
        self.heart_flags.1 = heart_flags;
        // The two illustrated hemidiaphragms belong to the organ overview.
        // Do not occlude picked tissues, or introduce a selectable atlas ID.
        let run = pz.as_ref().is_some_and(|z|z.p.run.is_some() && z.p.live.is_none());
        if let Some((_,v,i,count))=&self.diaphragm {
            let alpha=self.la[Layer::Organs as usize][0] * self.breath.gain as f32;
            if !mapped && alpha>0.004 && !exterior && self.selected.is_none() {
                let off = frame.focus * (-1. / d);
                let idx=self.inst.len() as u32;
                self.inst.push(InstBody([off.x as f32, off.y as f32, off.z as f32, (1. / d) as f32,
                    0.53,0.135,0.112,1.,0.,alpha,0.,0.,if run {11.}else{0.},0.,1.,0.]));
                self.solid.push(Draw{vpage:v.page,ipage:i.page,first_index:i.start,n_idx:*count,base_vertex:v.start as i32,inst:idx});
                st.tris_drawn+=(*count/3) as u64;
            }
        }
        if let Some(stage) = &self.pose.daily {
            st.tris_drawn += stage.draw(&mut self.inst, &mut self.solid, frame.focus, d);
        }
        // the generic exercise bike (body_core::bike), drawn solid while seated
        if pz.is_some() && self.pose.on {
            for b in &self.pose.bike {
                let dz = if b.tread {
                    pz.as_ref().and_then(|pose|pose.p.run.as_ref()).map_or(0., |run|
                        (1. - (self.pose.crank_deg * 16. / 360.).fract()) * run.stride_m / 16.)
                } else { 0. };
                let off = (v3(b.origin.x, b.origin.y, b.origin.z+dz) - frame.focus) / d;
                let idx = self.inst.len() as u32;
                self.inst.push(InstBody([off.x as f32, off.y as f32, off.z as f32, (1.0 / d) as f32, b.colour[0], b.colour[1], b.colour[2], 1.0, 0.0, 1.0, 0.0, 0.0, b.mode as f32, 0.0, 0.0, 0.0]));
                self.solid.push(Draw { vpage: b.v.page, ipage: b.i.page, first_index: b.i.start, n_idx: b.n_idx, base_vertex: b.v.start as i32, inst: idx });
                st.tris_drawn += (b.n_idx / 3) as u64;
            }
        }
        // sort: solid by page (fewer buffer switches), ghost back to front
        self.solid.sort_by_key(|d| (d.vpage, d.ipage));
        self.ghost.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
        self.ghost_sorted.clear();
        self.ghost_sorted.extend(self.ghost.iter().map(|g| g.1));
        st.draw_calls = (self.solid.len() + self.ghost_sorted.len()) as u32;

        self.skin_cut = skin_cut;

        // timing marks
        if any_drawn {
            let s = self.cur.as_mut().unwrap();
            if s.t_first_draw == 0.0 {
                s.t_first_draw = crate::now_ms();
            }
            if any_skin_drawn && s.t_skin == 0.0 {
                s.t_skin = crate::now_ms();
            }
        }

        // LOD requests. Range path (subject has lods.bin): merge the wanted blocks into a few range requests, nearest to the
        // focus first, at most 4 in flight, and abort requests nobody wants any more. Otherwise one .glb per block.
        {
            let s = self.cur.as_mut().unwrap();
            let use_ranges = self.range_ok && s.ana.lodpack.is_some();
            let mut wants: Vec<Want> = vec![];
            let mut glb: Vec<(f64, usize, usize)> = vec![];
            for &(px, i, lod, dist) in &requests {
                match (use_ranges, s.ana.nodes[i].lods.get(lod).and_then(|l| l.pack)) {
                    (true, Some(p)) => wants.push(Want { node: i, lod, offset: p.offset, len: ranges::block_len(p.vertices, p.triangles), vertices: p.vertices, triangles: p.triangles, dist, px }),
                    _ => glb.push((px, i, lod)),
                }
            }
            // cancel requests whose blocks nobody wants (the camera left): after 0.25 s of nobody wanting them
            let mut to_cancel: Vec<u32> = vec![];
            for (gid, g) in self.groups.iter_mut() {
                if g.cancelled || g.epoch != s.epoch {
                    continue;
                }
                if ranges::still_wanted(&g.pending, &want_all) || now - g.t0 < 0.1 {
                    g.unwanted_since = None;
                } else {
                    let t0 = *g.unwanted_since.get_or_insert(now);
                    if now - t0 >= 0.25 {
                        to_cancel.push(*gid);
                    }
                }
            }
            for gid in to_cancel {
                if let Some(g) = self.groups.get_mut(&gid) {
                    g.cancelled = true;
                    kc_cancel(gid);
                    self.net.range_cancelled += 1;
                }
            }
            let live = self.groups.values().filter(|g| !g.cancelled).count();
            let free = ranges::GROUP_HANDOVER.saturating_sub(live);
            let plan = ranges::plan(&wants, ranges::MERGE_GAP, ranges::MAX_REQUEST);
            let mut queued = plan.iter().skip(free).map(|g| g.items.len()).sum::<usize>();
            if let Some(lp) = s.ana.lodpack.as_ref() {
                for g in plan.iter().take(free) {
                    let gid = self.next_gid;
                    self.next_gid += 1;
                    let items: Vec<String> = g.items.iter().map(|w| format!("[{},{},{},{},{}]", w.node, w.lod, w.offset - g.start, w.vertices, w.triangles)).collect();
                    let url = format!("/packages/{}/{}", s.name, lp.file);
                    kc_range(s.epoch, gid, &url, g.start as f64, g.end as f64, &format!("[{}]", items.join(",")), lp.bytes as f64);
                    for w in &g.items {
                        s.rt[w.node].inflight.push(w.lod);
                    }
                    self.groups.insert(gid, GroupRt { epoch: s.epoch, pending: g.items.iter().map(|w| (w.node, w.lod)).collect(), t0: now, unwanted_since: None, cancelled: false });
                    self.net.range_reqs += 1;
                    self.net.range_req_bytes += g.bytes();
                    self.net.range_blocks += g.items.len() as u64;
                }
            }
            glb.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap_or(std::cmp::Ordering::Equal));
            queued += glb.len().saturating_sub(MAX_INFLIGHT.saturating_sub(self.in_flight));
            st.queued = queued as u32;
            let slots = MAX_INFLIGHT.saturating_sub(self.in_flight);
            for &(_, i, lod) in glb.iter().take(slots) {
                let n = &s.ana.nodes[i];
                if let (Some(pkg), Some(l)) = (n.pkg.as_ref(), n.lods.get(lod)) {
                    let url = format!("/packages/{}/{}/{}", s.name, pkg, l.file);
                    kc_req(s.epoch, i as u32, lod as u32, &url);
                    s.rt[i].inflight.push(lod);
                    self.in_flight += 1;
                    self.net.glb_reqs += 1;
                }
            }
            st.inflight = (self.in_flight + self.groups.len()) as u32;
        }

        // memory cap: evict least-recently-seen LODs that are not in use
        if self.gpu.used_bytes() > cap {
            let target = (cap as f64 * 0.9) as u64;
            let s = self.cur.as_mut().unwrap();
            let mut cands: Vec<(f64, usize, usize)> = vec![];
            for (i, r) in s.rt.iter().enumerate() {
                let base_lod = s.ana.nodes[i].base.as_ref().map(|b| b.lod);
                for x in &r.res {
                    if Some(x.lod) == base_lod || Some(x.lod) == r.cur || r.fade.map(|f| f.0 == x.lod).unwrap_or(false) {
                        continue;
                    }
                    cands.push((x.last_seen, i, x.lod));
                }
            }
            cands.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
            for (_, i, lod) in cands {
                if self.gpu.used_bytes() <= target {
                    break;
                }
                let r = &mut s.rt[i];
                if let Some(p) = r.res.iter().position(|x| x.lod == lod) {
                    let x = r.res.swap_remove(p);
                    self.pose.cache.borrow_mut().remove(&(s.epoch, i, lod));
                    self.gpu.release(x.v, x.i);
                    st.evicted_total += 1;
                }
            }
        }
        st.cut_nodes = cut_now.iter().enumerate().filter(|(i, b)| **b || gen_w[*i] > 0.5).count() as u32;
        st.resident_lods = self.cur.as_ref().unwrap().rt.iter().map(|r| r.res.len() as u32).sum();
        // holes are only meaningful once the base is in; count frames
        if base_done {
            self.frames_counted += 1;
            if st.holes > 0 {
                self.frames_with_holes += 1;
            }
        }
        self.stats = st;

        let mut tint_t = self.appearance.site_table(self.tone);
        let mut surf_t = self.appearance.surface_table();
        // heat flush and sweat (scenario playback, display rule): extra blood redness through the same skin colour model,
        // as the ratio to the site's own redness so melanin and the site specials (lips) are kept; wet skin is glossier
        // and its micro-roughness lower
        if self.flush > 0.0 || self.wet > 0.0 {
            let (fl, wet) = (self.flush.clamp(0.0, 1.0), self.wet.clamp(0.0, 1.0));
            for s in 1..tint_t.len().min(self.appearance.sites.len()) {
                let st = &self.appearance.sites[s];
                let w = flush_weight(&st.name);
                if fl > 0.0 && w > 0.0 {
                    let a = self.appearance.skin_with(self.tone, 1.0, st.redness);
                    let b = self.appearance.skin_with(self.tone, 1.0, (st.redness + FLUSH_MAX * w * fl).min(1.0));
                    for k in 0..3 {
                        tint_t[s][k] *= b[k] / a[k].max(1e-6);
                    }
                }
                if wet > 0.0 && st.name != "scalp" && st.name != "anogenital" {
                    tint_t[s][3] *= 1.0 + 1.2 * wet;
                    surf_t[s][2] *= 1.0 - 0.4 * wet;
                }
            }
        }
        // generated epidermis at the focus keeps the plain skin colour (taken before the hair tint below)
        let epi_c = {
            let t = tint_t[if self.focus_site > 0 && self.focus_site < 21 { self.focus_site } else { 9 }];
            [t[0], t[1], t[2], 1.0]
        };
        // scalp (site 1) and beard zone (site 5) toward the hair colour while a style is shown (display rule). From a
        // head-sized view down to about 3 cm the drawn strands cover more of the scalp by themselves and real scalp shows
        // between them, so the tint eases to 45 % of its weight there
        let near = {
            let t = ((cam.w() as f32 - 0.03) / (0.25 - 0.03)).clamp(0.0, 1.0);
            0.45 + 0.55 * t * t * (3.0 - 2.0 * t)
        };
        let [age_skin, age_finish] = self.ageing.rows();
        let ageing = self.ageing.effective();
        for (site, w) in [(1usize, self.scalp_hair), (5usize, self.beard_shadow)] {
            if w > 0.0 {
                let mut w = (w * near).clamp(0.0, 1.0);
                let mut shade = self.hair_colour;
                if site == 1 && ageing {
                    // Density affects coverage once. Tint only the shadow under the retained groom.
                    w *= age_finish[3];
                    for (c, silver) in shade.iter_mut().zip([0.645, 0.655, 0.67]) {
                        *c += (silver - *c) * age_finish[2];
                    }
                }
                // toward the hair colour a little shadowed (the hair mass shades the skin under it); in linear colour any
                // skin left in the mix outweighs dark hair, so the head-scale weight is close to 1
                for k in 0..3 {
                    tint_t[site][k] = tint_t[site][k] * (1.0 - w) + 0.7 * shade[k] * w;
                }
                tint_t[site][3] *= 1.0 - 0.9 * w;
            }
        }
        let zt = match self.cur.as_ref() {
            Some(c) => self.appearance.zone_table(&c.landmarks),
            None => ([[0.0; 4]; 12], [[0.0; 4]; 12]),
        };
        // heart beat: full motion at organ scale and above, faded out before the heart's generated tissue (L3 shows
        // below w 12 mm, and it does not move) so tissue and mesh stay together
        let heart_rows = {
            let name = self.cur.as_ref().map(|c| c.name.as_str()).unwrap_or("");
            match self.heart.as_ref() {
                Some(h) if self.heart_on && h.subject == name => {
                    let w = cam.w() as f32;
                    let t = ((w - 0.015) / (0.05 - 0.015)).clamp(0.0, 1.0);
                    self.heart_amp = t * t * (3.0 - 2.0 * t);
                    h.rows(self.heart_phase, self.heart_amp)
                }
                _ => {
                    self.heart_amp = 0.0;
                    [[0.0; 4]; 7]
                }
            }
        };
        let [ar, ag, ab] = self.appearance.areola_linear(self.tone);
        let fu = BodyFrame {
            age_skin, age_finish,
            areola: [ar, ag, ab, if self.cur.as_ref()?.name == "male_ref" { 1. } else { 0. }],
            view_proj: frame.view_proj.to_f32(),
            cam: [-(basis.forward.x as f32), -(basis.forward.y as f32), -(basis.forward.z as f32), 0.0],
            right: [basis.right.x as f32, basis.right.y as f32, basis.right.z as f32, 0.0],
            up: [basis.up.x as f32, basis.up.y as f32, basis.up.z as f32, 0.0],
            fwd: [basis.forward.x as f32, basis.forward.y as f32, basis.forward.z as f32, 0.0],
            // z: pixel height at unit view depth (2 tan(fov/2) / viewport px), so a pixel at clip.w is clip.w * z render units
            params: [if srgb { 0.0 } else { 1.0 }, (now % 1000.0) as f32, (2.0 * (FOV_Y * 0.5).tan() / px_h.max(1.0)) as f32, 0.0],
            bg: [0.016, 0.020, 0.030, 1.0],
            wardrobe: [cover, if self.cur.as_ref()?.name == "female_ref" {1.} else {0.},
                       if self.diagram {1.} else {0.}, if ageing {1.} else {0.}],
            tint: tint_t,
            hair: [self.hair_colour[0], self.hair_colour[1], self.hair_colour[2], 1.0],
            epi: epi_c,
            focus: [frame.focus.x as f32, frame.focus.y as f32, frame.focus.z as f32, frame.d as f32],
            sss: [self.appearance.ld_mm[0], self.appearance.ld_mm[1], self.appearance.ld_mm[2], 0.0],
            surf: surf_t,
            zone: zt.0,
            zlab: zt.1,
            fog: [0.0; 4],
            heart: heart_rows,
            breath: {
                let mut rows=self.breath.rows();
                rows[1][1]=if run {1.} else {0.};
                rows
            },
            pose: pz.as_ref().map(|z| z.p.gpu_rows(z.theta)).unwrap_or([[0.0; 4]; bpose::GPU_ROWS]),
            muscles: self.pose.muscles.get(&self.pose.modes.1).filter(|_| pz.is_some() && self.pose.contracting)
                .map(|muscles| muscles.gpu_rows(self.pose.crank_deg)).unwrap_or([[0.;4];64]),
            transport: [[0.;4];6],
            sarc: [[0.;4];5],
        };
        Some((fu, self.inst.len()))
    }

    pub fn cardiac_cycle(&self) -> Option<&'static body_core::chambers::Cycle> {
        // The chamber shader follows the moving trunk and the thoracic field.
        if !self.heart_on { return None; }
        let subject = &self.cur.as_ref()?.name;
        let beat = self.heart.as_ref()?;
        if beat.subject != *subject { return None; }
        body_core::chambers::cycle(subject).filter(|c| (c.beat-beat.beat_s).abs() < 1e-5)
    }

    /// Submit the frame.
    pub fn render(&mut self, gpu: &mut Gpu, fu: &BodyFrame, detail: Option<&mut crate::detail::Detail>) -> Option<u32> {
        let inst = std::mem::take(&mut self.inst);
        let solid = std::mem::take(&mut self.solid);
        let ghost = std::mem::take(&mut self.ghost_sorted);
        let mut detail = detail;
        if let Some(dt) = detail.as_deref_mut() {
            let near = self.heart.as_ref().is_some_and(|h|h.near(fu.focus));
            dt.flow.cardiac(self.cardiac_cycle(),self.valve_mask,near,self.heart_width);
        }
        let r = gpu.render_body(&mut self.gpu, fu, &inst, &solid, &ghost, detail);
        self.inst = inst;
        self.solid = solid;
        self.ghost_sorted = ghost;
        r
    }

    /// Clear the screen (no subject yet).
    pub fn render_empty(&mut self, gpu: &mut Gpu, bg: [f32; 4]) {
        let fu = BodyFrame { view_proj: [0.0; 16], cam: [0.0; 4], right: [0.0; 4], up: [0.0; 4], fwd: [0.0; 4], params: [0.0; 4], bg, wardrobe: [0.;4], areola: [0.;4], age_skin: [0.;4], age_finish: [0.,0.,0.,1.], tint: [[0.0; 4]; 21], hair: [0.0; 4], epi: [0.0; 4], focus: [0.0; 4], sss: [0.0; 4], surf: [[0.0; 4]; 21], zone: [[0.0; 4]; 12], zlab: [[0.0; 4]; 12], fog: [0.0; 4], heart: [[0.0; 4]; 7], breath: [[0.;4];2], muscles: [[0.;4];64], transport: [[0.;4];6], sarc: [[0.;4];5], pose: [[0.0; 4]; bpose::GPU_ROWS] };
        let _ = gpu.render_body(&mut self.gpu, &fu, &[], &[], &[], None);
    }

    /// Structures a generator applies to: nodes carrying one of the ontology ids and a package (so a field can exist).
    /// (node index, package path, bbox min, bbox max)
    /// The node whose package is one of the structure ids (last part of the package path, e.g. `ventricle_l`).
    pub fn find_by_structure(&self, ids: &[&str]) -> Option<usize> {
        let s = self.cur.as_ref()?;
        s.ana.nodes.iter().position(|n| n.pkg.as_deref().map(|p| p.rsplit('/').next().map(|l| ids.contains(&l)).unwrap_or(false)).unwrap_or(false))
    }

    /// Mesh nodes a generator applies to: ontology match, or (many nodes carry no ontology term) the structure id, the last
    /// part of the package path, in `ids`.
    pub fn detail_candidates(&self, ontology: &[String], ids: &[String]) -> Vec<(usize, String, V3, V3)> {
        let Some(s) = self.cur.as_ref() else { return vec![] };
        let mut out = vec![];
        for (i, n) in s.ana.nodes.iter().enumerate() {
            if let Some(p) = &n.pkg {
                let sid = p.rsplit('/').next().unwrap_or("");
                if n.ontology.iter().any(|(_, v)| ontology.iter().any(|o| o == v)) || ids.iter().any(|x| x == sid) {
                    out.push((i, p.clone(), n.bmin, n.bmax));
                }
            }
        }
        out
    }
}

/// Samples per side of the grid laid over the pinned target's screen rectangle.
pub const REVEAL_GRID: usize = 12;

/// Box of node `p`'s meshes and every mesh below it, posed (seated on the bike).
fn node_tree_box(s: &Subject, prt: &PoseRt, pz: &PoseNow, p: usize) -> Option<(V3, V3)> {
    let (mut lo, mut hi) = (v3(f64::MAX, f64::MAX, f64::MAX), v3(f64::MIN, f64::MIN, f64::MIN));
    let mut any = false;
    // meshes only: a group node's own box is the standing one
    for i in 0..s.ana.nodes.len() {
        if s.ana.nodes[i].is_mesh && s.ana.is_ancestor_or_self(p, i) {
            let n = &s.ana.nodes[i];
            if (n.bmax - n.bmin).len() <= 0.0 {
                continue;
            }
            let (a, b) = prt.node_box(Some(pz), i, n.bmin, n.bmax);
            lo = v3(lo.x.min(a.x), lo.y.min(a.y), lo.z.min(a.z));
            hi = v3(hi.x.max(b.x), hi.y.max(b.y), hi.z.max(b.z));
            any = true;
        }
    }
    if !any {
        let n = s.ana.nodes.get(p)?;
        return ((n.bmax - n.bmin).len() > 0.0).then_some((n.bmin, n.bmax));
    }
    Some((lo, hi))
}

/// Screen rectangle (ndc, clamped to the viewport) of a node and everything below it, or None when it is off screen.
fn target_rect(s: &Subject, prt: &PoseRt, pz: Option<&PoseNow>, cam: &CameraState, aspect: f64, p: usize) -> Option<(f64, f64, f64, f64)> {
    let (lo, hi) = match pz {
        Some(z) => node_tree_box(s, prt, z, p)?,
        None => {
            let (mut lo, mut hi) = (v3(f64::MAX, f64::MAX, f64::MAX), v3(f64::MIN, f64::MIN, f64::MIN));
            let mut any = false;
            for i in 0..s.ana.nodes.len() {
                if (i == p || s.ana.nodes[i].is_mesh) && s.ana.is_ancestor_or_self(p, i) {
                    let n = &s.ana.nodes[i];
                    if (n.bmax - n.bmin).len() <= 0.0 {
                        continue;
                    }
                    lo = v3(lo.x.min(n.bmin.x), lo.y.min(n.bmin.y), lo.z.min(n.bmin.z));
                    hi = v3(hi.x.max(n.bmax.x), hi.y.max(n.bmax.y), hi.z.max(n.bmax.z));
                    any = true;
                }
            }
            if !any {
                return None;
            }
            (lo, hi)
        }
    };
    let (mut x0, mut y0, mut x1, mut y1) = (f64::MAX, f64::MAX, f64::MIN, f64::MIN);
    for k in 0..8 {
        let c = v3(if k & 1 == 0 { lo.x } else { hi.x }, if k & 2 == 0 { lo.y } else { hi.y }, if k & 4 == 0 { lo.z } else { hi.z });
        match cam.project_ndc(aspect, c) {
            Some((x, y)) => {
                x0 = x0.min(x);
                x1 = x1.max(x);
                y0 = y0.min(y);
                y1 = y1.max(y);
            }
            None => return Some((-0.95, -0.95, 0.95, 0.95)), // the camera is at or inside the box: use the whole view
        }
    }
    let (x0, y0, x1, y1) = (x0.max(-0.95), y0.max(-0.95), x1.min(0.95), y1.min(0.95));
    if x1 <= x0 || y1 <= y0 {
        return None;
    }
    Some((x0, y0, x1, y1))
}

/// The reveal rule for the pinned target `p`: ray samples over its screen rectangle against every drawn structure,
/// then `plan_reveal` peels the layers in front. `fresh` is what the ordinary cutaway cuts right now.
/// Returns (extra structures to cut, measurement, rounds).
#[allow(clippy::too_many_arguments)]
fn reveal_for(s: &Subject, prt: &PoseRt, pz: Option<&PoseNow>, layers: &[Mode; LAYER_COUNT], cam: &CameraState, aspect: f64, p: usize, fresh: &[usize]) -> Option<(Vec<usize>, Reveal, usize, [f64; 4])> {
    let (x0, y0, x1, y1) = target_rect(s, prt, pz, cam, aspect, p)?;
    let cands: Vec<usize> = s.ana.mesh_nodes().filter(|&i| layers[s.ana.nodes[i].layer as usize] == Mode::On && !s.rt[i].res.is_empty()).collect();
    let mut samples: Vec<Vec<(usize, f64)>> = Vec::with_capacity(REVEAL_GRID * REVEAL_GRID);
    for gx in 0..REVEAL_GRID {
        for gy in 0..REVEAL_GRID {
            let nx = x0 + (x1 - x0) * (gx as f64 + 0.5) / REVEAL_GRID as f64;
            let ny = y0 + (y1 - y0) * (gy as f64 + 0.5) / REVEAL_GRID as f64;
            let (o, d) = cam.ray(aspect, nx, ny);
            let mut hits = vec![];
            for &i in &cands {
                let r = &s.rt[i];
                let Some(res) = r.cur.and_then(|l| r.res_of(l)).or_else(|| r.res.iter().min_by_key(|x| x.lod)) else { continue };
                if let Some(t) = prt.ray(pz, s, i, res, o, d, f64::INFINITY) {
                    if t > 0.0 {
                        hits.push((i, t));
                    }
                }
            }
            samples.push(hits);
        }
    }
    let is_target = |n: usize| s.ana.is_ancestor_or_self(p, n);
    let (extra, r, rounds) = plan_reveal(&samples, &is_target, fresh, REVEAL_MIN, 24);
    Some((extra, r, rounds, [x0, y0, x1, y1]))
}

pub fn js(s: &str) -> String {
    let mut o = String::with_capacity(s.len() + 2);
    o.push('"');
    for c in s.chars() {
        match c {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            '\n' => o.push_str("\\n"),
            c if (c as u32) < 0x20 => o.push(' '),
            c => o.push(c),
        }
    }
    o.push('"');
    o
}

/// Most redness a full heat flush adds (skin_with units; the face's resting redness is 0.14). Display rule.
const FLUSH_MAX: f32 = 0.30;

/// How strongly a skin site shows a heat flush (display rule): thermal flushing is most visible on the face, ears and
/// neck, then the upper chest and the limbs (forearm skin blood flow rises up to ~8x in heat, Johnson & Kellogg); palms and
/// soles have thick skin over their vessels; the scalp is mostly hidden.
fn flush_weight(site: &str) -> f32 {
    match site {
        "face" | "face_lower" => 1.0,
        "ear" => 0.9,
        "eyebrow" | "neck" => 0.8,
        "forearm" => 0.7,
        "trunk_anterior" | "upper_arm" | "hand_dorsum" => 0.6,
        "eyelid" | "trunk_posterior" | "thigh" | "lower_leg" => 0.5,
        "axilla" | "foot_dorsum" | "palm" => 0.4,
        "sole" | "scalp" => 0.3,
        "lip" => 0.2,
        _ => 0.0,
    }
}

/// Blue at half flow, neutral at rest, orange at twice rest. The neutral
/// reference is regional. Values outside the ramp retain exact hover numbers.
fn flow_colour(q: f32) -> [f32; 3] {
    let t = q.max(0.5).log2().clamp(-1., 1.);
    let endpoint = if t < 0. { [0.012, 0.22, 0.84] } else { [1., 0.122, 0.016] };
    std::array::from_fn(|j| 0.60 + t.abs() * (endpoint[j] - 0.60))
}

/// Gene expression colour ramp, linear RGB (the same stops as detail.wgsl `expr_ramp` and the legend #exprleg)
pub fn expr_ramp(u: f32) -> [f32; 3] {
    const C: [[f32; 3]; 5] = [[0.011, 0.004, 0.053], [0.144, 0.009, 0.159], [0.503, 0.040, 0.089], [0.896, 0.188, 0.010], [0.973, 1.000, 0.371]];
    let s = u.clamp(0.0, 1.0) * 4.0;
    let k = (s.floor() as usize).min(3);
    let t = s - k as f32;
    let (a, b) = (C[k], C[k + 1]);
    [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t]
}
