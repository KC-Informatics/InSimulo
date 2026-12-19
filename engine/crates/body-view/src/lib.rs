//! kc-body viewer: WebGPU (via wgpu, web-sys canvas) front end for body-core.
//!
//! Picking is a CPU f64 ray cast against the items drawn last frame (not a depth-buffer readback): a readback is
//! asynchronous (stale by 1-2 frames and a pipeline stall) and the depth value cannot hold a 1 nm offset at 1 m from
//! the origin, while the f64 ray hits the exact analytic surfaces. See README.

mod body;

/// Schematic L5 display cycles. The active L4 material point stays in the viewer.
#[wasm_bindgen]
pub fn exchange_routes() -> String {
    body_core::exchange::ROUTES.to_owned()
}

#[wasm_bindgen]
pub fn exchange_frame(kind: &str, phase: f64) -> Vec<f64> {
    body_core::exchange::frame(kind, phase)
}
mod detail;
mod molecular_view;
mod site;
mod hair;
mod flow;
mod gi_peristalsis;
mod heart;
mod chamber;
mod genhost;
mod tissue_finish;
mod impact_flora;
mod skin_impact;
mod tissue_remodel;
mod gpu;
mod proc;
mod sim_static;
mod vl;

use body_core::camera::{CameraState, OrbitCamera, NOTCH};
use body_core::history::NavHistory;
use body_core::math::{v3, V3};
use body_core::scales::{format_screen_readout, level_of_width, level_width, ruler_marker};
use body_core::scene::pixel_diameter;
use body_core::script::{home_state, Event as SEvent, Script};
use body_core::testscene::{breadcrumb, dive_point, pick_ray, Crumb, Item, ItemKind, Shape, TestScene, TravStats, CULL_D};
use body::{Body, Mode};
use gpu::{BodyGpu, FrameUniform, Gpu, InstanceRaw, MESH_COUNT};
use std::cell::{Cell, RefCell};
use std::collections::{HashMap, HashSet};
use std::rc::Rc;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;
use wasm_bindgen::prelude::*;
use wasm_bindgen::JsCast;

/// Pinch zoom speed relative to the finger distance (1.0 = the picture grows exactly as the fingers spread). A bit above 1
/// so the whole body -> cells range (about 5 decades) takes a few pinches, not a dozen.
const PINCH_GAIN: f64 = 1.6;
/// moving with the zoom lock on: how long a structure stays under the screen centre before the lock (card, highlight) goes to it
const RELOCK_DWELL_S: f64 = 0.25;

#[wasm_bindgen]
extern "C" {
    /// HUD update, called every frame (index.html).
    #[wasm_bindgen(js_name = kcHud)]
    fn kc_hud(readout: &str, marker: f64, level: u32, crumbs: &str, fps: f64, frame_ms: f64, info: &str);
    /// The name label under the cursor changed (empty name = hide it).
    #[wasm_bindgen(js_name = kcHover)]
    fn kc_hover(name: &str, x: f64, y: f64, kind: &str);
    /// Automation events: kind = "checkpoint" | "gate" | "flight" | "done" | "error".
    #[wasm_bindgen(js_name = kcEvent)]
    fn kc_event(kind: &str, name: &str, json: &str);
    /// Anatomy HUD state (JSON), about 5 Hz.
    #[wasm_bindgen(js_name = kcBody)]
    fn kc_body(json: &str);
    #[wasm_bindgen(js_name = kcFocusSearch)]
    fn kc_focus_search();
}

fn window() -> web_sys::Window {
    web_sys::window().expect("window")
}
fn now_ms() -> f64 {
    window().performance().map(|p| p.now()).unwrap_or(0.0)
}

struct Params {
    msaa: u32,
    dpr: Option<f64>,
    shots: bool,
    script: Option<String>,
    budget_ms: f64,
    cap: usize,
    repeat: u32,
    /// "test" keeps the E1 procedural scene
    scene: String,
    subjects: Vec<String>,
    mem_mb: f64,
    err_px: f64,
}

fn parse_params() -> Params {
    let search = window().location().search().unwrap_or_default();
    let q = web_sys::UrlSearchParams::new_with_str(&search).ok();
    let get = |k: &str| q.as_ref().and_then(|q| q.get(k));
    Params {
        msaa: get("msaa").and_then(|s| s.parse().ok()).unwrap_or(4),
        dpr: get("dpr").and_then(|s| s.parse().ok()),
        shots: get("shots").map(|s| s == "1").unwrap_or(false),
        script: get("script"),
        budget_ms: get("budget").and_then(|s| s.parse().ok()).unwrap_or(2.0),
        cap: get("cap").and_then(|s| s.parse().ok()).unwrap_or(30_000),
        repeat: get("repeat").and_then(|s| s.parse().ok()).unwrap_or(1),
        scene: get("scene").unwrap_or_else(|| "body".into()),
        subjects: get("subjects")
            .map(|s| s.split(',').map(|x| x.trim().to_string()).filter(|x| !x.is_empty()).collect())
            .unwrap_or_else(|| vec!["female_ref".into(), "male_ref".into()]), // male_bp3d (BodyParts3D, day 1) stays on disk; ?subjects= can list it
        mem_mb: get("mem").and_then(|s| s.parse().ok()).unwrap_or(1500.0),
        err_px: get("err").and_then(|s| s.parse().ok()).unwrap_or(1.0),
    }
}

#[derive(Default, Clone)]
struct Rec {
    all: Vec<f32>,
    moving: Vec<f32>,
    cpu: Vec<f32>,
    gpu: Vec<f32>,
    collect: Vec<f32>,
    pump: Vec<f32>,
    items_max: usize,
    cache_max: usize,
    missing_frames: u32,
    calls_max: u32,
    calls_sum: u64,
    tris_max: u64,
    gpu_mb_max: f64,
}

fn pct(v: &[f32], p: f64) -> f64 {
    if v.is_empty() {
        return 0.0;
    }
    let mut s = v.to_vec();
    s.sort_by(f32::total_cmp);
    let i = (((s.len() as f64 - 1.0) * p).round() as usize).min(s.len() - 1);
    s[i] as f64
}
fn avg(v: &[f32]) -> f64 {
    if v.is_empty() {
        0.0
    } else {
        v.iter().map(|x| *x as f64).sum::<f64>() / v.len() as f64
    }
}
fn max(v: &[f32]) -> f64 {
    v.iter().cloned().fold(0.0f32, f32::max) as f64
}
fn summary_json(v: &[f32]) -> String {
    let mean = avg(v);
    format!(
        "{{\"frames\":{},\"avg_fps\":{:.2},\"min_fps\":{:.2},\"p50_ms\":{:.2},\"p99_ms\":{:.2},\"worst_ms\":{:.2},\"mean_ms\":{:.3}}}",
        v.len(),
        if mean > 0.0 { 1000.0 / mean } else { 0.0 },
        { let w = max(v); if w > 0.0 { 1000.0 / w } else { 0.0 } },
        pct(v, 0.5),
        pct(v, 0.99),
        max(v),
        mean
    )
}

#[derive(Copy, Clone, PartialEq)]
enum Drag {
    None,
    Orbit,
    Pan,
}

struct App {
    canvas: web_sys::HtmlCanvasElement,
    gpu: Gpu,
    scene: TestScene,
    cam: OrbitCamera,
    hist: NavHistory,
    items: Vec<Item>,
    trav: TravStats,
    params: Params,
    css_w: f64,
    css_h: f64,
    px_w: u32,
    px_h: u32,
    last_t: f64,
    fps_ema: f64,
    frame_ms_ema: f64,
    /// where the CPU time of the last frame went (ingest, wheel pick, body update, detail update, render, hover): debugging
    dbg_ms: [f64; 6],
    fps_acc_n: u32,
    fps_acc_t: f64,
    frame_no: u64,
    // input
    drag: Drag,
    last_x: f64,
    last_y: f64,
    cursor: (f64, f64),
    pointers: HashMap<i32, (f64, f64)>,
    pinch_dist: f64,
    keys: HashSet<String>,
    // scene state
    last_gen: f64,
    crumbs: Vec<Crumb>,
    crumb_str: String,
    /// trail names below the anatomy node while the focus is in generated tissue (tissue, cell level)
    tissue_trail: Vec<String>,
    // script
    script: Option<Script>,
    passes_left: u32,
    pass_no: u32,
    gated: bool,
    skip_frames: u32,
    rec: Rec,
    last_pass: Option<Rec>,
    flight_peak: f64,
    /// floor of the thin-layer slowdown for the flight under way (0: the normal slowdown; 1: none), see `fly_view_rate`
    flight_min_rate: f64,
    returning_from_joint: bool,
    flight_t0: f64,
    flight_w0: f64,
    flight_n: u32,
    arrive: Option<(f64, u32, usize, usize)>,
    gpu_done: Arc<AtomicU64>,
    gpu_submit_ms: f64,
    err: Option<String>,
    // E2 anatomy mode
    body: Option<Body>,
    body_inited: bool,
    saved_heart_on: Option<bool>,
    saved_flow_enabled: Option<bool>,
    saved_flow_speed: Option<f32>,
    body_path: Vec<usize>,
    crumb_t: f64,
    hover_t: f64,
    hover_dirty: bool,
    /// the cursor is over the canvas (not over a panel / outside the window)
    cursor_in: bool,
    /// camera state at the last hover pick: when the camera has moved since, the label is re-picked
    hover_cam: Option<CameraState>,
    hover_sent: Option<(String, i32, i32, String)>,
    detail: Option<detail::Detail>,
    /// generated thing under the cursor (distance, label) when it is nearer than the anatomy
    detail_hover: Option<(f64, String, String)>,
    pinch_mid: (f64, f64),
    last_tap: (f64, f64, f64),
    last_dbl_ms: f64,
    down: (f64, f64, f64),
    wheel: Option<(f64, f64, f64)>,
    /// cursor position (ndc) of the wheel zoom whose anchor was moved into the wall of a generated structure
    dive_xy: Option<(f64, f64)>,
    /// with a zoom lock, where the wheel gesture aims (ndc): the screen centre, or when the centre ray misses the locked
    /// structure (a bronchus, a lung of a pair framed by its box) the nearest point of the screen that meets it; found once
    /// per gesture
    lock_aim: Option<(f64, f64)>,
    /// moving with the lock on (WASD held, a pan drag): the structure now under the screen centre and since when (s); the
    /// lock goes over to it after RELOCK_DWELL_S there, or when the move stops
    relock_pending: Option<(usize, f64)>,
    /// Zoom lock: a click on a structure centres it and the wheel then zooms into the screen centre (into that
    /// structure's tissue), wherever the cursor is; WASD / drags move the view and the zoom follows the centre. Esc, a
    /// click on nothing, Home, Backspace or a flight end it. (point, name, structure)
    zoom_lock: Option<(V3, String, usize)>,
    /// the last single click (x, y, ms): the second click of a double click does not re-lock
    last_click: (f64, f64, f64),
    /// the wheel zoom began with the cursor on the skin: the skin stays the zoom target while its mesh fades into the
    /// generated tissue (without it the next pick goes through the faded skin to whatever lies behind, e.g. the brain)
    wheel_skin: bool,
    /// after Tab from inside generated tissue: (zoom width to keep, deadline in s) until the new body's wall field is loaded
    tab_retarget: Option<(f64, f64)>,
    hud_t: f64,
}

impl App {
    fn anatomy_camera(mut cam: CameraState, motion: Option<(usize, body_core::muscles::MaterialFrame)>) -> CameraState {
        if let Some((_, frame)) = motion {
            let p = cam.focus;
            let [x,y,z] = frame.display_focus([p.x,p.y,p.z], cam.w());
            cam.focus = v3(x,y,z);
        }
        cam
    }

    fn release_muscle(&mut self) {
        let Some(body) = self.body.as_mut() else { return };
        let Some(subject) = body.cur.as_ref() else { return };
        if body.pose.following.is_none() { return; }
        let cam = self.cam.cur;
        // Only a deep cycling release switches to standing. The manual
        // pose stays active, so release from the displayed anchor even at
        // cellular scale. The old rest coordinate can be outside the body.
        if body.pose.articulating() || (body_core::scales::level_of_width(cam.w()) <= 1 && cam.w() < 2.0) {
            self.cam.set_state(Self::anatomy_camera(cam,body.pose.material(subject,cam.focus)));
        }
        body.pose.release(subject,cam.w(),body.time_s);
        if let Some(d) = self.detail.as_mut() { d.moving = None; }
        self.hover_cam = None;
    }
    fn aspect(&self) -> f64 {
        self.css_w / self.css_h
    }

    fn ndc(&self, x: f64, y: f64) -> (f64, f64) {
        (2.0 * x / self.css_w - 1.0, 1.0 - 2.0 * y / self.css_h)
    }

    /// World point under the cursor: nearest drawn surface along the ray, else the focus plane.
    fn pick(&self, nx: f64, ny: f64) -> (V3, Option<(f64, usize)>) {
        if let Some(point) = self.material_point(nx, ny) {
            return (point, None);
        }
        let (o, d) = self.cam.cur.ray(self.aspect(), nx, ny);
        let hit = match &self.body {
            Some(b) => b.pick_ray(o, d),
            None => pick_ray(&self.items, o, d),
        };
        match hit {
            Some((t, _)) => (o + d * t, hit),
            None => {
                let f = self.cam.cur.basis().forward;
                let t = (self.cam.cur.focus - o).dot(f) / d.dot(f);
                (o + d * t, None)
            }
        }
    }

    /// The point on the ray under (nx, ny) at the focal plane.
    fn material_point(&self, nx: f64, ny: f64) -> Option<V3> {
        let body = self.body.as_ref()?;
        let camera = self.cam.cur;
        let delta = self.focal_point(nx,ny) - camera.focus;
        body.pose.rest_offset(body.cur.as_ref()?,camera.focus,delta,camera.w())
    }

    fn focal_point(&self, nx: f64, ny: f64) -> V3 {
        let (o, d) = self.cam.cur.ray(self.aspect(), nx, ny);
        let f = self.cam.cur.basis().forward;
        let t = (self.cam.cur.focus - o).dot(f) / d.dot(f);
        o + d * t
    }

    /// Deep enough that a pick from the camera, inside tissue, meets the far side of what it is in (or an organ behind
    /// it), not what the user is looking at.
    fn deep(&self) -> bool {
        self.cam.cur.w() < 5e-3
    }

    fn fly(&mut self, to: CameraState) {
        self.returning_from_joint = false;
        self.end_skin_wheel();
        self.flight_min_rate = 0.0;
        self.set_zoom_lock(None);
        self.user_moved();
        self.hist.push(self.cam.cur);
        self.cam.fly_to(to);
    }

    fn home_cam(&self) -> CameraState {
        // seated on the bike: frame the posed body and the bike
        if let Some(vb) = self.body.as_ref().and_then(|b| b.view_box()) {
            return body_core::subject::home_state(&vb, self.aspect());
        }
        match self.body.as_ref().and_then(|b| b.cur.as_ref()) {
            Some(s) => body_core::subject::home_state(&s.bbox(), self.aspect()),
            None => home_state(self.aspect()),
        }
    }

    /// Fly to frame a node, keep the view direction, and pin it so the cutaway reveals it.
    fn fly_to_node(&mut self, n: usize) {
        self.fly_to_node_w(n, 0.0);
    }

    /// As `fly_to_node`, but never framing tighter than `min_w` metres across.
    fn fly_to_node_w(&mut self, n: usize, min_w: f64) {
        let a = self.aspect();
        if self.body.as_ref().is_some_and(|b| b.pose.articulating()) {
            self.release_muscle();
        }
        let to = self.body.as_ref().and_then(|b| b.frame_node(n, &self.cam.cur, a, min_w));
        if let Some(to) = to {
            if let Some(b) = self.body.as_mut() {
                b.pinned = Some(n);
            }
            self.fly(to);
            if let Some(b) = self.body.as_mut() {
                b.flight_pin = Some(n); // after fly(), which clears it: the trail ends at this node until the user moves the camera
            }
        }
    }

    fn switch_subject(&mut self, name: Option<String>) {
        self.end_skin_wheel();
        self.set_zoom_lock(None);
        if let Some(b) = self.body.as_mut() {
            // Keep the outgoing rider and its material camera together while
            // the incoming meshes load. Retire the anchor at the actual swap.
            let n = name.unwrap_or_else(|| b.next_subject_name());
            b.switch_to(&n);
        }
    }

    /// Scripted actions (tour / stress).
    fn do_action(&mut self, a: &str) {
        if self.body.is_none() {
            return;
        }
        if a == "home" || a == "out" {
            if let Some(b) = self.body.as_mut() {
                b.pinned = None;
                b.select(None);
            }
            let h = self.home_cam();
            self.fly(h);
        } else if let Some(ids) = a.strip_prefix("fly:struct:") {
            // by structure id (not by a search string): the node whose package is one of the comma-separated ids
            let ids: Vec<&str> = ids.split(',').collect();
            match self.body.as_ref().and_then(|b| b.find_by_structure(&ids)) {
                Some(i) => {
                    let name = self.body.as_ref().map(|b| b.node_name(i)).unwrap_or_default();
                    kc_event("action", a, &format!("{{\"target\":{}}}", body::js(&name)));
                    self.fly_to_node_w(i, 0.0);
                }
                None => kc_event("action", a, "{\"target\":null}"),
            }
            return;
        } else if let Some(q) = a.strip_prefix("fly:") {
            let owned: Vec<&str>;
            let cands: &[&str] = match q {
                "heart" => &["heart", "wall of ventricle", "cardiac"],
                "left ventricle" => &["left ventricle", "ventricle of heart", "left atrium", "heart"],
                "left kidney" => &["left kidney", "kidney"],
                "brain" => &["brain", "white matter of left cerebral hemisphere", "cerebral hemisphere", "cerebrum"],
                "knee" => &["patella", "knee", "femur", "tibia"],
                other => {
                    owned = vec![other];
                    &owned
                }
            };
            let found = self.body.as_ref().and_then(|b| b.find(cands));
            match found {
                Some(i) => {
                    let name = self.body.as_ref().map(|b| b.node_name(i)).unwrap_or_default();
                    kc_event("action", a, &format!("{{\"target\":{}}}", body::js(&name)));
                    // a knee is ~25 cm of anatomy: the patella alone would frame far too tight
                    self.fly_to_node_w(i, if q == "knee" { 0.28 } else { 0.0 });
                }
                None => kc_event("action", a, "{\"target\":null}"),
            }
            return;
        } else if a == "switch:next" {
            if let Some(b) = self.body.as_mut() {
                let cur = b.subject_name().to_string();
                let to = if cur != "male_bp3d" { "male_bp3d" } else { "female_ref" };
                let to = if b.subjects.iter().any(|s| s == to) { to.to_string() } else { b.next_subject_name() };
                b.switch_to(&to);
            }
        } else if a == "hw:load" {
            if let Some(d) = self.detail.as_mut() {
                d.preload();
            }
        } else if a == "hw:target" {
            // the middle of the left ventricle wall, from the loaded field (if no field is there the focus stays)
            let p = self.detail.as_ref().and_then(|d| d.wall_point());
            let c = self.cam.cur;
            let to = match p {
                Some(p) => CameraState::new(body_core::math::v3(p[0], p[1], p[2]), c.yaw, c.pitch, 5e-2),
                None => CameraState::new(c.focus, c.yaw, c.pitch, 5e-2),
            };
            kc_event("action", a, &format!("{{\"point\":{}}}", match p { Some(p) => format!("[{:e},{:e},{:e}]", p[0], p[1], p[2]), None => "null".into() }));
            self.fly(to);
            return;
        } else if let Some(w) = a.strip_prefix("hw:w:") {
            let c = self.cam.cur;
            let w: f64 = w.parse().unwrap_or(c.w());
            self.fly(CameraState::new(c.focus, c.yaw, c.pitch, w));
        } else if a == "stress_setup" {
            if let Some(b) = self.body.as_mut() {
                b.pinned = None;
                b.select(None);
                b.set_all_layers(Mode::On);
                b.set_layer(0, Mode::Off); // skin off: every internal system visible at once
                b.err_px = 0.15;
                b.cut_enabled = false;
            }
        }
        kc_event("action", a, "{}");
    }

    /// The user moved the camera by hand: the trail goes back to following what is at the centre of the screen.
    /// A new navigation that is not a wheel gesture (a flight - Home, a guided zoom, an organ or search result, a breadcrumb,
    /// history -, a click on a structure, a set view, a subject switch) ends a skin wheel zoom. The flag was only re-read
    /// when the next wheel gesture started, so after a wheel zoom onto the skin a guided flight to the brain ran as a skin
    /// zoom: the skin anchor kept the body fill off (black behind the tissue) and the skin was never peeled.
    fn end_skin_wheel(&mut self) {
        self.wheel_skin = false;
        self.wheel = None;
        if let Some(d) = self.detail.as_mut() {
            d.skin_wheel = false;
        }
        if let Some(b) = self.body.as_mut() {
            b.skin_zoom = false;
        }
    }

    fn user_moved(&mut self) {
        if let Some(d) = self.detail.as_mut() { d.liver_preview = None; }
        if let Some(b) = self.body.as_mut() {
            b.flight_pin = None;
        }
    }

    fn set_zoom_lock(&mut self, lock: Option<(V3, String, usize)>) {
        match &lock {
            Some((_, name, _)) => kc_event("zoomlock", "on", &format!("{{\"name\":{}}}", serde_json::to_string(name).unwrap_or_else(|_| "\"\"".into()))),
            None if self.zoom_lock.is_some() => kc_event("zoomlock", "off", "{}"),
            None => {}
        }
        // the tissue display prefers the locked structure's own tissue where organs overlap
        let prefer = lock.as_ref().and_then(|(_, _, root)| {
            let s = self.body.as_ref()?.cur.as_ref()?;
            Some((0..s.ana.nodes.len()).filter(|&i| s.ana.is_ancestor_or_self(*root, i)).collect::<std::collections::HashSet<usize>>())
        });
        if let Some(d) = self.detail.as_mut() {
            if prefer.is_some() {
                d.site.request(None);
            }
            d.prefer_nodes = prefer;
        }
        self.zoom_lock = lock;
    }

    /// Pick under (nx, ny); with a zoom lock, on the locked structure only (what lies in front of it - the muscle over a
    /// bone clicked through the cutaway - is passed through), else the plain pick.
    fn pick_locked(&self, nx: f64, ny: f64) -> (V3, Option<(f64, usize)>) {
        if let (Some((_, _, n)), Some(b)) = (self.zoom_lock.as_ref(), self.body.as_ref()) {
            let (o, d) = self.cam.cur.ray(self.aspect(), nx, ny);
            if let Some((t, i)) = b.pick_ray_in(o, d, *n) {
                return (o + d * t, Some((t, i)));
            }
        }
        self.pick(nx, ny)
    }

    /// With a zoom lock: where the ray under (nx, ny) runs inside the locked structure, as ray parameters (entry, exit).
    fn locked_span(&self, nx: f64, ny: f64) -> Option<(V3, V3, f64, f64)> {
        let (_, _, n) = self.zoom_lock.as_ref()?;
        let b = self.body.as_ref()?;
        let (o, d) = self.cam.cur.ray(self.aspect(), nx, ny);
        let dl = d.len().max(1e-30);
        // cast from 1 m behind the camera: with the camera already inside the structure its entry lies behind the camera
        // (a pick from the camera met the far wall and the aim ran on through it)
        let back = 1.0 / dl;
        let (t_in, _) = b.pick_ray_in(o - d * back, d, *n)?;
        let t_in = t_in - back;
        let t_skip = t_in + 1e-6 / dl;
        let t_out = b.pick_ray_in(o + d * t_skip, d, *n).map(|(t2, _)| t_skip + t2).unwrap_or(t_in + 3.0e-3 / dl);
        Some((o, d, t_in, t_out))
    }

    /// The zoom target with a lock on: the generated-tissue aim point (`dived`) when it lies inside the locked structure,
    /// else a point a little inside it - 1.5 mm in, or half its thickness there if less. The aim point alone went for
    /// whatever tissue was ready along the ray: a femur clicked through the cutaway zoomed into the thigh muscle over it
    /// (a bone's tissue loads only once the camera is inside it). None without a lock.
    fn locked_target(&self, nx: f64, ny: f64, dived: Option<V3>) -> Option<V3> {
        let (o, d, t_in, _) = self.locked_span(nx, ny)?;
        let q = self.locked_mesh_target(nx, ny, dived)?;
        // the structure's generated tissue, where its mesh is a thin shell over it (the male liver capsule)
        let n = self.zoom_lock.as_ref()?.2;
        let t0 = if t_in > 0.0 { t_in } else { ((q - o).dot(d) / d.dot(d).max(1e-60)).max(0.0) };
        Some(self.detail.as_ref().and_then(|det| det.into_node_tissue(n, o, d, t0, q)).unwrap_or(q))
    }

    /// `locked_target` from the mesh of the locked structure alone.
    fn locked_mesh_target(&self, nx: f64, ny: f64, dived: Option<V3>) -> Option<V3> {
        let (o, d, t_in, t_out) = self.locked_span(nx, ny)?;
        if t_in <= 0.0 {
            // the camera is inside it: keep the aim it has; with none (WASD drops it) straight ahead at the focal plane,
            // short of the far wall. The pick from in here met the far wall, or the organ behind: a WASD tap then a wheel
            // went out through the lung into the back muscle, 9.7 cm (Neon)
            if let Some(a) = self.cam.anchor_point() {
                return Some(a);
            }
            let dd = d.dot(d).max(1e-60);
            let tf = (self.focal_point(nx, ny) - o).dot(d) / dd;
            let t = if t_out > 0.0 { tf.min(0.5 * t_out) } else { tf };
            return Some(o + d * t.max(0.0));
        }
        let dd = d.dot(d).max(1e-60);
        if let Some(q) = dived {
            let t = (q - o).dot(d) / dd;
            if t >= t_in && t <= t_out {
                return Some(q);
            }
        }
        let dl = dd.sqrt();
        let depth = (0.5 * (t_out - t_in) * dl).min(1.5e-3);
        Some(o + d * (t_in + depth / dl))
    }

    /// Where a locked wheel gesture aims (ndc): the centre when its ray meets the locked structure (or deep in tissue),
    /// else the nearest point of a spiral around the centre whose ray does; the centre when none does.
    fn locked_aim(&self) -> (f64, f64) {
        if self.deep() || self.locked_span(0.0, 0.0).is_some() {
            return (0.0, 0.0);
        }
        // Try the projected screen position of the locked node's own 3D centre first (and a tight ring around it):
        // paired organs framed by their combined bounding box sit off-centre (e.g. left/right kidney, adrenal, trapezius,
        // cerebral hemisphere), so the centre ray misses them while their own projected centre hits immediately.
        if let Some((lp, _, _)) = self.zoom_lock.as_ref() {
            if let Some((cx, cy)) = self.cam.cur.project_ndc(self.aspect(), *lp) {
                if cx.abs() <= 0.95 && cy.abs() <= 0.95 && self.locked_span(cx, cy).is_some() {
                    return (cx, cy);
                }
                for r in [0.03, 0.06, 0.10] {
                    for a in 0..8 {
                        let ang = std::f64::consts::TAU * a as f64 / 8.0;
                        let (x, y) = (cx + r * ang.cos(), cy + r * ang.sin());
                        if x.abs() <= 0.95 && y.abs() <= 0.95 && self.locked_span(x, y).is_some() {
                            return (x, y);
                        }
                    }
                }
            }
        }
        for k in 1..=12 {
            let r = 0.06 * k as f64;
            let n = 8 + 2 * k;
            for a in 0..n {
                let ang = std::f64::consts::TAU * a as f64 / n as f64 + 0.37 * k as f64;
                let (x, y) = (r * ang.cos(), r * ang.sin());
                if x.abs() > 0.95 || y.abs() > 0.95 {
                    continue;
                }
                if self.locked_span(x, y).is_some() {
                    return (x, y);
                }
            }
        }
        (0.0, 0.0)
    }

    /// The view moved with the lock on (WASD, a pan): the lock follows the structure now at the centre (selected, so the
    /// cutaway holds it), or ends when the centre is on nothing.
    fn relock_centre(&mut self) {
        if self.zoom_lock.is_none() {
            return;
        }
        // still on the locked structure (through what lies in front of it, or with the camera inside it): keep it. The span
        // is cast from behind the camera: a pick from the camera inside the structure met its far wall or missed it
        if let Some((o, d, t_in, _)) = self.locked_span(0.0, 0.0) {
            let q = if t_in > 0.0 { o + d * t_in } else { self.focal_point(0.0, 0.0) };
            if let Some(l) = self.zoom_lock.as_mut() {
                l.0 = q;
            }
            return;
        }
        if self.deep() {
            // off its edge deep in tissue: the centre ray from here meets whatever lies far behind; keep the lock
            return;
        }
        let (p, hit) = self.pick(0.0, 0.0);
        match hit {
            Some((_, n)) => {
                if self.zoom_lock.as_ref().map(|l| l.2) != Some(n) {
                    // while moving, the card and highlight wait until a structure has stayed under the centre a moment: a
                    // fast WASD sweep across the male torso swapped them 10 times in 1.3 s. The ring keeps to the centre.
                    let moving = !self.keys.is_empty() || matches!(self.drag, Drag::Pan);
                    if moving {
                        let since = match self.relock_pending {
                            Some((m, t)) if m == n => t,
                            _ => {
                                self.relock_pending = Some((n, self.last_t));
                                self.last_t
                            }
                        };
                        if self.last_t - since < RELOCK_DWELL_S {
                            if let Some(l) = self.zoom_lock.as_mut() {
                                l.0 = p;
                            }
                            return;
                        }
                    }
                    self.relock_pending = None;
                    let name = self.body.as_ref().map(|b| b.node_name(n)).unwrap_or_default();
                    if let Some(b) = self.body.as_mut() {
                        b.select(Some(n));
                    }
                    self.set_zoom_lock(Some((p, name, n)));
                } else if let Some(l) = self.zoom_lock.as_mut() {
                    l.0 = p;
                }
            }
            None => self.set_zoom_lock(None),
        }
    }

    fn handle_wheel(&mut self, e: &web_sys::WheelEvent) {
        let (x, y) = (e.offset_x() as f64, e.offset_y() as f64);
        let dy = e.delta_y();
        let notches = match e.delta_mode() {
            1 => -dy / 3.0,
            2 => -dy * 10.0,
            _ => -dy / 100.0,
        }
        .clamp(-4.0, 4.0);
        if notches == 0.0 {
            return;
        }
        self.user_moved();
        let (mx,my) = self.ndc(x,y);
        // The material section has a parent-local focal plane. A macro
        // ray hit behind it would displace the anchor by thousands of nm.
        if self.cam.cur.w()<=3.1e-5 && self.detail.as_ref().is_some_and(|d|d.anchored_view()) {
            let pivot=self.focal_point(mx,my);
            self.end_skin_wheel();
            self.cam.zoom_at(notches,pivot,mx,my);
            return;
        }
        // Oblique rectal dives: the front mesh intersection moves away
        // from the thin lining while zooming. Preserve its focal plane
        // continuously, with the normal damped cursor zoom and history.
        if self.cam.cur.w() <= 0.0012 && self.detail.as_ref()
            .is_some_and(|d| d.on_rectal_lining(self.cam.cur.focus))
        {
            let point = self.focal_point(mx, my);
            self.end_skin_wheel();
            self.cam.zoom_at(notches, point, mx, my);
            return;
        }
        if let Some(point) = self.material_point(mx,my) {
            self.end_skin_wheel();
            self.cam.home = Some(self.home_cam());
            self.cam.zoom_at(notches,point,mx,my);
            return;
        }
        if self.zoom_lock.is_some() {
            // a wheel right after the click: the glide that centres the locked point ends now (zooming from the half-way
            // camera aimed past the point - up to 3 cm off, Neon)
            self.cam.finish_glide();
        }
        // zoom lock: into the screen centre (where the locked structure is), not toward the cursor - or, when the centre
        // misses it, the nearest point of the screen on it (an organ chosen from the list is framed by its box, whose
        // centre can be empty: the wheel went into the vertebra behind the bronchus, the oesophagus between the lungs)
        let (nx, ny) = if self.zoom_lock.is_some() {
            if self.wheel.map(|(_, _, wt)| self.last_t - wt > 1.0).unwrap_or(true) {
                self.lock_aim = Some(self.locked_aim());
            }
            self.lock_aim.unwrap_or((0.0, 0.0))
        } else {
            self.ndc(x, y)
        };
        let (p, hit) = self.pick_locked(nx, ny);
        // Capture the hit in rest coordinates before the next animated frame.
        // At whole-body scale the camera tracks the interpolated transition.
        if notches > 0. && self.cam.cur.w() < 0.45 {
            let anchor = self.body.as_mut().and_then(|b| {
                if !b.pose.articulating() {return None}
                let (_,node) = hit?;
                b.pose.capture(b.cur.as_ref()?,node,p)
            });
            if let Some(rest) = anchor {
                let mut state = self.cam.cur;
                state.focus = rest;
                self.cam.set_state(state);
                self.cam.zoom_at(notches, rest, nx, ny);
                return;
            }
        }
        if self.wheel.map(|(_, _, wt)| self.last_t - wt > 1.0).unwrap_or(true) {
            // a new wheel gesture: on the skin when the cursor meets the skin. A skin zoom goes on while the cursor meets
            // nothing near the focal plane: deep in, the skin mesh has faded into its generated tissue and is no longer picked,
            // and what the ray meets instead lies far behind it (the brain behind the cheek), not in view at this scale.
            let on_skin = hit.zip(self.body.as_ref()).map(|((_, i), b)| b.is_skin_node(i)).unwrap_or(false);
            let still = self.wheel_skin && {
                let (o, dir) = self.cam.cur.ray(self.aspect(), nx, ny);
                let f = self.cam.cur.basis().forward;
                let t_focus = (self.cam.cur.focus - o).dot(f) / dir.dot(f);
                let w = self.cam.cur.w();
                match hit {
                    Some((t, _)) => (t - t_focus).abs() * dir.len() > 3.0 * w + 1e-3,
                    None => w < 0.3, // empty sky around the whole body ends a skin zoom
                }
            };
            self.wheel_skin = on_skin || still;
            if let Some(d) = self.detail.as_mut() {
                d.skin_wheel = self.wheel_skin;
            }
        }
        let dived = self.dive_point(nx, ny, p, hit.map(|(_, n)| n));
        let p = if self.zoom_lock.is_some() {
            self.dive_xy = Some((nx, ny));
            let deep = self.deep();
            self.locked_target(nx, ny, dived).or(self.cam.anchor_point()).unwrap_or_else(|| if deep { self.focal_point(nx, ny) } else { p })
        } else {
            match dived {
                Some(q) => {
                    self.dive_xy = Some((nx, ny));
                    q
                }
                None => {
                    if self.dive_xy.map(|(x, y)| (x - nx).abs() > 1e-9 || (y - ny).abs() > 1e-9).unwrap_or(false) {
                        self.dive_xy = None;
                    }
                    p
                }
            }
        };
        let zoom_rate = if notches > 0.0 {
            self.detail.as_ref().map(|d| d.zoom_speed_free()).unwrap_or(1.0)
        } else {
            1.0
        };
        // a zoom out turns about the point under the cursor at the focal plane, never about one behind it: about the dive
        // point in the middle of the liver, 4 cm behind the focus, a zoom out from cell scale (after a WASD tap, which
        // drops the zoom-in record it would retrace) threw the focus 31 m toward the camera - the body shrank to a dot,
        // then snapped home
        let p = if notches < 0.0 {
            let f = self.focal_point(nx, ny);
            if (p - f).dot(self.cam.cur.basis().forward) > 0.0 { f } else { p }
        } else {
            p
        };
        // zooming out wide eases back to the whole body (camera.rs home_pull)
        self.cam.home = Some(self.home_cam());
        self.cam.zoom_at(notches * zoom_rate, p, nx, ny);
        self.wheel = Some((nx, ny, self.last_t));
    }

    /// Zoom anchor for a cursor over a structure that a generator fills (left-ventricle wall): the middle of the part of
    /// the cursor ray that runs inside the structure, so that zooming in ends in the tissue and not on its surface or in
    /// the cavity behind it. When the camera is already inside, the point of the focal plane under the cursor.
    /// None when no generator field is loaded there (the anatomy surface stays the anchor).
    fn dive_point(&self, nx: f64, ny: f64, p: V3, hit_node: Option<usize>) -> Option<V3> {
        let d = self.detail.as_ref()?;
        let (o, dir) = self.cam.cur.ray(self.aspect(), nx, ny);
        if d.skin_anchor_active() {
            // The skin under the cursor. A hit far from the focal plane (the camera has sunk into the coarse skin mesh at
            // 0.1 mm per screen and the ray found the far side of the body) is not a zoom target: stay on the focal plane.
            let f = self.cam.cur.basis().forward;
            let t_focus = (self.cam.cur.focus - o).dot(f) / dir.dot(f);
            let w = self.cam.cur.w();
            if let Some(t) = self.body.as_ref().and_then(|b| b.skin_ray(o, dir)) {
                let hit = o + dir * t;
                if (hit - (o + dir * t_focus)).len() <= 3.0 * w + 1e-3 {
                    return Some(d.snap_point(hit));
                }
            }
            return Some(o + dir * t_focus);
        }
        let dd = dir.dot(dir);
        let t_hit = (p - o).dot(dir) / dd;
        let b = self.cam.cur.basis();
        let t_focus = (self.cam.cur.focus - o).dot(b.forward) / dir.dot(b.forward);
        if let Some(t) = d.dive_t(o, dir, t_hit, t_focus, hit_node) {
            return Some(o + dir * t);
        }
        // Only when the cursor ray missed every anatomy surface and ready organ at tissue scale inside the body:
        // pull smoothly toward the nearest visible on-screen organ tissue rather than diving into an inter-organ gap.
        let w = self.cam.cur.w();
        if hit_node.is_none() && w <= 0.015 {
            if let Some(ap) = self.cam.anchor_point() {
                if d.in_ready_tissue(ap) {
                    return None;
                }
            }
            let focus_p = o + dir * t_focus;
            if self.body.as_ref().map(|body| body.inside_skin(focus_p)).unwrap_or(false) {
                return d.nearest_tissue_point(focus_p, b.right, b.up, b.forward, w);
            }
        }
        None
    }

    fn pointer_down(&mut self, e: &web_sys::PointerEvent) {
        let (x, y) = (e.offset_x() as f64, e.offset_y() as f64);
        self.cursor = (x, y);
        self.cursor_in = e.pointer_type() != "touch"; // no hover tooltips under a finger
        self.down = (x, y, now_ms());
        self.pointers.insert(e.pointer_id(), (x, y));
        let _ = self.canvas.set_pointer_capture(e.pointer_id());
        if self.pointers.len() == 2 {
            self.drag = Drag::None;
            self.cam.pan_end();
            let pts: Vec<_> = self.pointers.values().cloned().collect();
            self.pinch_dist = ((pts[0].0 - pts[1].0).powi(2) + (pts[0].1 - pts[1].1).powi(2)).sqrt().max(1.0);
            self.pinch_mid = ((pts[0].0 + pts[1].0) / 2.0, (pts[0].1 + pts[1].1) / 2.0);
            return;
        }
        self.last_x = x;
        self.last_y = y;
        let b = e.button();
        if b == 1 || b == 2 || (b == 0 && e.shift_key()) {
            let (nx, ny) = self.ndc(x, y);
            let (p, _) = self.pick(nx, ny);
            self.cam.pan_begin(p);
            self.drag = Drag::Pan;
        } else if b == 0 {
            self.drag = Drag::Orbit;
        }
    }

    fn pointer_move(&mut self, e: &web_sys::PointerEvent) {
        let (x, y) = (e.offset_x() as f64, e.offset_y() as f64);
        self.cursor = (x, y);
        if e.pointer_type() == "touch" {
            self.cursor_in = false;
        } else {
            self.cursor_in = true;
            self.hover_dirty = true;
        }
        if !self.pointers.contains_key(&e.pointer_id()) {
            return;
        }
        self.pointers.insert(e.pointer_id(), (x, y));
        if self.pointers.len() == 2 {
            let pts: Vec<_> = self.pointers.values().cloned().collect();
            let dist = ((pts[0].0 - pts[1].0).powi(2) + (pts[0].1 - pts[1].1).powi(2)).sqrt().max(1.0);
            let mid = ((pts[0].0 + pts[1].0) / 2.0, (pts[0].1 + pts[1].1) / 2.0);
            let notches = PINCH_GAIN * (dist / self.pinch_dist).ln() / (-NOTCH.ln());
            self.pinch_dist = dist;
            self.user_moved();
            // two fingers: the point that was under the old midpoint follows the new midpoint (pan) and the zoom heads
            // for it (pinch-zoom toward the midpoint)
            let old = self.pinch_mid;
            self.pinch_mid = mid;
            let (ox, oy) = self.ndc(old.0, old.1);
            let (nx, ny) = self.ndc(mid.0, mid.1);
            if let (Some(before), Some(after)) = (self.material_point(ox,oy), self.material_point(nx,ny)) {
                if (after-before).len() > 1e-12 {
                    self.cam.center_on(self.cam.cur.focus + before - after);
                }
                if notches.abs() > 1e-9 {
                    self.cam.home = Some(self.home_cam());
                    self.cam.zoom_at(notches,before,nx,ny);
                }
                return;
            }
            let (p, hit) = self.pick(ox, oy);
            // over a generated structure the zoom heads for the inside of its wall (as the wheel does), so a pinch
            // from the whole body ends in the tissue and not on the surface
            let pz = if notches.abs() > 1e-9 {
                match self.dive_point(ox, oy, p, hit.map(|(_, n)| n)) {
                    Some(q) => {
                        self.dive_xy = Some((ox, oy));
                        q
                    }
                    None => p,
                }
            } else {
                p
            };
            let (dmx, dmy) = (mid.0 - old.0, mid.1 - old.1);
            if dmx != 0.0 || dmy != 0.0 {
                self.cam.pan_begin(p);
                self.cam.pan_drag(2.0 * dmx / self.css_w, -2.0 * dmy / self.css_h);
                self.cam.pan_end();
            }
            if notches.abs() > 1e-9 {
                let zoom_rate = if notches > 0.0 {
                    self.detail.as_ref().map(|d| d.zoom_speed_free()).unwrap_or(1.0)
                } else {
                    1.0
                };
                self.cam.home = Some(self.home_cam());
                self.cam.zoom_at(notches * zoom_rate, pz, nx, ny);
            }
            return;
        }
        let (dx, dy) = (x - self.last_x, y - self.last_y);
        self.last_x = x;
        self.last_y = y;
        match self.drag {
            Drag::Orbit => {
                self.user_moved();
                self.cam.orbit(dx, dy)
            }
            Drag::Pan => {
                self.user_moved();
                let (sx,sy) = (2.0 * dx / self.css_w, -2.0 * dy / self.css_h);
                if let Some(p) = self.material_point(-sx,-sy) {
                    self.cam.set_state(CameraState {focus:p,..self.cam.cur});
                    return;
                }
                self.cam.pan_drag(sx, sy);
                self.relock_centre();
            }
            Drag::None => {}
        }
    }

    fn pointer_up(&mut self, e: &web_sys::PointerEvent) {
        let (x, y) = (e.offset_x() as f64, e.offset_y() as f64);
        let click = e.type_() == "pointerup" && e.button() == 0 && !e.shift_key() && (x - self.down.0).hypot(y - self.down.1) < 5.0 && now_ms() - self.down.2 < 500.0 && self.pointers.len() == 1;
        let t_click = now_ms();
        let (lx, ly, lt) = self.last_click;
        let second = t_click - lt < 450.0 && (x - lx).hypot(y - ly) < 8.0;
        if click && self.body.is_some() && !second {
            self.last_click = (x, y, t_click);
            let (nx, ny) = self.ndc(x, y);
            if let Some(point) = self.material_point(nx,ny) {
                self.user_moved();
                self.cam.center_on(point);
                self.end_skin_wheel();
                return;
            }
            let (p, hit) = self.pick(nx, ny);
            if let Some(b) = self.body.as_mut() {
                b.select(hit.map(|h| h.1));
            }
            // lock the zoom on what was clicked and bring it to the centre; a click on nothing unlocks
            match hit {
                Some((_, n)) => {
                    let name = self.body.as_ref().map(|b| b.node_name(n)).unwrap_or_default();
                    self.user_moved();
                    self.end_skin_wheel();
                    self.cam.center_on(p);
                    self.dive_xy = None;
                    self.set_zoom_lock(Some((p, name, n)));
                }
                None => self.set_zoom_lock(None),
            }
        }
        // a double tap on a touch screen acts as a double click (browsers do not reliably synthesise dblclick for touch)
        if click && e.pointer_type() == "touch" {
            let t = now_ms();
            let (lx, ly, lt) = self.last_tap;
            if t - lt < 350.0 && (x - lx).hypot(y - ly) < 32.0 {
                self.last_tap = (0.0, 0.0, 0.0);
                self.double_click_at(x, y);
            } else {
                self.last_tap = (x, y, t);
            }
        }
        self.pointers.remove(&e.pointer_id());
        let _ = self.canvas.release_pointer_capture(e.pointer_id());
        if self.drag == Drag::Pan {
            self.cam.pan_end();
        }
        self.drag = Drag::None;
    }

    fn dblclick(&mut self, e: &web_sys::MouseEvent) {
        if now_ms() - self.last_dbl_ms < 600.0 {
            return; // the double tap was already handled from the pointer events
        }
        self.double_click_at(e.offset_x() as f64, e.offset_y() as f64);
    }

    fn double_click_at(&mut self, x: f64, y: f64) {
        self.last_dbl_ms = now_ms();
        self.user_moved();
        let (nx, ny) = self.ndc(x, y);
        // NAVIGATION.md: double-click flies to the clicked point and zooms in x8, on the real bodies too.
        // (Framing a whole structure is F; double-clicking the skin must not just re-frame the body.)
        // the first click of the double click has locked on the point (and started centring it): fly to that point
        let recent = now_ms() - self.last_click.2 < 700.0;
        let (p, hit) = match (&self.zoom_lock, recent) {
            (Some((q, _, _)), true) => (*q, None),
            _ => self.pick(nx, ny),
        };
        let mut to = self.cam.cur;
        to.focus = p;
        to.log_w = (self.cam.cur.w() / 8.0).max(body_core::scales::W_MIN).log10();
        let keep = self.zoom_lock.clone();
        self.fly(to);
        // a double click keeps (or makes) the zoom lock on the point it flew to
        let lock = match (keep, hit) {
            (Some((_, n, i)), _) => Some((n, i)),
            (None, Some((_, i))) => Some((self.body.as_ref().map(|b| b.node_name(i)).unwrap_or_default(), i)),
            (None, None) => None,
        };
        if let Some((name, i)) = lock {
            self.set_zoom_lock(Some((p, name, i)));
        }
    }

    /// Touch "frame": the selected structure, else what is under the screen centre.
    fn frame_sel(&mut self) {
        let sel = self.body.as_ref().and_then(|b| b.selected);
        if let Some(n) = sel {
            self.fly_to_node(n);
            return;
        }
        let (nx, ny) = (0.0, 0.0);
        if let Some((_, n)) = self.pick(nx, ny).1 {
            self.fly_to_node(n);
        }
    }

    /// Touch ruler: jump to screen width `w`. Going in aims at what is in the middle of the screen (inside the wall of a
    /// generated structure when its field is loaded); going out keeps the focus.
    fn fly_scale(&mut self, w: f64) {
        self.user_moved();
        let c = self.cam.cur;
        let mut to = c;
        to.log_w = w.clamp(body_core::scales::W_MIN, 4.0).log10();
        if w < c.w() {
            let (p, hit) = self.pick(0.0, 0.0);
            let q = self.dive_point(0.0, 0.0, p, hit.map(|(_, n)| n)).or(hit.map(|_| p));
            if let Some(q) = q {
                to.focus = q;
            }
        }
        self.fly(to);
    }

    /// Touch "back": out by one level of the trail (cells -> tissue -> organ -> its parent ... -> body).
    fn back_out(&mut self) {
        if self.body.is_none() {
            return;
        }
        let c = self.cam.cur;
        let tl = self.tissue_trail.len();
        if tl >= 2 {
            self.fly(CameraState::new(c.focus, c.yaw, c.pitch, 2.5e-3_f64.max(c.w())));
            return;
        }
        if tl == 1 {
            self.fly(CameraState::new(c.focus, c.yaw, c.pitch, 5e-2_f64.max(c.w())));
            return;
        }
        let n = self.body_path.len();
        if n >= 2 {
            let i = n - 1; // crumb index of the parent: 0 = Body, i>=1 = body_path[i-1]
            let node = self.body_path[i - 1];
            self.fly_to_node(node);
        } else {
            let h = self.home_cam();
            if let Some(b) = self.body.as_mut() {
                b.pinned = None;
                b.select(None);
            }
            self.fly(h);
        }
    }

    fn goto_level(&mut self, level: usize) {
        self.user_moved();
        let mut to = self.cam.cur;
        to.log_w = level_width(level).log10();
        self.fly(to);
    }

    fn frame_under_cursor(&mut self) {
        let (nx, ny) = self.ndc(self.cursor.0, self.cursor.1);
        let (_, hit) = self.pick(nx, ny);
        if self.body.is_some() {
            if let Some((_, n)) = hit {
                self.fly_to_node(n);
            }
            return;
        }
        if let Some((_, i)) = hit {
            let it = self.items[i];
            let size = it.half.x.max(it.half.y).max(it.half.z) * 2.0;
            let mut to = self.cam.cur;
            to.focus = it.centre;
            to.log_w = (size * 3.5).clamp(body_core::scales::W_MIN, 4.0).log10();
            self.fly(to);
        }
    }

    fn key_down(&mut self, e: &web_sys::KeyboardEvent) {
        if e.ctrl_key() || e.alt_key() || e.meta_key() || key_target_is_typing(e) {
            return;
        }
        let k = e.key();
        let kl = k.to_lowercase();
        if self.body.is_some() {
            if e.shift_key() {
                if let Some(li) = body_core::anatomy::LAYER_KEYS.iter().position(|x| x.to_lowercase() == kl) {
                    if !e.repeat() {
                        if let Some(b) = self.body.as_mut() {
                            b.cycle_layer(li);
                        }
                    }
                    e.prevent_default();
                    return;
                }
            }
            match kl.as_str() {
                "/" => {
                    kc_focus_search();
                    e.prevent_default();
                    return;
                }
                "tab" => {
                    // Tab is the browser's focus key first: it switches body only for a pointer user whose focus sits on the 3D view itself. A
                    // keyboard user (focus on a control, on the page, or on the view reached with Tab) is never intercepted and so can walk the
                    // toolbar, Layers and panel controls; Shift+Tab always goes back.
                    if tab_switches_body(e) {
                        if !e.repeat() {
                            self.switch_subject(None);
                        }
                        e.prevent_default();
                    }
                    return;
                }
                "escape" => {
                    if let Some(b) = self.body.as_mut() {
                        b.select(None);
                    }
                    self.set_zoom_lock(None);
                    return;
                }
                "c" => {
                    if let Some(b) = self.body.as_mut() {
                        b.cut_enabled = !b.cut_enabled;
                    }
                    e.prevent_default();
                    return;
                }
                _ => {}
            }
        }
        let handled = match kl.as_str() {
            "w" | "a" | "s" | "d" | "arrowup" | "arrowdown" | "arrowleft" | "arrowright" => {
                self.keys.insert(kl);
                true
            }
            "home" => {
                let h = self.home_cam();
                self.fly(h);
                true
            }
            "backspace" => {
                let cur = self.cam.cur;
                let s = if e.shift_key() { self.hist.forward(cur) } else { self.hist.back(cur) };
                if let Some(s) = s {
                    self.end_skin_wheel();
                    self.set_zoom_lock(None);
                    self.flight_min_rate = 0.0;
                    self.cam.fly_to(s);
                }
                true
            }
            "f" => {
                if !e.repeat() {
                    self.frame_under_cursor();
                }
                true
            }
            d if d.len() == 1 && d.as_bytes()[0] >= b'1' && d.as_bytes()[0] <= b'9' => {
                if !e.repeat() {
                    self.goto_level((d.as_bytes()[0] - b'1') as usize);
                }
                true
            }
            _ => false,
        };
        if handled {
            e.prevent_default();
        }
    }

    fn resize_if_needed(&mut self) {
        let css_w = self.canvas.client_width().max(1) as f64;
        let css_h = self.canvas.client_height().max(1) as f64;
        let dpr = self.params.dpr.unwrap_or_else(|| window().device_pixel_ratio()).clamp(0.5, 3.0);
        let pw = (css_w * dpr).round().max(1.0) as u32;
        let ph = (css_h * dpr).round().max(1.0) as u32;
        self.css_w = css_w;
        self.css_h = css_h;
        self.cam.aspect = css_w / css_h;
        if pw != self.px_w || ph != self.px_h {
            self.canvas.set_width(pw);
            self.canvas.set_height(ph);
            self.gpu.resize(pw, ph);
            self.px_w = pw;
            self.px_h = ph;
        }
    }

    fn scene_ready(&self, now: f64) -> bool {
        if let Some(b) = &self.body {
            // the heart-wall run also waits for the generator runtime (fields loaded, wanted tiles in)
            if self.script.as_ref().map(|s| s.name == "heartwall").unwrap_or(false) {
                if let Some(d) = self.detail.as_ref() {
                    if !d.settled() {
                        return false;
                    }
                }
            }
            return b.is_ready(now);
        }
        self.trav.missing == 0 && self.scene.cache.pending_len() == 0 && now - self.last_gen > 0.2
    }

    fn state_json(&self) -> String {
        let c = self.cam.cur;
        let spd = self
            .detail
            .as_ref()
            .map(|d| if self.cam.flight.is_some() { d.zoom_speed_flight() } else { d.zoom_speed_free() })
            .unwrap_or(1.0);
        format!(
            "{{\"focus\":[{:e},{:e},{:e}],\"yaw\":{},\"pitch\":{},\"w\":{:e},\"log_w\":{},\"aspect\":{},\"css\":[{},{}],\"px\":[{},{}],\"moving\":{},\"flying\":{},\"zoom_speed\":{:.4}}}",
            c.focus.x, c.focus.y, c.focus.z, c.yaw, c.pitch, c.w(), c.log_w, self.aspect(), self.css_w, self.css_h, self.px_w, self.px_h,
            self.cam.is_moving(), self.cam.flight.is_some(), spd
        )
    }

    fn checkpoint_json(&self, name: &str, now: f64) -> String {
        let mut j = self.checkpoint_json_base(name, now);
        if self.body.is_some() {
            j.pop();
            j.push_str(&format!(",\"body\":{}", self.body_json()));
            if let Some(d) = self.detail.as_ref() {
                j.push_str(&format!(",\"detail\":{}", d.stats_json()));
            }
            j.push('}');
        }
        j
    }

    /// The scale readout; a second line names what is generated on screen and how it is known.
    fn readout_text(&self, w: f64) -> String {
        let mut s = format_screen_readout(w);
        if let Some(l) = self.detail.as_ref().and_then(|d| d.readout.as_ref()) {
            s.push('\n');
            s.push_str(l);
        }
        s
    }

    fn checkpoint_json_base(&self, name: &str, now: f64) -> String {
        format!(
            "{{\"name\":\"{}\",\"pass\":{},\"t\":{:.3},\"camera\":{},\"items\":{},\"missing\":{},\"pending\":{},\"cache\":{},\"generated\":{},\"evicted\":{},\"fps\":{:.1},\"crumb\":\"{}\",\"readout\":\"{}\"}}",
            name, self.pass_no, now, self.state_json(), self.items.len(), self.trav.missing, self.scene.cache.pending_len(), self.scene.cache.len(),
            self.scene.cache.generated_total, self.scene.cache.evicted_total, self.fps_ema, self.crumb_str.replace('"', "'").replace('\u{1f}', " > "),
            format_screen_readout(self.cam.cur.w())
        )
    }

    fn pass_json(&self, rec: &Rec) -> String {
        format!(
            "{{\"script\":\"{}\",\"pass\":{},\"all\":{},\"moving\":{},\"cpu_ms\":{{\"avg\":{:.3},\"max\":{:.3}}},\"gpu_latency_ms\":{{\"avg\":{:.3},\"max\":{:.3}}},\"collect_ms\":{{\"avg\":{:.3},\"max\":{:.3}}},\"pump_ms\":{{\"avg\":{:.3},\"max\":{:.3}}},\"items_max\":{},\"cache_max\":{},\"cache_cap\":{},\"generated\":{},\"evicted\":{},\"frames_with_missing\":{},\"adapter\":\"{}\",\"calls_max\":{},\"calls_avg\":{:.1},\"tris_max\":{},\"gpu_mb_max\":{:.1},\"body\":{}}}",
            self.script.as_ref().map(|s| s.name.as_str()).unwrap_or(""),
            self.pass_no,
            summary_json(&rec.all),
            summary_json(&rec.moving),
            avg(&rec.cpu), max(&rec.cpu),
            avg(&rec.gpu), max(&rec.gpu),
            avg(&rec.collect), max(&rec.collect),
            avg(&rec.pump), max(&rec.pump),
            rec.items_max, rec.cache_max, self.scene.cache.cap,
            self.scene.cache.generated_total, self.scene.cache.evicted_total, rec.missing_frames,
            self.gpu.adapter_info.replace('\'', ""),
            rec.calls_max,
            if rec.all.is_empty() { 0.0 } else { rec.calls_sum as f64 / rec.all.len() as f64 },
            rec.tris_max,
            rec.gpu_mb_max,
            self.body_stats_json()
        )
    }

    fn handle_script_events(&mut self, ev: Vec<SEvent>, now: f64) {
        for e in ev {
            match e {
                SEvent::Checkpoint(n) => {
                    self.update_crumbs();
                    let j = self.checkpoint_json(&n, now);
                    kc_event("checkpoint", &n, &j);
                }
                SEvent::Gate(n) => {
                    if self.params.shots {
                        self.gated = true;
                        let j = self.checkpoint_json(&n, now);
                        kc_event("gate", &n, &j);
                    } else if let Some(s) = self.script.as_mut() {
                        s.resume();
                    }
                }
                SEvent::Action(a) => self.do_action(&a),
                SEvent::FlightStart => {
                    self.flight_t0 = now;
                    self.flight_peak = self.cam.cur.w();
                    self.flight_w0 = self.cam.cur.w();
                }
                SEvent::FlightEnd => {
                    self.flight_n += 1;
                    self.arrive = Some((now, self.flight_n, self.trav.missing, self.scene.cache.pending_len()));
                    let j = format!(
                        "{{\"n\":{},\"duration_s\":{:.3},\"from_w\":{:e},\"to_w\":{:e},\"peak_w\":{:e}}}",
                        self.flight_n, now - self.flight_t0, self.flight_w0, self.cam.cur.w(), self.flight_peak
                    );
                    kc_event("flight", &format!("{}#{}", self.script.as_ref().map(|s| s.name.as_str()).unwrap_or(""), self.flight_n), &j);
                }
                SEvent::Finished => {
                    let rec = std::mem::take(&mut self.rec);
                    let j = self.pass_json(&rec);
                    self.last_pass = Some(rec);
                    let name = self.script.as_ref().map(|s| s.name.clone()).unwrap_or_default();
                    kc_event("done", &name, &j);
                    if self.passes_left > 1 {
                        self.passes_left -= 1;
                        self.pass_no += 1;
                        self.flight_n = 0;
                        let a = self.aspect();
                        self.script = Script::new(&name, a);
                    } else {
                        self.script = None;
                    }
                }
            }
        }
    }

    fn update_crumbs(&mut self) {
        if self.body.is_some() {
            return;
        }
        self.crumbs = breadcrumb(&self.scene, &self.items, self.cam.cur.focus);
        self.crumb_str = self.crumbs.iter().map(|c| c.label.clone()).collect::<Vec<_>>().join("\u{1f}");
    }

    fn frame_test(&mut self, now: f64) -> (f64, f64, f64) {
        // scene
        let t0 = now_ms();
        self.trav = self.scene.collect(&self.cam.cur, self.aspect(), self.css_h, now, &mut self.items);
        let t1 = now_ms();
        let mut gen = 0;
        while now_ms() - t1 < self.params.budget_ms {
            let n = self.scene.pump(1, now);
            if n == 0 {
                break;
            }
            gen += n;
        }
        if gen > 0 {
            self.last_gen = now;
        }
        let t2 = now_ms();
        if let Some((t_arr, n, m0, p0)) = self.arrive {
            if now - t_arr >= 0.5 {
                self.arrive = None;
                let j = format!(
                    "{{\"n\":{},\"at_arrival\":{{\"missing\":{},\"pending\":{}}},\"at_plus_0_5s\":{{\"missing\":{},\"pending\":{},\"items\":{},\"elapsed_s\":{:.3}}}}}",
                    n, m0, p0, self.trav.missing, self.scene.cache.pending_len(), self.items.len(), now - t_arr
                );
                let name = self.script.as_ref().map(|s| s.name.as_str()).unwrap_or("");
                kc_event("arrival", &format!("{}#{}", name, n), &j);
            }
        }

        // render
        let d = self.cam.cur.distance(self.aspect());
        let fr = self.cam.cur.frame(self.aspect(), Some(CULL_D * d));
        let fwd = self.cam.cur.basis().forward;
        let cam_pos = fwd * -1.0;
        let fu = FrameUniform {
            view_proj: fr.view_proj.to_f32(),
            cam: [cam_pos.x as f32, cam_pos.y as f32, cam_pos.z as f32, 0.0],
            fog: [CULL_D as f32 * 0.45, CULL_D as f32 * 0.95, if self.gpu.srgb_surface { 0.0 } else { 1.0 }, 0.0],
            bg: [0.016, 0.022, 0.034, 1.0],
        };
        let mut buckets: [Vec<InstanceRaw>; MESH_COUNT] = Default::default();
        let cp = self.cam.cur.position(self.aspect());
        for it in &self.items {
            let c = fr.to_render(it.centre);
            let h = it.half / d;
            let z = (it.centre - cp).dot(fwd);
            let hmax = it.half.x.max(it.half.y).max(it.half.z);
            let px = pixel_diameter(&self.cam.cur, self.css_h, hmax, z.max(hmax * 0.01));
            let mesh = match it.shape {
                Shape::Sphere => {
                    if px < 24.0 {
                        4
                    } else {
                        0
                    }
                }
                Shape::Cube => 1,
                Shape::Cylinder => 2,
                Shape::Octa => 3,
            };
            let var = if it.kind == ItemKind::Body { 1.0 } else { 0.82 + 0.36 * ((it.rot[0] * 91.7).fract().abs()) };
            buckets[mesh].push(InstanceRaw([
                c[0], c[1], c[2], it.lo,
                h.x as f32, h.y as f32, h.z as f32, it.hi,
                it.rot[0], it.rot[1], it.rot[2], it.rot[3],
                it.colour[0], it.colour[1], it.colour[2], var,
            ]));
        }
        let mut inst: Vec<InstanceRaw> = Vec::with_capacity(self.items.len());
        let mut counts = [0u32; MESH_COUNT];
        for (i, b) in buckets.iter().enumerate() {
            counts[i] = b.len() as u32;
            inst.extend_from_slice(b);
        }
        match self.gpu.render(&fu, &inst, &counts) {
            Ok(_) => {}
            Err(e) => {
                if self.err.is_none() {
                    kc_event("error", "render", &e);
                }
                self.err = Some(e);
            }
        }
        (t0, t1, t2)
    }

    fn body_stats_json(&self) -> String {
        let Some(b) = &self.body else { return "{}".into() };
        let st = &b.stats;
        let (done, total, inflight, nxt) = b.loading_summary();
        let mb = |x: u64| x as f64 / 1048576.0;
        format!(
            "{{\"drawn\":{},\"calls\":{},\"tris\":{},\"visible\":{},\"holes\":{},\"holes_frames\":{},\"frames_counted\":{},\"lagging\":{},\"cut\":{},\"resident_lods\":{},\"gpu_used_mb\":{:.1},\"gpu_reserved_mb\":{:.1},\"cap_mb\":{:.0},\"uploaded_mb\":{:.1},\"evicted\":{},\"upload_ms\":{:.2},\"upload_ms_max\":{:.2},\"errors\":{},\"msgs\":{},\"queued\":{},\"inflight\":{},\"base\":[{},{}],\"next_permille\":{},\"err_px\":{},\"net\":{{\"range_reqs\":{},\"range_req_bytes\":{},\"range_cancelled\":{},\"range_blocks\":{},\"glb_reqs\":{},\"range_fallbacks\":{},\"range_ok\":{},\"groups\":{}}},\"reveal\":{},\"detail\":{}}}",
            st.drawn_nodes, st.draw_calls, st.tris_drawn, st.visible_nodes, st.holes, b.frames_with_holes, b.frames_counted, st.lagging, st.cut_nodes, st.resident_lods,
            mb(b.gpu.used_bytes()), mb(b.gpu.reserved_bytes()), b.cap_bytes as f64 / 1048576.0, mb(st.uploaded_total), st.evicted_total,
            st.upload_ms_frame, st.upload_ms_max, st.errors, st.msgs_total, st.queued, inflight, done, total, nxt, b.err_px,
            b.net.range_reqs, b.net.range_req_bytes, b.net.range_cancelled, b.net.range_blocks, b.net.glb_reqs, b.net.range_fallbacks, b.range_ok, b.groups_live(),
            b.reveal_json(),
            self.detail.as_ref().map(|d| d.stats_json()).unwrap_or_else(|| "null".into())
        )
    }

    fn body_json(&self) -> String {
        let Some(b) = &self.body else { return "null".into() };
        let subs: Vec<String> = b.subjects.iter().map(|x| body::js(x)).collect();
        let (t_begin, t_first, t_skin, t_base) = b.cur.as_ref().map(|s| (s.t_begin, s.t_first_draw, s.t_skin, s.t_base)).unwrap_or((0.0, 0.0, 0.0, 0.0));
        let sel = b.selected.map(|i| b.node_json(i)).unwrap_or_else(|| "null".into());
        let hover = match &b.hover {
            Some(h) => format!("{{\"name\":{},\"x\":{:.0},\"y\":{:.0}}}", body::js(&b.node_name(h.node)), self.cursor.0, self.cursor.1),
            None => "null".into(),
        };
        let crumbs: Vec<String> = std::iter::once("Body".to_string())
            .chain(self.body_path.iter().map(|&i| b.node_name(i)))
            .chain(self.tissue_trail.iter().cloned())
            .map(|n| body::js(&n))
            .collect();
        format!(
            "{{\"subject\":{},\"flowEpoch\":{},\"subjects\":[{}],\"layers\":{},\"sel\":{},\"hover\":{},\"crumbs\":[{}],\"badge\":{},\"w\":{:e},\"tone\":{},\"sites\":{},\"cut_enabled\":{},\"cut_names\":{},\"pinned\":{},\"ready\":{},\"t\":{{\"begin\":{:.1},\"first\":{:.1},\"skin\":{:.1},\"base\":{:.1}}},\"stats\":{}}}",
            body::js(b.subject_name()),
            b.cur.as_ref().map_or(0,|s|s.epoch),
            subs.join(","),
            b.layers_json(),
            sel,
            hover,
            crumbs.join(","),
            b.badge && !self.detail.as_ref().map(|d| d.showing()).unwrap_or(false),
            self.cam.cur.w(),
            body::js(&b.appearance.tones[b.tone].id),
            body::js(b.sites_status()),
            b.cut_enabled,
            b.cut_names_json(self.last_t),
            b.pinned.map(|p| body::js(&b.node_name(p))).unwrap_or_else(|| "null".into()),
            b.is_ready(self.last_t),
            t_begin, t_first, t_skin, t_base,
            self.body_stats_json()
        )
    }

    fn frame_body(&mut self, now: f64, dt: f64, raw_dt: f64) -> (f64, f64, f64) {
        let t0 = now_ms();
        let aspect = self.aspect();
        let srgb = self.gpu.srgb_surface;
        let px_h = self.px_h as f64;
        let (nx, ny) = self.ndc(self.cursor.0, self.cursor.1);
        // ingest finished worker output (budgeted), then handle a completed subject switch
        let mut swap = None;
        let mut first_subject = false;
        let mut transfer = None;
        if let Some(b) = self.body.as_mut() {
            b.at_rest = self.cam.flight.is_none() && !self.cam.is_moving();
            if b.next.is_some() && b.at_rest {
                transfer = self.detail.as_ref().and_then(|d| {
                    let current = b.cur.as_ref()?;
                    if current.name != d.subject() { return None; }
                    let (node, generator) = d.transfer_target()?;
                    Some((current.ana.nodes.get(node)?.id.clone(), generator.to_owned()))
                });
            }
            b.ingest(t0, now);
            swap = b.pending_swap.take();
            first_subject = !self.body_inited && b.cur.is_some();
        }
        if first_subject {
            self.body_inited = true;
            let h = self.home_cam();
            self.cam.set_state(h);
        }
        if let Some((a, b)) = swap {
            if let Some(d) = self.detail.as_mut() {
                d.flow.gi = None;
                d.flow.clear();
                d.flow.set_cells(flow::CellPlan::default());
            }
            let tracked = self.body.as_mut().and_then(|body| body.pose.following.take()).is_some();
            if tracked { transfer = None; }
            // A moving material point is subject-specific. Mapping a sub-mm
            // focus through whole-body bounds can leave the camera in air.
            let st = if tracked || transfer.is_some() {
                self.tissue_trail.clear();
                self.tab_retarget = None;
                self.detail_hover = None;
                self.hover_cam = None;
                if let Some(d) = self.detail.as_mut() { d.moving = None; }
                // Until the new subject's field is ready, show its organ or the
                // whole body. A mapped 200 µm coordinate can be in empty space.
                let body = self.body.as_ref().unwrap();
                transfer.as_ref().and_then(|(id,_)| {
                    let ix = body.cur.as_ref()?.ana.by_id.get(id)?;
                    body.frame_node(*ix, &self.cam.cur, aspect, 0.12)
                }).unwrap_or_else(|| body_core::subject::home_state(&b, aspect))
            } else {
                body_core::subject::map_state(&self.cam.cur, &a, &b)
            };
            let in_tissue = !self.tissue_trail.is_empty();
            let w_keep = self.cam.cur.w();
            let old_angles = [self.cam.cur.yaw, self.cam.cur.pitch];
            self.cam.set_state(st);
            if let Some((structure, generator)) = transfer {
                let subject = self.body.as_ref().unwrap().subject_name();
                let mut data = serde_json::json!({"subject":subject,"structure":structure,"gen":generator,"width":w_keep});
                if let Some(p) = self.detail.as_ref().and_then(|d| d.corresponding_retina(subject, &structure)) {
                    data["retina"] = serde_json::json!({"point":p,"angles":old_angles});
                }
                kc_event("action", "tab:tissue", &data.to_string());
            }
            if in_tissue {
                // deep zoom: the box mapping cannot land in a wall a few mm thick; go to the same structure in the new body
                // once its field is loaded, at the zoom the user had
                self.tab_retarget = Some((w_keep, now + 20.0));
                kc_event("action", "tab:retarget", &format!("{{\"w\":{:e}}}", w_keep));
                if let Some(d) = self.detail.as_mut() {
                    d.preload();
                }
            }
            self.hist = NavHistory::new();
            self.body_path.clear();
            self.crumb_str = "Body".to_string();
        }
        let t1 = now_ms();
        // while zooming with the wheel: if the cutaway reveals a deeper surface under the cursor, aim at it
        if let Some((wx, wy, wt)) = self.wheel {
            if now - wt > 1.0 {
                self.wheel = None;
            } else if self.frame_no % 3 == 0 && self.cam.flight.is_none() && !self.cam.zooming_out() {
                // (not on the way out: a deeper aim there throws the focus toward the camera)
                let (p, hit) = self.pick_locked(wx, wy);
                let dived = self.dive_point(wx, wy, p, hit.map(|(_, n)| n));
                // with a zoom lock: only into the locked structure
                let dived = if self.zoom_lock.is_some() { self.locked_target(wx, wy, dived) } else { dived };
                let held = self.dive_xy.map(|(x, y)| (x - wx).abs() < 1e-9 && (y - wy).abs() < 1e-9).unwrap_or(false);
                let target = match dived {
                    Some(q) => {
                        self.dive_xy = Some((wx, wy));
                        Some(q)
                    }
                    // an anchor that is in the wall stays there, whatever surface the cursor ray meets
                    None if held => None,
                    // locked, deep in tissue: what the ray from the camera meets lies behind the locked structure
                    None if self.zoom_lock.is_some() && self.deep() => None,
                    None => hit.map(|_| p),
                };
                if let Some(p) = target {
                    if let Some(ap) = self.cam.anchor_point() {
                        if (p - ap).len() > 0.02 * self.cam.cur.w() {
                            self.cam.reanchor(p);
                        }
                    }
                }
            }
        }
        let t_wheel = now_ms();
        if let Some((w_keep, deadline)) = self.tab_retarget {
            // only once the generator state belongs to the new subject (it is reset in the detail update of the swap frame)
            let same = match (self.detail.as_ref(), self.body.as_ref()) {
                (Some(d), Some(b)) => d.subject() == b.subject_name(),
                _ => false,
            };
            let p = if same { self.detail.as_ref().and_then(|d| d.wall_point()) } else { None };
            if let Some(p) = p {
                let c = self.cam.cur;
                self.cam.set_state(CameraState::new(v3(p[0], p[1], p[2]), c.yaw, c.pitch, w_keep));
                self.tab_retarget = None;
                kc_event("action", "tab:landed", &format!("{{\"point\":[{:e},{:e},{:e}]}}", p[0], p[1], p[2]));
            } else if now > deadline {
                self.tab_retarget = None;
                kc_event("action", "tab:timeout", "{}");
            }
        }
        let body = self.body.as_mut().unwrap();
        // The tilt changes during a dive. Reconstruct the focus from the
        // captured point and the new screen basis at every rendered width.
        if let (Some(s),Some(cursor)) = (body.cur.as_ref(),self.cam.zoom_cursor()) {
            if let Some(p) = body.pose.zoom_focus(s,self.cam.cur,aspect,cursor) {
                self.cam.cur.focus = p;
                if let Some(q) = body.pose.zoom_focus(s,self.cam.tgt,aspect,cursor) {
                    self.cam.tgt.focus = q;
                }
            }
        }
        let cam = self.cam.cur;
        let moving = body.cur.as_ref().and_then(|subject| body.pose.material(subject, cam.focus));
        let anatomy_cam = Self::anatomy_camera(cam,moving);
        let deceased = PATIENT_DECEASED.with(|c| c.get());
        if !deceased {
            if let Some(subject)=body.cur.as_ref(){
                // The flow clock also clips elapsed wall time at 250 ms. The 100 ms camera limit would make breaths lag heartbeats during slow frames.
                body.breath.tick(&subject.name, raw_dt, cam.w());
            }
        }
        if deceased {
            if self.saved_heart_on.is_none() {
                self.saved_heart_on = Some(body.heart_on);
            }
            body.heart_on = false;
        }
        if let Some(d) = self.detail.as_mut() {
            d.moving = moving;
            d.pose_block = body.posed() && moving.is_none();
            d.patient_deceased = deceased;
            if deceased {
                if self.saved_flow_enabled.is_none() {
                    self.saved_flow_enabled = Some(d.flow.enabled);
                }
                if self.saved_flow_speed.is_none() {
                    self.saved_flow_speed = Some(d.flow.speed);
                }
                d.flow.enabled = false;
                d.flow.speed = 0.0;
            }
        }
        body.gen_fade = self.detail.as_ref().map(|d| d.fade_nodes()).unwrap_or_default();
        if let Some(d) = self.detail.as_mut() {
            let close = self.cam.cur.w() < 0.4;
            body.focus_site = if close { body.region_at(self.cam.cur.focus).map(|r| r.0).unwrap_or(0) } else { 0 };
            d.skin_alpha = body.skin_alpha();
            d.skin_pinned = body.skin_pinned();
            d.skin_wheel = self.wheel_skin;
            body.skin_zoom = self.wheel_skin;
            let hf = cam.frame(aspect, None);
            d.hair.set_view(self.px_h as f32, (body_core::camera::FOV_Y * 0.5).tan() as f32, cam.w() as f32, body.skin_alpha(), [hf.focus.x as f32, hf.focus.y as f32, hf.focus.z as f32], hf.d as f32);
            d.flow.resting_beat = body.heart.as_ref().and_then(|h|body_core::chambers::cycle(&h.subject))
                .map_or(0.8,|c|c.beat as f64);
            d.flow.vital_clock = if deceased {
                Some((0.0, 0.0))
            } else {
                body.breath.speed.filter(|_|body.breath.rates[0]>0.)
                    .map(|speed|(body.breath.rates[0],speed))
            };
            d.flow.set_view(self.px_h as f32, (body_core::camera::FOV_Y * 0.5).tan() as f32, [hf.focus.x as f32, hf.focus.y as f32, hf.focus.z as f32], hf.d as f32, now);
            if !deceased && d.flow.gi.is_some() {
                if let Some(sub) = &body.cur { d.flow.update_gi(sub, now, cam.w()); }
            }
            body.heart_phase = d.flow.phase();
            // the heart's tissue contracts with the same beat (detail.wgsl contract)
            let name = body.cur.as_ref().map(|c| c.name.as_str()).unwrap_or("");
            d.heart_strain = if deceased {
                0.0
            } else {
                match body.heart.as_ref() {
                    Some(h) if body.heart_on && h.subject == name => h.fibre_strain(body.heart_phase),
                    _ => 0.0,
                }
            };
        }
        let t_a = now_ms();
        let mut t_b = t_a;
        let mut t_c = t_a;
        let flight_target = self.cam.flight.as_ref().filter(|f| f.is_zooming_in()).map(|f| f.to.focus);
        let mut probe_updated = false;
        let mut probe_projection = None;
        match body.update(&anatomy_cam, aspect, px_h, now, dt, (nx, ny), srgb) {
            Some((mut fu, _)) => {
                if let Some((node, frame)) = moving {
                    fu.transport = frame.tissue_rows(body.pose.fibre_axis(node,None));
                }
                t_b = now_ms();
                if let Some(dt_) = self.detail.as_mut() {
                    dt_.view_px_w = px_h as f64 * aspect;
                    dt_.update(body, &cam, aspect, now, dt, flight_target, self.cam.flight.as_ref().map(|f|f.to.w()));
                    let probe = self.cursor_in && self.cam.flight.is_none() &&
                        dt_.stats.drawn_tiles > 0 && dt_.needs_surface_pick();
                    let pixel = probe.then(|| [
                        (self.cursor.0 * self.px_w as f64 / self.css_w) as u32,
                        (self.cursor.1 * self.px_h as f64 / self.css_h) as u32,
                    ]);
                    let refresh = self.hover_dirty || self.hover_cam != Some(cam) || now - self.hover_t > 0.25;
                    probe_updated = dt_.track_pixel(pixel, refresh);
                    if probe { probe_projection = Some((fu.view_proj, fu.focus[3] as f64)); }
                    dt_.section_weight=0.;
                    if let Some((node,frame)) = moving {
                        let fibre=body.pose.fibre_axis(node,dt_.focus_axis);
                        fu.transport = frame.tissue_rows(fibre);
                        if cam.w() < 0.0006 && dt_.inside_vl(node) {
                            if let Some(cell)=body.pose.cell(node,&frame) {
                                vl::section(&mut fu,dt_,&cam,aspect,node,&frame,fibre,cell);
                            }
                        }
                    }
                    if moving.is_none() && cam.w() < 8e-6 && !dt_.expr_on {
                        if let Some(node) = dt_.cardiac_section_node() {
                            heart::section(&mut fu,dt_,&cam,aspect,node,body.heart_phase,body.heart_on);
                        }
                    }
                    if fu.sarc[0][0] == 0. { dt_.section_origin = None; }
                    dt_.assemble(&mut fu,&cam,aspect,body.heart_phase);
                    fu.params[3] = dt_.rbc_time_s() as f32;
                    let shafts_a = dt_.hair_shafts_alpha();
                    dt_.hair.set_shafts_alpha(shafts_a);
                    dt_.frame_fill = 0.;
                    if let Some((fill, fog_frac, alpha, fog_alpha)) = dt_.interior_fill(&cam, aspect) {
                        dt_.frame_fill = alpha;
                        let base_lin = if srgb {
                            [fu.bg[0], fu.bg[1], fu.bg[2]]
                        } else {
                            [fu.bg[0].max(0.0).powf(2.2), fu.bg[1].max(0.0).powf(2.2), fu.bg[2].max(0.0).powf(2.2)]
                        };
                        let lin = [
                            base_lin[0] * (1.0 - alpha) + fill[0] * alpha,
                            base_lin[1] * (1.0 - alpha) + fill[1] * alpha,
                            base_lin[2] * (1.0 - alpha) + fill[2] * alpha,
                        ];
                        fu.bg = if srgb {
                            [lin[0], lin[1], lin[2], 1.0]
                        } else {
                            [lin[0].max(0.0).powf(1.0 / 2.2), lin[1].max(0.0).powf(1.0 / 2.2), lin[2].max(0.0).powf(1.0 / 2.2), 1.0]
                        };
                        let d_m = fu.focus[3] as f64;
                        let w_m = cam.w().max(1e-12);
                        let k = (d_m / ((fog_frac as f64) * w_m)) as f32 * fog_alpha;
                        fu.fog = [lin[0], lin[1], lin[2], k];
                    }
                }
                t_c = now_ms();
                // No surface acquisition or clear until the direct target is visible.
                if !self.detail.as_ref().is_some_and(|d| d.hold_section_frame()) {
                    let _ = body.render(&mut self.gpu, &fu, self.detail.as_mut());
                }
            }
            None => body.render_empty(&mut self.gpu, [0.016, 0.020, 0.030, 1.0]),
        }
        let t2 = now_ms();
        self.dbg_ms = [t1 - t0, t_wheel - t1, t_b - t_a, t_c - t_b, t2 - t_c, 0.0];
        // hover (20 Hz) and the centre-of-screen breadcrumb (5 Hz)
        // E3: the label follows the scene, not only the mouse. It is re-picked when the camera moved (or every 0.25 s, so a
        // cut that fades away is noticed), hidden while the camera flies and while the cursor is not over the canvas
        // (over a panel, or outside the window).
        if self.cam.flight.is_some() || !self.cursor_in || self.detail.as_ref().is_some_and(|d|d.section_weight>0.5) {
            self.hover_dirty = false;
            self.hover_cam = None;
            if let Some(b) = self.body.as_mut() {
                b.hover = None;
            }
        } else if probe_updated || (self.hover_dirty || self.hover_cam != Some(cam) || now - self.hover_t > 0.25) && now - self.hover_t > 0.05 {
            self.hover_dirty = false;
            self.hover_t = now;
            self.hover_cam = Some(cam);
            let (o, d) = cam.ray(aspect, nx, ny);
            let (eye, direction) = anatomy_cam.ray(aspect,nx,ny);
            let hit = self.body.as_ref().and_then(|b| b.pick_ray(eye, direction)
                .filter(|&(_,node)| probe_projection.is_none() || !b.covered_by_detail(node)));
            let dh = self.detail.as_ref().and_then(|dt| {
                if let Some((m,scale)) = probe_projection {
                    let (z, label, kind) = dt.pixel_hit()?;
                    // Solve z = clip.z / clip.w along the camera ray so an
                    // opaque anatomical surface can still obscure this tissue.
                    let at = |i:usize, v:V3| m[i] as f64*v.x + m[i+4] as f64*v.y + m[i+8] as f64*v.z;
                    let origin = (eye - anatomy_cam.focus) * (1.0 / scale);
                    let t = (at(2,origin)+m[14] as f64 - z*(at(3,origin)+m[15] as f64)) /
                            (z*at(3,direction)-at(2,direction)) * scale;
                    (t > 0. && t.is_finite()).then_some((t,label,kind))
                } else { dt.pick(o,d) }
            });
            // generated detail wins when it is nearer than the anatomy surface under the cursor
            let dh = match (dh, hit) {
                (Some(g), Some(h)) if g.0 > h.0 => None,
                (g, _) => g,
            };
            self.detail_hover = dh.or_else(|| {
                // Only empty fluid gets this label. Epithelial hits retain their cell keys.
                let label = self.detail.as_ref()?.fluid_hover(cam.focus)?;
                Some(((cam.focus - o).len(), label, String::new()))
            });
            // in a skin zoom with the camera down in the epidermis the ray leaves the skin mesh from inside and meets the far
            // structure behind it (the brain behind the cheek): the cursor is still on skin
            let hit = match (self.wheel_skin, hit, self.body.as_ref().and_then(|b| b.skin_node())) {
                (true, Some(h), Some(sk)) => {
                    let f = cam.basis().forward;
                    let t_focus = (cam.focus - o).dot(f) / d.dot(f);
                    if (h.0 - t_focus).abs() * d.len() > 3.0 * cam.w() + 1e-3 { Some((t_focus, sk)) } else { Some(h) }
                }
                (_, h, _) => h,
            };
            if let Some(b) = self.body.as_mut() {
                b.hover = if self.detail_hover.is_some() { None } else { hit.map(|h| body::Hover { node: h.1 }) };
            }
        }
        if self.cam.flight.is_some() || !self.cursor_in || self.detail.as_ref().is_some_and(|d|d.section_weight>0.5) {
            self.detail_hover = None;
        }
        {
            let cur_h = match (&self.detail_hover, self.body.as_ref().and_then(|b| b.hover.as_ref())) {
                (Some((_, label, kind)), _) => Some((label.clone(), self.cursor.0 as i32, self.cursor.1 as i32, kind.clone())),
                (None, Some(h)) => self.body.as_ref().map(|b| {
                    let key = if !b.perfusion.1.is_empty() && !b.expr_on && cam.w() > 0.03 {
                        format!("flow:{}",h.node)
                    } else { String::new() };
                    (b.node_name(h.node), self.cursor.0 as i32, self.cursor.1 as i32, key)
                }),
                _ => None,
            };
            if cur_h != self.hover_sent {
                self.hover_sent = cur_h.clone();
                match cur_h {
                    Some((name, x, y, kind)) => kc_hover(&name, x as f64, y as f64, &kind),
                    None => kc_hover("", 0.0, 0.0, ""),
                }
            }
        }
        if now - self.crumb_t > 0.2 {
            self.crumb_t = now;
            let (o, d) = cam.ray(aspect, 0.0, 0.0);
            let hit = self.body.as_ref().and_then(|body| {
                if body.posed() && (cam.w() >= 1.0 || body.flight_pin.is_some()) {
                    None
                } else {
                    let (eye,direction) = anatomy_cam.ray(aspect,0.,0.);
                    body.pick_ray(eye, direction)
                }
            });
            if let Some(b) = self.body.as_mut() {
                b.centre_node = hit.map(|h| h.1);
            }
            // after a flight to a node the trail ends at that node until the user moves the camera by hand
            let pinned_node = self.body.as_ref().and_then(|b| b.flight_pin);
            self.body_path = match pinned_node {
                Some(n) => self.body.as_ref().unwrap().crumb_path(n),
                None => hit.map(|h| self.body.as_ref().unwrap().crumb_path(h.1)).unwrap_or_default(),
            };
            // a zoom on the skin past its generated tissue: the trail stays on the skin, not on the far structure that the
            // centre ray meets through the faded skin mesh (the brain behind the cheek)
            if self.wheel_skin && pinned_node.is_none() {
                let f = cam.basis().forward;
                let t_focus = (cam.focus - o).dot(f) / d.dot(f);
                let far = hit.map(|h| (h.0 - t_focus).abs() * d.len() > 3.0 * cam.w() + 1e-3).unwrap_or(true);
                if far {
                    if let Some(sk) = self.body.as_ref().and_then(|b| b.skin_node()) {
                        self.body_path = self.body.as_ref().unwrap().crumb_path(sk);
                    }
                }
            }
            // the whole body in view (w >= 1 m): the trail is just "Body", not whatever lies under the screen centre
            if cam.w() >= 1.0 && pinned_node.is_none() {
                self.body_path.clear();
            }
            // inside generated tissue the trail follows the focus into the tissue, not what the centre ray meets
            let tissue = self.detail.as_ref().and_then(|d| {
                if let Some(trail)=d.assembly_trail() {Some(trail)}
                else if d.section_weight>0.5 {
                    d.moving.map(|x|x.0).or_else(||d.cardiac_section_node())
                        .map(|n|(n,vec!["Myofibril".to_owned(),"Sarcomere".to_owned()]))
                } else {d.trail()}
            });
            if let Some((n, _)) = &tissue {
                self.body_path = self.body.as_ref().unwrap().crumb_path(*n);
            }
            let mut names = self.body.as_ref().map(|b| b.crumb_names_of(&self.body_path)).unwrap_or_default();
            self.tissue_trail.clear();
            if let Some((_, extra)) = tissue {
                self.tissue_trail = extra.clone();
                names.extend(extra);
            }
            self.crumb_str = std::iter::once("Body".to_string()).chain(names).collect::<Vec<_>>().join("\u{1f}");
        }
        self.dbg_ms[5] = now_ms() - t2;
        (t0, t1, t2)
    }

    fn frame(&mut self, t_ms: f64) {
        let t_start = now_ms();
        let now = t_ms / 1000.0;
        let raw_dt = if self.last_t > 0.0 { now - self.last_t } else { 1.0 / 60.0 };
        self.last_t = now;
        let dt = raw_dt.clamp(0.0005, 0.1);
        self.frame_no += 1;
        self.resize_if_needed();

        // keyboard pan
        if !self.keys.is_empty() {
            let k = |n: &str, m: &str| (self.keys.contains(n) || self.keys.contains(m)) as i32 as f64;
            let (r, u) = (k("d", "arrowright") - k("a", "arrowleft"), k("w", "arrowup") - k("s", "arrowdown"));
            if r != 0.0 || u != 0.0 {
                self.user_moved();
                if let Some(p) = self.material_point(r*dt, u*dt*self.aspect()) {
                    self.cam.center_on(self.cam.tgt.focus + (p - self.cam.cur.focus));
                } else {
                    self.cam.key_pan(r, u, dt);
                    self.relock_centre();
                }
            }
        }
        // the move stopped with a switch of the lock still waiting: it goes to what is under the centre now
        if self.relock_pending.is_some() && self.keys.is_empty() && !matches!(self.drag, Drag::Pan) {
            self.relock_centre();
            self.relock_pending = None;
        }

        // script
        let was_moving = self.cam.is_moving();
        if self.script.is_some() && !self.gated && self.body.as_ref().map(|b| b.cur.is_some()).unwrap_or(true) {
            let ready = self.scene_ready(now);
            let mut ev = vec![];
            let a = self.aspect();
            let _ = a;
            let mut s = self.script.take().unwrap();
            s.update(&mut self.cam, ready, dt, &mut ev);
            self.script = Some(s);
            self.handle_script_events(ev, now);
        }
        if self.cam.flight.is_none() {
            self.flight_min_rate = 0.0; // the floor is for the flight it was set with only (script flights start without fly())
        }
        let flight_rate = self.detail.as_ref().map(|d| d.zoom_speed_flight()).unwrap_or(1.0).max(self.flight_min_rate);
        self.cam.update_with_flight_rate(dt, flight_rate);
        if self.returning_from_joint && self.cam.flight.is_none() {
            self.returning_from_joint = false;
            // A user who interrupts the flight in tissue still needs the lock.
            if self.cam.cur.w() > 1.1 && self.body.as_ref().is_some_and(|b| b.pose.articulating()) {
                self.release_muscle();
            }
        }
        if self.cam.flight.is_some() {
            self.flight_peak = self.flight_peak.max(self.cam.cur.w());
        }

        let (t0, t1, t2) = if self.body.is_some() { self.frame_body(now, dt, raw_dt) } else { self.frame_test(now) };
        let t3 = now_ms();
        // GPU latency: time from submit until the queue reports the work done (includes vsync-free queue wait)
        let done = f64::from_bits(self.gpu_done.load(Ordering::Relaxed));
        let gpu_ms = if done > self.gpu_submit_ms { done - self.gpu_submit_ms } else { 0.0 };
        {
            let a = self.gpu_done.clone();
            self.gpu_submit_ms = t3;
            self.gpu.queue.on_submitted_work_done(move || {
                let t = web_sys::window().and_then(|w| w.performance()).map(|p| p.now()).unwrap_or(0.0);
                a.store(t.to_bits(), Ordering::Relaxed);
            });
        }

        // stats
        self.fps_acc_n += 1;
        self.fps_acc_t += raw_dt;
        if self.fps_acc_t >= 0.5 {
            self.fps_ema = self.fps_acc_n as f64 / self.fps_acc_t;
            self.frame_ms_ema = 1000.0 * self.fps_acc_t / self.fps_acc_n as f64;
            self.fps_acc_n = 0;
            self.fps_acc_t = 0.0;
        }
        if self.script.is_some() && !self.gated {
            if self.skip_frames > 0 {
                self.skip_frames -= 1;
            } else if self.frame_no > 5 {
                let ms = (raw_dt * 1000.0) as f32;
                self.rec.all.push(ms);
                if was_moving || self.cam.is_moving() {
                    self.rec.moving.push(ms);
                }
                self.rec.cpu.push((t3 - t_start) as f32);
                self.rec.gpu.push(gpu_ms as f32);
                self.rec.collect.push((t1 - t0) as f32);
                self.rec.pump.push((t2 - t1) as f32);
                self.rec.items_max = self.rec.items_max.max(self.items.len());
                self.rec.cache_max = self.rec.cache_max.max(self.scene.cache.len());
                if self.trav.missing > 0 {
                    self.rec.missing_frames += 1;
                }
                if let Some(b) = &self.body {
                    self.rec.calls_max = self.rec.calls_max.max(b.stats.draw_calls);
                    self.rec.calls_sum += b.stats.draw_calls as u64;
                    self.rec.tris_max = self.rec.tris_max.max(b.stats.tris_drawn);
                    self.rec.gpu_mb_max = self.rec.gpu_mb_max.max(b.gpu.used_bytes() as f64 / 1048576.0);
                    self.rec.items_max = self.rec.items_max.max(b.stats.drawn_nodes as usize);
                    if b.stats.holes > 0 {
                        self.rec.missing_frames += 1;
                    }
                }
            }
        }

        // HUD
        if self.frame_no % 6 == 1 {
            self.update_crumbs();
        }
        let w = self.cam.cur.w();
        let info = if let Some(b) = &self.body {
            let (d, t, inf, _) = b.loading_summary();
            let note = match b.sites_status() {
                "none" | "mismatch" | "generic_only" => " | note: skin tone is uniform, no per-region tone data for this skin mesh yet",
                "partial" => " | note: per-region skin tone on some detail levels only",
                _ => "",
            };
            format!(
                "{} | {} draws | {:.1}k tris | GPU {:.0} MB | base {}/{} | in flight {} | cut {} | cpu {:.1} ms | gpu {:.1} ms | parts {:.1}/{:.1}/{:.1}/{:.1}/{:.1}/{:.1} | evalcut {:.1} rev {:.1}{}",
                b.subject_name(), b.stats.draw_calls, b.stats.tris_drawn as f64 / 1000.0, b.gpu.used_bytes() as f64 / 1048576.0, d, t, inf, b.stats.cut_nodes, t3 - t_start, gpu_ms, self.dbg_ms[0], self.dbg_ms[1], self.dbg_ms[2], self.dbg_ms[3], self.dbg_ms[4], self.dbg_ms[5], b.cut_ms, b.reveal_ms, note
            )
        } else {
            format!(
            "items {} | gen {} | cache {} | pend {} | cpu {:.1} ms (scene {:.1} + gen {:.1})",
            self.items.len(), self.scene.cache.generated_total, self.scene.cache.len(), self.scene.cache.pending_len(), t3 - t_start, t1 - t0, t2 - t1
        )
        };
        kc_hud(&self.readout_text(w), ruler_marker(w), level_of_width(w) as u32, &self.crumb_str, self.fps_ema, self.frame_ms_ema, &info);
        if self.body.is_some() && now - self.hud_t > 0.2 {
            self.hud_t = now;
            let j = self.body_json();
            kc_body(&j);
        }
    }
}

thread_local! {
    static APP: RefCell<Option<Rc<RefCell<App>>>> = const { RefCell::new(None) };
}

fn with_app<R>(f: impl FnOnce(&mut App) -> R) -> Option<R> {
    APP.with(|a| a.borrow().as_ref().map(|rc| f(&mut rc.borrow_mut())))
}

/// True when a key event comes from a field the person is typing into (`<input>`, `<textarea>`, `<select>` or a `contenteditable`
/// element): the single-key shortcuts (`/`, `C`, `F`, `W`, `1`-`9`, `Shift+S` ...) must leave those keystrokes alone.
fn key_target_is_typing(e: &web_sys::KeyboardEvent) -> bool {
    e.target()
        .and_then(|t| t.dyn_into::<web_sys::Element>().ok())
        .map(|el| matches!(el.closest("input, textarea, select, [contenteditable]:not([contenteditable=false])"), Ok(Some(_))))
        .unwrap_or(false)
}

thread_local! {
    /// True from a pointer press on the 3D view until the view loses focus: the person is steering with a mouse / finger, so Tab may switch the body.
    /// (`:focus-visible` cannot tell this apart: browsers start matching it as soon as a key is pressed on a clicked element.)
    static VIEW_POINTER_FOCUS: Cell<bool> = const { Cell::new(false) };
    /// True when the active patient is deceased: suspends cardiac beat, chest-wall respiration,
    /// L4/L5 capillary RBC flow, and macro vascular blood-flow streak motion until revived/reset.
    static PATIENT_DECEASED: Cell<bool> = const { Cell::new(false) };
}

/// True only when a plain Tab should switch the body: the key event's target is the 3D view (`#view`) AND the person put the focus there with a pointer,
/// not with the keyboard. Everything else keeps Tab as ordinary focus movement, so no keyboard user is trapped on the canvas.
fn tab_switches_body(e: &web_sys::KeyboardEvent) -> bool {
    if e.shift_key() || !VIEW_POINTER_FOCUS.with(|f| f.get()) {
        return false;
    }
    e.target().and_then(|t| t.dyn_into::<web_sys::Element>().ok()).map(|el| el.id() == "view").unwrap_or(false)
}

fn listen<E: JsCast + 'static>(target: &web_sys::EventTarget, name: &str, app: &Rc<RefCell<App>>, mut f: impl FnMut(&mut App, E) + 'static) {
    let app = app.clone();
    let cb = Closure::<dyn FnMut(web_sys::Event)>::new(move |e: web_sys::Event| {
        if let Ok(e) = e.dyn_into::<E>() {
            f(&mut app.borrow_mut(), e);
        }
    });
    let _ = target.add_event_listener_with_callback(name, cb.as_ref().unchecked_ref());
    cb.forget();
}

#[wasm_bindgen]
pub async fn start(canvas_id: String) -> Result<(), JsValue> {
    console_error_panic_hook::set_once();
    let doc = window().document().ok_or("no document")?;
    let canvas: web_sys::HtmlCanvasElement = doc
        .get_element_by_id(&canvas_id)
        .ok_or("canvas not found")?
        .dyn_into()
        .map_err(|_| "not a canvas")?;
    let params = parse_params();
    let dpr = params.dpr.unwrap_or_else(|| window().device_pixel_ratio()).clamp(0.5, 3.0);
    let css_w = canvas.client_width().max(1) as f64;
    let css_h = canvas.client_height().max(1) as f64;
    let (pw, ph) = ((css_w * dpr).round().max(1.0) as u32, (css_h * dpr).round().max(1.0) as u32);
    canvas.set_width(pw);
    canvas.set_height(ph);
    let gpu = Gpu::new(canvas.clone(), pw, ph, params.msaa).await.map_err(|e| JsValue::from_str(&e))?;
    let aspect = css_w / css_h;
    let scene = TestScene::new(params.cap);
    let body = if params.scene == "test" { None } else { Some(Body::new(BodyGpu::new(&gpu), params.subjects.clone(), params.mem_mb, params.err_px)) };
    let det = body.as_ref().map(|b| {
        let mut d = detail::Detail::new(&gpu, &b.gpu.frame_bgl);
        d.constrained = params.mem_mb <= 512.;
        PENDING_CELLS.with(|p|d.flow.set_cells(p.take()));
        PENDING_GI.with(|p|gi_peristalsis::Cutaway::set(&mut d.flow.gi, p.take()));
        PENDING_TISSUE.with(|p|d.remodel=p.take());
        d
    });
    let script = params.script.as_deref().and_then(|n| Script::new(n, aspect));
    let passes = params.repeat.max(1);
    let app = Rc::new(RefCell::new(App {
        canvas: canvas.clone(),
        gpu,
        scene,
        cam: OrbitCamera::new(home_state(aspect), aspect),
        hist: NavHistory::new(),
        items: vec![],
        trav: TravStats::default(),
        css_w,
        css_h,
        px_w: pw,
        px_h: ph,
        last_t: 0.0,
        fps_ema: 0.0,
        frame_ms_ema: 0.0,
        dbg_ms: [0.0; 6],
        fps_acc_n: 0,
        fps_acc_t: 0.0,
        frame_no: 0,
        drag: Drag::None,
        last_x: 0.0,
        last_y: 0.0,
        cursor: (css_w / 2.0, css_h / 2.0),
        pointers: HashMap::new(),
        pinch_dist: 1.0,
        keys: HashSet::new(),
        last_gen: -10.0,
        crumbs: vec![],
        crumb_str: String::new(),
        tissue_trail: vec![],
        script,
        passes_left: passes,
        pass_no: 1,
        gated: false,
        skip_frames: 0,
        rec: Rec::default(),
        last_pass: None,
        flight_peak: 0.0,
        flight_min_rate: 0.0,
        returning_from_joint: false,
        flight_t0: 0.0,
        flight_w0: 0.0,
        flight_n: 0,
        arrive: None,
        gpu_done: Arc::new(AtomicU64::new(0)),
        gpu_submit_ms: 0.0,
        err: None,
        body,
        body_inited: false,
        saved_heart_on: None,
        saved_flow_enabled: None,
        saved_flow_speed: None,
        body_path: vec![],
        crumb_t: 0.0,
        hover_t: 0.0,
        hover_dirty: false,
        cursor_in: false,
        hover_cam: None,
        hover_sent: None,
        detail: det,
        detail_hover: None,
        pinch_mid: (0.0, 0.0),
        last_tap: (0.0, 0.0, 0.0),
        last_dbl_ms: 0.0,
        down: (0.0, 0.0, 0.0),
        wheel: None,
        dive_xy: None,
        lock_aim: None,
        relock_pending: None,
        zoom_lock: None,
        last_click: (0.0, 0.0, 0.0),
        wheel_skin: false,
        tab_retarget: None,
        hud_t: 0.0,
        params,
    }));

    let ct: web_sys::EventTarget = canvas.clone().into();
    listen::<web_sys::WheelEvent>(&ct, "wheel", &app, |a, e| {
        e.prevent_default();
        a.handle_wheel(&e);
    });
    listen::<web_sys::PointerEvent>(&ct, "pointerdown", &app, |a, e| {
        VIEW_POINTER_FOCUS.with(|f| f.set(true));
        a.pointer_down(&e)
    });
    listen::<web_sys::Event>(&ct, "blur", &app, |_a, _e| VIEW_POINTER_FOCUS.with(|f| f.set(false)));
    listen::<web_sys::PointerEvent>(&ct, "pointermove", &app, |a, e| a.pointer_move(&e));
    listen::<web_sys::PointerEvent>(&ct, "pointerup", &app, |a, e| a.pointer_up(&e));
    listen::<web_sys::PointerEvent>(&ct, "pointercancel", &app, |a, e| a.pointer_up(&e));
    listen::<web_sys::PointerEvent>(&ct, "pointerleave", &app, |a, e| {
        if e.pointer_type() != "touch" {
            a.cursor_in = false;
        }
    });
    listen::<web_sys::PointerEvent>(&ct, "pointerenter", &app, |a, e| a.cursor_in = e.pointer_type() != "touch");
    listen::<web_sys::MouseEvent>(&ct, "dblclick", &app, |a, e| a.dblclick(&e));
    listen::<web_sys::Event>(&ct, "contextmenu", &app, |_, e| e.prevent_default());
    let wt: web_sys::EventTarget = window().into();
    listen::<web_sys::KeyboardEvent>(&wt, "keydown", &app, |a, e| a.key_down(&e));
    listen::<web_sys::KeyboardEvent>(&wt, "keyup", &app, |a, e| {
        a.keys.remove(&e.key().to_lowercase());
    });
    listen::<web_sys::Event>(&wt, "blur", &app, |a, _| a.keys.clear());

    APP.with(|c| *c.borrow_mut() = Some(app.clone()));

    // animation loop
    let f: Rc<RefCell<Option<Closure<dyn FnMut(f64)>>>> = Rc::new(RefCell::new(None));
    let g = f.clone();
    let app2 = app.clone();
    *g.borrow_mut() = Some(Closure::new(move |t: f64| {
        app2.borrow_mut().frame(t);
        let _ = window().request_animation_frame(f.borrow().as_ref().unwrap().as_ref().unchecked_ref());
    }));
    window().request_animation_frame(g.borrow().as_ref().unwrap().as_ref().unchecked_ref())?;
    Ok(())
}

// ---------------------------------------------------------------------------------------------------------------
// automation / debug API (wrapped by window.__kcbody in index.html)

#[wasm_bindgen]
pub fn gpu_info() -> String {
    with_app(|a| a.gpu.adapter_info.clone()).unwrap_or_default()
}

#[wasm_bindgen]
pub fn state_json() -> String {
    with_app(|a| a.state_json()).unwrap_or_default()
}

#[wasm_bindgen]
pub fn stats_json() -> String {
    with_app(|a| {
        let rec = a.last_pass.clone().unwrap_or_else(|| a.rec.clone());
        a.pass_json(&rec)
    })
    .unwrap_or_default()
}

/// Frame intervals (ms) of the current pass.
#[wasm_bindgen]
pub fn frame_times() -> Vec<f32> {
    with_app(|a| a.last_pass.as_ref().map(|r| r.all.clone()).unwrap_or_else(|| a.rec.all.clone())).unwrap_or_default()
}

#[wasm_bindgen]
pub fn resume_script() {
    with_app(|a| {
        a.gated = false;
        a.skip_frames = 4;
        if let Some(s) = a.script.as_mut() {
            s.resume();
        }
    });
}

/// Is the scene fully loaded and the camera still (for drivers that wait before a screenshot).
#[wasm_bindgen]
pub fn is_settled() -> bool {
    with_app(|a| !a.cam.is_moving() && a.scene_ready(a.last_t)).unwrap_or(false)
}

/// Project a world point (f64 metres) to CSS pixels through the same f32 camera-relative pipeline the GPU uses.
/// Returns [x, y, depth] or [] if behind the camera.
#[wasm_bindgen]
pub fn project_css(x: f64, y: f64, z: f64) -> Vec<f64> {
    with_app(|a| {
        let d = a.cam.cur.distance(a.aspect());
        let fr = a.cam.cur.frame(a.aspect(), Some(if a.body.is_some() { 6.0 } else { CULL_D * d }));
        match fr.project_f32(v3(x, y, z), a.css_w, a.css_h) {
            Some((px, py, dz)) => vec![px, py, dz],
            None => vec![],
        }
    })
    .unwrap_or_default()
}

/// Pick at a CSS pixel: [x, y, z, kind (1 site item, 0 body, -1 focus plane), level, part, t].
#[wasm_bindgen]
pub fn pick_css(px: f64, py: f64) -> Vec<f64> {
    with_app(|a| {
        let (nx, ny) = a.ndc(px, py);
        let (p, hit) = a.pick(nx, ny);
        if a.body.is_some() {
            return match hit {
                Some((t, n)) => vec![p.x, p.y, p.z, 2.0, n as f64, 0.0, t],
                None => vec![p.x, p.y, p.z, -1.0, 0.0, 0.0, 0.0],
            };
        }
        match hit {
            Some((t, i)) => {
                let it = a.items[i];
                vec![p.x, p.y, p.z, if it.kind == ItemKind::Site { 1.0 } else { 0.0 }, it.level as f64, it.part as f64, t]
            }
            None => vec![p.x, p.y, p.z, -1.0, 0.0, 0.0, 0.0],
        }
    })
    .unwrap_or_default()
}

#[wasm_bindgen]
pub fn begin_detail_jump(target: &str, node: usize) -> bool {
    with_app(|a| a.detail.as_mut().is_some_and(|d| d.begin_detail_jump(target, node))).unwrap_or(false)
}

#[wasm_bindgen]
pub fn begin_eye_jump(target: &str, node: usize) -> bool {
    with_app(|a| a.detail.as_mut().is_some_and(|d| d.begin_eye_jump(target, node))).unwrap_or(false)
}

#[wasm_bindgen]
pub fn set_view(x: f64, y: f64, z: f64, yaw: f64, pitch: f64, w: f64) {
    with_app(|a| {
        a.end_skin_wheel();
        if let Some(d) = a.detail.as_mut() { d.liver_preview = None; }
        a.cam.set_state(CameraState::new(v3(x, y, z), yaw, pitch, w));
    });
}

#[wasm_bindgen]
pub fn fly_view(x: f64, y: f64, z: f64, yaw: f64, pitch: f64, w: f64) {
    with_app(|a| a.fly(CameraState::new(v3(x, y, z), yaw, pitch, w)));
}

/// As `fly_view`, with the thin-layer slowdown of this flight kept at or above `min_rate` (1: none). The guided zoom's
/// travel legs use it: nothing is read on the way down to tissue scale, and the slowdown tripled their time.
#[wasm_bindgen]
pub fn fly_view_rate(x: f64, y: f64, z: f64, yaw: f64, pitch: f64, w: f64, min_rate: f64) {
    with_app(|a| {
        let preview = a.detail.as_ref().and_then(|d| d.guide_preview(v3(x, y, z), w));
        a.fly(CameraState::new(v3(x, y, z), yaw, pitch, w));
        if let Some(d) = a.detail.as_mut() { d.liver_preview = preview; }
        a.flight_min_rate = if min_rate.is_finite() { min_rate.clamp(0.0, 1.0) } else { 0.0 };
    });
}

/// As `fly_view`, but a zoom lock stays on (the wheel-settle slide along the view line into the tissue of the structure
/// in view: it dropped the lock mid-zoom on the male liver, Neon).
#[wasm_bindgen]
pub fn slide_view(x: f64, y: f64, z: f64, yaw: f64, pitch: f64, w: f64) {
    with_app(|a| {
        // taken out first, so fly() finds no lock to end and tells the page nothing (an "off" left the label hidden with
        // the lock still on: the male liver and rib, Neon)
        let keep = a.zoom_lock.take();
        let keep_prefer = a.detail.as_mut().and_then(|d| d.prefer_nodes.take());
        // the slide ends a wheel gesture, it does not start a new navigation: a skin wheel zoom stays one
        let (keep_skin, keep_wheel) = (a.wheel_skin, a.wheel);
        a.fly(CameraState::new(v3(x, y, z), yaw, pitch, w));
        a.wheel = keep_wheel;
        if keep_skin {
            a.wheel_skin = true;
            if let Some(d) = a.detail.as_mut() {
                d.skin_wheel = true;
            }
            if let Some(b) = a.body.as_mut() {
                b.skin_zoom = true;
            }
        }
        if let Some(mut l) = keep {
            l.0 = v3(x, y, z);
            a.zoom_lock = Some(l);
            if let Some(d) = a.detail.as_mut() {
                d.prefer_nodes = keep_prefer;
            }
        }
    });
}

#[wasm_bindgen]
pub fn home() {
    with_app(|a| {
        // Keep the material frame while backing out. Releasing it inside
        // e.g. the neck blocks the tissue renderer until the mesh is visible.
        let manual = a.body.as_ref().is_some_and(|b| b.pose.articulating() && b.pose.following.is_some());
        let s = a.home_cam();
        a.fly(s);
        a.returning_from_joint = manual;
    });
}

/// Sites as JSON: [{id,name,centre:[..],deep:[..]}].
#[wasm_bindgen]
pub fn sites_json() -> String {
    with_app(|a| {
        let v: Vec<String> = a
            .scene
            .sites
            .iter()
            .map(|s| {
                let d = dive_point(s);
                format!(
                    "{{\"id\":{},\"name\":\"{}\",\"centre\":[{:e},{:e},{:e}],\"deep\":[{:e},{:e},{:e}]}}",
                    s.id, s.name, s.centre.x, s.centre.y, s.centre.z, d.x, d.y, d.z
                )
            })
            .collect();
        format!("[{}]", v.join(","))
    })
    .unwrap_or_default()
}

/// Fly to one of the breadcrumb entries.
#[wasm_bindgen]
pub fn fly_to_crumb(i: usize) {
    with_app(|a| {
        if a.body.is_some() {
            if i == 0 {
                let h = a.home_cam();
                a.fly(h);
            } else if let Some(&n) = a.body_path.get(i - 1) {
                a.fly_to_node(n);
            }
            return;
        }
        if let Some(c) = a.crumbs.get(i).cloned() {
            let mut to = a.cam.cur;
            to.focus = c.centre;
            to.log_w = c.width.clamp(body_core::scales::W_MIN, 4.0).log10();
            a.fly(to);
        }
    });
}

/// Touch controls: frame the selection (or the middle of the screen), and back out one level.
#[wasm_bindgen]
pub fn frame_sel() {
    with_app(|a| a.frame_sel());
}

#[wasm_bindgen]
pub fn fly_scale(w: f64) {
    with_app(|a| a.fly_scale(w));
}

#[wasm_bindgen]
pub fn back_out() {
    with_app(|a| a.back_out());
}

// ---------------------------------------------------------------------------------------------------------------
// E2 anatomy API

/// Register a subject (JS fetched index.json). Returns JSON {"epoch":n,"order":[[node,offset,verts,tris],...]}.
#[wasm_bindgen]
pub fn begin_subject(name: String, index_json: String) -> Result<String, JsValue> {
    with_app(|a| {
        let b = a.body.as_mut().ok_or_else(|| JsValue::from_str("not in body mode"))?;
        let (epoch, order) = b.begin_subject(&name, &index_json, now_ms()).map_err(|e| JsValue::from_str(&e))?;
        if b.cur.is_some() { if let Some(d) = &mut a.detail { d.flow.gi = None; } }
        let o: Vec<String> = order.iter().map(|x| format!("[{},{},{},{},{}]", x[0], x[1], x[2], x[3], x[4])).collect();
        Ok(format!("{{\"epoch\":{},\"order\":[{}]}}", epoch, o.join(",")))
    })
    .unwrap_or_else(|| Err(JsValue::from_str("not started")))
}

#[wasm_bindgen]
pub fn body_json() -> String {
    with_app(|a| a.body_json()).unwrap_or_default()
}

/// Parse appearance.json (skin tones, hair and iris colours); an error leaves the built-in values in place.
#[wasm_bindgen]
pub fn set_appearance(json: &str) -> Result<(), JsValue> {
    with_app(|a| a.body.as_mut().ok_or_else(|| JsValue::from_str("not in body mode"))?.set_appearance(json).map_err(|e| JsValue::from_str(&e)))
        .unwrap_or_else(|| Err(JsValue::from_str("not started")))
}

/// Validate first. A bad packet leaves the current optical state untouched.
#[wasm_bindgen]
pub fn set_body_ageing(json: &str) -> Result<(), JsValue> {
    let value = body_core::appearance::BodyAgeAppearance::parse(json)
        .map_err(|e| JsValue::from_str(&e))?;
    with_app(|a| a.body.as_mut()
        .ok_or_else(|| JsValue::from_str("not in body mode"))?
        .set_body_ageing(value).map_err(|e| JsValue::from_str(&e)))
        .unwrap_or_else(|| Err(JsValue::from_str("not started")))
}

#[wasm_bindgen]
pub fn clear_body_ageing() {
    with_app(|a| {
        if let Some(b) = a.body.as_mut() {
            b.clear_body_ageing();
        }
    });
}

#[wasm_bindgen]
pub fn body_ageing_state() -> String {
    with_app(|a| a.body.as_ref().map(|b| b.body_ageing_state()))
        .flatten().unwrap_or_else(|| serde_json::json!({
            "subject": null, "epoch": null, "effective": false,
            "appearance": body_core::appearance::BodyAgeAppearance::default(),
        }).to_string())
}

/// The tones / hair / iris choices and the current tone, as JSON.
#[wasm_bindgen]
pub fn appearance_json() -> String {
    with_app(|a| a.body.as_ref().map(|b| b.appearance_json()).unwrap_or_else(|| "null".into())).unwrap_or_default()
}

/// Choose the display skin tone by id. Returns false for an unknown id.
#[wasm_bindgen]
pub fn set_tone(id: &str) -> bool {
    with_app(|a| a.body.as_mut().map(|b| b.set_tone(id)).unwrap_or(false)).unwrap_or(false)
}

/// Skin region at a world point: {"site":"face","generic":bool} (site "" = unknown), or null when there is no skin point there.
#[wasm_bindgen]
pub fn skin_region(x: f64, y: f64, z: f64) -> String {
    with_app(|a| {
        let b = a.body.as_ref()?;
        let (site, generic) = b.region_at(v3(x, y, z))?;
        let n = body_core::gen::skin_tissue::SITE_NAMES.get(site).copied().unwrap_or("");
        Some(format!("{{\"site\":\"{}\",\"generic\":{}}}", if site == 0 { "" } else { n }, generic))
    })
    .flatten()
    .unwrap_or_else(|| "null".into())
}

/// Choose the iris colour by id ("" = default for the tone). Returns false for an unknown id.
#[wasm_bindgen]
pub fn set_iris(id: &str) -> bool {
    with_app(|a| a.body.as_mut().map(|b| b.set_iris(id)).unwrap_or(false)).unwrap_or(false)
}

/// Per-vertex body sites of the skin LODs for the next begin_subject (skin_site_lods.json text + skin_site_lods.bin).
#[wasm_bindgen]
pub fn set_skin_sites(header: &str, data: Vec<u8>) -> Result<(), JsValue> {
    with_app(|a| a.body.as_mut().ok_or_else(|| JsValue::from_str("not in body mode"))?.set_skin_sites(header, data).map_err(|e| JsValue::from_str(&e)))
        .unwrap_or_else(|| Err(JsValue::from_str("not started")))
}

/// Face landmarks of the next begin_subject (face_landmarks.json text), for the face colour zones.
#[wasm_bindgen]
pub fn set_face_landmarks(json: &str) -> Result<(), JsValue> {
    with_app(|a| a.body.as_mut().ok_or_else(|| JsValue::from_str("not in body mode"))?.set_face_landmarks(json).map_err(|e| JsValue::from_str(&e)))
        .unwrap_or_else(|| Err(JsValue::from_str("not started")))
}

#[wasm_bindgen]
pub fn set_layer(i: usize, mode: &str) {
    with_app(|a| {
        if let (Some(b), Some(m)) = (a.body.as_mut(), Mode::parse(mode)) {
            b.set_layer(i, m);
        }
    });
}

#[wasm_bindgen]
pub fn set_cutaway(on: bool) {
    with_app(|a| {
        if let Some(b) = a.body.as_mut() {
            b.cut_enabled = on;
        }
    });
}

#[wasm_bindgen]
pub fn set_err_px(v: f64) {
    with_app(|a| {
        if let Some(b) = a.body.as_mut() {
            b.err_px = v.max(0.01);
        }
    });
}

/// Search nodes by name: JSON [{i,name,system,mesh}].
#[wasm_bindgen]
pub fn search(q: &str) -> String {
    with_app(|a| a.body.as_ref().map(|b| b.search_json(q)).unwrap_or_else(|| "[]".into())).unwrap_or_default()
}

#[wasm_bindgen]
pub fn fly_to_node(i: usize) {
    with_app(|a| a.fly_to_node(i));
}

/// The zoom lock: [x, y, z] of the locked point, or empty when none (tests and the page).
#[wasm_bindgen]
pub fn zoom_lock() -> Vec<f64> {
    with_app(|a| a.zoom_lock.as_ref().map(|(p, _, _)| vec![p.x, p.y, p.z]).unwrap_or_default()).unwrap_or_default()
}

/// The locked structure's node index, or -1 without a zoom lock.
#[wasm_bindgen]
pub fn zoom_lock_node() -> i32 {
    with_app(|a| a.zoom_lock.as_ref().map(|l| l.2 as i32).unwrap_or(-1)).unwrap_or(-1)
}

/// End the zoom lock (the Unlock button on the page).
#[wasm_bindgen]
pub fn zoom_unlock() {
    with_app(|a| a.set_zoom_lock(None));
}

/// Lock the zoom on node `i` (an organ chosen from the list, a search result): as a click on it does, without the
/// centring glide (the page has just framed it).
#[wasm_bindgen]
pub fn lock_node(i: usize) {
    with_app(|a| {
        let Some((c, name)) = a.body.as_ref().and_then(|b| {
            let s = b.cur.as_ref()?;
            let n = s.ana.nodes.get(i)?;
            let (lo, hi) = b.node_box_now(i).unwrap_or((n.bmin, n.bmax));
            Some(((lo + hi) * 0.5, n.name.clone()))
        }) else {
            return;
        };
        a.set_zoom_lock(Some((c, name, i)));
    });
}

#[wasm_bindgen]
pub fn select_node(i: i32) {
    with_app(|a| {
        if let Some(b) = a.body.as_mut() {
            b.select(if i >= 0 { Some(i as usize) } else { None });
        }
    });
}

#[wasm_bindgen]
pub fn switch_subject(name: &str) {
    with_app(|a| a.switch_subject(if name.is_empty() { None } else { Some(name.to_string()) }));
}

/// Look a node up by (fuzzy) name: JSON {i,name,centre:[..],radius,bmin:[..],bmax:[..]} or null.
#[wasm_bindgen]
pub fn find_node(q: &str) -> String {
    with_app(|a| {
        let b = a.body.as_ref()?;
        let s = b.cur.as_ref()?;
        let i = s.ana.find(&[q])?;
        let n = &s.ana.nodes[i];
        // seated on the bike: where the node is drawn now
        let (lo, hi) = b.node_box_now(i).unwrap_or((n.bmin, n.bmax));
        Some(format!(
            "{{\"i\":{},\"id\":{},\"name\":{},\"mesh\":{},\"centre\":[{:e},{:e},{:e}],\"radius\":{:e},\"bmin\":[{:e},{:e},{:e}],\"bmax\":[{:e},{:e},{:e}]}}",
            i, body::js(&n.id), body::js(&n.name), n.is_mesh,
            (lo.x + hi.x) / 2.0, (lo.y + hi.y) / 2.0, (lo.z + hi.z) / 2.0, n.radius,
            lo.x, lo.y, lo.z, hi.x, hi.y, hi.z
        ))
    })
    .flatten()
    .unwrap_or_else(|| "null".into())
}

/// Box of node `i` where it is drawn now ([[min], [max]]: posed while seated on the bike), or null.
#[wasm_bindgen]
pub fn node_box_json(i: usize) -> String {
    with_app(|a| {
        let b = a.body.as_ref()?;
        let n = b.cur.as_ref()?.ana.nodes.get(i)?;
        let (lo, hi) = b.node_box_now(i).unwrap_or((n.bmin, n.bmax));
        Some(format!("[[{:e},{:e},{:e}],[{:e},{:e},{:e}]]", lo.x, lo.y, lo.z, hi.x, hi.y, hi.z))
    })
    .flatten()
    .unwrap_or_else(|| "null".into())
}

// ------------------------------------------------------------------------------------------ E4 generator exports

/// `/generators/index.json` (array of generator.json objects). Returns how many generators were registered.
#[wasm_bindgen]
pub fn gen_register(index_json: &str) -> Result<u32, JsValue> {
    with_app(|a| match a.detail.as_mut() {
        Some(d) => d.register(index_json).map(|n| n as u32).map_err(|e| JsValue::from_str(&e)),
        None => Ok(0),
    })
    .unwrap_or_else(|| Err(JsValue::from_str("not started")))
}

#[wasm_bindgen]
pub fn gen_template(slot: u32, name: &str, bytes: &[u8]) -> Result<(), JsValue> {
    with_app(|a| match a.detail.as_mut() {
        Some(d) => d.add_template(slot, name, bytes).map_err(|e| JsValue::from_str(&e)),
        None => Ok(()),
    })
    .unwrap_or(Ok(()))
}

/// A field of a slot, pooled under `key` ("subject/pkg/name") for the other slots of the structure (`gen_field_reuse`).
#[wasm_bindgen]
pub fn gen_field_keyed(slot: u32, name: &str, key: &str, header_json: &str, bytes: &[u8]) -> Result<(), JsValue> {
    with_app(|a| match a.detail.as_mut() {
        Some(d) => d.add_field_keyed(slot, name, key, header_json, bytes).map_err(|e| JsValue::from_str(&e)),
        None => Ok(()),
    })
    .unwrap_or(Ok(()))
}

/// Hand a slot the pooled field `key` when another slot still holds it; false: fetch it and use `gen_field_keyed`.
#[wasm_bindgen]
pub fn gen_field_reuse(slot: u32, name: &str, key: &str) -> bool {
    with_app(|a| a.detail.as_mut().map(|d| d.use_field_keyed(slot, name, key)).unwrap_or(false)).unwrap_or(false)
}

/// The coarse skin band map a worker computed from the big skin fields (the main thread never holds them).
#[wasm_bindgen]
pub fn gen_band_map(slot: u32, header_json: &str, bytes: &[u8]) -> Result<(), JsValue> {
    with_app(|a| match a.detail.as_mut() {
        Some(d) => d.add_band_map(slot, header_json, bytes).map_err(|e| JsValue::from_str(&e)),
        None => Ok(()),
    })
    .unwrap_or(Ok(()))
}

#[wasm_bindgen]
pub fn gen_ready(slot: u32) {
    with_app(|a| {
        if let Some(d) = a.detail.as_mut() {
            d.set_ready(slot);
        }
    });
}

#[wasm_bindgen]
pub fn gen_failed(slot: u32, msg: &str) {
    with_app(|a| {
        if let Some(d) = a.detail.as_mut() {
            d.set_failed(slot, msg);
        }
    });
}

/// Current modelled retinal layer boundaries along the focus ray from the globe centre.
#[wasm_bindgen]
pub fn retinal_section() -> String {
    with_app(|a| a.detail.as_ref().and_then(|d| d.retinal_section()))
        .flatten().map(|s|s.to_string()).unwrap_or_else(|| "null".to_string())
}

/// Cut renal blood cells, walls and podocytes on the same focal plane.
#[wasm_bindgen]
pub fn section_glomeruli(active: bool) {
    with_app(|a| {
        if let Some(d) = a.detail.as_mut() {
            d.section_glomeruli(active);
        }
    });
}

/// Hold or release the local retinal red-cell illustration.
#[wasm_bindgen]
pub fn pause_retinal_cells(pause: bool) {
    with_app(|a| {
        if let Some(d) = a.detail.as_mut() {
            d.pause_retinal_cells(pause);
        }
    });
}

/// Display preference only. Resident surface tiles can be toggled without
/// re-running the cell generators or losing their deterministic ownership.
#[wasm_bindgen]
pub fn set_microbiome(on: bool) {
    with_app(|a| {
        if let Some(d) = a.detail.as_mut() {
            d.microbiome = on;
        }
    });
}

#[wasm_bindgen]
pub fn set_organ_impacts(subject:&str, colours: Vec<f32>)->bool {
    with_app(|a| {
        let Some(b)=a.body.as_mut() else{return false;};
        let Some(s)=b.cur.as_ref() else{return false;};
        if s.name!=subject || colours.len()!=s.ana.nodes.len()*3{return false;}
        b.regional_brain.clear();
        b.brain_live = false;
        b.impacts=colours.chunks_exact(3).map(|x|if x.iter().all(|v|v.is_finite() && (0.0..=1.0).contains(v)){[x[0],x[1],x[2]]}else{[f32::NAN;3]}).collect();
        if !b.impacts.iter().any(|x|x[0].is_finite()){b.impacts.clear();}
        true
    }).unwrap_or(false)
}

/// Anatomy-indexed linear RGB. NaN marks anatomy outside the dissection.
/// Use the ordinary mesh draw, depth and picking paths. Never tint a cell tile.
#[wasm_bindgen]
pub fn set_regional_brain(subject: &str, colours: Vec<f32>) -> bool {
    with_app(|a| {
        let Some(b) = a.body.as_mut() else { return false };
        let Some(s) = b.cur.as_ref() else { return false };
        if s.name != subject || colours.len() != s.ana.nodes.len() * 3 {
            return false;
        }
        let mut parcels = Vec::with_capacity(s.ana.nodes.len());
        let mut any = false;
        for rgb in colours.chunks_exact(3) {
            if rgb.iter().all(|v| (0.0..=1.0).contains(v)) {
                any = true;
            } else if !rgb.iter().all(|v| v.is_nan()) {
                return false;
            }
            parcels.push([rgb[0], rgb[1], rgb[2]]);
        }
        if any {
            b.regional_brain = parcels;
        }
        any
    }).unwrap_or(false)
}

#[wasm_bindgen]
pub fn regional_brain_visible() -> bool {
    with_app(|a| a.body.as_ref().is_some_and(|b| b.brain_live)).unwrap_or(false)
}

#[wasm_bindgen]
pub fn clear_organ_impacts(){
    with_app(|a|{if let Some(b)=a.body.as_mut(){b.impacts.clear(); b.regional_brain.clear(); b.brain_live = false;}});
}

#[wasm_bindgen]
pub fn set_flora_profile(raw:&str)->Result<(),JsValue>{
    let profile = if raw.is_empty(){None}else{Some(body_core::flora_profile::FloraProfile::parse(raw).map_err(|e|JsValue::from_str(&e))?)};
    with_app(|a| {
        if let Some(d)=a.detail.as_mut(){
            d.profile=profile; d.flora_tiles.clear();d.guild_counts=[0;9];
        }
    });
    Ok(())
}

#[wasm_bindgen]
pub fn flora_counts()->Vec<u32>{
    with_app(|a|a.detail.as_ref().map(|d|d.guild_counts.to_vec()).unwrap_or_default()).unwrap_or_default()
}

#[wasm_bindgen]
pub fn commensal_count() -> u32 {
    with_app(|a| a.detail.as_ref().map_or(0, |d| d.commensals)).unwrap_or(0)
}

#[wasm_bindgen]
pub fn nearest_commensal() -> Vec<f64> {
    with_app(|a| a.detail.as_ref().map_or_else(Vec::new, |d| d.nearest_commensal())).unwrap_or_default()
}

/// Resolve a resident cell in its resting frame. Zero clears a guided lock.
#[wasm_bindgen]
pub fn gen_assembly_target(row:&str,kind:&str,level:u8,crista:bool)->String{
    with_app(|a|a.detail.as_mut().and_then(|d|d.assembly_target(row,kind,level,crista,"")))
        .flatten().map_or_else(||"null".into(),|v|v.to_string())
}

#[wasm_bindgen]
pub fn gen_molecular_target(row:&str,kind:&str,template:&str)->String{
    with_app(|a|a.detail.as_mut().and_then(|d|d.assembly_target(row,kind,6,matches!(template,"atp_synthase_monomer"|"atp_synthase_dimer"),template)))
        .flatten().map_or_else(||"null".into(),|v|v.to_string())
}

/// CPU-only deterministic placement vectors. These never affect the scene.
#[wasm_bindgen]
pub fn spatial_vector_json(input:&str)->Result<String,JsValue>{
    body_core::gen::spatial::vector(input).map(|v|v.to_string()).map_err(|e|JsValue::from_str(&e))
}

#[wasm_bindgen]
pub fn spatial_profiles_json()->String{
    serde_json::to_string(body_core::gen::cell_l5_organelles::PROFILES).unwrap()
}

/// Detail statistics (JSON), for the automation surface.
#[wasm_bindgen]
pub fn gen_stats() -> String {
    with_app(|a| a.detail.as_ref().map(|d| d.stats_json()).unwrap_or_else(|| "null".into())).unwrap_or_default()
}

/// The muscle fibre direction of the generated tissue at the focus (body axes, unit), or empty.
#[wasm_bindgen]
pub fn gen_fibre_axis() -> Vec<f64> {
    with_app(|a| a.detail.as_ref().and_then(|d| d.focus_axis).map(|v| vec![v[0] as f64, v[1] as f64, v[2] as f64]).unwrap_or_default()).unwrap_or_default()
}

#[wasm_bindgen]
pub fn gen_reset_stats() {
    with_app(|a| {
        if let Some(d) = a.detail.as_mut() {
            d.reset_stats();
        }
    });
}

/// An explicit local site can be entirely contained by its parent.
#[wasm_bindgen]
pub fn gen_prefer_site(node: i32) {
    with_app(|a| {
        if let Some(d) = a.detail.as_mut() {
            d.site.request(usize::try_from(node).ok());
        }
    });
}

/// Test switch: generated detail on or off (to measure its cost).
#[wasm_bindgen]
pub fn gen_enable(on: bool) {
    with_app(|a| {
        if let Some(d) = a.detail.as_mut() {
            d.enabled = on;
        }
    });
}

thread_local! {
    static PENDING_TISSUE: std::cell::RefCell<tissue_remodel::Remodel> = std::cell::RefCell::default();
    static PENDING_GI: RefCell<Option<gi_peristalsis::Sample>> = const { RefCell::new(None) };
    static PENDING_CELLS: std::cell::RefCell<flow::CellPlan> = std::cell::RefCell::default();
}

#[wasm_bindgen]
pub fn set_tissue_remodeling(spec_json: &str) -> Result<(), JsValue> {
    let profile = tissue_remodel::Profile::parse(spec_json).map_err(|e| JsValue::from_str(&e))?;
    PENDING_TISSUE.with(|p| {
        p.replace(tissue_remodel::Remodel { profile, ..Default::default() });
        with_app(|a| if let Some(d) = &mut a.detail {
            let next = p.take();
            if d.remodel.profile != next.profile { d.remodel = next; }
        });
    });
    Ok(())
}

#[wasm_bindgen]
pub fn clear_tissue_remodeling() {
    PENDING_TISSUE.with(|p| p.take());
    with_app(|a| if let Some(d) = &mut a.detail { d.remodel = Default::default(); });
}

#[wasm_bindgen]
pub fn tissue_remodeling_state() -> String {
    with_app(|a| a.detail.as_ref().map(|d| d.remodel.state())).flatten()
        .unwrap_or_else(|| PENDING_TISSUE.with(|p| p.borrow().state())).to_string()
}

/// Native GI result, player frame or compact gi_3d_payload. Pass paused:true
/// for an exact still. A compact frame needs an explicit oral_pill_attached.
#[wasm_bindgen]
pub fn set_gi_transit(spec_json: &str) -> Result<(), JsValue> {
    let sample = gi_peristalsis::Sample::parse(spec_json).map_err(JsValue::from_str)?;
    PENDING_GI.with(|p| {
        p.replace(sample);
        with_app(|a| if let Some(d) = &mut a.detail {
            gi_peristalsis::Cutaway::set(&mut d.flow.gi, p.take());
        });
    });
    Ok(())
}

#[wasm_bindgen]
pub fn clear_gi_transit() {
    PENDING_GI.with(|p| p.take());
    with_app(|a| if let Some(d) = &mut a.detail { d.flow.gi = None; });
}

#[wasm_bindgen]
pub fn gi_transit_stats() -> String {
    with_app(|a| a.detail.as_ref()?.flow.gi.as_ref().map(|g| g.state())).flatten()
        .or_else(|| PENDING_GI.with(|p| p.borrow().as_ref().map(|s| s.state())))
        .unwrap_or_else(gi_peristalsis::off).to_string()
}

#[wasm_bindgen]
pub fn set_vascular_cells(spec_json: &str) -> Result<(), JsValue> {
    let spec = flow::CellPlan::parse(spec_json).map_err(|e|JsValue::from_str(&e))?;
    PENDING_CELLS.with(|p| {
        p.replace(spec);
        with_app(|a| if let Some(d) = &mut a.detail { d.flow.set_cells(p.take()); });
    });
    // The JS hook only queues work. Never recursively borrow App from kcBody.
    #[cfg(target_arch = "wasm32")]
    if vascular_cells_need_flow() {
        if let Some(win) = web_sys::window() {
            if let Ok(f) = js_sys::Reflect::get(&win, &"kcRequestCellFlow".into()) {
                if let Some(cb) = f.dyn_ref::<js_sys::Function>() { let _ = cb.call0(&win); }
            }
        }
    }
    Ok(())
}

#[wasm_bindgen]
pub fn vascular_cells_need_flow() -> bool {
    with_app(|a| a.detail.as_ref().map(|d| d.flow.need_cell_pack())).flatten()
        .unwrap_or_else(|| PENDING_CELLS.with(|p| p.borrow().has_routes()))
}

#[wasm_bindgen]
pub fn vascular_flow_epoch() -> u32 {
    with_app(|a| a.body.as_ref()?.cur.as_ref().map(|s| s.epoch)).flatten().unwrap_or(0)
}

#[wasm_bindgen]
pub fn clear_vascular_cells() {
    PENDING_CELLS.with(|p|p.take());
    with_app(|a| if let Some(d) = &mut a.detail { d.flow.set_cells(flow::CellPlan::default()); });
}

#[wasm_bindgen]
pub fn trafficking_state() -> String {
    with_app(|a| {
        let d=a.detail.as_ref()?;
        let mode=if !d.flow.enabled {"off"}else if d.flow.xray {"xray"}else{"in"};
        let flow=serde_json::from_str::<serde_json::Value>(&d.flow.state_json()).ok()?;
        Some(serde_json::json!({"version":1,"supports_extravasation_phase":true,
            "macro":{"mode":mode,"ribbon_segments":flow["drawn_segments"],"submitted_markers":d.flow.cell_state()["drawn"],
            "loaded":flow["loaded"],"subject":d.subject()},"local":d.traffic.state()}).to_string())
    }).flatten().unwrap_or_else(||r#"{"version":1,"local":{"active":false}}"#.to_owned())
}

#[wasm_bindgen]
pub fn vascular_cells_state() -> String {
    with_app(|a|a.detail.as_ref().map(|d|d.flow.cell_state())).flatten()
        .unwrap_or_else(||PENDING_CELLS.with(|p|p.borrow().idle())).to_string()
}

/// Load the subject's blood-flow file (circulation/flow_l1.bin bytes).
#[wasm_bindgen]
pub fn set_flow_data(data: Vec<u8>) -> Result<(), JsValue> {
    with_app(|a| match a.detail.as_mut() {
        Some(d) => d.flow.load(data).map_err(|e| JsValue::from_str(&e)),
        None => Err(JsValue::from_str("no renderer yet")),
    })
    .unwrap_or_else(|| Err(JsValue::from_str("no app")))
}

/// Blood-flow layer on/off; `xray` = drawn over everything (else hidden behind the anatomy in front).
#[wasm_bindgen]
pub fn set_flow_on(on: bool, xray: bool) {
    let deceased = PATIENT_DECEASED.with(|c| c.get());
    with_app(|a| {
        if deceased {
            a.saved_flow_enabled = Some(on);
        }
        if let Some(b) = a.body.as_mut() {
            b.xray = !deceased && on && xray;
        }
        if let Some(d) = a.detail.as_mut() {
            d.flow.enabled = !deceased && on;
            d.flow.xray = xray;
        }
    });
}

/// Blood-flow playback: simulated seconds per real second (1 real time, 0.25 slow motion), ribbon width x vessel radius, opacity.
#[wasm_bindgen]
pub fn set_flow_style(speed: f32, width: f32, opacity: f32) {
    let deceased = PATIENT_DECEASED.with(|c| c.get());
    with_app(|a| {
        let clamped_speed = speed.clamp(0.0, 4.0);
        if deceased {
            a.saved_flow_speed = Some(clamped_speed);
        }
        if let Some(d) = a.detail.as_mut() {
            d.flow.speed = if deceased { 0.0 } else { clamped_speed };
            d.flow.width = width.clamp(0.2, 4.0);
            d.flow.opacity = opacity.clamp(0.0, 1.0);
        }
    });
}

/// Values are indexed by this subject's index.json. Dropping the array
/// disables the overlay without disturbing layer, flow or generator state.
#[wasm_bindgen]
pub fn set_perfusion(subject: &str, ratios: Vec<f32>) {
    with_app(|a| {
        if let Some(b) = a.body.as_mut() {
            b.perfusion = (subject.to_owned(), ratios);
        }
    });
}

/// Scenario playback: skin heat flush and sweat, each 0..1 (display rule; the page maps the model's skin blood flow and
/// sweat rate onto them). 0, 0 = resting skin.
#[wasm_bindgen]
pub fn set_skin_state(flush: f32, wet: f32) {
    with_app(|a| {
        if let Some(b) = a.body.as_mut() {
            b.flush = if flush.is_finite() { flush.clamp(0.0, 1.0) } else { 0.0 };
            b.wet = if wet.is_finite() { wet.clamp(0.0, 1.0) } else { 0.0 };
        }
    });
}

/// Scenario playback: beat length now (s, = 60 / heart rate); 0 = back to the file's rest beat. Takes effect smoothly (the beat
/// in progress just runs on at the new rate).
#[wasm_bindgen]
pub fn set_flow_beat(beat_s: f32) {
    with_app(|a| {
        if let Some(d) = a.detail.as_mut() {
            d.flow.beat_s_now = if beat_s.is_finite() && beat_s > 0.0 { beat_s } else { 0.0 };
        }
    });
}

/// Scenario playback: flow multiplier per drawn vessel edge (flow_l1.json edge order), blood moved per beat = rest x m,
/// applied from the next beat boundary. Wrong length or empty = all 1 (rest).
#[wasm_bindgen]
pub fn set_flow_edge_scale(m: Vec<f32>) {
    with_app(|a| {
        if let Some(d) = a.detail.as_mut() {
            d.flow.set_edge_scale(&m);
        }
    });
}

/// Seated-on-the-bike pose (data/routes/motion/<subject>_pose.json text, docs/MOTION.md step 3). Returns the subject it is for.
#[wasm_bindgen]
pub fn set_pose_data(json: &str) -> Result<String, JsValue> {
    with_app(|a| match a.body.as_mut() {
        Some(b) => b.set_pose_data(json).map_err(|e| JsValue::from_str(&e)),
        None => Err(JsValue::from_str("no body yet")),
    })
    .unwrap_or_else(|| Err(JsValue::from_str("no app")))
}

#[wasm_bindgen]
pub fn load_muscles(subject: &str, json: &str) -> Result<(), JsValue> {
    let data: serde_json::Value = serde_json::from_str(json).map_err(|e| JsValue::from_str(&e.to_string()))?;
    let cadence=data["cadence_rpm"].as_f64().unwrap_or_default();
    if data["subject"].as_str() != Some(subject) || !(60. ..=110.).contains(&cadence) {
        return Err(JsValue::from_str("Wrong subject or cadence for muscle data"));
    }
    let parsed = body_core::muscles::BodyMuscles::parse(json).map_err(|e| JsValue::from_str(&e))?;
    with_app(|app| {
        if let Some(body) = app.body.as_mut() {
            for (slot,(_,entry)) in parsed.list.iter().enumerate() {
                if entry.base=="vastus_lateralis" {
                    body.pose.cycles.insert((subject.to_owned(),slot),body_core::sarcomere::Cycle::at_cadence(entry,cadence));
                }
            }
            body.pose.muscles.insert(subject.to_string(), parsed);
            body.pose.invalidate_picks();
            app.hover_cam = None;
        }
    });
    Ok(())
}

#[wasm_bindgen]
pub fn muscle_ride(enabled: bool) {
    with_app(|app| {
        if !enabled { app.release_muscle(); }
        if let Some(body) = app.body.as_mut() {
            if body.pose.contracting != enabled {
                body.pose.contracting = enabled;
                body.pose.invalidate_picks();
                app.hover_cam = None;
            }
        }
    });
}

#[wasm_bindgen]
pub fn daily_pose(subject: &str, angles: &[f64], frame: &[f64], furniture: &[f64]) -> bool {
    with_app(|app| {
        let Some(b) = app.body.as_mut() else { return false };
        let Some(cam) = b.daily_frame(subject, angles, frame, furniture) else { return false };
        app.hover_cam = None;
        app.cam.set_state(cam);
        true
    }).unwrap_or(false)
}

#[wasm_bindgen]
pub fn articulate(values: &[f64]) -> bool {
    with_app(|app| {
        app.hover_cam = None;
        app.body.as_mut().is_some_and(|b| b.articulate(values))
    }).unwrap_or(false)
}

#[wasm_bindgen]
pub fn follow_part(package: &str) -> bool {
    with_app(|app| {
        if package.is_empty() {
            if app.body.as_ref().is_some_and(|b| b.pose.articulating()) {
                app.release_muscle();
            }
            return false;
        }
        let Some(b) = app.body.as_mut() else {return false};
        if !b.pose.articulating() {return false}
        let Some(s) = b.cur.as_ref() else {return false};
        b.pose.following = s.ana.mesh_nodes().find(|&i| s.ana.nodes[i].pkg.as_deref()
            .and_then(|name| name.rsplit('/').next()) == Some(package));
        b.pose.following.is_some()
    }).unwrap_or(false)
}

#[wasm_bindgen]
pub fn follow_muscle(package: &str) -> bool {
    with_app(|app| {
        if package.is_empty() { app.release_muscle(); return false; }
        app.body.as_mut().is_some_and(|body| body.pose.track(package))
    }).unwrap_or(false)
}

#[wasm_bindgen]
pub fn muscle_state() -> String {
    with_app(|app| {
        let body = app.body.as_ref()?;
        let subject = body.cur.as_ref()?;
        let (node, frame) = body.pose.material(subject,app.cam.cur.focus)?;
        let fibre = body.pose.fibre_axis(node,app.detail.as_ref().and_then(|d|d.focus_axis));
        let tissue = frame.tissue_rows(fibre);
        let shown = App::anatomy_camera(app.cam.cur,Some((node,frame)));
        let axes = shown.basis();
        let focus = app.cam.cur.focus;
        let state = frame.state;
        Some(serde_json::json!({
            "package":subject.ana.nodes[node].pkg, "crank":body.pose.crank_deg,
            "rest":[focus.x,focus.y,focus.z], "centre":frame.centre, "axis":frame.columns,
            "fibre_axis":fibre, "pitch_um":tissue[0][3], "stripe_fraction":tissue[1][3],
            "display_focus":[shown.focus.x,shown.focus.y,shown.focus.z],
            "cell":body.pose.cell(node,&frame),
            "watts":if body.pose.data.get(&subject.name).is_some_and(|p|p.run.is_some()) {None}
                else {Some(if body.pose.effort.working {body_core::sarcomere::params().watts} else {0.})},
            "section":app.detail.as_ref().map_or(0.,|d|d.section_weight),
            "right":[axes.right.x,axes.right.y,axes.right.z],"up":[axes.up.x,axes.up.y,axes.up.z],
            "sarcomere_um":state.ls_um, "a_band":state.a_band_frac, "activation":state.act,
            "fascicle_mm":state.lf_mm, "stretch":state.lam_long
        }).to_string())
    }).flatten().unwrap_or_else(|| "null".to_string())
}

#[wasm_bindgen]
pub fn set_posed(on: bool) {
    with_app(|a| {
        if let Some(b) = a.body.as_mut() {
            b.set_posed(on);
        }
        if let Some(d) = a.detail.as_mut() {
            d.pose_block = a.body.as_ref().map(|b| b.posed()).unwrap_or(false);
        }
    });
}

/// The unwrapped turn counter drives the head phases through crank wrap.
/// The slower PCr and oxygen envelopes use scenario time, not render time.
#[wasm_bindgen]
pub fn set_cell_time(turns:f64, working:bool, elapsed_s:f64, recovery_s:f64) {
    if ![turns,elapsed_s,recovery_s].iter().all(|v|v.is_finite() && *v>=0.) {return;}
    with_app(|a| if let Some(b)=a.body.as_mut() {
        b.pose.effort = body_core::sarcomere::Effort{turns:turns.floor(),working,elapsed_s,recovery_s};
    });
}

/// Left crank angle in degrees (0 = left crank straight up); the page turns it from the scenario clock.
#[wasm_bindgen]
pub fn set_crank(deg: f64) {
    with_app(|a| {
        if let Some(b) = a.body.as_mut() {
            b.set_crank(deg);
        }
    });
}

/// Pose state as JSON (on, active for the subject on screen, crank angle, posed node counts, labels).
#[wasm_bindgen]
pub fn pose_state() -> String {
    with_app(|a| a.body.as_ref().map(|b| b.pose_json()).unwrap_or_else(|| "null".into())).unwrap_or_default()
}

/// Heart beat display data (packages/<subject>/circulation/heart_l1.json text) for `subject`; plays when it is current.
#[wasm_bindgen]
pub fn set_heart_data(subject: &str, json: &str) -> Result<(), JsValue> {
    let h = heart::HeartBeat::parse(subject, json).map_err(|e| JsValue::from_str(&e))?;
    with_app(|a| {
        if let Some(b) = a.body.as_mut() {
            b.heart = Some(h);
        }
    });
    Ok(())
}

/// Absolute rate, respiratory drive and display-time scale from the same scenario cursor.
#[wasm_bindgen]
pub fn set_vital_drive(activity:u32, hr:f64, load:f64, rr:f64, vt:f64, speed:f64) {
    with_app(|a| {
        if let Some(b)=a.body.as_mut() {
            b.breath.drive=body_core::breath::Drive{activity,hr,load,rr,vt};
            if speed.is_finite() {b.breath.speed=Some(speed.clamp(0.,4.));}
        }
    });
}

#[wasm_bindgen]
pub fn vital_state()->String {
    with_app(|a|a.body.as_ref().and_then(|body| {
        let subject=&body.cur.as_ref()?.name;
        let p=body_core::breath::profile(subject)?;
        let v=&body.breath;
        let [hr,rr,vt]=v.rates;
        let litres=v.litres();
        let dome=&p.diaphragm.pos;
        let centre=[dome[0] as f64,dome[1] as f64,dome[2] as f64];
        Some(serde_json::json!({"subject":subject,"bpm":hr,"rr":rr,"vt_l":vt,"phase":v.phase,
            "litres":litres,"gain":v.gain,"speed":v.speed,"heart_phase":body.heart_phase,
            "target":p.target(v.drive),"bounds":p.bounds,"dome":centre,
            "dome_dy_mm":1000.*body_core::breath::displacement(centre,p.bounds,litres*v.gain)[1]}).to_string())
    })).flatten().unwrap_or_else(||"null".into())
}

/// Skin-bound material. The optional blue diagram is for atlas review.
#[wasm_bindgen]
pub fn set_clothing(enabled: bool, diagram: bool) {
    with_app(|a| {
        if let Some(b) = a.body.as_mut() {
            b.clothing = enabled;
            b.cloth_alpha = if enabled && !b.xray { 1. } else { 0. };
            b.diagram = diagram;
        }
    });
}

#[wasm_bindgen]
pub fn clothing_alpha() -> f32 {
    with_app(|a| a.body.as_ref().map_or(0., |b| b.cloth_alpha * b.skin_alpha().0)).unwrap_or(0.)
}

/// Heart beat display on / off.
#[wasm_bindgen]
pub fn set_heart_beat(on: bool) {
    let deceased = PATIENT_DECEASED.with(|c| c.get());
    with_app(|a| {
        if deceased {
            a.saved_heart_on = Some(on);
        }
        if let Some(b) = a.body.as_mut() {
            b.heart_on = !deceased && on;
        }
    });
}

/// Declare patient vital arrest (`dead = true`) or revive/reset (`dead = false`).
/// While deceased: halts cardiac beat, chest-wall respiration, L4/L5 capillary RBC flow,
/// and macro vascular blood-flow streaks; cleanly restores prior user preferences on `false`.
#[wasm_bindgen]
pub fn set_patient_deceased(dead: bool) {
    PATIENT_DECEASED.with(|c| c.set(dead));
    with_app(|a| {
        if dead {
            if let Some(b) = a.body.as_mut() {
                if a.saved_heart_on.is_none() {
                    a.saved_heart_on = Some(b.heart_on);
                }
                b.heart_on = false;
                b.xray = false;
            }
            if let Some(d) = a.detail.as_mut() {
                if a.saved_flow_enabled.is_none() {
                    a.saved_flow_enabled = Some(d.flow.enabled);
                }
                if a.saved_flow_speed.is_none() {
                    a.saved_flow_speed = Some(d.flow.speed);
                }
                d.patient_deceased = true;
                d.heart_strain = 0.0;
                d.flow.enabled = false;
                d.flow.speed = 0.0;
                d.flow.vital_clock = Some((0.0, 0.0));
            }
        } else {
            let restore_heart = a.saved_heart_on.take();
            let restore_flow_on = a.saved_flow_enabled.take();
            let restore_flow_speed = a.saved_flow_speed.take();
            if let Some(b) = a.body.as_mut() {
                if let Some(h) = restore_heart {
                    b.heart_on = h;
                }
                if let Some(d) = a.detail.as_ref() {
                    let flow_on = restore_flow_on.unwrap_or(d.flow.enabled);
                    b.xray = flow_on && d.flow.xray;
                }
            }
            if let Some(d) = a.detail.as_mut() {
                d.patient_deceased = false;
                if let Some(on) = restore_flow_on {
                    d.flow.enabled = on;
                }
                if let Some(sp) = restore_flow_speed {
                    d.flow.speed = sp;
                }
                d.flow.vital_clock = None;
            }
        }
    });
}

/// Returns `true` when corpse vital-arrest is active.
#[wasm_bindgen]
pub fn is_patient_deceased() -> bool {
    PATIENT_DECEASED.with(|c| c.get())
}

/// Heart beat state as JSON: data loaded for which subject, on, beat phase, motion amplitude now (0..1).
#[wasm_bindgen]
pub fn heart_state() -> String {
    with_app(|a| {
        a.body
            .as_ref()
            .map(|b| {
                let valves = b.cardiac_cycle().map(|c| c.valves.iter().map(|v|{
                    let [area,q,_]=v.at(b.heart_phase);
                    serde_json::json!({"id":v.id,"centre":v.centre,"normal":v.normal,"from":v.start,
                        "to":v.end,"area":area,"flow_ml_s":q})
                }).collect::<Vec<_>>());
                serde_json::json!({"subject":b.heart.as_ref().map(|h|&h.subject),"on":b.heart_on,
                    "phase":b.heart_phase,"amp":b.heart_amp,"valves":valves,
                    "sarcomere_nm":a.detail.as_ref().map(|d|heart::period_nm(d.heart_strain)),
                    "cardiac_section":a.detail.as_ref().filter(|d|d.cardiac_section_node().is_some())
                        .map_or(0.,|d|d.section_weight)}).to_string()
            })
            .unwrap_or_else(|| "null".into())
    })
    .unwrap_or_default()
}

/// State of the blood-flow layer as JSON.
#[wasm_bindgen]
pub fn flow_state() -> String {
    with_app(|a| a.detail.as_ref().map(|d| d.flow.state_json()).unwrap_or_else(|| "null".into())).unwrap_or_default()
}

/// Drop the loaded flow (subject change).
#[wasm_bindgen]
pub fn clear_flow() {
    with_app(|a| {
        if let Some(d) = a.detail.as_mut() {
            d.flow.clear()
        }
    });
}

/// Load the strand set of a hair style (`header` = the .json text, `data` = the .bin bytes). `far` = the thinned far set.
#[wasm_bindgen]
pub fn set_hair_set(style: &str, far: bool, header: &str, data: Vec<u8>) -> Result<(), JsValue> {
    with_app(|a| match a.detail.as_mut() {
        Some(d) => d.hair.add_set(style, far, header, &data).map_err(|e| JsValue::from_str(&e)),
        None => Err(JsValue::from_str("not in body mode")),
    })
    .unwrap_or_else(|| Err(JsValue::from_str("not started")))
}

/// Which style is drawn ("none" has only eyebrows and eyelashes).
#[wasm_bindgen]
pub fn set_hair_style(style: &str) {
    let _ = with_app(|a| {
        if let Some(d) = a.detail.as_mut() {
            d.hair.set_style(style)
        }
        sync_scalp_tint(a);
    });
}

/// Scalp and beard-zone tint toward the hair colour, from the hair layer state (see Body::scalp_hair).
/// The mix is in linear colour, so it has to be strong to read: at 0.5 a dark-haired scalp still looked like a pale cap
/// (probe 05 Dec: (226,204,167) bare -> (129,115,98) at 0.5, (108,94,82) at 0.8, (96,83,74) at 0.92, next to strands near (30,25,20)).
fn sync_scalp_tint(a: &mut App) {
    let (on, style) = match a.detail.as_ref() {
        Some(d) => (d.hair.enabled, d.hair.style.clone()),
        None => (false, String::new()),
    };
    let head = style.split('_').next().unwrap_or("");
    let scalp = if !on { 0.0 } else { match head { "cropped" => 0.97, "short" | "medium" | "long" => 1.0, _ => 0.0 } };
    let beard = if on && style.ends_with("_beard") { 0.5 } else { 0.0 };
    if let Some(bd) = a.body.as_mut() {
        bd.scalp_hair = scalp;
        bd.beard_shadow = beard;
    }
}

/// Hair layer on / off.
#[wasm_bindgen]
pub fn set_hair_on(on: bool) {
    let _ = with_app(|a| {
        if let Some(d) = a.detail.as_mut() {
            d.hair.enabled = on
        }
        sync_scalp_tint(a);
    });
}

/// Hair colour as sRGB 0..1 (from the appearance hair colours).
#[wasm_bindgen]
pub fn set_hair_colour(r: f32, g: f32, b: f32) {
    let lin = |c: f32| c.clamp(0.0, 1.0).powf(2.2);
    let _ = with_app(|a| {
        let c = [lin(r), lin(g), lin(b)];
        if let Some(d) = a.detail.as_mut() {
            d.hair.colour = c;
        }
        if let Some(bd) = a.body.as_mut() {
            bd.hair_colour = c;
        }
    });
}

/// State of the hair renderer as JSON.
#[wasm_bindgen]
pub fn hair_state() -> String {
    with_app(|a| a.detail.as_ref().map(|d| d.hair.state_json()).unwrap_or_else(|| "null".into())).unwrap_or_default()
}

/// Drop all loaded hair sets (subject change).
#[wasm_bindgen]
pub fn clear_hair() {
    let _ = with_app(|a| {
        if let Some(d) = a.detail.as_mut() {
            d.hair.clear()
        }
    });
}

// ------------------------------------------------------------------------------------------ L1->L4 drug layer exports

/// Turn the L1->L4 drug concentration overlay on or off (off by default).
#[wasm_bindgen]
pub fn set_drug_on(on: bool) {
    let _ = with_app(|a| {
        if on {
            expr_off(a);
        }
        if let Some(d) = a.detail.as_mut() {
            d.drug_on = on;
            if on {
                d.oxygen_on = false;
            } else {
                d.drug_playing = false;
            }
        }
    });
}

fn expr_off(a: &mut App) {
    if let Some(d) = a.detail.as_mut() {
        d.expr_on = false;
    }
    if let Some(b) = a.body.as_mut() {
        b.expr_on = false;
    }
}

/// Gene expression overlay: `kinds_json` = {"kind" or "family|kind": level 0..1, or < 0 for a kind the atlas does not
/// resolve} for the drawn cells; `nodes` = per anatomy node of `subject` (index.json order) the organ's tissue level, < 0 =
/// no tissue (grey). Replaces the previous table; does not switch the overlay on.
#[wasm_bindgen]
pub fn set_expression(kinds_json: &str, subject: &str, nodes: Vec<f32>) -> Result<(), JsValue> {
    let kinds: std::collections::HashMap<String, f32> = serde_json::from_str(kinds_json).map_err(|e| JsValue::from_str(&format!("expression kinds: {e}")))?;
    let _ = with_app(|a| {
        if let Some(d) = a.detail.as_mut() {
            d.expr_kinds = kinds;
        }
        if let Some(b) = a.body.as_mut() {
            b.expr_subject = subject.to_string();
            b.expr_nodes = nodes;
        }
    });
    Ok(())
}

/// Gene expression overlay on / off (off by default). On switches the drug and oxygen overlays off (one colour code at a time).
#[wasm_bindgen]
pub fn set_expression_on(on: bool) {
    let _ = with_app(|a| {
        if let Some(d) = a.detail.as_mut() {
            d.expr_on = on;
            if on {
                d.drug_on = false;
                d.drug_playing = false;
                d.oxygen_on = false;
            }
        }
        if let Some(b) = a.body.as_mut() {
            b.expr_on = on;
        }
    });
}

#[wasm_bindgen]
pub fn expression_state() -> String {
    with_app(|a| {
        let (on, nk) = a.detail.as_ref().map(|d| (d.expr_on, d.expr_kinds.len())).unwrap_or((false, 0));
        let (bon, subj, nn) = a.body.as_ref().map(|b| (b.expr_on, b.expr_subject.clone(), b.expr_nodes.len())).unwrap_or((false, String::new(), 0));
        format!("{{\"on\":{},\"body_on\":{},\"kinds\":{},\"subject\":{},\"nodes\":{}}}", on, bon, nk, crate::body::js(&subj), nn)
    })
    .unwrap_or_default()
}

/// Select the reference compound ("propranolol", "metformin", "iohexol").
#[wasm_bindgen]
pub fn set_drug_compound(name: &str) {
    if let Some(c) = body_core::gen::drugflow::DrugCompound::parse(name) {
        let _ = with_app(|a| {
            if let Some(d) = a.detail.as_mut() {
                d.drug_compound = c;
                d.drug_custom = None;
            }
        });
    }
}

/// Apply a custom compound / patient sandbox JSON specification (model only, not checked against people).
/// Returns JSON `{"ok":true,"warnings":[...]}` or `{"ok":false,"error":"..."}`.
#[wasm_bindgen]
pub fn set_drug_custom(spec_json: &str) -> String {
    let spec: body_core::gen::drugflow::CustomDrugSpec = match serde_json::from_str(spec_json) {
        Ok(s) => s,
        Err(e) => return format!("{{\"ok\":false,\"error\":{}}}", body::js(&format!("invalid JSON: {e}"))),
    };
    let warnings = match spec.validate() {
        Ok(w) => w,
        Err(e) => return format!("{{\"ok\":false,\"error\":{}}}", body::js(&e)),
    };
    let _ = with_app(|a| {
        expr_off(a);
        if let Some(d) = a.detail.as_mut() {
            d.drug_custom = Some(spec);
            d.drug_on = true;
            d.oxygen_on = false;
        }
    });
    let wj: Vec<String> = warnings.iter().map(|w| body::js(w)).collect();
    format!("{{\"ok\":true,\"warnings\":[{}]}}", wj.join(","))
}

/// Clear the custom compound / patient sandbox override and return to preset drugs.
#[wasm_bindgen]
pub fn clear_drug_custom() {
    let _ = with_app(|a| {
        if let Some(d) = a.detail.as_mut() {
            d.drug_custom = None;
        }
    });
}

/// Set post-dose time in seconds (0..43200 = 0..12 h).
#[wasm_bindgen]
pub fn set_drug_time(t_s: f64) {
    let t = if t_s.is_finite() { t_s.clamp(0.0, 43_200.0) } else { 0.0 };
    let _ = with_app(|a| {
        if let Some(d) = a.detail.as_mut() {
            d.drug_time_s = t;
        }
    });
}

/// Start / stop accelerated dose-time playback (`rate_s_per_s` = simulated seconds per real second; <= 0 keeps default 900).
#[wasm_bindgen]
pub fn set_drug_play(playing: bool, rate_s_per_s: f64) {
    let _ = with_app(|a| {
        if let Some(d) = a.detail.as_mut() {
            d.drug_playing = playing;
            if rate_s_per_s.is_finite() && rate_s_per_s > 0.0 {
                d.drug_rate = rate_s_per_s.clamp(1.0, 7200.0);
            }
        }
    });
}

/// Current L1->L4 drug layer state + active organ legend numbers as JSON.
#[wasm_bindgen]
pub fn drug_state() -> String {
    with_app(|a| a.detail.as_ref().map(|d| d.drug_state_json()).unwrap_or_else(|| "null".into())).unwrap_or_default()
}

// ------------------------------------------------------------------------------------------ L1->L4 oxygen layer exports

/// Turn the L1->L4 tissue & capillary oxygen (PO2) overlay on or off (off by default).
#[wasm_bindgen]
pub fn set_oxygen_on(on: bool) {
    let _ = with_app(|a| {
        if on {
            expr_off(a);
        }
        if let Some(d) = a.detail.as_mut() {
            d.oxygen_on = on;
            if on {
                d.drug_on = false;
                d.drug_playing = false;
            }
        }
    });
}

/// Select oxygen perfusion scenario ("normal", "reduced", "severe").
#[wasm_bindgen]
pub fn set_oxygen_scenario(name: &str) {
    if let Some(sc) = body_core::gen::oxygen::OxygenScenario::parse(name) {
        let _ = with_app(|a| {
            if let Some(d) = a.detail.as_mut() {
                d.oxygen_scenario = sc;
            }
        });
    }
}

/// Drive the organ in view from a playing L1 scenario: blood flow and oxygen use as multiples of rest, haematocrit
/// (<= 0: the subject's resting value) and a legend label. Overrides the fixed scenarios and sets the capillary red-cell
/// speed; a flow <= 0 clears it (back to the fixed scenario).
#[wasm_bindgen]
/// `l1`: empty, or the organ's L1 compartment [rest flow, flow now, rest O2 use, O2 use now (mL/min), L1 haematocrit at
/// rest, now]: then the O2 use is matched to the share of spare extraction that compartment uses (oxygen.rs L1Bed).
pub fn set_oxygen_live(flow_scale: f64, demand_scale: f64, hct: f64, label: &str, l1: &[f64]) {
    let _ = with_app(|a| {
        if let Some(d) = a.detail.as_mut() {
            if flow_scale > 0.0 && flow_scale.is_finite() && demand_scale.is_finite() {
                let l1 = (l1.len() == 6 && l1.iter().all(|x| x.is_finite() && *x > 0.0))
                    .then(|| body_core::gen::oxygen::L1Bed { q0: l1[0], q: l1[1], vo2_0: l1[2], vo2: l1[3], hct0: l1[4], hct: l1[5] });
                let drive = body_core::gen::oxygen::O2Drive { flow_scale, demand_scale: demand_scale.max(0.0), hct: if hct > 0.0 && hct < 0.8 { Some(hct) } else { None }, l1 };
                d.set_oxygen_live(Some((drive, label.to_string())));
            } else {
                d.set_oxygen_live(None);
            }
        }
    });
}

/// Current L1->L4 oxygen layer state + active organ PO2/SvO2/hypoxia numbers as JSON.
#[wasm_bindgen]
pub fn oxygen_state() -> String {
    with_app(|a| a.detail.as_ref().map(|d| d.oxygen_state_json()).unwrap_or_else(|| "null".into())).unwrap_or_default()
}

/// Baseline 4-niche, 9-guild commensal microbiome & cross-organ host readout (JSON).
#[wasm_bindgen]
pub fn microbiome_baseline(subject: &str) -> String {
    body_core::microbiome::baseline_json(subject)
}

/// Bidirectional 12-gene <-> 9-guild microbiome perturbation steady state (JSON).
#[wasm_bindgen]
pub fn microbiome_perturb(req_json: &str) -> String {
    body_core::microbiome::perturb_json(req_json)
}

/// 4-day broad-spectrum antibiotic depletion + recovery trajectory (Palleja 2018; JSON).
/// Accepts `f64` at the JS/WASM boundary so non-integer or overflowing JS numbers (e.g. `4.75`,
/// `4294967300`, `-4294967292`) are rejected cleanly before `u32` conversion.
#[wasm_bindgen]
pub fn microbiome_antibiotic_course(subject: &str, days: f64, fiber_g_day: f64) -> String {
    body_core::microbiome::antibiotic_course_f64_json(subject, days, fiber_g_day)
}

/// Named primary-literature microbiome preset (healthy, ibs_d, high_fiber, mouthwash, fut2_nonsecretor, nod2_risk; JSON).
#[wasm_bindgen]
pub fn microbiome_preset(preset_name: &str, subject: &str) -> String {
    body_core::microbiome::preset_json(preset_name, subject)
}

/// Named presets with their canonical slider values, primary citations and scope caveats (JSON).
#[wasm_bindgen]
pub fn microbiome_preset_catalog() -> String {
    body_core::microbiome::preset_catalog_json()
}

#[cfg(test)]
mod vital_arrest_tests {
    use super::*;

    #[test]
    fn corpse_vital_arrest_toggles_and_restores_cleanly() {
        set_patient_deceased(false);
        assert!(!is_patient_deceased());
        set_patient_deceased(true);
        assert!(is_patient_deceased());
        // Calling set_heart_beat / set_flow_on while deceased must never clear deceased state
        set_heart_beat(true);
        set_flow_on(true, false);
        set_flow_style(1.0, 1.0, 1.0);
        assert!(is_patient_deceased());
        set_patient_deceased(false);
        assert!(!is_patient_deceased());
    }
}
