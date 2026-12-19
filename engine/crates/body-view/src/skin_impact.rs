//! Illustrative surface effects. Animation runs in wall time independently of the
//! caller's biological clock. Neither the mark nor its colour is a clinical estimate.
use body_core::math::{v3, V3};
use serde_json::{json, Value};
use std::{cell::RefCell, collections::VecDeque};
use wasm_bindgen::prelude::*;

const CAP: usize = 8;
const DAY: f64 = 86400.;
const UP: V3 = v3(0., 1., 0.);
const FRONT: V3 = v3(0., 0., 1.);
const RIGHT: V3 = v3(1., 0., 0.);
const GRAVITY: V3 = v3(0., -9.81, 0.);

#[derive(Clone, Debug)]
struct Impact {
    rock: bool,
    hit: V3,
    start: V3,
    n: V3,
    u: V3,
    radius: f64,
    length: f64,
    severity: f64,
    open_defect: f64,
    flight: f64,
    born: f64,
    age: f64,
    fixed: Option<f64>,
}
#[derive(Default)]
struct Scene {
    hits: VecDeque<Impact>,
    subject: String,
}
thread_local! { static SCENE: RefCell<Scene> = RefCell::new(Scene::default()); }

fn number(
    v: &Value,
    k: &'static str,
    default: f64,
    min: f64,
    max: f64,
) -> Result<f64, &'static str> {
    match v.get(k) {
        None => Ok(default),
        Some(x) => x.as_f64().filter(|f| (min..=max).contains(f)).ok_or(k),
    }
}
fn vector(v: &Value, k: &'static str, limit: f64) -> Result<Option<V3>, &'static str> {
    let Some(raw) = v.get(k) else { return Ok(None) };
    let [x, y, z]: [f64; 3] = serde_json::from_value(raw.clone()).map_err(|_| k)?;
    if [x, y, z].iter().any(|n| !n.is_finite() || n.abs() > limit) {
        return Err(k);
    }
    Ok(Some(v3(x, y, z)))
}

// Frontal atlas seeds for the clinical site catalogue. Use the active skin BVH
// when available, including its current LOD. An explicit pick always wins.
fn anchor(v: &Value, subject: &str) -> Result<V3, &'static str> {
    let site = v
        .get("site_id")
        .or_else(|| v.get("organ_id"))
        .and_then(Value::as_str)
        .ok_or("hit_pos_m or site_id")?;
    let f = subject == "female_ref";
    let (x, y) = match site {
        "head" | "brain" | "skull" => (0., 1.71),
        "neck" | "carotid_artery" => (0.025, 1.535),
        "chest" | "chest_pleura" | "ribs" | "heart" | "lungs" | "lung" => (0.055, 1.36),
        "liver" => (-0.075, 1.18),
        "spleen" => (0.085, 1.18),
        "skin" | "abdomen" | "trunk" | "stomach" => (0.03, 1.115),
        "femoral_artery" | "femur" | "bone" | "thigh" => (0.105, 0.655),
        "leg" | "tibia" | "shin" => (0.103, 0.355),
        "arm" | "forearm" | "radial_artery" => (0.345, 1.03),
        _ => return Err("unknown site_id or organ_id"),
    };
    let seed = if f {
        v3(x * 0.94, y * 0.917, 0.065)
    } else {
        v3(x, y, 0.135)
    };
    Ok(crate::with_app(|app| {
        let b = app.body.as_ref()?;
        for dx in [0., -0.02, 0.02, -0.04, 0.04] {
            let o = v3(seed.x + dx, seed.y, 0.6);
            if let Some(t) = b.skin_ray(o, -FRONT) {
                return Some(o - FRONT * t);
            }
        }
        None
    })
    .flatten()
    .unwrap_or(seed))
}

impl Impact {
    fn parse(input: &str, subject: &str, now: f64) -> Result<Self, &'static str> {
        let v: Value = serde_json::from_str(input).map_err(|_| "invalid JSON")?;
        let rock = match v["kind"].as_str() {
            Some("rock") => true,
            Some("scalpel") => false,
            _ => return Err("kind"),
        };
        let hit = match vector(&v, "hit_pos_m", 3.)? {
            Some(p) => p,
            None => anchor(&v, subject)?,
        };
        let n = vector(&v, "hit_normal", 100.)?.unwrap_or(FRONT).norm();
        if n == V3::ZERO {
            return Err("hit_normal");
        }
        let axis = vector(&v, "tangent", 100.)?.unwrap_or(if n.x.abs() > 0.9 { UP } else { RIGHT });
        let projected = axis - n * n.dot(axis);
        if projected.len() < 1e-7 {
            return Err("tangent");
        }
        let u = projected.norm();
        let start = vector(&v, "start_pos_m", 10.)?.unwrap_or(hit + n * 0.85);
        let age = number(&v, "elapsed_seconds", 0., 0., 1e10)?;
        let fixed = if v.get("animation_seconds").is_some() {
            Some(number(&v, "animation_seconds", 0., 0., 1e10)?)
        } else {
            None
        };
        Ok(Self {
            rock,
            hit,
            n,
            u,
            start,
            age,
            fixed,
            born: now - age,
            radius: number(&v, "radius_m", 0.032, 0.001, 0.25)?,
            length: number(&v, "length_m", 0.075, 0.001, 0.5)?,
            severity: number(&v, "severity", 0.75, 0., 1.)?,
            open_defect: 0.,
            flight: number(
                &v,
                "flight_duration_s",
                if rock { 0.42 } else { 0.28 },
                0.05,
                3.,
            )?,
        })
    }
    fn time(&self, now: Option<f64>) -> f64 {
        let t = self
            .fixed
            .unwrap_or_else(|| now.map_or(self.age, |t| (t - self.born).max(0.)));
        // JS supplies f32 clock samples. Snap only the rounded contact sample.
        if t as f32 == self.flight as f32 {
            self.flight
        } else {
            t
        }
    }
    fn progress(&self, t: f64) -> f64 {
        (t / self.flight).min(1.)
    }
    fn active(&self, t: f64) -> bool {
        t < self.flight + if self.rock { 0.55 } else { 0.09 }
    }
    fn visible(&self, t: f64) -> bool {
        self.severity > 0.
            && if self.rock {
                t >= self.flight && (self.age < 21. * DAY || self.open_defect > 0.)
            } else {
                t > 0.
            }
    }
    fn point(&self, t: f64) -> V3 {
        let q = self.progress(t);
        if !self.rock {
            return self.hit
                + self.u * (self.length * (q - 0.5))
                + self.n * ((t - self.flight).max(0.) * 0.6);
        }
        if t == self.flight {
            return self.hit;
        }
        if t < self.flight {
            return self.start.lerp(self.hit, q) - GRAVITY * (0.5 * t * (self.flight - t));
        }
        let v = (self.hit - self.start) / self.flight + GRAVITY * (0.5 * self.flight);
        let reflected = v - self.n * (2. * v.dot(self.n).min(0.));
        let dt = t - self.flight;
        self.hit + (reflected * 0.48 + self.u * 0.45) * dt + GRAVITY * (0.5 * dt * dt)
    }
    // Continuous linear-light tint envelope. The shader modulates absorption
    // by local albedo and adds smaller-scale relief and mottling.
    fn colour(&self) -> (&'static str, V3, f64) {
        let d = self.age / DAY;
        let stops = if self.rock {
            [
                (0., "acute", v3(0.40, 0.012, 0.016)),
                (0.5 / 24., "bruise", v3(0.36, 0.008, 0.013)),
                (0.25, "bruise", v3(0.102, 0.014, 0.115)),
                (2., "bruise", v3(0.047, 0.015, 0.095)),
                (5., "olive", v3(0.148, 0.157, 0.029)),
                (8., "ochre", v3(0.43, 0.222, 0.032)),
            ]
        } else {
            [
                (0., "incision", v3(0.26, 0.002, 0.004)),
                (0.5 / 24., "clot", v3(0.19, 0.003, 0.004)),
                (1., "scab", v3(0.052, 0.009, 0.005)),
                (5., "granulation", v3(0.135, 0.018, 0.018)),
                (8., "granulation", v3(0.51, 0.115, 0.128)),
                (14., "scar", v3(0.74, 0.49, 0.385)),
            ]
        };
        let mut a = stops[0];
        for b in &stops[1..] {
            if d < b.0 {
                let f = (d - a.0) / (b.0 - a.0);
                // Immediate erythema precedes optically dense ecchymosis.
                // This envelope is illustrative, not a forensic dating rule.
                let opacity = if self.rock {0.25 + 0.75 * (1. - (-self.age/5400.).exp())} else {1.};
                return (a.1, a.2.lerp(b.2, f * f * (3. - 2. * f)), opacity);
            }
            a = *b;
        }
        if !self.rock {
            return (a.1, a.2, 1.);
        }
        (
            if d >= 21. { "resolved" } else { a.1 },
            a.2,
            ((21. - d) / 13.).clamp(0., 1.),
        )
    }
}

fn context() -> (String, Option<f64>) {
    crate::with_app(|a| {
        (
            a.body
                .as_ref()
                .map(|b| b.subject_name().to_owned())
                .unwrap_or_default(),
            Some(crate::now_ms() / 1000.),
        )
    })
    .unwrap_or_else(|| ("female_ref".into(), None))
}
/// Inputs are in metres in the body pick frame. An optional animation_seconds
/// freezes the visual sweep only, for frame captures. A bad packet returns
/// {ok:false,error} without touching previously accepted marks.
#[wasm_bindgen]
pub fn trigger_skin_impact(json: &str) -> String {
    let (subject, now) = context();
    match Impact::parse(json, &subject, now.unwrap_or(0.)) {
        Err(e) => json!({"ok":false,"error":e}).to_string(),
        Ok(h) => SCENE.with_borrow_mut(|s| {
            if s.subject != subject {
                s.hits.clear();
                s.subject = subject;
            }
            if s.hits.len() == CAP {
                s.hits.pop_front();
            }
            s.hits.push_back(h);
            s.inspect(now)
        }),
    }
}
/// Absolute biological age for every record, independent of display time.
/// In headless API tests with no App this also supplies the playback clock.
#[wasm_bindgen]
pub fn set_skin_impact_time(elapsed_seconds: f32) {
    if elapsed_seconds.is_finite() && elapsed_seconds >= 0. {
        SCENE.with_borrow_mut(|s| {
            for h in &mut s.hits {
                h.age = elapsed_seconds as f64;
            }
        });
    }
}
/// The clinical model supplies epithelial loss separately from pigmentation.
/// Only the newest blunt injury belongs to the current follow-up.
#[wasm_bindgen]
pub fn set_latest_skin_defect(fraction: f32) {
    if (0.0..=1.0).contains(&fraction) {
        SCENE.with_borrow_mut(|s| {
            if let Some(h) = s.hits.back_mut().filter(|h| h.rock) {
                h.open_defect = fraction as f64;
            }
        });
    }
}
#[wasm_bindgen]
pub fn clear_skin_impacts() {
    SCENE.with_borrow_mut(|s| s.hits.clear())
}
#[wasm_bindgen]
pub fn skin_impact_state() -> String {
    let (subject, now) = context();
    SCENE.with_borrow_mut(|s| {
        if s.subject != subject {
            s.hits.clear();
            s.subject = subject;
        }
        s.inspect(now)
    })
}
impl Scene {
    fn inspect(&self, now: Option<f64>) -> String {
        let mut projectile = None;
        let mut progress = 0.;
        let mut visible = 0;
        let mut impacts = vec![];
        for h in &self.hits {
            let t = h.time(now);
            let (stage, tint, opacity) = h.colour();
            if h.visible(t) {
                visible += 1;
            }
            if h.active(t) {
                projectile = Some(h.point(t).arr());
                progress = h.progress(t);
            } else if projectile.is_none() {
                progress = 1.;
            }
            impacts.push(json!({"kind":if h.rock{"rock"}else{"scalpel"},"hit_pos_m":h.hit.arr(),"hit_normal":h.n.arr(),
                "tangent":h.u.arr(),"elapsed_seconds":h.age,"animation_seconds":t,"stage":if h.open_defect>0. {"open_wound"} else {stage},"open_defect_01":h.open_defect,"tint_linear":tint.arr(),
                "opacity":h.severity*opacity,"radius_m":h.radius,"length_m":h.length,"visible":h.visible(t),
                "pulse":h.rock && (0. ..0.25).contains(&(t-h.flight))}));
        }
        json!({"ok":true,"active_impacts":self.hits.len(),"subject":self.subject,"impacts":impacts,
            "projectile_active":projectile.is_some(),"projectile_pos_m":projectile,"projectile_progress_01":progress,
            "impacts_visible_count":visible}).to_string()
    }
}

// Uniform records are tightly packed vec4 rows (centre/radius, normal/signed
// length, tangent/days, linear tint/opacity, reveal fraction/padding).
#[repr(C)]
#[derive(Copy, Clone, bytemuck::Pod, bytemuck::Zeroable, Default)]
struct Marks {
    count: [u32; 4],
    rows: [[[f32; 4]; 5]; CAP],
}
type Vertex = [f32; 10];
const MAX_VERTS: usize = CAP * 3 * (100 + 80);

fn row(v: V3, w: f64) -> [f32; 4] {
    [v.x as f32, v.y as f32, v.z as f32, w as f32]
}
fn triangle(out: &mut Vec<Vertex>, a: V3, b: V3, c: V3, col: V3, alpha: f64) {
    let n = (b - a).cross(c - a).norm();
    for p in [a, b, c] {
        out.push([p.x, p.y, p.z, n.x, n.y, n.z, col.x, col.y, col.z, alpha].map(|x| x as f32))
    }
}

impl Impact {
    fn mesh(&self, t: f64, out: &mut Vec<Vertex>) {
        let p = self.point(t);
        let dt = (t - self.flight).max(0.);
        let side = self.n.cross(self.u);
        if !self.rock {
            // Bevelled, two-sided instrument silhouette. Its tip is the point
            // where the progressively exposed seam ends.
            let fade = (1. - dt / 0.09).max(0.);
            // Cant the instrument out of the seam's sight line.
            let axis = (self.n * 0.76 - self.u * 0.34 + side * 0.55).norm();
            let up = axis.cross(self.u).norm();
            let bevel = axis.cross(up);
            let edge = [
                (0., 0.),
                (0.011, -0.005),
                (0.044, -0.006),
                (0.055, -0.004),
                (0.148, -0.006),
                (0.152, 0.005),
                (0.045, 0.006),
                (0.018, 0.004),
            ];
            let rim = |i: usize| p + axis * edge[i].0 + up * edge[i].1;
            for i in 0..edge.len() {
                for face in [-1., 1.] {
                    let c = if i < 2 {
                        v3(0.91, 0.96, 1.)
                    } else if (3..=5).contains(&i) {
                        v3(0.16, 0.215, 0.25)
                    } else {
                        v3(0.48, 0.58, 0.68)
                    };
                    triangle(
                        out,
                        rim(i),
                        rim((i + 1) % edge.len()),
                        p + axis * 0.049 + bevel * (face * 0.003),
                        c,
                        fade,
                    );
                }
            }
            return;
        }
        // Five staggered rings and two poles, 100 flat facets. Rotate the
        // same irregular silhouette each frame so mineral patches tumble too.
        let axis = v3(0.71, 0.34, 0.54).norm();
        let (sn, cs) = (t * 13.7).sin_cos();
        let r = self.radius.clamp(0.024, 0.045);
        let vertex = |j: usize, i: usize| {
            let i = i % 10;
            let raw = if j == 0 {
                -UP
            } else if j == 6 {
                UP
            } else {
                let lat = (j as f64 - 3.) * 0.5;
                let a = (i as f64 + 0.5 * (j % 2) as f64) * std::f64::consts::TAU / 10.;
                let amp = 0.97 + 0.12 * ((j * 51 + i * 103) as f64).sin();
                v3(
                    a.cos() * lat.cos(),
                    lat.sin() * 0.87,
                    a.sin() * lat.cos() * 0.92,
                ) * amp
            };
            p + (raw * cs + axis.cross(raw) * sn + axis * (axis.dot(raw) * (1. - cs))) * r
        };
        let fade = ((0.55 - dt) / 0.18).clamp(0., 1.);
        for j in 0..6 {
            for i in 0..10 {
                let [a, b, c, d] = [
                    vertex(j, i),
                    vertex(j, i + 1),
                    vertex(j + 1, i),
                    vertex(j + 1, i + 1),
                ];
                let mineral =
                    v3(0.34, 0.29, 0.23) * (0.84 + 0.23 * ((i * 31 + j * 97) as f64).sin());
                if j > 0 {
                    triangle(out, a, b, c, mineral, fade)
                }
                if j < 5 {
                    triangle(out, b, d, c, mineral * 1.14, fade)
                }
            }
        }
        if t >= self.flight && dt < 0.25 {
            let f = dt / 0.25;
            let circle = |i: usize, outer: f64| {
                let a = i as f64 * std::f64::consts::TAU / 40.;
                self.hit
                    + self.n * (0.004 + 0.012 * f)
                    + (self.u * a.cos() + side * a.sin())
                        * r
                        * (0.8 + 1.25 * f + outer * (0.155 - 0.11 * f))
            };
            for i in 0..40 {
                let [a, b, c, d] = [
                    circle(i, 0.),
                    circle(i, 1.),
                    circle(i + 1, 0.),
                    circle(i + 1, 1.),
                ];
                let col = v3(1., 0.78, 0.52);
                triangle(out, a, b, c, col, 0.84 * (1. - f));
                triangle(out, b, d, c, col, 0.84 * (1. - f));
            }
        }
    }
}

pub struct Effects {
    pub uniform: wgpu::Buffer,
    pub vertices: wgpu::Buffer,
    pub pipe: wgpu::RenderPipeline,
    scratch: Vec<Vertex>,
    marked: bool,
}
impl Effects {
    pub fn new(
        g: &crate::gpu::Gpu,
        shader: &wgpu::ShaderModule,
        layout: &wgpu::PipelineLayout,
    ) -> Self {
        let device = &g.device;
        let buffer = |label, size, usage| {
            device.create_buffer(&wgpu::BufferDescriptor {
                label: Some(label),
                size,
                usage: usage | wgpu::BufferUsages::COPY_DST,
                mapped_at_creation: false,
            })
        };
        let pipe = device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
            label: Some("impact geometry"),
            layout: Some(layout),
            vertex: wgpu::VertexState {
                module: shader,
                entry_point: Some("vs_effect"),
                compilation_options: Default::default(),
                buffers: &[Some(wgpu::VertexBufferLayout {
                    array_stride: std::mem::size_of::<Vertex>() as u64,
                    step_mode: wgpu::VertexStepMode::Vertex,
                    attributes: &wgpu::vertex_attr_array![0=>Float32x3,1=>Float32x3,2=>Float32x4],
                })],
            },
            primitive: Default::default(),
            depth_stencil: Some(wgpu::DepthStencilState {
                format: crate::gpu::DEPTH_FORMAT,
                depth_write_enabled: Some(true),
                depth_compare: Some(wgpu::CompareFunction::Greater),
                stencil: Default::default(),
                bias: Default::default(),
            }),
            multisample: wgpu::MultisampleState {
                count: g.samples,
                ..Default::default()
            },
            fragment: Some(wgpu::FragmentState {
                module: shader,
                entry_point: Some("fs_effect"),
                compilation_options: Default::default(),
                targets: &[Some(wgpu::ColorTargetState {
                    format: g.config.format,
                    blend: Some(wgpu::BlendState::ALPHA_BLENDING),
                    write_mask: wgpu::ColorWrites::ALL,
                })],
            }),
            multiview_mask: None,
            cache: None,
        });
        Self {
            pipe,
            uniform: buffer(
                "skin marks",
                std::mem::size_of::<Marks>() as u64,
                wgpu::BufferUsages::UNIFORM,
            ),
            vertices: buffer(
                "impact mesh",
                (MAX_VERTS * std::mem::size_of::<Vertex>()) as u64,
                wgpu::BufferUsages::VERTEX,
            ),
            scratch: vec![],
            marked: false,
        }
    }
    pub fn prepare(&mut self, queue: &wgpu::Queue) -> u32 {
        SCENE.with_borrow(|scene| {
            if scene.hits.is_empty() && !self.marked {
                return 0;
            }
            let now = crate::now_ms() / 1000.;
            self.scratch.clear();
            let mut marks = Marks::default();
            for h in &scene.hits {
                let t = h.time(Some(now));
                if h.active(t) {
                    h.mesh(t, &mut self.scratch)
                }
                if !h.visible(t) {
                    continue;
                }
                let (_, tint, a) = h.colour();
                marks.rows[marks.count[0] as usize] = [
                    row(h.hit, h.radius),
                    row(h.n, if h.rock { -h.length } else { h.length }),
                    row(h.u, h.age / DAY),
                    row(tint, h.severity * a),
                    [h.progress(t) as f32, h.open_defect as f32, 0., 0.],
                ];
                marks.count[0] += 1;
            }
            if marks.count[0] > 0 || self.marked {
                queue.write_buffer(&self.uniform, 0, bytemuck::bytes_of(&marks));
            }
            self.marked = marks.count[0] > 0;
            if !self.scratch.is_empty() {
                debug_assert!(self.scratch.len() <= MAX_VERTS);
                queue.write_buffer(&self.vertices, 0, bytemuck::cast_slice(&self.scratch));
            }
            self.scratch.len() as u32
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn geometry_budget_and_endpoints() {
        for kind in ["rock", "scalpel"] {
            let h = Impact::parse(
                &json!({"kind":kind,"site_id":"skin"}).to_string(),
                "male_ref",
                0.,
            )
            .unwrap();
            for t in [0., h.flight / 2., h.flight, h.flight + 0.05] {
                let mut mesh = vec![];
                h.mesh(t, &mut mesh);
                assert!(!mesh.is_empty() && mesh.len() <= MAX_VERTS / CAP);
                assert!(mesh.iter().flatten().all(|x| x.is_finite()));
                if h.rock && t < h.flight {
                    assert_eq!(mesh.len(), 300);
                }
            }
            if h.rock {
                assert_eq!(h.point(h.flight), h.hit);
                assert!((h.point(h.flight + 0.1) - h.hit).dot(h.n) > 0.);
            } else {
                assert!((h.point(h.flight) - h.point(0.) - h.u * h.length).len() < 1e-9);
            }
        }
    }
}
