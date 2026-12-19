//! Optional rendering channel. Named paths come from a fingerprinted companion
//! index, not proximity to the camera. Separate directed components have
//! separate arrivals and departures. Never jump a marker across missing beds.
use super::Flow;
use serde_json::{json, Value};
use std::collections::HashSet;

#[derive(Default, Clone, PartialEq)]
pub struct Plan {
    routes: Vec<Route>,
    stop: Vec<String>,
}
#[derive(Clone, PartialEq)]
struct Route {
    id: String,
    kind: u8,
    keys: Vec<String>,
    from: String,
    to: String,
    flux: f32,
    speed: f32,
}
fn token(v: &Value) -> Result<String, String> {
    let s = v.as_str().ok_or("expected identifier")?;
    if s.is_empty()
        || s.len() > 80
        || !s
            .bytes()
            .all(|c| c.is_ascii_alphanumeric() || b"_-".contains(&c))
    {
        return Err("invalid identifier".into());
    }
    Ok(s.to_ascii_lowercase().replace('-', "_"))
}
fn keys(v: &Value) -> Result<Vec<String>, String> {
    let a = v.as_array().ok_or("expected keyword list")?;
    if a.len() > 16 {
        return Err("too many keywords".into());
    }
    a.iter().map(token).collect()
}
impl Plan {
    pub fn parse(raw: &str) -> Result<Self, String> {
        if raw.len() > 32768 {
            return Err("vascular spec too large".into());
        }
        let v: Value = serde_json::from_str(raw).map_err(|e| e.to_string())?;
        let list = v
            .as_array()
            .or_else(|| v["routes"].as_array())
            .ok_or("expected routes")?;
        if list.len() > 16 {
            return Err("too many routes".into());
        }
        let mut plan = Self::default();
        let mut ids = HashSet::new();
        for r in list {
            let id = token(&r["route_id"])?;
            if !ids.insert(id.clone()) {
                return Err("duplicate route".into());
            }
            let kind = match r["cell_type"].as_str() {
                Some("ctc" | "cancer_ctc") => 0,
                Some("neutrophil") => 1,
                Some("monocyte") => 2,
                _ => return Err("invalid cell type".into()),
            };
            let flux = r["flux_intensity"].as_f64().ok_or("expected flux")?;
            let speed = r["speed_scale"].as_f64().ok_or("expected speed")?;
            if !(0.0..=1.).contains(&flux) || !(0.5..=2.).contains(&speed) {
                return Err("flux or speed out of range".into());
            }
            if flux > 0. {
                plan.routes.push(Route {
                    id,
                    kind,
                    keys: keys(r.get("edge_keywords").unwrap_or(&r["vessel_waypoints"]))?,
                    from: token(&r["source_organ"])?,
                    to: token(&r["target_organ"])?,
                    flux: flux as f32,
                    speed: speed as f32,
                });
            }
        }
        if let Some(v) = v.get("occluded_keywords") {
            plan.stop = keys(v)?;
        }
        Ok(plan)
    }
    pub fn empty(&self) -> bool {
        self.routes.is_empty() && self.stop.is_empty()
    }
    pub fn has_routes(&self) -> bool {
        !self.routes.is_empty()
    }
    pub fn incoming(&self, organ: &str, neut: bool) -> f32 {
        self.routes
            .iter()
            .filter(|r| {
                r.kind == u8::from(neut) && (r.to == organ || (organ == "lungs" && r.to == "lung"))
            })
            .map(|r| r.flux)
            .fold(0., f32::max)
    }
    pub fn idle(&self) -> Value {
        json!({"routes":self.routes.len(),"particles":0,"drawn":0,"occluded_edges":0,"draw_calls":0,"pending":!self.empty()})
    }
}

fn u(data: &[u8], i: usize) -> usize {
    u32::from_le_bytes(data[i..i + 4].try_into().unwrap()) as usize
}
fn f(data: &[u8], i: usize) -> f32 {
    f32::from_bits(u(data, i) as u32)
}
struct Pack<'a> {
    data: &'a [u8],
    n: usize,
    ns: usize,
    points: usize,
}
impl<'a> Pack<'a> {
    fn new(data: &'a [u8]) -> Self {
        let (n, ns) = (u(data, 12), u(data, 20));
        Self {
            data,
            n,
            ns,
            points: 32 + 64 * n + n * (ns + 1) * 4,
        }
    }
    fn labels(&self) -> Vec<&'static str> {
        let hash = self.data[32..32 + 64 * self.n]
            .iter()
            .chain(&self.data[self.points..self.points + 20 * u(self.data, 16)])
            .fold(2166136261u32, |h, x| {
                (h ^ (*x as u32)).wrapping_mul(16777619)
            });
        let mut labels = vec![""; self.n];
        let prefix = format!("{} {} ", hash, self.n);
        for section in include_str!("flow_cells_index.txt").split("@ ") {
            if !section.starts_with(&prefix) {
                continue;
            }
            let mut i = 0;
            let mut label = "";
            for row in section.lines().skip(1) {
                let (a, b) = row.split_once(' ').unwrap();
                let j = a.parse::<usize>().unwrap();
                labels[i..j].fill(label);
                i = j;
                label = b;
            }
            labels[i..].fill(label);
            break;
        }
        labels
    }
    fn point(&self, i: usize) -> [f32; 3] {
        std::array::from_fn(|k| f(self.data, self.points + i * 20 + k * 4))
    }
    fn arc(&self, i: usize) -> f32 {
        f(self.data, self.points + i * 20 + 16)
    }
    fn disp(&self, i: usize, phase: f32) -> f32 {
        let z = phase * self.ns as f32;
        let k = (z as usize).min(self.ns - 1);
        let j = 32 + 64 * self.n + (i * (self.ns + 1) + k) * 4;
        let a = f(self.data, j);
        a + (f(self.data, j + 4) - a) * (z - k as f32)
    }
    fn edges(&self) -> Vec<Edge> {
        self.labels()
            .into_iter()
            .enumerate()
            .filter_map(|(i, label)| {
                let r = 32 + i * 64;
                let first = u(self.data, r);
                let count = u(self.data, r + 4);
                let dn = self.disp(i, 1.);
                if count < 2 || u(self.data, r + 12) & 3 != 3 || !dn.is_finite() || dn.abs() < 1e-7
                {
                    return None;
                }
                let last = first + count - 1;
                let len = self.arc(last);
                if !len.is_finite() || len < 1e-5 {
                    return None;
                }
                let (a, b) = if dn > 0. {
                    (first, last)
                } else {
                    (last, first)
                };
                Some(Edge {
                    i,
                    first,
                    last,
                    label,
                    len,
                    kind: u(self.data, r + 8),
                    dn,
                    entry: self.point(a),
                    end: self.point(b),
                    mid: self.point((a + b) / 2),
                })
            })
            .collect()
    }
    fn marker(&self, e: &Edge, s: f32, kind: u8, alpha: f32) -> [f32; 4] {
        let s = if e.dn < 0. { e.len - s } else { s };
        let (mut lo, mut hi) = (e.first, e.last);
        while hi > lo + 1 {
            let m = (lo + hi) / 2;
            if self.arc(m) > s {
                hi = m
            } else {
                lo = m
            }
        }
        let t = ((s - self.arc(lo)) / (self.arc(hi) - self.arc(lo)).max(1e-10)).clamp(0., 1.);
        [lo as f32, t, kind as f32, alpha]
    }
}
#[derive(Clone)]
struct Edge {
    i: usize,
    first: usize,
    last: usize,
    label: &'static str,
    len: f32,
    kind: usize,
    dn: f32,
    entry: [f32; 3],
    end: [f32; 3],
    mid: [f32; 3],
}
fn distance(a: [f32; 3], b: [f32; 3]) -> f32 {
    (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f32>().sqrt()
}
fn matches(e: &Edge, k: &str) -> bool {
    let n = e.label;
    // The limb beds also contain "circumflex" branches.
    // For a coronary keyword, use the named cardiac artery only.
    if k == "circumflex" {
        return n.ends_with(":circumflex_artery_l")
            || n.contains("circumflex_branch_of_left_coronary");
    }
    n.contains(k)
        || match k {
            "anterior_interventricular" | "lad" => n.contains("anterior_descending_artery_l"),
            "aorta" => n.contains("aortic_arch"),
            "pelvic" => n.contains("iliac_vein"),
            "pulmonary" => e.kind == 2 || e.kind == 3,
            "portal" => e.kind == 4,
            _ => false,
        }
}
impl Route {
    fn allowed(&self, e: &Edge) -> bool {
        let n = e.label;
        match (self.from.as_str(), self.to.as_str()) {
            ("colon" | "gut", "liver") => e.kind == 4 || n.contains("mesenteric_vein"),
            ("lung" | "lungs", "brain") => {
                e.kind == 3
                    || (e.kind == 0
                        && (n.contains("ascending_aorta")
                            || n.contains("aortic_arch")
                            || n.contains("carotid") && !n.contains("external_")
                            || n.contains("cerebral")))
            }
            ("prostate", "bone" | "bone_marrow") => {
                n.contains("iliac_vein") || n.contains("vertebral_vein")
            }
            (_, "heart") => {
                e.kind == 0
                    && (n.contains("coronary") || matches(e, "lad") || matches(e, "circumflex"))
            }
            (_, "lungs" | "lung") if self.kind != 0 => e.kind == 2,
            _ => true,
        }
    }
    fn select(&self, all: &[Edge]) -> (Vec<Edge>, bool) {
        let mut chosen = Vec::new();
        // Keep representation of each named bed before filling the edge budget.
        let mut seen = HashSet::new();
        for key in &self.keys {
            let mut hits: Vec<_> = all
                .iter()
                .filter(|e| self.allowed(e) && matches(e, key) && e.len > 0.004)
                .collect();
            hits.sort_by(|a, b| b.len.total_cmp(&a.len));
            for e in hits.into_iter().take(5) {
                if seen.insert(e.i) {
                    chosen.push(e.clone());
                }
            }
        }
        let fallback = chosen.is_empty();
        if fallback {
            let words: &[&str] = match self.to.as_str() {
                "brain" => &["internal_carotid", "common_carotid", "cerebral"],
                "liver" => &["portal", "hepatic_artery"],
                "heart" => &["coronary", "lad"],
                "lung" | "lungs" => &["pulmonary"],
                "bone" | "bone_marrow" => &["iliac", "femoral"],
                "kidney" => &["renal_artery"],
                "colon" => &["mesenteric_artery"],
                _ => &[],
            };
            // Prefer named regional vessels. For a re-packed atlas lacking
            // the index, allow only known arterial/portal regions in body space.
            chosen = all
                .iter()
                .filter(|e| {
                    if e.len < 0.006 {
                        return false;
                    }
                    if !e.label.is_empty() {
                        return self.allowed(e) && words.iter().any(|w| matches(e, w));
                    }
                    let [x, y, _] = e.mid;
                    match self.to.as_str() {
                        "liver" => e.kind == 4,
                        "lung" | "lungs" => e.kind == 2,
                        "heart" => {
                            e.kind == 0
                                && x.abs() < 0.09
                                && (1.19..1.45).contains(&y)
                                && e.len < 0.09
                        }
                        "brain" => e.kind == 0 && x.abs() < 0.10 && y > 1.47,
                        "bone" | "bone_marrow" => {
                            e.kind == 1 && x.abs() < 0.14 && (0.77..1.03).contains(&y)
                        }
                        _ => false,
                    }
                })
                .cloned()
                .collect();
            chosen.sort_by(|a, b| b.len.total_cmp(&a.len));
            chosen.truncate(5);
        }
        chosen.truncate(24);
        (chosen, fallback)
    }
}

struct Agent {
    origin: usize,
    kind: u8,
    edge: usize,
    s: f32,
    speed: f32,
}
struct Bed {
    edge: Edge,
    next: Option<usize>,
    delta: f32,
}
pub(super) struct Channel {
    agents: Vec<Agent>,
    beds: Vec<Bed>,
    blocked: Vec<Edge>,
    shifts: Vec<f32>,
    ph: Vec<f32>,
    summary: Value,
    verts: Vec<[f32; 4]>,
    markers_dirty: bool,
    opacity: f32,
    buffer: wgpu::Buffer,
    pipes: [wgpu::RenderPipeline; 2],
    joins: u64,
    arrivals: u64,
}
fn assemble(data: &[u8], plan: &Plan) -> (Vec<Agent>, Vec<Bed>, Vec<Edge>, Value) {
    let pack = Pack::new(data);
    let all = pack.edges();
    let mut agents = Vec::new();
    let mut beds = Vec::new();
    let mut routes = Vec::new();
    for route in &plan.routes {
        let (selected, fallback) = route.select(&all);
        let base = beds.len();
        let start = agents.len();
        // Carry fractional occupancy across edges. Rounding each edge up
        // would saturate short branches even at arbitrarily small flux.
        let mut expected = 0.0_f32;
        for (j, e) in selected.iter().enumerate() {
            let next = selected
                .iter()
                .position(|other| other.i != e.i && distance(e.end, other.entry) <= 0.00005)
                .map(|k| base + k);
            beds.push(Bed {
                edge: e.clone(),
                next,
                delta: 0.,
            });
            let before = expected.round() as usize;
            expected += route.flux * (e.len / 0.034).clamp(1., 6.);
            let n = expected.round() as usize - before;
            for i in 0..n {
                agents.push(Agent {
                    origin: base + j,
                    kind: route.kind,
                    edge: base + j,
                    s: e.len * ((i as f32 + 0.5) / n as f32),
                    speed: route.speed,
                })
            }
        }
        routes.push(
            json!({"route_id":route.id,"particles":agents.len()-start,"fallback":fallback,
            "source":route.from,"target":route.to,
            "edges":selected.iter().map(|e|json!([e.i,e.label])).collect::<Vec<_>>(),
            "directed_joins":beds[base..].iter().filter(|b|b.next.is_some()).count()}),
        );
    }
    let blocked: Vec<_> = all
        .iter()
        .filter(|e| e.kind == 0 && plan.stop.iter().any(|k| matches(e, k)))
        .cloned()
        .collect();
    let summary = json!({"routes":routes.len(),"mapping":routes,"occluded_edges":blocked.len(),"particles":agents.len(),
        "occluded_ids":blocked.iter().map(|e|e.i).collect::<Vec<_>>(),"pending":false,
        "scope":"Directed segment samples. Missing beds are separate inflows. Exaggerated marker sizes. Each magenta cluster denotes one illustrative agent, not a measured cell count."});
    (agents, beds, blocked, summary)
}

impl Channel {
    pub(super) fn new(flow: &Flow, plan: &Plan) -> Option<Self> {
        if plan.empty() {
            return None;
        }
        let set = flow.set.as_ref()?;
        let (agents, beds, blocked, summary) = assemble(&set.raw, plan);
        let n = agents.len() + blocked.len();
        let pack = Pack::new(&set.raw);
        let mut shifts = vec![0.; pack.n];
        for e in &blocked {
            shifts[e.i] = 0.95 * flow.ph[e.i * 2 + 1] * pack.disp(e.i, flow.phase as f32)
                / f(&set.raw, 32 + e.i * 64 + 32).max(1e-6);
        }
        let buffer = flow.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("vascular-markers"),
            size: 16 * n.max(1) as u64,
            usage: wgpu::BufferUsages::VERTEX | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        // Scenario changes reuse the two existing pipelines until clear.
        let pipes = if let Some(current) = &flow.cells {
            current.pipes.clone()
        } else {
            let shader = flow
                .device
                .create_shader_module(wgpu::ShaderModuleDescriptor {
                    label: Some("vascular-cells"),
                    source: wgpu::ShaderSource::Wgsl(
                        concat!(
                            include_str!("common.wgsl"),
                            include_str!("flow.wgsl"),
                            include_str!("vascular_cells.wgsl")
                        )
                        .into(),
                    ),
                });
            let layout = flow
                .device
                .create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
                    label: Some("cell-pl"),
                    bind_group_layouts: &[Some(&flow.frame_bgl), Some(&flow.bgl)],
                    immediate_size: 0,
                });
            let mk = |cmp| {
                flow.device
                    .create_render_pipeline(&wgpu::RenderPipelineDescriptor {
                        label: Some("vascular-cells"),
                        layout: Some(&layout),
                        vertex: wgpu::VertexState {
                            module: &shader,
                            entry_point: Some("cell_vs"),
                            compilation_options: Default::default(),
                            buffers: &[Some(wgpu::VertexBufferLayout {
                                array_stride: 16,
                                step_mode: wgpu::VertexStepMode::Instance,
                                attributes: &wgpu::vertex_attr_array![0=>Float32x4],
                            })],
                        },
                        primitive: wgpu::PrimitiveState {
                            topology: wgpu::PrimitiveTopology::TriangleStrip,
                            ..Default::default()
                        },
                        depth_stencil: Some(wgpu::DepthStencilState {
                            format: crate::gpu::DEPTH_FORMAT,
                            depth_write_enabled: Some(false),
                            depth_compare: Some(cmp),
                            stencil: Default::default(),
                            bias: Default::default(),
                        }),
                        multisample: wgpu::MultisampleState {
                            count: flow.samples,
                            mask: !0,
                            alpha_to_coverage_enabled: false,
                        },
                        fragment: Some(wgpu::FragmentState {
                            module: &shader,
                            entry_point: Some("cell_fs"),
                            compilation_options: Default::default(),
                            targets: &[Some(wgpu::ColorTargetState {
                                format: flow.format,
                                blend: Some(wgpu::BlendState::PREMULTIPLIED_ALPHA_BLENDING),
                                write_mask: wgpu::ColorWrites::ALL,
                            })],
                        }),
                        multiview_mask: None,
                        cache: None,
                    })
            };
            [
                mk(wgpu::CompareFunction::Always),
                mk(wgpu::CompareFunction::Greater),
            ]
        };
        let mut channel = Self {
            agents,
            beds,
            blocked,
            shifts,
            summary,
            buffer,
            pipes,
            verts: Vec::with_capacity(n),
            markers_dirty: true,
            opacity: 1.,
            ph: flow.ph.clone(),
            joins: 0,
            arrivals: 0,
        };
        // A changed load does not teleport surviving markers to their
        // initial phase. Only inherit within an unchanged directed route.
        if let Some(old) = &flow.cells {
            let same = plan.routes.len() == flow.plan.routes.len()
                && plan.routes.iter().zip(&flow.plan.routes).all(|(a, b)| {
                    a.id == b.id
                        && a.kind == b.kind
                        && a.keys == b.keys
                        && a.from == b.from
                        && a.to == b.to
                });
            if same
                && old.beds.len() == channel.beds.len()
                && old
                    .beds
                    .iter()
                    .zip(&channel.beds)
                    .all(|(a, b)| a.edge.i == b.edge.i)
            {
                let mut previous = std::collections::HashMap::new();
                for a in old.agents.iter().rev() {
                    previous.entry(a.origin).or_insert_with(Vec::new).push(a);
                }
                for a in &mut channel.agents {
                    if let Some(b) = previous.get_mut(&a.origin).and_then(Vec::pop) {
                        a.edge = b.edge;
                        a.s = b.s.min(channel.beds[a.edge].edge.len);
                    }
                }
                channel.joins = old.joins;
                channel.arrivals = old.arrivals;
            }
        }
        channel.apply_occlusion();
        Some(channel)
    }
    fn apply_occlusion(&mut self) {
        for e in &self.blocked {
            self.ph[2 * e.i] += self.shifts[e.i];
            self.ph[2 * e.i + 1] *= 0.05;
        }
    }
    pub(super) fn advance(&mut self, data: &[u8], old: f32, new: f32, beats: u64, ph: &[f32]) {
        let pack = Pack::new(data);
        // Only the banked phase and occlusion multipliers live in this
        // table. The within-beat displacement still updates every tick.
        if beats > 0 {
            for e in &self.blocked {
                let j = e.i * 2;
                let spacing = f(data, 32 + 64 * e.i + 32).max(1e-6);
                let scaled = self.ph[j]
                    + e.dn / spacing * self.ph[j + 1]
                    + (beats - 1) as f32 * 0.05 * ph[j + 1] * e.dn / spacing;
                self.shifts[e.i] = (scaled - ph[j]).fract();
            }
            self.ph.copy_from_slice(ph);
            self.apply_occlusion();
        }
        if (beats == 0 && old == new) || self.agents.is_empty() {
            return;
        }
        self.markers_dirty = true;
        for b in &mut self.beds {
            let e = &b.edge;
            let ds = pack.disp(e.i, new) - pack.disp(e.i, old) + beats as f32 * e.dn;
            b.delta = ds * e.dn.signum() * self.ph[2 * e.i + 1];
        }
        for a in &mut self.agents {
            let mut dt = 1.;
            for _ in 0..32 {
                let b = &self.beds[a.edge];
                let speed = b.delta * a.speed;
                if speed <= 0.0 || a.s + dt * speed < b.edge.len {
                    a.s = (a.s + dt * speed).max(0.);
                    break;
                }
                dt -= (b.edge.len - a.s) / speed;
                if let Some(idx) = b.next {
                    a.edge = idx;
                    self.joins += 1
                } else {
                    a.edge = a.origin;
                    self.arrivals += 1
                }
                a.s = 0.;
            }
        }
    }
    pub(super) fn populated(&self) -> bool {
        !self.agents.is_empty() || !self.blocked.is_empty()
    }
    pub(super) fn upload(&mut self, data: &[u8], queue: &wgpu::Queue, opacity: f32) -> &[f32] {
        if self.opacity != opacity {
            self.markers_dirty = true;
            self.opacity = opacity;
        }
        if !self.markers_dirty {
            return &self.ph;
        }
        self.markers_dirty = false;
        let pack = Pack::new(data);
        self.verts.clear();
        for a in &self.agents {
            let b = &self.beds[a.edge];
            let q = a.s / b.edge.len;
            let fade = (q.min(1. - q) * 10.).clamp(0., 1.);
            self.verts
                .push(pack.marker(&b.edge, a.s, a.kind, fade * opacity));
        }
        for e in &self.blocked {
            self.verts.push(pack.marker(e, e.len * 0.06, 3, opacity));
        }
        if !self.verts.is_empty() {
            queue.write_buffer(&self.buffer, 0, bytemuck::cast_slice(&self.verts));
        }
        &self.ph
    }
    pub(super) fn draw(&self, pass: &mut wgpu::RenderPass<'_>, xray: bool) -> u32 {
        if self.verts.is_empty() {
            return 0;
        }
        pass.set_pipeline(&self.pipes[usize::from(!xray)]);
        pass.set_vertex_buffer(0, self.buffer.slice(..));
        pass.draw(0..4, 0..self.verts.len() as u32);
        1
    }
    pub(super) fn state(&self, shown: bool) -> Value {
        let mut v = self.summary.clone();
        let drawn = if shown { self.verts.len() } else { 0 };
        v["drawn"] = json!(drawn);
        v["draw_calls"] = json!(usize::from(drawn > 0));
        v["transfers"] = json!(self.joins);
        v["departures"] = json!(self.arrivals);
        v["streak_factor"] = json!(if self.blocked.is_empty() { 1. } else { 0.05 });
        v["samples"] = json!(self.verts.iter().take(24).collect::<Vec<_>>());
        v
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn pack_mapping() {
        let Some(root) = std::env::var_os("KC_BODY_PACKAGES") else {
            return;
        };
        for subject in ["female_ref", "male_ref"] {
            for base in ["flow_l1", "flow_l1_limbs"] {
                let p = std::path::PathBuf::from(&root)
                    .join(subject)
                    .join("circulation")
                    .join(base);
                let data = std::fs::read(p.with_extension("bin")).unwrap();
                let m: Value =
                    serde_json::from_slice(&std::fs::read(p.with_extension("json")).unwrap())
                        .unwrap();
                let pack = Pack::new(&data);
                for (i, name) in pack.labels().iter().enumerate() {
                    assert!(
                        !name.is_empty() && m["edge_ids"][i].as_str().unwrap().starts_with(name)
                    );
                }
                for (from, to, kind, keys) in [
                    ("colon", "liver", "ctc", "portal mesenteric hepatic"),
                    ("lung", "brain", "ctc", "pulmonary ascending_aorta carotid"),
                    ("prostate", "bone", "ctc", "pelvic vertebral"),
                    ("systemic", "lungs", "monocyte", "pulmonary"),
                    (
                        "systemic",
                        "heart",
                        "neutrophil",
                        "anterior_interventricular coronary circumflex",
                    ),
                    ("colon", "liver", "ctc", "absent"),
                ] {
                    let raw = json!({"routes":[{"route_id":"test","cell_type":kind,"edge_keywords":keys.split_whitespace().collect::<Vec<_>>(),
             "source_organ":from,"target_organ":to,"flux_intensity":1,"speed_scale":1}],"occluded_keywords":["coronary","lad"]});
                    let (agents, beds, blocked, info) =
                        assemble(&data, &Plan::parse(&raw.to_string()).unwrap());
                    assert!(!agents.is_empty() && !blocked.is_empty());
                    assert_eq!(info["particles"], agents.len());
                    assert_eq!(info["mapping"][0]["fallback"], keys == "absent");
                    for b in &beds {
                        let e = &b.edge;
                        if to == "heart" {
                            assert!(!e.label.starts_with("limb:") && e.kind == 0);
                        }
                        for s in [0., e.len * 0.31, e.len] {
                            let v = pack.marker(e, s, 0, 1.);
                            let i = v[0] as usize;
                            let distance = pack.arc(i) + (pack.arc(i + 1) - pack.arc(i)) * v[1];
                            assert!(
                                (distance - if e.dn < 0. { e.len - s } else { s }).abs() < 1e-6
                            );
                        }
                        if let Some(j) = b.next {
                            assert!(distance(e.end, beds[j].edge.entry) <= 0.00005)
                        }
                    }
                }
            }
        }
    }
}
