//! Solver-driven GI cutaway in atlas coordinates. No live anatomy, picking or
//! tissue field is changed. This is an illustrative transport layer: speed is
//! the local wave speed, mass determines occupancy, not a fluid simulation.
use crate::body::Subject;
use body_core::math::{v3, V3};
use serde_json::{json, Value};
use wgpu::util::DeviceExt;
const IDS: [&str; 7] = [
    "oesophagus",
    "stomach",
    "duodenum",
    "jejunum",
    "ileum",
    "proximal_colon",
    "distal_colon",
];
const MAX_BEADS: usize = 2048;

#[derive(Default, Clone)]
pub struct Sample {
    // mass, mm/s, contractility, wavelength (mm)
    waves: [[f32; 4]; 7],
    minutes: f64,
    solid: f32,
    liquid: f32,
    size: f32,
    ph: f32,
    pill: bool,
    paused: bool,
    subject: Option<String>,
}
fn number(v: &Value, hi: f64) -> Result<f32, &'static str> {
    v.as_f64()
        .filter(|x| (0.0..=hi).contains(x))
        .map(|x| x as f32)
        .ok_or("GI number missing or out of range")
}
impl Sample {
    pub fn parse(input: &str) -> Result<Option<Self>, &'static str> {
        if input.trim().is_empty() {
            return Ok(None);
        }
        let root: Value = serde_json::from_str(input).map_err(|_| "Invalid GI JSON")?;
        if root.is_null()
            || root.as_object().is_some_and(|m| m.is_empty())
            || root["active"] == false
        {
            return Ok(None);
        }
        let g = root["stepJson"]
            .get("gi_transit")
            .or(root.get("gi_transit"))
            .or(root.get("gi_3d_payload"))
            .unwrap_or(&root);
        if g["active"] == false {
            return Ok(None);
        }
        if g["active"] != true {
            return Err("Expected active GI solver frame");
        }
        let mut s = Self::default();
        s.subject = root
            .get("subject")
            .map(|x| {
                x.as_str()
                    .filter(|n| matches!(*n, "female_ref" | "male_ref"))
                    .map(String::from)
                    .ok_or("Unknown GI subject")
            })
            .transpose()?;
        let flag = |name: &str| {
            g.get(name)
                .or(root.get(name))
                .map_or(Ok(false), |x| x.as_bool().ok_or("Invalid GI flag"))
        };
        s.pill = flag("oral_pill_attached")?;
        s.paused = flag("paused")? || root["playing"] == false;
        let raw = g.get("stomach_breakdown");
        let b = raw.unwrap_or(&g["stomach_visual"]);
        s.minutes = g["elapsed_minutes"]
            .as_f64()
            .filter(|m| (0.0..=4320.).contains(m))
            .ok_or("Invalid GI clock")?;
        s.solid = number(&b["solid_bolus_fraction"], 1.)?;
        s.liquid = number(&b["liquid_chyme_fraction"], 1.)?;
        s.size = number(&b["particle_size_mm"], 8.)?;
        s.ph = number(
            &b[if raw.is_some() {
                "gastric_acid_ph"
            } else {
                "acid_ph"
            }],
            14.,
        )?;
        let hz = number(&b["antral_contraction_hz"], 1.)?;
        let rows = g["segments"]
            .as_array()
            .filter(|a| a.len() == 7)
            .ok_or("Expected seven GI segments")?;
        let mut seen = [false; 7];
        for a in rows {
            let i = IDS
                .iter()
                .position(|id| a["id"] == *id)
                .ok_or("Unknown GI segment")?;
            if seen[i] {
                return Err("Duplicate GI segment");
            }
            seen[i] = true;
            let speed = 10. * number(&a["wave_speed_cm_s"], 10.)?;
            let wavelength = if i == 1 && hz > 0. {
                (speed / hz).max(1.)
            } else {
                [270., 90., 70., 80., 75., 110., 110.][i]
            };
            s.waves[i] = [
                number(
                    &a[if raw.is_some() {
                        "mass_fraction"
                    } else {
                        "fill_01"
                    }],
                    1.,
                )?,
                speed,
                number(&a["wave_amplitude_01"], 1.)?,
                wavelength,
            ];
        }
        let sum = s.waves.iter().map(|w| w[0]).sum::<f32>();
        let out = g
            .get("excreted_fraction")
            .map(|x| number(x, 1.))
            .transpose()?;
        if (s.solid + s.liquid - s.waves[1][0]).abs() > 0.00021
            || sum > 1.0005
            || out.is_some_and(|e| (sum + e - 1.).abs() > 0.00051)
        {
            return Err("Inconsistent GI mass fractions");
        }
        Ok(Some(s))
    }
    pub fn state(&self) -> Value {
        json!({"active":true,"status":"pending","draw_calls":0,"particles":0,
            "elapsed_minutes":self.minutes,"paused":self.paused,"oral_pill_attached":self.pill,
            "solid_bolus_fraction":self.solid,"liquid_chyme_fraction":self.liquid,"particle_size_mm":self.size,
            "gastric_acid_ph":self.ph,"mass_fractions":self.waves.map(|x|x[0])})
    }
}
pub fn off() -> Value {
    json!({"active":false,"status":"off","particles":0,"draw_calls":0})
}

// Embedded, low-detail route cache, b6f41fa reference packages. Little-endian
// u32 counts, signed i16 in 0.1 mm, u16 surface indices. Package paths + bounds
// guard against wrong subjects and moved organs. Bowel rings are centroids
// of harmonic cross sections on the inner open LOD0 tubes, not bounding-box
// splines. Blind ends use geodesic distance. Short gaps at cardia, pylorus
// and ileocaecal valve are inferred cuffs, not measured lumen connections.
// Stomach: -2.2 mm isosurface of the largest filled SDF component, weighted
// medial path and fixed interior seeds with >=10 mm wall clearance.
struct Reader(&'static [u8]);
impl Reader {
    fn take(&mut self, n: usize) -> &'static [u8] {
        let (a, b) = self.0.split_at(n);
        self.0 = b;
        a
    }
    fn count(&mut self) -> usize {
        u32::from_le_bytes(self.take(4).try_into().unwrap()) as usize
    }
    fn mm(&mut self) -> f64 {
        i16::from_le_bytes(self.take(2).try_into().unwrap()) as f64 * 0.1
    }
    fn point(&mut self) -> V3 {
        v3(self.mm(), self.mm(), self.mm())
    }
    fn anchors(&mut self) -> Vec<(&'static str, V3, V3)> {
        let mut ids = Vec::new();
        while self.0[0] != 0 {
            let n = self.0.iter().position(|&b| b == 0).unwrap();
            ids.push(std::str::from_utf8(self.take(n)).unwrap());
            self.take(1);
        }
        self.take(1);
        ids.into_iter()
            .map(|id| (id, self.point(), self.point()))
            .collect()
    }
    fn points(&mut self) -> Vec<(V3, f64)> {
        (0..self.count())
            .map(|_| (self.point(), self.mm()))
            .collect()
    }
}
#[derive(Clone, Copy)]
struct Ring {
    p: V3,
    r: f64,
    s: f64,
    t: V3,
    u: V3,
}
struct Path(Vec<Ring>);
impl Path {
    fn new(points: Vec<(V3, f64)>) -> Self {
        let mut u = v3(1., 0., 0.);
        let mut s = 0.;
        Self(
            points
                .iter()
                .enumerate()
                .map(|(i, &(p, r))| {
                    let prev = points[i.saturating_sub(1)].0;
                    s += (p - prev).len();
                    let t = (points[(i + 1).min(points.len() - 1)].0 - prev).norm();
                    if u.dot(t).abs() > 0.9999 {
                        u = v3(0., 1., 0.);
                    }
                    u = t.cross(u).cross(t).norm();
                    Ring { p, r, s, t, u }
                })
                .collect(),
        )
    }
    fn length(&self) -> f64 {
        self.0.last().unwrap().s
    }
    fn at(&self, s: f64) -> Ring {
        let i = self
            .0
            .partition_point(|r| r.s < s)
            .clamp(1, self.0.len() - 1);
        let (a, b) = (self.0[i - 1], self.0[i]);
        let w = ((s - a.s) / (b.s - a.s)).clamp(0., 1.);
        Ring {
            p: a.p.lerp(b.p, w),
            r: a.r + (b.r - a.r) * w,
            s,
            t: a.t.lerp(b.t, w).norm(),
            u: a.u.lerp(b.u, w).norm(),
        }
    }
}
type Vertex = [[f32; 4]; 2];
fn vec4(p: V3, w: f32) -> [f32; 4] {
    [p.x as f32, p.y as f32, p.z as f32, w]
}
#[derive(Default)]
struct Wall {
    verts: Vec<Vertex>,
    indices: Vec<u32>,
}
impl Wall {
    fn tube(&mut self, path: &Path, id: usize) {
        const N: u32 = 20;
        for (i, q) in path.0.iter().enumerate() {
            let start = self.verts.len() as u32;
            for j in 0..N {
                let (s, c) = (std::f64::consts::TAU * j as f64 / N as f64).sin_cos();
                let n = q.u * c + q.t.cross(q.u) * s;
                let r = q.r
                    * if id >= 5 {
                        0.89 + 0.07 * (q.s * 0.27 + s * 0.7).cos()
                    } else {
                        0.95
                    };
                self.verts
                    .push([vec4(q.p + n * r, id as f32), vec4(n * r, q.s as f32)]);
                if i > 0 {
                    let a = start + j;
                    let b = start + (j + 1) % N;
                    self.indices.extend([a - N, b - N, a, a, b - N, b]);
                }
            }
        }
    }
    fn stomach(&mut self, path: &Path, data: &mut Reader) {
        let start = self.verts.len() as u32;
        let p: Vec<_> = (0..data.count()).map(|_| data.point()).collect();
        let mut n = vec![V3::ZERO; p.len()];
        let mut volume = 0.;
        for _ in 0..data.count() {
            let [a, b, c] =
                [(); 3].map(|_| u16::from_le_bytes(data.take(2).try_into().unwrap()) as usize);
            let v = (p[b] - p[a]).cross(p[c] - p[a]);
            volume += v.dot(p[a] - p[0]);
            for i in [a, b, c] {
                n[i] += v;
                self.indices.push(start + i as u32);
            }
        }
        for (p, n) in p.into_iter().zip(n) {
            // Inverse-distance blending avoids visible jumps between sampled rings.
            let (mut sum, mut weight) = (0., 0.);
            for r in &path.0 {
                let w = 1. / (4. + (r.p - p).len2()).powi(3);
                sum += w * r.s;
                weight += w;
            }
            self.verts.push([
                vec4(p, 1.),
                vec4(n.norm() * volume.signum(), (sum / weight) as f32),
            ]);
        }
    }
}
struct Atlas {
    paths: [Path; 7],
    seeds: Vec<(V3, f64)>,
    wall: Wall,
    range: [f32; 2],
}
impl Atlas {
    fn read(subject: &str, ana: Option<&Subject>) -> Option<Self> {
        let mut d = Reader(match subject {
            "female_ref" => include_bytes!("gi_peristalsis/female_ref.gi"),
            "male_ref" => include_bytes!("gi_peristalsis/male_ref.gi"),
            _ => return None,
        });
        let anchors = d.anchors();
        if let Some(sub) = ana {
            for (id, lo, hi) in &anchors {
                let n = sub
                    .ana
                    .nodes
                    .iter()
                    .find(|n| n.pkg.as_deref() == Some(*id))?;
                if (n.bmin * 1000. - *lo).len() > 0.25 || (n.bmax * 1000. - *hi).len() > 0.25 {
                    return None;
                }
            }
        }
        let paths = std::array::from_fn(|_| Path::new(d.points()));
        let mut wall = Wall::default();
        for (i, p) in paths.iter().enumerate() {
            if i != 1 {
                wall.tube(p, i)
            }
        }
        wall.stomach(&paths[1], &mut d);
        let seeds = d.points();
        debug_assert!(d.0.is_empty());
        Some(Self {
            paths,
            seeds,
            wall,
            range: [anchors[1].1.y as f32, anchors[1].2.y as f32],
        })
    }
}

// Each tracer has finite cross-section and remains in the moving frame.
// No population is propagated from a cumulative "active stage". The solver
// independently supplies all seven simultaneous compartment occupancies.
fn beads(a: &Atlas, s: &Sample, time: f64, out: &mut Vec<Vertex>) -> [usize; 7] {
    let mut counts = [0; 7];
    out.clear();
    let mut add = |i: usize, p: V3, r: f64, t: V3, kind: f32| {
        if r > 0. {
            counts[i] += 1;
            out.push([vec4(p, r as f32), vec4(t, kind)]);
        }
    };
    let oes = &a.paths[0];
    let tip = time * s.waves[0][1] as f64;
    let remaining = s.waves[0][0] as f64;
    // A single swallow, never a repeating train injected from the throat.
    if remaining > 0. && tip < oes.length() + 32. {
        for j in 0..18 {
            let arc = tip + 12. - j as f64 * 2.4;
            if arc < 0. || arc > oes.length() {
                continue;
            }
            let r = oes.at(arc);
            let shift = (j as f64 * 2.4).sin() * r.r * 0.21;
            add(
                0,
                r.p + r.u * shift,
                r.r * (0.26 + 0.37 * remaining.sqrt()),
                r.t,
                0.,
            );
        }
    }
    // Seed ordering favours the dependent part of the gastric envelope.
    // The gastric diameter is the *reported* mean, not a target-size fit.
    let phase = std::f64::consts::TAU * time * s.waves[1][1] as f64 / s.waves[1][3] as f64;
    for (idx, &(p, depth)) in a.seeds.iter().enumerate() {
        let j = idx as f64;
        let solid = idx % 3 != 1;
        let w = if solid { s.solid } else { s.liquid };
        let fill = (w as f64 * a.seeds.len() as f64 - j).clamp(0., 1.);
        if fill == 0. {
            continue;
        }
        let (sn, cs) = (phase + p.y * 0.056 + j * 0.08).sin_cos();
        let r = if solid {
            s.size as f64 * 0.5 * (1. + 0.14 * (j * 5.31).sin())
        } else {
            0.85
        };
        let clearance = if solid && idx % 2 == 0 && depth > 16. {
            2.2
        } else {
            1.28
        };
        let q = (depth - 5. - r * clearance).clamp(0., 8.) * s.waves[1][2] as f64;
        let p = p + v3(cs, sn, 0.31 * sn) * q;
        let axis = v3(cs, sn, 0.45).norm();
        let radius = r * fill.sqrt();
        // A subset of tracers visibly cleaves as mean diameter falls.
        // Daughter volume fractions sum to one. This partitions the symbol,
        // never the solver mass. Keep the split inside the SDF clearance.
        if solid && idx % 2 == 0 && depth > 16. {
            let split = ((5.6 - s.size as f64) * 0.56 + 0.31 * (j * 0.43).sin()).clamp(0., 1.);
            let share = 0.41 * split;
            let dir = v3(-sn, cs, 0.);
            let sep = split * 1.83 * radius;
            add(
                1,
                p - dir * (share * sep),
                radius * (1. - share).cbrt(),
                axis,
                1.,
            );
            add(
                1,
                p + dir * ((1. - share) * sep),
                radius * share.cbrt(),
                axis,
                1.,
            );
        } else {
            add(1, p, radius, axis, if solid { 1. } else { 2. });
        }
    }
    // Fine efflux only at the antral outlet. Fractional end weights fade
    // tracers as their compartment empties. Gut transit and churning have
    // distinct scales and both follow the input waves in mm per second.
    for i in 1..7 {
        let path = &a.paths[i];
        let w = s.waves[i];
        let count = if i == 1 {
            (s.liquid * 150.) as f64
        } else {
            (w[0] * 750.) as f64
        };
        let len = path.length();
        let span = if i == 1 { len * 0.38 } else { len };
        for k in 0..count.ceil() as usize {
            let j = k as f64;
            // Deterministic, decorrelated centre, cross-section and calibre.
            let phase = ((j + 1.) * 71.371).sin() * 13679.235;
            let f = (phase.rem_euclid(1.) + w[1] as f64 * time / span).fract();
            let q = path.at(len - span + f * span);
            let (sn, cs) = (j * 2.4 + f * 5.).sin_cos();
            let p = q.p + (q.u * cs + q.t.cross(q.u) * sn) * q.r * (0.33 + 0.14 * (j * 13.1).cos());
            let r = if i == 1 {
                0.74
            } else {
                (q.r * 0.24).min(3.1) * (0.76 + 0.24 * (j * 9.54).sin())
            };
            add(
                i,
                p,
                r * (count - j).min(1.).sqrt() * (20. * f.min(1. - f)).min(1.),
                q.t,
                if i >= 4 { 3. } else { 2. },
            );
        }
    }
    // A single illustrative oral tracer follows the median mass quantile.
    // This does not infer tablet dissolution, bioavailability or drug PK.
    if s.pill {
        // Follow the swallow front up to the lower sphincter. Spread
        // the gastric tracer coordinate over the remaining quantile.
        let mut q = 0.5;
        for (i, w) in s.waves.iter().enumerate() {
            let mass = w[0] as f64;
            if mass > q || (i == 0 && tip < oes.length() && mass > 0.) {
                let path = &a.paths[i];
                let x = if i == 0 {
                    tip.min(path.length())
                } else {
                    let x = (1. - q / mass) * path.length();
                    if i == 1 {
                        x * ((tip - oes.length()) / 30.).clamp(0., 1.)
                    } else {
                        x
                    }
                };
                let ring = path.at(x);
                add(i, ring.p, ring.r.min(5.) * 0.65, ring.t, 4.);
                break;
            }
            q -= mass;
        }
    }
    debug_assert!(out.len() <= MAX_BEADS);
    counts
}
struct Buffers {
    atlas: Atlas,
    subject: String,
    vertices: wgpu::Buffer,
    indices: wgpu::Buffer,
    beads: wgpu::Buffer,
    uniform: wgpu::Buffer,
    group: wgpu::BindGroup,
    wall: wgpu::RenderPipeline,
    particles: wgpu::RenderPipeline,
    veil: wgpu::RenderPipeline,
}
impl Buffers {
    fn new(
        device: &wgpu::Device,
        frame: &wgpu::BindGroupLayout,
        format: wgpu::TextureFormat,
        samples: u32,
        sub: &Subject,
    ) -> Option<Self> {
        let atlas = Atlas::read(&sub.name, Some(sub))?;
        let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("GI cutaway"),
            source: wgpu::ShaderSource::Wgsl(
                concat!(
                    include_str!("common.wgsl"),
                    include_str!("gi_peristalsis.wgsl")
                )
                .into(),
            ),
        });
        let layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("GI wave parameters"),
            entries: &[wgpu::BindGroupLayoutEntry {
                binding: 0,
                visibility: wgpu::ShaderStages::VERTEX_FRAGMENT,
                ty: wgpu::BindingType::Buffer {
                    ty: wgpu::BufferBindingType::Uniform,
                    has_dynamic_offset: false,
                    min_binding_size: None,
                },
                count: None,
            }],
        });
        let pl = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("GI"),
            bind_group_layouts: &[Some(frame), Some(&layout)],
            immediate_size: 0,
        });
        let pipeline = |vs: &str, fs: &str, instance: bool, transparent: bool| {
            device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
                label: Some(fs),
                layout: Some(&pl),
                vertex: wgpu::VertexState {
                    module: &shader,
                    entry_point: Some(vs),
                    compilation_options: Default::default(),
                    buffers: &[Some(wgpu::VertexBufferLayout {
                        array_stride: 32,
                        step_mode: if instance {
                            wgpu::VertexStepMode::Instance
                        } else {
                            wgpu::VertexStepMode::Vertex
                        },
                        attributes: &wgpu::vertex_attr_array![0=>Float32x4,1=>Float32x4],
                    })],
                },
                primitive: Default::default(),
                depth_stencil: Some(wgpu::DepthStencilState {
                    format: crate::gpu::DEPTH_FORMAT,
                    depth_write_enabled: Some(!transparent),
                    depth_compare: Some(wgpu::CompareFunction::Greater),
                    stencil: Default::default(),
                    bias: Default::default(),
                }),
                multisample: wgpu::MultisampleState {
                    count: samples,
                    ..Default::default()
                },
                fragment: Some(wgpu::FragmentState {
                    module: &shader,
                    entry_point: Some(fs),
                    compilation_options: Default::default(),
                    targets: &[Some(wgpu::ColorTargetState {
                        format,
                        blend: transparent.then_some(wgpu::BlendState::ALPHA_BLENDING),
                        write_mask: wgpu::ColorWrites::ALL,
                    })],
                }),
                multiview_mask: None,
                cache: None,
            })
        };
        let wall = pipeline("gut_vs", "lumen_fs", false, false);
        let particles = pipeline("food_vs", "food_fs", true, false);
        let veil = pipeline("gut_vs", "serosa_fs", false, true);
        let buffer = |label: &str, usage: wgpu::BufferUsages, size: u64| {
            device.create_buffer(&wgpu::BufferDescriptor {
                label: Some(label),
                size,
                usage: usage | wgpu::BufferUsages::COPY_DST,
                mapped_at_creation: false,
            })
        };
        let vertices = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("GI shell"),
            contents: bytemuck::cast_slice(&atlas.wall.verts),
            usage: wgpu::BufferUsages::VERTEX,
        });
        let indices = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("GI faces"),
            contents: bytemuck::cast_slice(&atlas.wall.indices),
            usage: wgpu::BufferUsages::INDEX,
        });
        let beads = buffer(
            "GI tracers",
            wgpu::BufferUsages::VERTEX,
            MAX_BEADS as u64 * 32,
        );
        let uniform = buffer("GI state", wgpu::BufferUsages::UNIFORM, 9 * 16);
        let group = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("GI"),
            layout: &layout,
            entries: &[wgpu::BindGroupEntry {
                binding: 0,
                resource: uniform.as_entire_binding(),
            }],
        });
        Some(Self {
            subject: sub.name.clone(),
            atlas,
            wall,
            particles,
            veil,
            vertices,
            indices,
            beads,
            uniform,
            group,
        })
    }
}
pub struct Cutaway {
    sample: Sample,
    last_frame: Option<f64>,

    gpu: Option<Buffers>,
    instances: Vec<Vertex>,
    counts: [usize; 7],
    status: &'static str,
    time: f64,
}
impl Cutaway {
    pub fn set(dst: &mut Option<Self>, sample: Option<Sample>) {
        let Some(s) = sample else {
            *dst = None;
            return;
        };
        if let Some(g) = dst {
            // A scrub or pause pins exact motor phase. During compressed
            // playback the mass clock can jump minutes per sample. Keep the
            // short churning cycle at natural cadence to avoid strobing.
            if s.paused
                || s.minutes < g.sample.minutes
                || s.minutes - g.sample.minutes > 40.
                || (g.sample.minutes < 0.25 && s.minutes >= 0.25)
            {
                g.last_frame = None;
            }

            g.sample = s;
        } else {
            *dst = Some(Self {
                sample: s,
                last_frame: None,
                gpu: None,
                instances: Vec::with_capacity(MAX_BEADS),
                counts: [0; 7],
                status: "pending",
                time: 0.,
            });
        }
    }
    pub fn state(&self) -> Value {
        let mut v = self.sample.state();
        v["status"] = json!(self.status);
        v["draw_calls"] = json!(if self.status == "ready" {
            2 + usize::from(!self.instances.is_empty())
        } else {
            0
        });
        v["particles"] = json!(self.instances.len());
        v["by_segment"] = json!(self.counts);
        v["wave_seconds"] = json!(self.time);
        v["subject"] = json!(self.gpu.as_ref().map(|g| &g.subject));
        v["registration"] = json!("atlas cutaway with inferred junctions");
        v
    }
    pub fn update(
        &mut self,
        device: &wgpu::Device,
        frame: &wgpu::BindGroupLayout,
        format: wgpu::TextureFormat,
        samples: u32,
        queue: &wgpu::Queue,
        sub: &Subject,
        now: f64,
        width: f64,
    ) {
        self.instances.clear();
        self.counts = [0; 7];
        if self.sample.subject.as_ref().is_some_and(|x| *x != sub.name) {
            self.status = "wrong_subject";
            return;
        }
        if width < 0.035 {
            self.status = "tissue_scale";
            return;
        }
        if self.gpu.is_none() {
            if self.status == "unregistered" {
                return;
            }
            self.gpu = Buffers::new(device, frame, format, samples, sub);
        }
        let Some(g) = &self.gpu else {
            self.status = "unregistered";
            return;
        };
        if g.subject != sub.name {
            self.status = "wrong_subject";
            return;
        }
        self.status = "ready";
        let s = &self.sample;
        if s.paused || self.last_frame.is_none() {
            self.time = s.minutes * 60.;
        } else if let Some(last) = self.last_frame {
            self.time += (now - last).clamp(0., 0.25);
        }
        self.last_frame = Some(now);
        self.counts = beads(&g.atlas, s, self.time, &mut self.instances);
        let mut params = [[0.; 4]; 9];
        params[..7].copy_from_slice(&s.waves);
        for w in &mut params[..7] {
            w[1] = (self.time * w[1] as f64 % w[3] as f64) as f32;
        }
        params[7] = [self.time as f32, s.ph, s.liquid, s.solid];
        let [lo, hi] = g.atlas.range;
        params[8] = [lo, hi, g.atlas.paths[1].length() as f32, width as f32];
        queue.write_buffer(&g.uniform, 0, bytemuck::cast_slice(&params));
        if !self.instances.is_empty() {
            queue.write_buffer(&g.beads, 0, bytemuck::cast_slice(&self.instances));
        }
    }
    pub fn draw(&self, pass: &mut wgpu::RenderPass<'_>, frame: &wgpu::BindGroup) -> u32 {
        if self.status != "ready" {
            return 0;
        }
        let Some(g) = &self.gpu else { return 0 };
        let n = g.atlas.wall.indices.len() as u32;
        pass.set_bind_group(0, frame, &[]);
        pass.set_bind_group(1, &g.group, &[]);
        pass.set_pipeline(&g.wall);
        pass.set_index_buffer(g.indices.slice(..), wgpu::IndexFormat::Uint32);
        pass.set_vertex_buffer(0, g.vertices.slice(..));
        pass.draw_indexed(0..n, 0, 0..1);
        if !self.instances.is_empty() {
            pass.set_pipeline(&g.particles);
            pass.set_vertex_buffer(0, g.beads.slice(..));
            pass.draw(0..6 * 10 * 7, 0..self.instances.len() as u32);
        }
        pass.set_pipeline(&g.veil);
        pass.set_vertex_buffer(0, g.vertices.slice(..));
        pass.draw_indexed(0..n, 0, 0..1);
        2 + u32::from(!self.instances.is_empty())
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn compressed_playback_and_pause() {
        let mut layer = None;
        let sample = |minutes, paused| {
            Some(Sample {
                minutes,
                paused,
                ..Default::default()
            })
        };
        Cutaway::set(&mut layer, sample(15., false));
        layer.as_mut().unwrap().last_frame = Some(1.);
        Cutaway::set(&mut layer, sample(16.5, false));
        assert_eq!(layer.as_ref().unwrap().last_frame, Some(1.));
        Cutaway::set(&mut layer, sample(16.5, true));
        assert_eq!(layer.as_ref().unwrap().last_frame, None);
        layer.as_mut().unwrap().last_frame = Some(2.);
        Cutaway::set(&mut layer, sample(0., false));
        assert_eq!(layer.as_ref().unwrap().last_frame, None);
        Cutaway::set(&mut layer, None);
        assert!(layer.is_none());
    }
    #[test]
    fn cached_routes_and_budgets() {
        for subject in ["male_ref", "female_ref"] {
            let a = Atlas::read(subject, None).unwrap();
            assert!(a
                .wall
                .indices
                .iter()
                .all(|i| (*i as usize) < a.wall.verts.len()));
            for (i, p) in a.paths.iter().enumerate() {
                for r in &p.0 {
                    assert!(r.r > 0. && r.p.len().is_finite() && r.u.len() > 0.99)
                }
                if i > 0 {
                    assert_eq!(p.at(0.).p, a.paths[i - 1].0.last().unwrap().p);
                }
                assert!(p
                    .0
                    .windows(2)
                    .all(|w| w[1].s > w[0].s && w[1].s - w[0].s < 6.));
            }
            for i in 0..7 {
                let mut s = Sample {
                    pill: true,
                    ..Default::default()
                };
                s.waves = [[0., 30., 1., 90.]; 7];
                s.waves[i][0] = 1.;
                if i == 1 {
                    s.solid = 1.;
                    s.size = 8.;
                }
                let mut b = vec![];
                let counts = beads(&a, &s, 1., &mut b);
                assert!(counts[i] > 0 && b.len() <= MAX_BEADS);
                assert!(b.iter().flatten().flatten().all(|v| v.is_finite()));
            }
        }
    }
}
