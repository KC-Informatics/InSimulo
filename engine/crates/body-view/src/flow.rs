//! Blood-flow layer: every scan vessel of the subject drawn as a camera-facing ribbon along its centreline, with streaks
//! moving at the simulated blood speed over the heartbeat (level-1 circulation model joined to the scan vessels; file
//! format in sim/circulation/flow_pack.py, "KCFLOW01"). One instance per centreline segment.
use crate::gpu::Gpu;
#[path = "vascular_cells.rs"]
mod cells;
pub use cells::Plan as CellPlan;

const MAGIC: &[u8; 8] = b"KCFLOW01";

struct Set {
    raw: Vec<u8>, // retain the moved pack for optional signed arc-length sampling
    bg: wgpu::BindGroup,
    projection: wgpu::BindGroup,
    n_points: u32,
    uni: wgpu::Buffer,
    n_seg: u32,
    n_edges: u32,
    n_samples: u32,
    beat_s: f32,
    peak: f32,
    /// per edge: distance one whole rest beat moves the blood, in streak spacings (the file's last displacement entry / spacing)
    dn_sp: Vec<f32>,
    /// per edge: [streak offset at the start of this beat (spacings, mod 1), flow multiplier this beat]; uploaded per frame
    ph_buf: wgpu::Buffer,
    _bufs: [wgpu::Buffer; 4],
}

pub struct Flow {
    pub gi: Option<crate::gi_peristalsis::Cutaway>,
    device: wgpu::Device,
    queue: wgpu::Queue,
    samples: u32,
    format: wgpu::TextureFormat,
    frame_bgl: wgpu::BindGroupLayout,
    bgl: wgpu::BindGroupLayout,
    /// [drawn over everything (x-ray), drawn in place (hidden by the anatomy in front)]
    pipes: [wgpu::RenderPipeline; 2],
    projector: wgpu::ComputePipeline,
    project_layout: wgpu::BindGroupLayout,
    set: Option<Set>,
    pub(crate) plan: CellPlan,
    cells_prepared: bool,
    cell_alpha: f32,
    cells: Option<cells::Channel>,
    pump: Option<crate::chamber::Pump>,
    show_pump: bool,
    hide_vessels: bool,
    pub resting_beat: f64,
    pub enabled: bool,
    /// true: over everything; false: depth tested against the anatomy
    pub xray: bool,
    /// simulated seconds per real second (1 = real time; 0.25 = slow motion)
    pub speed: f32,
    /// ribbon width as a multiple of the vessel radius
    pub width: f32,
    pub opacity: f32,
    clock: f64,
    /// where we are in the current beat, 0..1
    phase: f64,
    /// beat length now (s); 0 = the file's rest beat. Scenario playback sets it from the heart rate (60 / HR).
    pub beat_s_now: f32,
    /// Shared clock with the ventilatory controller. None retains legacy replay.
    pub vital_clock: Option<(f64, f64)>,
    /// flow multiplier per edge for the NEXT beat (empty = all 1). A multiplier only takes effect at a beat boundary, so a
    /// change never makes the streaks jump mid-beat.
    pending: Vec<f32>,
    /// [offset, multiplier] per edge for the beat in progress
    ph: Vec<f32>,
    // The within-beat phase goes in the frame uniform. This buffer
    // changes only on beat boundaries and marker plan/pack changes.
    phases_dirty: bool,
    beats_done: u64,
    last_now: f64,
    wpp: f32,
    org: [f32; 4],
    drawn_segs: u32,
}

impl Flow {
    pub fn new(g: &Gpu, frame_bgl: &wgpu::BindGroupLayout) -> Flow {
        let device = g.device.clone();
        let sb = |binding: u32| wgpu::BindGroupLayoutEntry {
            binding,
            visibility: wgpu::ShaderStages::VERTEX,
            ty: wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Storage { read_only: true }, has_dynamic_offset: false, min_binding_size: None },
            count: None,
        };
        let bgl = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("flow"),
            entries: &[
                wgpu::BindGroupLayoutEntry {
                    binding: 0,
                    visibility: wgpu::ShaderStages::VERTEX | wgpu::ShaderStages::FRAGMENT,
                    ty: wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Uniform, has_dynamic_offset: false, min_binding_size: None },
                    count: None,
                },
                sb(1),
                sb(2),
                sb(3),
                sb(4),
                sb(5),
                sb(6),
            ],
        });
        // Build pipelines with the other scene pipelines. A subject change
        // only replaces the buffers, never the shaders or pipeline layouts.
        let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("kc-body-flow"),
            source: wgpu::ShaderSource::Wgsl(concat!(include_str!("common.wgsl"), include_str!("flow.wgsl")).into()),
        });
        let layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("flow-pl"),
            bind_group_layouts: &[Some(frame_bgl), Some(&bgl)],
            immediate_size: 0,
        });
        let mk = |label: &str, cmp: wgpu::CompareFunction| {
            device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
                label: Some(label),
                layout: Some(&layout),
                vertex: wgpu::VertexState { module: &shader, entry_point: Some("vs"), compilation_options: Default::default(), buffers: &[] },
                primitive: wgpu::PrimitiveState { topology: wgpu::PrimitiveTopology::TriangleStrip, cull_mode: None, ..Default::default() },
                depth_stencil: Some(wgpu::DepthStencilState {
                    format: crate::gpu::DEPTH_FORMAT,
                    depth_write_enabled: Some(false),
                    depth_compare: Some(cmp),
                    stencil: Default::default(),
                    bias: Default::default(),
                }),
                multisample: wgpu::MultisampleState { count: g.samples, mask: !0, alpha_to_coverage_enabled: false },
                fragment: Some(wgpu::FragmentState {
                    module: &shader,
                    entry_point: Some("fs"),
                    compilation_options: Default::default(),
                    targets: &[Some(wgpu::ColorTargetState { format: g.config.format, blend: Some(wgpu::BlendState::PREMULTIPLIED_ALPHA_BLENDING), write_mask: wgpu::ColorWrites::ALL })],
                }),
                multiview_mask: None,
                cache: None,
            })
        };
        let pipes = [mk("flow-xray", wgpu::CompareFunction::Always), mk("flow-depth", wgpu::CompareFunction::Greater)];
        let compute = |binding, ty| wgpu::BindGroupLayoutEntry {
            binding, visibility: wgpu::ShaderStages::COMPUTE, count: None,
            ty: wgpu::BindingType::Buffer { ty, has_dynamic_offset: false, min_binding_size: None },
        };
        let project_layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("flow-projection"),
            entries: &[
                compute(0, wgpu::BufferBindingType::Uniform),
                compute(3, wgpu::BufferBindingType::Storage { read_only: true }),
                compute(7, wgpu::BufferBindingType::Storage { read_only: false }),
            ],
        });
        let project_pl = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("flow-project-pl"),
            bind_group_layouts: &[Some(frame_bgl), Some(&project_layout)],
            immediate_size: 0,
        });
        let projector = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
            label: Some("flow-project"), layout: Some(&project_pl), module: &shader,
            entry_point: Some("project_flow"), compilation_options: Default::default(), cache: None,
        });
        Flow {
            queue: g.queue.clone(),
            samples: g.samples,
            format: g.config.format,
            frame_bgl: frame_bgl.clone(),
            device,
            bgl,
            pipes, projector, project_layout,
            set: None,
            plan: CellPlan::default(),
            cells_prepared: false,
            cell_alpha: 1.,
            cells: None,
            pump: None,
            gi: None,
            show_pump: false,
            hide_vessels: false,
            resting_beat: 0.8,
            enabled: false,
            xray: true,
            speed: 0.25,
            width: 1.0,
            opacity: 0.9,
            clock: 0.0,
            phase: 0.0,
            beat_s_now: 0.0,
            vital_clock: None,
            pending: Vec::new(),
            ph: Vec::new(),
            phases_dirty: false,
            beats_done: 0,
            last_now: -1.0,
            wpp: 0.0,
            org: [0.0, 0.0, 0.0, 1.0],
            drawn_segs: 0,
        }
    }

    pub fn update_gi(&mut self, sub: &crate::body::Subject, now: f64, width: f64) {
        if let Some(g) = &mut self.gi {
            g.update(&self.device, &self.frame_bgl, self.format, self.samples, &self.queue, sub, now, width);
        }
    }

    /// Only a changed specification should reset particle phases.
    pub fn set_cells(&mut self, plan: CellPlan) {
        if plan == self.plan { return; }
        self.cells = cells::Channel::new(self, &plan);
        self.plan = plan;
        self.phases_dirty = true;
    }
    pub fn has_cell_routes(&self) -> bool { self.plan.has_routes() }
    pub fn need_cell_pack(&self) -> bool { self.set.is_none() && self.has_cell_routes() }
    pub fn cell_state(&self) -> serde_json::Value {
        self.cells.as_ref().map_or_else(|| self.plan.idle(), |c|
            c.state(self.cells_prepared))
    }

    /// Load a subject's flow_l1.bin.
    pub fn load(&mut self, data: Vec<u8>) -> Result<(), String> {
        if data.len() < 32 || &data[0..8] != MAGIC {
            return Err("flow file: bad magic".into());
        }
        let u32_at = |o: usize| u32::from_le_bytes([data[o], data[o + 1], data[o + 2], data[o + 3]]);
        let n_edges = u32_at(12) as usize;
        let n_points = u32_at(16) as usize;
        let ns = u32_at(20) as usize;
        let beat_s = f32::from_le_bytes([data[24], data[25], data[26], data[27]]);
        let rec_end = 32 + n_edges * 64;
        let disp_end = rec_end + n_edges * (ns + 1) * 4;
        let pts_end = disp_end + n_points * 20;
        if data.len() < pts_end || n_points == 0 || n_points.div_ceil(64) > 65535 || ns < 2 || !(beat_s > 0.0) {
            return Err(format!("flow file: {} bytes, need {}", data.len(), pts_end));
        }
        let mut segs: Vec<u32> = Vec::with_capacity(n_points * 2);
        let mut peak = 0.0f32;
        let f32_at = |o: usize| f32::from_le_bytes([data[o], data[o + 1], data[o + 2], data[o + 3]]);
        let mut dn_sp = Vec::with_capacity(n_edges);
        for i in 0..n_edges {
            let r = 32 + i * 64;
            let spacing = f32_at(r + 32).max(1e-6);
            dn_sp.push(f32_at(rec_end + (i * (ns + 1) + ns) * 4) / spacing);
            let off = u32_at(r);
            let cnt = u32_at(r + 4);
            if off as usize + cnt as usize > n_points {
                return Err("flow file: edge points out of range".into());
            }
            peak = peak.max(f32::from_le_bytes([data[r + 20], data[r + 21], data[r + 22], data[r + 23]]));
            for k in 0..cnt.saturating_sub(1) {
                segs.push(off + k);
                segs.push(i as u32);
            }
        }
        let n_seg = (segs.len() / 2) as u32;
        let mk = |label: &str, bytes: &[u8]| {
            let size = ((bytes.len().max(4) + 3) / 4 * 4) as u64;
            let b = self.device.create_buffer(&wgpu::BufferDescriptor { label: Some(label), size, usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
            self.queue.write_buffer(&b, 0, &bytes[..(bytes.len() / 4 * 4)]);
            b
        };
        let b_edge = mk("flow-edges", &data[32..rec_end]);
        let b_disp = mk("flow-disp", &data[rec_end..disp_end]);
        let b_pts = mk("flow-points", &data[disp_end..pts_end]);
        let b_seg = mk("flow-segs", bytemuck::cast_slice(&segs));
        let ph: Vec<f32> = (0..n_edges).flat_map(|_| [0.0f32, 1.0]).collect();
        let ph_buf = mk("flow-phase", bytemuck::cast_slice(&ph));
        let uni = self.device.create_buffer(&wgpu::BufferDescriptor { label: Some("flow-uni"), size: 64, usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
        let transformed = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("flow-transformed"), size: n_points as u64 * 16,
            usage: wgpu::BufferUsages::STORAGE, mapped_at_creation: false,
        });
        let projection = self.device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("flow-projection"), layout: &self.project_layout,
            entries: &[
                wgpu::BindGroupEntry { binding: 0, resource: uni.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 3, resource: b_pts.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 7, resource: transformed.as_entire_binding() },
            ],
        });
        let bg = self.device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("flow"),
            layout: &self.bgl,
            entries: &[
                wgpu::BindGroupEntry { binding: 0, resource: uni.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 1, resource: b_edge.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 2, resource: b_disp.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 3, resource: b_pts.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 4, resource: b_seg.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 5, resource: ph_buf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 6, resource: transformed.as_entire_binding() },
            ],
        });
        self.set = Some(Set { raw:data, bg, projection, n_points: n_points as u32, uni, n_seg, n_edges: n_edges as u32, n_samples: ns as u32, beat_s, peak, dn_sp, ph_buf, _bufs: [b_edge, b_disp, b_pts, b_seg] });
        self.ph = ph;
        self.cells = None;
        self.cells = cells::Channel::new(self, &self.plan);
        self.phases_dirty = self.cells.is_some();
        self.pending.clear();
        // Loading visible streaks must not reset a heart already beating.
        if self.vital_clock.is_none() && (self.enabled || !self.has_cell_routes()) {
            self.phase = 0.0;
            self.beats_done = 0;
        }
        Ok(())
    }

    pub fn clear(&mut self) {
        self.set = None;
        self.cells_prepared = false;
        self.drawn_segs = 0;
        self.cells = None;
        self.ph.clear();
        self.pending.clear();
    }

    /// Flow multiplier per drawn edge (flow_l1.json edge order) from the next beat on: blood moved per beat = rest x m.
    /// For a scenario, m = (compartment flow / rest flow) x (beat now / rest beat): the flow per minute is the beat volume
    /// times the rate, so at a faster heart rate each beat moves less of it. Empty or wrong length = all 1.
    pub fn set_edge_scale(&mut self, m: &[f32]) {
        let n = self.set.as_ref().map(|s| s.n_edges as usize).unwrap_or(0);
        self.pending = if m.len() == n { m.iter().map(|v| if v.is_finite() { v.clamp(0.0, 40.0) } else { 1.0 }).collect() } else { Vec::new() };
        if self.pending.is_empty() {
            self.pending = vec![1.0; n];
        }
    }

    fn beat_s(&self) -> f64 {
        if let Some((bpm, _)) = self.vital_clock {
            return if bpm.is_finite() && bpm > 0.0 { 60.0 / bpm } else { 0.0 };
        }
        let file = self.set.as_ref().map(|s| s.beat_s).unwrap_or(self.resting_beat as f32);
        (if self.beat_s_now > 0.0 { self.beat_s_now } else { file }).clamp(0.2, 3.0) as f64
    }

    /// beat phase 0..1 (drives the heart beat display as well)
    pub fn phase(&self) -> f32 {
        self.phase as f32
    }

    /// per frame: screen scale, focus / render scale, and the wall clock (s) that drives the beat
    pub fn set_view(&mut self, px_h: f32, tan_h: f32, focus: [f32; 3], d: f32, now_s: f64) {
        self.org = [focus[0], focus[1], focus[2], 1.0 / d.max(1e-9)];
        self.wpp = 2.0 * tan_h / px_h.max(1.0);
        let before = (self.phase as f32, self.beats_done);
        if self.last_now >= 0.0 {
            let dt = (now_s - self.last_now).clamp(0.0, 0.25);   // a hidden tab or a stall does not jump the beat
            let sim = dt * self.vital_clock.map_or(self.speed as f64, |v|v.1);
            self.clock += sim;
            let beat_s = self.beat_s();
            if beat_s > 0.0 && sim > 0.0 {
                self.phase += sim / beat_s;
            }
            // at each beat boundary: bank the beat just finished (offset += multiplier x whole-beat travel, mod 1) and
            // switch to the pending multipliers. A huge jump (speed 4, slow frame) is capped at a few beats.
            let mut wraps = 0;
            while self.phase >= 1.0 {
                self.phase -= 1.0;
                wraps += 1;
                if wraps <= 8 {
                    if let Some(s) = self.set.as_ref() {
                        for (e, dn) in s.dn_sp.iter().enumerate() {
                            let o = self.ph[2 * e] + self.ph[2 * e + 1] * dn;
                            self.ph[2 * e] = o - o.floor();
                        }
                    }
                    if self.pending.len() * 2 == self.ph.len() {
                        for (e, m) in self.pending.iter().enumerate() {
                            self.ph[2 * e + 1] = *m;
                        }
                    }
                }
                self.beats_done += 1;
                self.phases_dirty = true;
            }
            if wraps > 8 {
                self.phase = self.phase.fract();
            }
        }
        if let (Some(c), Some(s)) = (&mut self.cells, &self.set) {
            c.advance(&s.raw, before.0, self.phase as f32, self.beats_done-before.1, &self.ph);
        }
        self.last_now = now_s;
    }

    pub fn cardiac(&mut self, cycle: Option<&body_core::chambers::Cycle>, mask: [f32;4], near: bool, width: f64) {
        self.show_pump = false;
        self.hide_vessels = near && width < 0.015;
        let w = ((width - 0.010) / 0.005).clamp(0.,1.) as f32;
        self.cell_alpha = w*w*(3.-2.*w);
        let Some(c) = cycle else { return };
        // Include both atlas heart overviews (364 and 342 mm at 1280x800).
        let overlay = self.enabled && self.xray && near && width < 0.45 && self.opacity > 0.;
        if width < 0.015 || (!overlay && !mask.iter().any(|&x| x>0.)) { return; }
        if self.pump.is_none() {
            self.pump = Some(crate::chamber::Pump::new(&self.device,&self.frame_bgl,self.format,self.samples));
        }
        // A guide centred on a valve should not have remote arterial
        // streaks projected over the leaflet opening.
        let close = overlay && width <= 0.11;
        let target = c.valves.iter().position(|v| close &&
            (0..3).map(|j|(v.centre[j]-self.org[j]).powi(2)).sum::<f32>() < 0.004*0.004);
        self.hide_vessels |= target.is_some();
        let opacity = if self.enabled { self.opacity } else { 0. };
        self.pump.as_ref().unwrap().update(&self.queue,c,self.phase(),mask,opacity,overlay,target);
        self.show_pump = true;
    }

    pub fn prepare(&mut self, enc: &mut wgpu::CommandEncoder, frame: &wgpu::BindGroup) {
        self.drawn_segs = 0;
        self.cells_prepared = false;
        let Some(s) = self.set.as_ref() else { return };
        let markers = self.cell_alpha > 0. && (self.enabled || self.has_cell_routes())
            && self.cells.as_ref().is_some_and(|c| c.populated());
        if (!self.enabled && !markers) || self.hide_vessels {
            return;
        }
        let u: [f32; 16] = [
            self.org[0], self.org[1], self.org[2], self.org[3],
            self.wpp, 1.5, self.opacity, self.width,
            // beat phase, unused (whole beats are banked per edge in the phase buffer), samples per beat, 1 = x-ray
            self.phase as f32, 0.0, s.n_samples as f32, if self.xray { 1.0 } else { 0.0 },
            // Beat length, rest beat, enable conservative ribbon culling in cell X-ray mode.
            self.beat_s() as f32, s.beat_s,
            if self.xray && self.cells.is_some() { 1. } else { 0. }, 0.,
        ];
        self.queue.write_buffer(&s.uni, 0, bytemuck::cast_slice(&u));
        if self.ph.len() == 2 * s.n_edges as usize {
            let phases = if let Some(c) = &mut self.cells {
                c.upload(&s.raw, &self.queue, self.cell_alpha)
            } else { &self.ph };
            if self.phases_dirty {
                self.queue.write_buffer(&s.ph_buf, 0, bytemuck::cast_slice(phases));
                self.phases_dirty = false;
            }
        }
        // Six vertices each used to skin four points per ribbon segment.
        // Evaluate each point once and reuse the result for both joins.
        let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor {
            label: Some("flow-project"), timestamp_writes: None,
        });
        pass.set_pipeline(&self.projector);
        pass.set_bind_group(0, frame, &[]);
        pass.set_bind_group(1, &s.projection, &[]);
        pass.dispatch_workgroups(s.n_points.div_ceil(64), 1, 1);
        self.cells_prepared = markers;
        if self.enabled { self.drawn_segs = s.n_seg; }
    }

    pub fn draw(&self, pass: &mut wgpu::RenderPass<'_>, frame_bg: &wgpu::BindGroup) -> u32 {
        let mut calls = 0;
        if let Some(s) = &self.set {
            if self.drawn_segs > 0 || self.cells_prepared {
                pass.set_pipeline(&self.pipes[if self.xray { 0 } else { 1 }]);
                pass.set_bind_group(0, frame_bg, &[]);
                pass.set_bind_group(1, &s.bg, &[]);
                if self.drawn_segs > 0 {
                    pass.draw(0..4, 0..s.n_seg);
                    calls += 1;
                }
                if self.cells_prepared {
                    if let Some(c) = &self.cells { calls += c.draw(pass, !self.enabled || self.xray); }
                }
            }
        }
        if self.show_pump {
            self.pump.as_ref().unwrap().draw(pass,frame_bg);
            calls += 1;
        }
        if let Some(g) = &self.gi { calls += g.draw(pass, frame_bg); }
        calls
    }

    pub fn state_json(&self) -> String {
        let (edges, segs, ns, beat, peak) = self.set.as_ref().map(|s| (s.n_edges, s.n_seg, s.n_samples, s.beat_s, s.peak)).unwrap_or((0, 0, 0, 0.0, 0.0));
        let (mut mmin, mut mmax) = (f32::INFINITY, f32::NEG_INFINITY);
        for e in 0..self.ph.len() / 2 {
            mmin = mmin.min(self.ph[2 * e + 1]);
            mmax = mmax.max(self.ph[2 * e + 1]);
        }
        if self.ph.is_empty() {
            (mmin, mmax) = (1.0, 1.0);
        }
        format!(
            "{{\"loaded\":{},\"enabled\":{},\"xray\":{},\"speed\":{},\"width\":{},\"opacity\":{},\"edges\":{},\"segments\":{},\"samples\":{},\"beat_s\":{:.4},\"beat_s_now\":{:.4},\"beats_done\":{},\"scale_min\":{:.3},\"scale_max\":{:.3},\"peak_speed_m_s\":{:.3},\"clock_s\":{:.3},\"beat_phase\":{:.3},\"drawn_segments\":{}}}",
            self.set.is_some(), self.enabled, self.xray, self.speed, self.width, self.opacity, edges, segs, ns, beat, self.beat_s(), self.beats_done, mmin, mmax, peak, self.clock, self.phase, self.drawn_segs
        )
    }
}
