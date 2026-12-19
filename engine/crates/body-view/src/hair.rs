//! Groomed hair strands (hair.l1.groom) drawn as camera-facing ribbons, one instance per strand segment.
//! Sets are keyed by (style, far): the far set is a thinned, fatter-strand version for a small head on screen.
use crate::gpu::Gpu;
use std::collections::HashMap;

const MAGIC: &[u8; 8] = b"KCHAIR01";

struct Set {
    bg: wgpu::BindGroup,
    uni: wgpu::Buffer,
    n_seg: u32,
    n_strands: u32,
    scales: [f32; 8],
    age_means: [f32; 2],
    _bufs: [wgpu::Buffer; 3],
}

// Full-set regional expectations for the strand shader. Compute once from
// KCHAIR01 material roots, before any pose or LOD selection.
fn scalp_means(records: &[u8], female: bool) -> [f32; 2] {
    let (origin, crown) = if female {
        ([-5.64, 1557.75, 18.38], [-6.01, 1642.96, -112.97])
    } else {
        ([0.72, 1723.66, 93.57], [2.56, 1824.18, -26.16])
    };
    let smooth = |l: f32, h: f32, v: f32| {
        let t = ((v-l)/(h-l)).clamp(0.,1.);
        t*t*(3.-2.*t)
    };
    let mut sum = [0.0f64; 2];
    let mut n = 0;
    for record in records.chunks_exact(32).filter(|r| r[18] == 0) {
        let p: [f32; 3] = std::array::from_fn(|i|
            1000. * f32::from_le_bytes(record[4*i..4*i+4].try_into().unwrap()));
        let [x,y,z] = [0,1,2].map(|i| p[i] - origin[i]);
        let t = smooth(42.,65.,x.abs()) * smooth(0.,22.,y)
            * (1.-smooth(54.,82.,y)) * smooth(-110.,-35.,z);
        let b = [0,1,2].map(|i| (p[i]-crown[i])/[52.,25.,52.][i]);
        let k = (-b.iter().map(|u| u*u).sum::<f32>()).exp();
        sum[0] += t.max(0.70*k) as f64;
        sum[1] += k.max(0.55*t) as f64;
        n += 1;
    }
    sum.map(|x| (x / n.max(1) as f64) as f32)
}

pub struct Hair {
    device: wgpu::Device,
    queue: wgpu::Queue,
    samples: u32,
    format: wgpu::TextureFormat,
    frame_bgl: wgpu::BindGroupLayout,
    bgl: wgpu::BindGroupLayout,
    pipe: Option<wgpu::RenderPipeline>,
    sets: HashMap<(String, bool), Set>,
    pub style: String,
    pub enabled: bool,
    /// linear rgb of the chosen hair colour
    pub colour: [f32; 3],
    /// layer opacity from the skin layer switch (on 1, ghost partial, off 0) and the fade at tissue scale (groups 0..3)
    pub layer_alpha: f32,
    /// body-hair opacity (groups 4..7: pubic, axillary, trunk, limbs), fading cleanly as hair.l2.shafts takes over (w <= 0.15 m)
    pub body_alpha: f32,
    skin_layer: f32,
    head_fade: f32,
    wpp: f32,
    org: [f32; 4],
    view_w: f32,
    pub full_below_m: f32,
    drawn: &'static str,
    drawn_segs: u32,
    cur: Option<(String, bool)>,
}

impl Hair {
    pub fn new(g: &Gpu, frame_bgl: &wgpu::BindGroupLayout) -> Hair {
        let device = g.device.clone();
        let sb = |binding: u32| wgpu::BindGroupLayoutEntry {
            binding,
            visibility: wgpu::ShaderStages::VERTEX,
            ty: wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Storage { read_only: true }, has_dynamic_offset: false, min_binding_size: None },
            count: None,
        };
        let bgl = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("hair"),
            entries: &[
                wgpu::BindGroupLayoutEntry {
                    binding: 0,
                    visibility: wgpu::ShaderStages::VERTEX | wgpu::ShaderStages::FRAGMENT,   // the fragment stage reads the MSAA sample count
                    ty: wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Uniform, has_dynamic_offset: false, min_binding_size: None },
                    count: None,
                },
                sb(1),
                sb(2),
                sb(3),
            ],
        });
        Hair {
            queue: g.queue.clone(),
            samples: g.samples,
            format: g.config.format,
            frame_bgl: frame_bgl.clone(),
            device,
            bgl,
            pipe: None,
            sets: HashMap::new(),
            style: "none".into(),
            enabled: true,
            colour: [0.05, 0.03, 0.02],
            layer_alpha: 1.0,
            body_alpha: 1.0,
            skin_layer: 1.0,
            head_fade: 1.0,
            wpp: 0.0,
            org: [0.0, 0.0, 0.0, 1.0],
            view_w: 100.0,
            full_below_m: 0.9,
            drawn: "none",
            drawn_segs: 0,
            cur: None,
        }
    }

    fn ensure_pipe(&mut self) {
        if self.pipe.is_some() {
            return;
        }
        let device = &self.device;
        let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("kc-body-hair"),
            source: wgpu::ShaderSource::Wgsl(concat!(include_str!("common.wgsl"), include_str!("hair.wgsl")).into()),
        });
        let layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("hair-pl"),
            bind_group_layouts: &[Some(&self.frame_bgl), Some(&self.bgl)],
            immediate_size: 0,
        });
        self.pipe = Some(device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
            label: Some("hair"),
            layout: Some(&layout),
            vertex: wgpu::VertexState { module: &shader, entry_point: Some("vs"), compilation_options: Default::default(), buffers: &[] },
            primitive: wgpu::PrimitiveState { topology: wgpu::PrimitiveTopology::TriangleList, cull_mode: None, ..Default::default() },
            depth_stencil: Some(wgpu::DepthStencilState {
                format: crate::gpu::DEPTH_FORMAT,
                depth_write_enabled: Some(true),
                depth_compare: Some(wgpu::CompareFunction::Greater),
                stencil: Default::default(),
                bias: Default::default(),
            }),
            multisample: wgpu::MultisampleState { count: self.samples, mask: !0, alpha_to_coverage_enabled: false },
            fragment: Some(wgpu::FragmentState {
                module: &shader,
                entry_point: Some("fs"),
                compilation_options: Default::default(),
                targets: &[Some(wgpu::ColorTargetState { format: self.format, blend: None, write_mask: wgpu::ColorWrites::ALL })],
            }),
            multiview_mask: None,
            cache: None,
        }));
    }

    /// Add (or replace) the strand set of a style. `header` is the .json text, `data` the .bin bytes.
    pub fn add_set(&mut self, style: &str, far: bool, header: &str, data: &[u8]) -> Result<(), String> {
        if data.len() < 32 || &data[0..8] != MAGIC {
            return Err("hair file: bad magic".into());
        }
        let u32_at = |o: usize| u32::from_le_bytes([data[o], data[o + 1], data[o + 2], data[o + 3]]);
        let n_strands = u32_at(16) as usize;
        let n_points = u32_at(20) as usize;
        let rec_end = 32 + n_strands * 32;
        let pts_end = rec_end + n_points * 12;
        if data.len() < pts_end {
            return Err(format!("hair file: {} bytes, need {}", data.len(), pts_end));
        }
        // per-group radius scale (far sets draw fewer, fatter strands) from the header
        // groups: 0=scalp, 1=eyebrow, 2=eyelash, 3=beard, 4=pubic, 5=axillary, 6=trunk, 7=limbs
        let mut scales = [1.0f32; 8];
        let mut female = false;
        if let Ok(j) = serde_json::from_str::<serde_json::Value>(header) {
            female = j["subject"] == "female_ref";
            if let Some(g) = j.get("groups").and_then(|g| g.as_object()) {
                for (_, v) in g.iter() {
                    let id = v.get("group_id").and_then(|x| x.as_u64()).unwrap_or(99) as usize;
                    if id < 8 {
                        // the file recommends sqrt(multiplicity); the full multiplicity keeps the covered area of the thinned set equal to the full set
                        let r = v.get("recommended_radius_scale").and_then(|x| x.as_f64()).unwrap_or(1.0) as f32;
                        let mult = r * r;
                        scales[id] = match id {
                            0 if far => mult * 1.5, // at body scale the thinned scalp set read pale/thin next to full
                            0..=3 => mult,
                            4 | 5 => if far { mult.powf(0.75).min(4.2) } else { 1.0 },
                            // trunk / limb sets are thinned up to 34x for the far view; mult^0.45 (max 2.4) kept ~7 % of the
                            // limb hair's real coverage and the arms and legs read bald at body scale. Strands there are under a
                            // pixel wide, so a wider strand only adds coverage (alpha = radius / pixel width): ~half of it now
                            6 | 7 => if far { mult.powf(0.8).min(18.0) } else { 1.0 },
                            _ => 1.0,
                        };
                    }
                }
            }
        }
        let age_means = if !far {
            scalp_means(&data[32..rec_end], female)
        } else if female {
            [0.1408892, 0.1403271]
        } else {
            [0.1223809, 0.1292921]
        };
        let mut segs: Vec<u32> = Vec::with_capacity(n_points * 2);
        for i in 0..n_strands {
            let r = 32 + i * 32;
            let off = u32::from_le_bytes([data[r + 12], data[r + 13], data[r + 14], data[r + 15]]);
            let cnt = u16::from_le_bytes([data[r + 16], data[r + 17]]) as u32;
            if (off + cnt) as usize > n_points {
                return Err("hair file: strand points out of range".into());
            }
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
        let b_str = mk("hair-strands", &data[32..rec_end]);
        let b_pts = mk("hair-points", &data[rec_end..pts_end]);
        let b_seg = mk("hair-segs", bytemuck::cast_slice(&segs));
        let uni = self.device.create_buffer(&wgpu::BufferDescriptor { label: Some("hair-uni"), size: 96, usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
        let bg = self.device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("hair"),
            layout: &self.bgl,
            entries: &[
                wgpu::BindGroupEntry { binding: 0, resource: uni.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 1, resource: b_str.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 2, resource: b_pts.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 3, resource: b_seg.as_entire_binding() },
            ],
        });
        self.sets.insert((style.to_string(), far), Set { bg, uni, age_means, n_seg, n_strands: n_strands as u32, scales, _bufs: [b_str, b_pts, b_seg] });
        // one style at a time on the GPU
        self.sets.retain(|(s, _), _| s == style);
        self.ensure_pipe();
        Ok(())
    }

    pub fn clear(&mut self) {
        self.sets.clear();
        self.cur = None;
    }

    pub fn set_style(&mut self, style: &str) {
        self.style = style.to_string();
        self.sets.retain(|(s, _), _| s == style);
    }

    /// per frame: screen scale (pixel height, vertical fov half-tangent), view width in metres, skin layer opacity (solid, ghost)
    pub fn set_view(&mut self, px_h: f32, tan_h: f32, w_m: f32, skin_alpha: (f32, f32), focus: [f32; 3], d: f32) {
        self.org = [focus[0], focus[1], focus[2], 1.0 / d.max(1e-9)];
        self.wpp = 2.0 * tan_h / px_h.max(1.0);
        self.view_w = w_m;
        // the layer switch: skin on = full, ghost = thin, off = none; and a fade when the screen is a few cm wide (generated
        // skin and 2 cm shafts take over there)
        let layer = (skin_alpha.0 + 0.35 * skin_alpha.1).clamp(0.0, 1.0);
        let fade = ((w_m - 0.006) / 0.012).clamp(0.0, 1.0);
        self.skin_layer = layer;
        self.head_fade = fade;
        self.layer_alpha = layer * fade;
        self.body_alpha = layer * fade;
    }

    /// Cross-fade body groom groups (4..7) cleanly against live hair.l2.shafts tile alpha (0..1) so
    /// there is neither double-rendered hair nor a bald flash during the ~15 cm handoff.
    pub fn set_shafts_alpha(&mut self, shafts_alpha: f32) {
        let sa = shafts_alpha.clamp(0.0, 1.0);
        let body_fade = if sa > 0.001 {
            // slightly steeper fade-out so combined stochastic groom + blended shafts never exceeds 1x density
            (1.0 - 1.15 * sa).clamp(0.0, 1.0)
        } else {
            self.head_fade
        };
        self.body_alpha = self.skin_layer * body_fade;
    }

    pub fn prepare(&mut self) {
        // pick which set to draw and write its uniform
        let far = self.view_w > self.full_below_m;
        let key = if far && self.sets.contains_key(&(self.style.clone(), true)) {
            Some((self.style.clone(), true))
        } else if self.sets.contains_key(&(self.style.clone(), false)) {
            Some((self.style.clone(), false))
        } else if self.sets.contains_key(&(self.style.clone(), true)) {
            Some((self.style.clone(), true))
        } else {
            None
        };
        self.drawn = "none";
        self.drawn_segs = 0;
        self.cur = None;
        let Some(k) = key else { return };
        let Some(s) = self.sets.get(&k) else { return };
        // Reuse the full groom for far strands, including when it arrived second.
        let means = self.sets.iter().find(|((style, far), _)| !*far && *style == self.style)
            .map_or(s.age_means, |(_, full)| full.age_means);
        let u: [f32; 24] = [
            self.colour[0], self.colour[1], self.colour[2], self.layer_alpha,
            self.wpp, 1.0, 1.0, self.samples as f32,
            s.scales[0], s.scales[1], s.scales[2], s.scales[3],
            s.scales[4], s.scales[5], s.scales[6], s.scales[7],
            self.org[0], self.org[1], self.org[2], self.org[3],
            self.body_alpha, means[0], means[1], 0.0,
        ];
        self.queue.write_buffer(&s.uni, 0, bytemuck::cast_slice(&u));
        self.drawn = if k.1 { "far" } else { "full" };
        self.drawn_segs = s.n_seg;
        self.cur = Some(k);
    }

    pub fn draw(&self, pass: &mut wgpu::RenderPass<'_>, frame_bg: &wgpu::BindGroup) -> u32 {
        let (Some(pipe), Some(k)) = (self.pipe.as_ref(), self.cur.as_ref()) else { return 0 };
        if !self.enabled || (self.layer_alpha < 0.02 && self.body_alpha < 0.02) || self.drawn == "none" {
            return 0;
        }
        let Some(s) = self.sets.get(k) else { return 0 };
        pass.set_pipeline(pipe);
        pass.set_bind_group(0, frame_bg, &[]);
        pass.set_bind_group(1, &s.bg, &[]);
        pass.draw(0..6, 0..s.n_seg);
        1
    }

    pub fn state_json(&self) -> String {
        let loaded: Vec<String> = self.sets.iter().map(|((s, f), v)| format!("{{\"style\":\"{}\",\"far\":{},\"strands\":{},\"segments\":{}}}", s, f, v.n_strands, v.n_seg)).collect();
        format!(
            "{{\"view_w\":{:.5},\"enabled\":{},\"style\":\"{}\",\"drawn\":\"{}\",\"segments\":{},\"alpha\":{:.3},\"full_below_m\":{},\"loaded\":[{}]}}",
            self.view_w, self.enabled, self.style, self.drawn, self.drawn_segs, self.layer_alpha, self.full_below_m, loaded.join(",")
        )
    }
}
