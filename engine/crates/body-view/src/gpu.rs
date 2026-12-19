//! wgpu renderer: instanced meshes, reversed-Z depth, optional 4x MSAA, WebGPU only.

use body_core::meshes::{self, Mesh};
use wgpu::util::DeviceExt;

pub const DEPTH_FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::Depth32Float;

#[repr(C)]
#[derive(Copy, Clone, bytemuck::Pod, bytemuck::Zeroable)]
pub struct FrameUniform {
    pub view_proj: [f32; 16],
    pub cam: [f32; 4],
    pub fog: [f32; 4],
    pub bg: [f32; 4],
}

/// centre.xyz + lo, half.xyz + hi, quaternion, colour.rgb + variation
#[repr(C)]
#[derive(Copy, Clone, bytemuck::Pod, bytemuck::Zeroable)]
pub struct InstanceRaw(pub [f32; 16]);

pub const MESH_COUNT: usize = 5; // sphere, cube, cylinder, octahedron, low-poly sphere

struct GpuMesh {
    vb: wgpu::Buffer,
    ib: wgpu::Buffer,
    n_idx: u32,
}

pub struct Gpu {
    pub surface: wgpu::Surface<'static>,
    pub device: wgpu::Device,
    pub queue: wgpu::Queue,
    pub config: wgpu::SurfaceConfiguration,
    pub adapter_info: String,
    pub samples: u32,
    pub srgb_surface: bool,
    pipeline: wgpu::RenderPipeline,
    frame_buf: wgpu::Buffer,
    bind_group: wgpu::BindGroup,
    meshes: Vec<GpuMesh>,
    inst_buf: wgpu::Buffer,
    inst_cap: usize,
    depth_view: wgpu::TextureView,
    msaa_view: Option<wgpu::TextureView>,
}

fn make_mesh(device: &wgpu::Device, m: &Mesh, label: &str) -> GpuMesh {
    let vb = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
        label: Some(label),
        contents: bytemuck::cast_slice(&m.verts),
        usage: wgpu::BufferUsages::VERTEX,
    });
    let mut idx = m.idx.clone();
    if idx.len() % 2 == 1 {
        idx.push(0); // index buffers need 4-byte-multiple sizes
    }
    let ib = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
        label: Some(label),
        contents: bytemuck::cast_slice(&idx),
        usage: wgpu::BufferUsages::INDEX,
    });
    GpuMesh { vb, ib, n_idx: m.idx.len() as u32 }
}

fn make_targets(device: &wgpu::Device, w: u32, h: u32, format: wgpu::TextureFormat, samples: u32) -> (wgpu::TextureView, Option<wgpu::TextureView>) {
    let depth = device.create_texture(&wgpu::TextureDescriptor {
        label: Some("depth"),
        size: wgpu::Extent3d { width: w, height: h, depth_or_array_layers: 1 },
        mip_level_count: 1,
        sample_count: samples,
        dimension: wgpu::TextureDimension::D2,
        format: DEPTH_FORMAT,
        usage: wgpu::TextureUsages::RENDER_ATTACHMENT,
        view_formats: &[],
    });
    let msaa = if samples > 1 {
        let t = device.create_texture(&wgpu::TextureDescriptor {
            label: Some("msaa"),
            size: wgpu::Extent3d { width: w, height: h, depth_or_array_layers: 1 },
            mip_level_count: 1,
            sample_count: samples,
            dimension: wgpu::TextureDimension::D2,
            format,
            usage: wgpu::TextureUsages::RENDER_ATTACHMENT,
            view_formats: &[],
        });
        Some(t.create_view(&Default::default()))
    } else {
        None
    };
    (depth.create_view(&Default::default()), msaa)
}

impl Gpu {
    pub async fn new(canvas: web_sys::HtmlCanvasElement, w: u32, h: u32, samples: u32) -> Result<Gpu, String> {
        let instance = wgpu::Instance::new(wgpu::InstanceDescriptor {
            backends: wgpu::Backends::BROWSER_WEBGPU,
            ..wgpu::InstanceDescriptor::new_without_display_handle()
        });
        // Canvas exists only on WebGPU. Keep the CPU tests buildable on native hosts.
        #[cfg(not(target_arch = "wasm32"))]
        let surface: wgpu::Surface<'static> = {
            let _ = canvas;
            Err::<_, String>("The viewer requires a browser canvas".into())?
        };
        #[cfg(target_arch = "wasm32")]
        let surface = instance.create_surface(wgpu::SurfaceTarget::Canvas(canvas)).map_err(|e| format!("create_surface: {e}"))?;
        let adapter = instance
            .request_adapter(&wgpu::RequestAdapterOptions {
                power_preference: wgpu::PowerPreference::HighPerformance,
                compatible_surface: Some(&surface),
                force_fallback_adapter: false,
                ..Default::default()
            })
            .await
            .map_err(|e| format!("request_adapter: {e}"))?;
        let info = adapter.get_info();
        let adapter_info = format!(
            "name='{}' vendor=0x{:04x} device=0x{:04x} type={:?} backend={:?} driver='{}' driver_info='{}'",
            info.name, info.vendor, info.device, info.device_type, info.backend, info.driver, info.driver_info
        );
        let (device, queue) = adapter
            .request_device(&wgpu::DeviceDescriptor { label: Some("kc-body"), required_limits: wgpu::Limits::default(), ..Default::default() })
            .await
            .map_err(|e| format!("request_device: {e}"))?;
        let mut config = surface.get_default_config(&adapter, w, h).ok_or("surface not supported by adapter")?;
        config.present_mode = wgpu::PresentMode::AutoVsync;
        surface.configure(&device, &config);
        let format = config.format;
        let srgb_surface = format.is_srgb();

        let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("kc-body"),
            source: wgpu::ShaderSource::Wgsl(include_str!("shader.wgsl").into()),
        });
        let bgl = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("frame"),
            entries: &[wgpu::BindGroupLayoutEntry {
                binding: 0,
                visibility: wgpu::ShaderStages::VERTEX | wgpu::ShaderStages::FRAGMENT,
                ty: wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Uniform, has_dynamic_offset: false, min_binding_size: None },
                count: None,
            }],
        });
        let layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor { label: Some("pl"), bind_group_layouts: &[Some(&bgl)], immediate_size: 0 });
        let frame_buf = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("frame"),
            size: std::mem::size_of::<FrameUniform>() as u64,
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let bind_group = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("frame"),
            layout: &bgl,
            entries: &[wgpu::BindGroupEntry { binding: 0, resource: frame_buf.as_entire_binding() }],
        });
        let vbl = wgpu::VertexBufferLayout {
            array_stride: 24,
            step_mode: wgpu::VertexStepMode::Vertex,
            attributes: &wgpu::vertex_attr_array![0 => Float32x3, 1 => Float32x3],
        };
        let ibl = wgpu::VertexBufferLayout {
            array_stride: 64,
            step_mode: wgpu::VertexStepMode::Instance,
            attributes: &wgpu::vertex_attr_array![2 => Float32x4, 3 => Float32x4, 4 => Float32x4, 5 => Float32x4],
        };
        let pipeline = device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
            label: Some("kc-body"),
            layout: Some(&layout),
            vertex: wgpu::VertexState { module: &shader, entry_point: Some("vs"), compilation_options: Default::default(), buffers: &[Some(vbl), Some(ibl)] },
            primitive: wgpu::PrimitiveState { topology: wgpu::PrimitiveTopology::TriangleList, cull_mode: Some(wgpu::Face::Back), ..Default::default() },
            depth_stencil: Some(wgpu::DepthStencilState {
                format: DEPTH_FORMAT,
                depth_write_enabled: Some(true),
                depth_compare: Some(wgpu::CompareFunction::Greater), // reversed-Z
                stencil: Default::default(),
                bias: Default::default(),
            }),
            multisample: wgpu::MultisampleState { count: samples, mask: !0, alpha_to_coverage_enabled: false },
            fragment: Some(wgpu::FragmentState {
                module: &shader,
                entry_point: Some("fs"),
                compilation_options: Default::default(),
                targets: &[Some(wgpu::ColorTargetState { format, blend: None, write_mask: wgpu::ColorWrites::ALL })],
            }),
            multiview_mask: None,
            cache: None,
        });
        let meshes = vec![
            make_mesh(&device, &meshes::sphere(14, 24), "sphere"),
            make_mesh(&device, &meshes::cube(), "cube"),
            make_mesh(&device, &meshes::cylinder(24), "cylinder"),
            make_mesh(&device, &meshes::octahedron(), "octa"),
            make_mesh(&device, &meshes::icosphere(1), "sphere-lo"),
        ];
        let inst_cap = 4096;
        let inst_buf = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("instances"),
            size: (inst_cap * 64) as u64,
            usage: wgpu::BufferUsages::VERTEX | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let (depth_view, msaa_view) = make_targets(&device, w, h, format, samples);
        Ok(Gpu { surface, device, queue, config, adapter_info, samples, srgb_surface, pipeline, frame_buf, bind_group, meshes, inst_buf, inst_cap, depth_view, msaa_view })
    }

    pub fn resize(&mut self, w: u32, h: u32) {
        if w == 0 || h == 0 {
            return;
        }
        self.config.width = w;
        self.config.height = h;
        self.surface.configure(&self.device, &self.config);
        let (d, m) = make_targets(&self.device, w, h, self.config.format, self.samples);
        self.depth_view = d;
        self.msaa_view = m;
    }

    /// Draw all instances. `inst` must be grouped by mesh: `counts[i]` consecutive instances use mesh i.
    /// Returns Ok(false) if the frame was skipped (surface outdated / occluded).
    pub fn render(&mut self, fu: &FrameUniform, inst: &[InstanceRaw], counts: &[u32; MESH_COUNT]) -> Result<bool, String> {
        let frame = match self.surface.get_current_texture() {
            wgpu::CurrentSurfaceTexture::Success(f) | wgpu::CurrentSurfaceTexture::Suboptimal(f) => f,
            wgpu::CurrentSurfaceTexture::Outdated | wgpu::CurrentSurfaceTexture::Lost => {
                self.surface.configure(&self.device, &self.config);
                return Ok(false);
            }
            _ => return Ok(false),
        };
        if inst.len() > self.inst_cap {
            self.inst_cap = inst.len().next_power_of_two();
            self.inst_buf = self.device.create_buffer(&wgpu::BufferDescriptor {
                label: Some("instances"),
                size: (self.inst_cap * 64) as u64,
                usage: wgpu::BufferUsages::VERTEX | wgpu::BufferUsages::COPY_DST,
                mapped_at_creation: false,
            });
        }
        self.queue.write_buffer(&self.frame_buf, 0, bytemuck::bytes_of(fu));
        if !inst.is_empty() {
            self.queue.write_buffer(&self.inst_buf, 0, bytemuck::cast_slice(inst));
        }
        let surf_view = frame.texture.create_view(&Default::default());
        let clear = wgpu::Color { r: fu.bg[0] as f64, g: fu.bg[1] as f64, b: fu.bg[2] as f64, a: 1.0 };
        let (view, resolve) = match &self.msaa_view {
            Some(m) => (m, Some(&surf_view)),
            None => (&surf_view, None),
        };
        let mut enc = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("frame") });
        {
            let mut pass = enc.begin_render_pass(&wgpu::RenderPassDescriptor {
                label: Some("main"),
                color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                    view,
                    depth_slice: None,
                    resolve_target: resolve,
                    ops: wgpu::Operations { load: wgpu::LoadOp::Clear(clear), store: wgpu::StoreOp::Store },
                })],
                depth_stencil_attachment: Some(wgpu::RenderPassDepthStencilAttachment {
                    view: &self.depth_view,
                    depth_ops: Some(wgpu::Operations { load: wgpu::LoadOp::Clear(0.0), store: wgpu::StoreOp::Discard }),
                    stencil_ops: None,
                }),
                timestamp_writes: None,
                occlusion_query_set: None,
                multiview_mask: None,
            });
            pass.set_pipeline(&self.pipeline);
            pass.set_bind_group(0, &self.bind_group, &[]);
            pass.set_vertex_buffer(1, self.inst_buf.slice(..));
            let mut first = 0u32;
            for (i, &n) in counts.iter().enumerate() {
                if n == 0 {
                    continue;
                }
                let m = &self.meshes[i];
                pass.set_vertex_buffer(0, m.vb.slice(..));
                pass.set_index_buffer(m.ib.slice(..), wgpu::IndexFormat::Uint16);
                pass.draw_indexed(0..m.n_idx, 0, first..first + n);
                first += n;
            }
        }
        self.queue.submit([enc.finish()]);
        self.queue.present(frame);
        Ok(true)
    }
}

// ---------------------------------------------------------------------------------------------------------------
// E2: anatomy renderer (arena-batched meshes, opaque + ghost pipelines)

use body_core::arena::{Alloc, Arena};

pub const VERT_PAGE: u32 = 1 << 21; // 2M vertices: 24 MB pos + 24 MB normals
pub const IDX_PAGE: u32 = 1 << 22; // 4M indices: 16 MB

#[repr(C)]
#[derive(Copy, Clone, bytemuck::Pod, bytemuck::Zeroable)]
pub struct BodyFrame {
    pub view_proj: [f32; 16],
    pub cam: [f32; 4],
    pub right: [f32; 4],
    pub up: [f32; 4],
    pub fwd: [f32; 4],
    pub params: [f32; 4],
    pub bg: [f32; 4],
    /// skin colour (linear rgb) + gloss per body site 0..20 for the current tone (site 0 = unassigned)
    pub tint: [[f32; 4]; 21],
    /// hair colour (linear rgb) for generated shafts; skin colour at the focus (linear rgb) for epidermal cells / melanocytes
    pub hair: [f32; 4],
    pub epi: [f32; 4],
    /// focus in body space (m) and d (m per render unit): body position = focus + render position * d
    pub focus: [f32; 4],
    /// diffuse mean free path of light in the skin, r g b (mm)
    pub sss: [f32; 4],
    /// per body site: furrow network spacing (mm), furrow depth (um), Beckmann roughness m, unused
    pub surf: [[f32; 4]; 21],
    /// face colour zones: centre (body space, m) + radius (m); CIELAB offset dL da db + unused
    pub zone: [[f32; 4]; 12],
    pub zlab: [[f32; 4]; 12],
    /// organ interior fog: linear RGB + rate k (1 / render_units); w == 0 disables fog
    pub fog: [f32; 4],
    /// heart beat (heart.rs rows, common.wgsl heart_disp); row 6 w (gate radius) == 0 = still
    pub heart: [[f32; 4]; 7],
    /// the body seated on the exercise bike (body_core::pose::BodyPose::gpu_rows, common.wgsl pose_body); row 55 w == 0
    /// = standing (nothing posed)
    pub pose: [[f32; 4]; body_core::pose::GPU_ROWS],
    pub muscles: [[f32;4]; body_core::muscles::MUSCLE_GPU_ROWS],
    pub transport: [[f32;4];6],
    pub sarc: [[f32;4];5],
    pub breath: [[f32;4];2],
    pub wardrobe: [f32;4],
    /// Tone-dependent chest pigment (linear RGB), enabled only on male_ref.
    pub areola: [f32;4],
    pub age_skin: [f32; 4],
    pub age_finish: [f32; 4],
}

const _: () = {
    assert!(std::mem::offset_of!(BodyFrame, age_skin) == 4176);
    assert!(std::mem::offset_of!(BodyFrame, age_finish) == 4192);
    assert!(std::mem::size_of::<BodyFrame>() == 4208);
};

/// offset.xyz + scale, colour.rgb + alpha(ghost weight), band lo, band hi, highlight, material flag (1 skin, 2 heart,
/// 3 vessel near the heart), pose mode (body_core::pose: 0 trunk / not posed, 1..11 rigid segment, 12 blend, 13 bike), 0, 0, 0
#[repr(C)]
#[derive(Copy, Clone, bytemuck::Pod, bytemuck::Zeroable)]
pub struct InstBody(pub [f32; 16]);
pub const INST_BODY_BYTES: usize = std::mem::size_of::<InstBody>();

#[derive(Copy, Clone, Debug)]
pub struct Draw {
    pub vpage: u32,
    pub ipage: u32,
    pub first_index: u32,
    pub n_idx: u32,
    pub base_vertex: i32,
    pub inst: u32,
}

pub struct BodyGpu {
    device: wgpu::Device,
    queue: wgpu::Queue,
    effects: crate::skin_impact::Effects,
    pub varena: Arena,
    pub iarena: Arena,
    pos_bufs: Vec<wgpu::Buffer>,
    nrm_bufs: Vec<wgpu::Buffer>,
    idx_bufs: Vec<wgpu::Buffer>,
    solid: wgpu::RenderPipeline,
    ghost: wgpu::RenderPipeline,
    frame_buf: wgpu::Buffer,
    pub(crate) bind_group: wgpu::BindGroup,
    pub(crate) frame_bgl: wgpu::BindGroupLayout,
    inst_buf: wgpu::Buffer,
    inst_cap: usize,
}

impl BodyGpu {
    pub fn new(g: &Gpu) -> BodyGpu {
        let device = g.device.clone();
        let queue = g.queue.clone();
        let format = g.config.format;
        let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("kc-body-mesh"),
            source: wgpu::ShaderSource::Wgsl(concat!(include_str!("common.wgsl"), include_str!("mesh.wgsl")).into()),
        });
        let bgl = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("body-frame"),
            entries: &[wgpu::BindGroupLayoutEntry {
                binding: 0,
                visibility: wgpu::ShaderStages::VERTEX_FRAGMENT | wgpu::ShaderStages::COMPUTE,
                ty: wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Uniform, has_dynamic_offset: false, min_binding_size: None },
                count: None,
            }, wgpu::BindGroupLayoutEntry {
                binding: 1,
                visibility: wgpu::ShaderStages::FRAGMENT,
                ty: wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Uniform, has_dynamic_offset: false, min_binding_size: None },
                count: None,
            }],
        });
        let layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor { label: Some("body-pl"), bind_group_layouts: &[Some(&bgl)], immediate_size: 0 });
        let frame_buf = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("body-frame"),
            size: std::mem::size_of::<BodyFrame>() as u64,
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let effects = crate::skin_impact::Effects::new(g, &shader, &layout);
        let bind_group = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("body-frame"),
            layout: &bgl,
            entries: &[
                wgpu::BindGroupEntry { binding: 0, resource: frame_buf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 1, resource: effects.uniform.as_entire_binding() },
            ],
        });
        let pos_l = wgpu::VertexBufferLayout { array_stride: 12, step_mode: wgpu::VertexStepMode::Vertex, attributes: &wgpu::vertex_attr_array![0 => Float32x3] };
        let nrm_l = wgpu::VertexBufferLayout { array_stride: 12, step_mode: wgpu::VertexStepMode::Vertex, attributes: &wgpu::vertex_attr_array![1 => Float32x3] };
        let inst_l = wgpu::VertexBufferLayout {
            array_stride: INST_BODY_BYTES as u64,
            step_mode: wgpu::VertexStepMode::Instance,
            attributes: &wgpu::vertex_attr_array![2 => Float32x4, 3 => Float32x4, 4 => Float32x4, 5 => Float32x4],
        };
        let mk = |label: &str, fs: &str, ghost: bool| {
            device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
                label: Some(label),
                layout: Some(&layout),
                vertex: wgpu::VertexState {
                    module: &shader,
                    entry_point: Some("vs"),
                    compilation_options: Default::default(),
                    buffers: &[Some(pos_l.clone()), Some(nrm_l.clone()), Some(inst_l.clone())],
                },
                // no culling: many source meshes are open or double-walled; the shader lights the back face like a front face
                primitive: wgpu::PrimitiveState { topology: wgpu::PrimitiveTopology::TriangleList, cull_mode: None, ..Default::default() },
                depth_stencil: Some(wgpu::DepthStencilState {
                    format: DEPTH_FORMAT,
                    depth_write_enabled: Some(!ghost),
                    depth_compare: Some(wgpu::CompareFunction::Greater),
                    stencil: Default::default(),
                    bias: Default::default(),
                }),
                multisample: wgpu::MultisampleState { count: g.samples, mask: !0, alpha_to_coverage_enabled: false },
                fragment: Some(wgpu::FragmentState {
                    module: &shader,
                    entry_point: Some(fs),
                    compilation_options: Default::default(),
                    targets: &[Some(wgpu::ColorTargetState {
                        format,
                        blend: if ghost {
                            Some(wgpu::BlendState {
                                color: wgpu::BlendComponent { src_factor: wgpu::BlendFactor::One, dst_factor: wgpu::BlendFactor::OneMinusSrcAlpha, operation: wgpu::BlendOperation::Add },
                                alpha: wgpu::BlendComponent { src_factor: wgpu::BlendFactor::One, dst_factor: wgpu::BlendFactor::OneMinusSrcAlpha, operation: wgpu::BlendOperation::Add },
                            })
                        } else {
                            None
                        },
                        write_mask: wgpu::ColorWrites::ALL,
                    })],
                }),
                multiview_mask: None,
                cache: None,
            })
        };
        let solid = mk("body-solid", "fs_solid", false);
        let ghost = mk("body-ghost", "fs_ghost", true);
        let inst_cap = 4096;
        let inst_buf = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("body-instances"),
            size: (inst_cap * INST_BODY_BYTES) as u64,
            usage: wgpu::BufferUsages::VERTEX | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        BodyGpu {
            device,
            queue,
            effects,
            varena: Arena::new(VERT_PAGE),
            iarena: Arena::new(IDX_PAGE),
            pos_bufs: vec![],
            nrm_bufs: vec![],
            idx_bufs: vec![],
            solid,
            ghost,
            frame_buf,
            bind_group,
            frame_bgl: bgl,
            inst_buf,
            inst_cap,
        }
    }

    /// Bytes of GPU memory reserved by the arena pages (what the memory cap is compared against is `used_bytes`).
    pub fn reserved_bytes(&self) -> u64 {
        self.varena.capacity() * 24 + self.iarena.capacity() * 4
    }
    /// Bytes holding live meshes.
    pub fn used_bytes(&self) -> u64 {
        self.varena.used() * 24 + self.iarena.used() * 4
    }

    /// Upload one mesh (positions, normals, u32 indices relative to the mesh). Writes in one go; the caller budgets.
    pub fn upload(&mut self, pos: &[f32], nrm: &[f32], idx: &[u32]) -> (Alloc, Alloc) {
        let nv = (pos.len() / 3) as u32;
        let v = self.varena.alloc(nv);
        let i = self.iarena.alloc(idx.len() as u32);
        while self.pos_bufs.len() < self.varena.pages() {
            let cap = self.varena.page_cap(self.pos_bufs.len()) as u64;
            let mk = |label: &str, dev: &wgpu::Device| {
                dev.create_buffer(&wgpu::BufferDescriptor { label: Some(label), size: cap * 12, usage: wgpu::BufferUsages::VERTEX | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false })
            };
            self.pos_bufs.push(mk("pos-page", &self.device));
            self.nrm_bufs.push(mk("nrm-page", &self.device));
        }
        while self.idx_bufs.len() < self.iarena.pages() {
            let cap = self.iarena.page_cap(self.idx_bufs.len()) as u64;
            self.idx_bufs.push(self.device.create_buffer(&wgpu::BufferDescriptor {
                label: Some("idx-page"),
                size: cap * 4,
                usage: wgpu::BufferUsages::INDEX | wgpu::BufferUsages::COPY_DST,
                mapped_at_creation: false,
            }));
        }
        self.queue.write_buffer(&self.pos_bufs[v.page as usize], v.start as u64 * 12, bytemuck::cast_slice(pos));
        self.queue.write_buffer(&self.nrm_bufs[v.page as usize], v.start as u64 * 12, bytemuck::cast_slice(nrm));
        self.queue.write_buffer(&self.idx_bufs[i.page as usize], i.start as u64 * 4, bytemuck::cast_slice(idx));
        (v, i)
    }

    pub fn release(&mut self, v: Alloc, i: Alloc) {
        self.varena.free(v);
        self.iarena.free(i);
    }
}

impl Gpu {
    /// Draw the anatomy: opaque draws (dithered fades), then ghost draws (blended, back to front by caller's order).
    /// Returns the number of draw calls issued, or None if the frame was skipped.
    pub fn render_body(&mut self, b: &mut BodyGpu, fu: &BodyFrame, inst: &[InstBody], solid: &[Draw], ghost: &[Draw], detail: Option<&mut crate::detail::Detail>) -> Option<u32> {
        let frame = match self.surface.get_current_texture() {
            wgpu::CurrentSurfaceTexture::Success(f) | wgpu::CurrentSurfaceTexture::Suboptimal(f) => f,
            wgpu::CurrentSurfaceTexture::Outdated | wgpu::CurrentSurfaceTexture::Lost => {
                self.surface.configure(&self.device, &self.config);
                return None;
            }
            _ => return None,
        };
        if inst.len() > b.inst_cap {
            b.inst_cap = inst.len().next_power_of_two();
            b.inst_buf = self.device.create_buffer(&wgpu::BufferDescriptor {
                label: Some("body-instances"),
                size: (b.inst_cap * INST_BODY_BYTES) as u64,
                usage: wgpu::BufferUsages::VERTEX | wgpu::BufferUsages::COPY_DST,
                mapped_at_creation: false,
            });
        }
        let effects = b.effects.prepare(&self.queue);
        self.queue.write_buffer(&b.frame_buf, 0, bytemuck::bytes_of(fu));
        if !inst.is_empty() {
            self.queue.write_buffer(&b.inst_buf, 0, bytemuck::cast_slice(inst));
        }
        let surf_view = frame.texture.create_view(&Default::default());
        let clear = wgpu::Color { r: fu.bg[0] as f64, g: fu.bg[1] as f64, b: fu.bg[2] as f64, a: 1.0 };
        let (view, resolve) = match &self.msaa_view {
            Some(m) => (m, Some(&surf_view)),
            None => (&surf_view, None),
        };
        let mut enc = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("body-frame") });
        let mut calls = 0u32;
        let mut detail = detail;
        if let Some(dt) = detail.as_deref_mut() {
            dt.prepare(&self.queue);
            dt.clear_depths(&mut enc);
            dt.hair.prepare();
            dt.flow.prepare(&mut enc, &b.bind_group);
        }
        {
            let mut pass = enc.begin_render_pass(&wgpu::RenderPassDescriptor {
                label: Some("body-main"),
                color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                    view,
                    depth_slice: None,
                    resolve_target: resolve,
                    ops: wgpu::Operations { load: wgpu::LoadOp::Clear(clear), store: wgpu::StoreOp::Store },
                })],
                depth_stencil_attachment: Some(wgpu::RenderPassDepthStencilAttachment {
                    view: &self.depth_view,
                    depth_ops: Some(wgpu::Operations { load: wgpu::LoadOp::Clear(0.0), store: wgpu::StoreOp::Discard }),
                    stencil_ops: None,
                }),
                timestamp_writes: None,
                occlusion_query_set: None,
                multiview_mask: None,
            });
            pass.set_bind_group(0, &b.bind_group, &[]);
            pass.set_vertex_buffer(2, b.inst_buf.slice(..));
            for (pi, (pipe, list)) in [(&b.solid, solid), (&b.ghost, ghost)].into_iter().enumerate() {
                if pi == 1 {
                    // generated tissue is opaque: drawn after the opaque anatomy, before the translucent shells
                    if let Some(dt) = detail.as_deref() {
                        calls += dt.draw(&mut pass, &b.bind_group);
                        calls += dt.hair.draw(&mut pass, &b.bind_group);
                    }
                }
                if list.is_empty() {
                    continue;
                }
                pass.set_pipeline(pipe);
                let (mut vp, mut ip) = (u32::MAX, u32::MAX);
                for d in list {
                    if d.vpage != vp {
                        pass.set_vertex_buffer(0, b.pos_bufs[d.vpage as usize].slice(..));
                        pass.set_vertex_buffer(1, b.nrm_bufs[d.vpage as usize].slice(..));
                        vp = d.vpage;
                    }
                    if d.ipage != ip {
                        pass.set_index_buffer(b.idx_bufs[d.ipage as usize].slice(..), wgpu::IndexFormat::Uint32);
                        ip = d.ipage;
                    }
                    pass.draw_indexed(d.first_index..d.first_index + d.n_idx, d.base_vertex, d.inst..d.inst + 1);
                    calls += 1;
                }
            }
            if effects > 0 {
                pass.set_pipeline(&b.effects.pipe);
                pass.set_bind_group(0, &b.bind_group, &[]);
                pass.set_vertex_buffer(0, b.effects.vertices.slice(..));
                pass.draw(0..effects, 0..1);
                calls += 1;
            }
            // blood flow: blended over the finished anatomy (x-ray) or depth tested against it
            if let Some(dt) = detail.as_deref() {
                calls += dt.flow.draw(&mut pass, &b.bind_group);
                if fu.sarc[0][2] > 0. {
                    calls += dt.draw_sarcomere(&mut pass, &b.bind_group);
                }
            }
        }
        if let Some(dt) = detail { dt.copy_depths(&mut enc); }
        self.queue.submit([enc.finish()]);
        self.queue.present(frame);
        Some(calls)
    }
}
