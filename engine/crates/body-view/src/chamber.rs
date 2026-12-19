//! Organ-scale display only. The source valve packages and the myocardial
//! generators remain authoritative at tissue scale.
use body_core::chambers::Cycle;

pub struct Pump {
    pipeline: wgpu::RenderPipeline,
    buffer: wgpu::Buffer,
    group: wgpu::BindGroup,
}

impl Pump {
    pub fn new(device:&wgpu::Device, frame:&wgpu::BindGroupLayout, format:wgpu::TextureFormat, samples:u32) -> Self {
        let shader=device.create_shader_module(wgpu::ShaderModuleDescriptor{
            label:Some("heart chambers"),
            source:wgpu::ShaderSource::Wgsl(concat!(include_str!("common.wgsl"),include_str!("chamber.wgsl")).into()),
        });
        let layout=device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor{
            label:Some("chamber clock"), entries:&[wgpu::BindGroupLayoutEntry{
                binding:0, visibility:wgpu::ShaderStages::VERTEX,
                ty:wgpu::BindingType::Buffer{ty:wgpu::BufferBindingType::Uniform,has_dynamic_offset:false,min_binding_size:None},
                count:None,
            }],
        });
        let pl=device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor{
            label:Some("chamber"), bind_group_layouts:&[Some(frame),Some(&layout)], immediate_size:0,
        });
        let pipeline=device.create_render_pipeline(&wgpu::RenderPipelineDescriptor{
            label:Some("chamber"),layout:Some(&pl),
            vertex:wgpu::VertexState{module:&shader,entry_point:Some("cardiac_vs"),compilation_options:Default::default(),buffers:&[]},
            primitive:wgpu::PrimitiveState{cull_mode:None,..Default::default()},
            depth_stencil:Some(wgpu::DepthStencilState{
                format:crate::gpu::DEPTH_FORMAT,depth_write_enabled:Some(true),
                depth_compare:Some(wgpu::CompareFunction::Greater),stencil:Default::default(),bias:Default::default(),
            }),
            multisample:wgpu::MultisampleState{count:samples,..Default::default()},
            fragment:Some(wgpu::FragmentState{
                module:&shader,entry_point:Some("cardiac_fs"),compilation_options:Default::default(),
                targets:&[Some(wgpu::ColorTargetState{format,blend:None,write_mask:wgpu::ColorWrites::ALL})],
            }),multiview_mask:None,cache:None,
        });
        let buffer=device.create_buffer(&wgpu::BufferDescriptor{
            label:Some("four valves"),size:4*8*16, usage:wgpu::BufferUsages::UNIFORM|wgpu::BufferUsages::COPY_DST,mapped_at_creation:false,
        });
        let group=device.create_bind_group(&wgpu::BindGroupDescriptor{
            label:Some("valve data"),layout:&layout,
            entries:&[wgpu::BindGroupEntry{binding:0,resource:buffer.as_entire_binding()}],
        });
        Self{pipeline,buffer,group}
    }

    pub fn update(&self,queue:&wgpu::Queue,cycle:&Cycle,phase:f32,alpha:[f32;4],blood:f32,xray:bool,target:Option<usize>) {
        let row=|a:[f32;3],k:f32|[a[0],a[1],a[2],k];
        let ports:[[ [f32;4];8];4]=std::array::from_fn(|i|{
            let v=&cycle.valves[i];
            let showing=target.is_none_or(|id|id==i);
            let sheet=if !showing {0.} else if xray {1.} else {alpha[i]};
            [row(v.centre,if i==0 {2.} else {3.}),row(v.u,sheet),row(v.v,if showing {blood} else {0.}),
             row(v.normal,xray as u8 as f32),row(v.start,0.),row(v.end,0.),row(v.bend,0.),row(v.at(phase),(i>=2) as u8 as f32)]
        });
        queue.write_buffer(&self.buffer,0,bytemuck::cast_slice(&ports));
    }

    pub fn draw(&self,pass:&mut wgpu::RenderPass<'_>,frame:&wgpu::BindGroup){
        pass.set_pipeline(&self.pipeline);
        pass.set_bind_group(0,frame,&[]);
        pass.set_bind_group(1,&self.group,&[]);
        pass.draw(0..6*(72*10 + 5*4*4*8),0..4);
    }
}
