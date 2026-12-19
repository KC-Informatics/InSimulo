//! Only the visible surface annotation changes. The anatomical tile,
//! oxygen tags, cell picks and worker-generated baseline remain immutable.
use body_core::flora_profile::{FloraProfile, COLOURS};
use body_core::gen::{
    geom,
    kidney_tissue::{push_tube, tube_batch},
};
use wgpu::util::DeviceExt;

pub struct Sample {
    pub buffers: Option<(wgpu::Buffer, wgpu::Buffer, u32)>,
    pub picks: Vec<f32>,
    pub counts: [u32; 9],
}
impl Sample {
    pub fn new(
        device: &wgpu::Device,
        profile: &FloraProfile,
        niche: usize,
        tile: [i64; 3],
        sites: &[f32],
    ) -> Self {
        let mut b = tube_batch(crate::tissue_finish::FLORA, None);
        let mut counts = [0; 9];
        let mut picks = Vec::new();
        for (i, g, j) in profile.sample(niche, sites.len() / 4, tile) {
            let slot = &sites[4 * i..4 * i + 4];
            // A glyph is a visual sample, not species-level morphology. Keep
            // its original apical centre. Additional glyphs share the same site.
            let a = 2.399963229728653 * (i + 1) as f64;
            let radius = if g == 6 || g == 7 { 0.48e-6 } else { 0.37e-6 };
            let length = if g == 6 || g == 7 { 0.12e-6 } else { 0.55e-6 };
            let side = match j {
                0 => 0.,
                1 => 0.87e-6,
                _ => -0.87e-6,
            };
            let c = [
                slot[0] as f64 - side * a.sin(),
                slot[1] as f64 + side * a.cos(),
                slot[2] as f64,
            ];
            let p = |d: f64| [c[0] + d * a.cos(), c[1] + d * a.sin(), c[2]];
            let rgb = COLOURS[g];
            let channel = |n: u32, bits: u32| {
                let x = ((rgb >> n) & 255) as f64 / 255.;
                (x.powf(2.2) * bits as f64).round() as u32
            };
            let colour = 1000 + (channel(16, 31) << 11) + (channel(8, 63) << 5) + channel(0, 31);
            push_tube(
                &mut b,
                &[p(-length), p(length)],
                radius,
                [0.; 3],
                [colour as f64, 0., 0., 0.],
                0.,
            );
            b.mark_tube_ends(3);
            counts[g] += 1;
            picks.extend([
                c[0] as f32,
                c[1] as f32,
                c[2] as f32,
                (length + radius) as f32,
            ]);
        }
        let buffers = if b.count == 0 {
            None
        } else {
            let (v, i) = geom::expand_tubes_lod(&b, 6, 0.15e-6, true);
            let buf = |contents: &[u8], usage| {
                device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                    label: Some("live surface flora"),
                    contents,
                    usage,
                })
            };
            Some((
                buf(bytemuck::cast_slice(&v), wgpu::BufferUsages::VERTEX),
                buf(bytemuck::cast_slice(&i), wgpu::BufferUsages::INDEX),
                i.len() as u32,
            ))
        };
        Self {
            buffers,
            picks,
            counts,
        }
    }
}
