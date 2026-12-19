//! Section through the material point, using the same transported fibre
//! and the same Step 4A state as the mesh and the camera.
use crate::{detail::Detail, gpu::BodyFrame};
use body_core::{
    camera::CameraState,
    math::v3,
    muscles::MaterialFrame,
    sarcomere::{params, Cell},
};

pub fn section(
    fu: &mut BodyFrame,
    detail: &mut Detail,
    cam: &CameraState,
    aspect: f64,
    node: usize,
    frame: &MaterialFrame,
    axis: [f64; 3],
    cell: Cell,
) {
    let p = params();
    let u = ((28e-6 - cam.w()) / 16e-6).clamp(0., 1.);
    let weight = (u * u * (3. - 2. * u)) as f32;
    let [x, y, z] = axis;
    let fibre = v3(x, y, z).norm();
    let tangent = transport(frame, fibre.arr());
    let dot = |v: [f32; 4]| {
        tangent
            .iter()
            .zip(v)
            .map(|(a, b)| a * b as f64)
            .sum::<f64>()
    };
    let (x, y) = (dot(fu.right), dot(fu.up));
    let len = x.hypot(y);
    let projected = if len > 1e-5 {
        [x / len, y / len]
    } else {
        [0., 1.]
    };
    let origin = detail
        .section_origin
        .filter(|(id, _)| *id == node)
        .map_or(cam.focus, |(_, q)| q);
    detail.section_origin = Some((node, origin));
    let pan = cam.focus - origin;
    // The zero-scroll landmark is a thick-filament crown 600 nm from M.
    // Map deliberate pans from resting material to the moving section.
    let cross: [f64; 3] = std::array::from_fn(|i| {
        -projected[1] * fu.right[i] as f64 + projected[0] * fu.up[i] as f64
    });
    let lateral = transport(frame, pan.arr())
        .iter()
        .zip(cross)
        .map(|(a, b)| a * b)
        .sum::<f64>();
    let dx = (600. + pan.dot(fibre) * 1e9 * cell.ls_um / 2.4) as f32;
    let dy = (lateral * 1e9) as f32;
    detail.section_weight = weight;
    fu.sarc = [
        [
            (cam.w() * 1e9) as f32,
            aspect as f32,
            weight,
            (1000. * cell.ls_um) as f32,
        ],
        [
            cell.phase as f32,
            cell.duty as f32,
            cell.ca_um as f32 / 8.,
            cell.activation as f32,
        ],
        [
            (500. * p.thick_um) as f32,
            (1000. * p.thin_um) as f32,
            (1000. * p.bare_half_um) as f32,
            p.crown_nm as f32,
        ],
        [projected[0] as f32, projected[1] as f32, dx, dy],
        [p.stroke_nm as f32, 0., 0., 0.],
    ];
    if weight > 0.5 {
        detail.readout =
            Some("Longitudinal diagram · Z discs in violet · M line in ivory".to_owned());
    }
}

fn transport(frame: &MaterialFrame, v: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| (0..3).map(|j| frame.columns[j][i] * v[j]).sum())
}
