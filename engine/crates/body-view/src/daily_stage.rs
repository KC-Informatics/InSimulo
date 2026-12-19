//! A rigid trunk-to-room transform. Render and pick in the existing trunk
//! frame. The supports, normals, camera and rays use the same inverse map.
use super::{v3, Affine, Alloc, Body, CameraState, Draw, InstBody, V3};

struct Prop {
    v: Alloc,
    i: Alloc,
    count: u32,
    origin: [f64; 3],
    colour: [f32; 3],
}
pub(super) struct Stage {
    pub(super) inverse: Affine,
    boxes: Vec<f64>,
    parts: Vec<Prop>,
}
impl Stage {
    pub(super) fn draw(
        &self,
        inst: &mut Vec<InstBody>,
        solid: &mut Vec<Draw>,
        focus: V3,
        d: f64,
    ) -> u64 {
        let mut n = 0;
        for p in &self.parts {
            let [x, y, z] = self.inverse.apply(p.origin);
            let offset = (v3(x, y, z) - focus) / d;
            let idx = inst.len() as u32;
            let [r, g, b] = p.colour;
            inst.push(InstBody([
                offset.x as f32,
                offset.y as f32,
                offset.z as f32,
                (1. / d) as f32,
                r,
                g,
                b,
                1.,
                0.,
                1.,
                0.,
                0.,
                -1.,
                self.inverse.r[2][1] as f32,
                (self.inverse.r[1][1] - 1.) as f32,
                0.,
            ]));
            solid.push(Draw {
                vpage: p.v.page,
                ipage: p.i.page,
                first_index: p.i.start,
                n_idx: p.count,
                base_vertex: p.v.start as i32,
                inst: idx,
            });
            n += (p.count / 3) as u64;
        }
        n
    }
}

impl Body {
    pub(super) fn clear_daily(&mut self) {
        if let Some(scene) = self.pose.daily.take() {
            for p in scene.parts {
                self.gpu.release(p.v, p.i)
            }
            body_core::camera::set_view_tilt(None);
        }
    }
    pub(crate) fn daily_frame(
        &mut self,
        subject: &str,
        angles: &[f64],
        frame: &[f64],
        boxes: &[f64],
    ) -> Option<CameraState> {
        let &[x, y, z, dx, dy, dz, deg, cx, cy, cz, yaw, pitch, width] = frame else {
            return None;
        };
        if self.cur.as_ref()?.name != subject
            || angles.len() != 25
            || boxes.len() > 9 * 48
            || boxes.len() % 9 != 0
            || !frame.iter().all(|v| v.is_finite() && v.abs() <= 180.)
            || !(0.5..=20.).contains(&width)
            || pitch.abs() > 1.5
            || deg.abs() > 100.
            || boxes.chunks_exact(9).any(|s| {
                !s[..3].iter().all(|v| v.is_finite() && v.abs() < 20.)
                    || !s[3..6].iter().all(|v| (0.0001..=20.).contains(v))
                    || !s[6..].iter().all(|v| (0.0..=1.).contains(v))
            })
        {
            return None;
        }
        let limits = &self.pose.data.get(subject)?.articulation.as_ref()?.limits;
        if angles
            .iter()
            .zip(limits)
            .any(|(q, [lo, hi])| !q.is_finite() || *q < lo - 1e-8 || *q > hi + 1e-8)
        {
            return None;
        }
        let (s, c) = deg.to_radians().sin_cos();
        let inverse = Affine::about(
            [[1., 0., 0.], [0., c, -s], [0., s, c]],
            [x, y, z],
            [x + dx, y + dy, z + dz],
        )
        .inverse();
        if !self.apply_angles(angles) {
            return None;
        }
        self.pose.following = None;
        self.pose.release_tilt = None;
        // Centre-only changes (the moving walkway) reuse the GPU buffers.
        let replace = self.pose.daily.as_ref().is_none_or(|p| {
            p.boxes.len() != boxes.len()
                || p.boxes
                    .chunks_exact(9)
                    .zip(boxes.chunks_exact(9))
                    .any(|(a, b)| a[3..] != b[3..])
        });
        if replace {
            self.clear_daily();
            let mut parts = Vec::new();
            for v in boxes.chunks_exact(9) {
                let part = body_core::bike::support_box(
                    [v[0], v[1], v[2]],
                    [v[3], v[4], v[5]],
                    [v[6] as f32, v[7] as f32, v[8] as f32],
                );
                let (a, b) = self.gpu.upload(&part.pos, &part.nrm, &part.idx);
                parts.push(Prop {
                    v: a,
                    i: b,
                    count: part.idx.len() as u32,
                    origin: part.origin,
                    colour: part.colour,
                });
            }
            self.pose.daily = Some(Stage {
                inverse,
                boxes: boxes.to_vec(),
                parts,
            });
        }
        let stage = self.pose.daily.as_mut()?;
        stage.inverse = inverse;
        for (piece, chars) in stage.parts.iter_mut().zip(boxes.chunks_exact(9)) {
            piece.origin = [chars[0], chars[1], chars[2]];
        }
        body_core::camera::set_view_tilt(Some(inverse.r));
        let [a, b, h] = inverse.apply([cx, cy, cz]);
        Some(CameraState::new(v3(a, b, h), yaw, pitch, width))
    }
}
