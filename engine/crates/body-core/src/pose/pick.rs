use super::{Affine, BodyPose, N_SEG};
use crate::math::{v3, V3};
use crate::meshproc::MeshCpu;

struct PickSupport {
    segment: usize,
    centre: [f64; 3],
    radius: [f64; 3],
}

impl PickSupport {
    fn intersects(group: &[Self], transforms: &[Affine; N_SEG], origin: V3, direction: V3, limit: f64) -> bool {
        let mut lower = [f64::MAX; 3];
        let mut upper = [f64::MIN; 3];
        for support in group {
            let transform = &transforms[support.segment];
            let centre = transform.apply(support.centre);
            for axis in 0..3 {
                let row = transform.r[axis];
                let radius = row[0].abs() * support.radius[0] + row[1].abs() * support.radius[1]
                    + row[2].abs() * support.radius[2] + 1e-5;
                lower[axis] = lower[axis].min(centre[axis] - radius);
                upper[axis] = upper[axis].max(centre[axis] + radius);
            }
        }
        let probe = MeshCpu {
            origin, bmin: v3(lower[0], lower[1], lower[2]), bmax: v3(upper[0], upper[1], upper[2]),
            pos: vec![], idx: vec![], bvh: vec![],
        };
        probe.box_span(origin, direction).is_some_and(|(start, _)| start <= limit)
    }
}

/// CPU copy of a blended mesh posed at `theta` (for picking), with its rest vertices' sparse blend weights.
pub struct PosedMesh {
    mode: u32,
    pub theta: f64,
    rest: Vec<f64>,
    /// per vertex: start into `ws` (n + 1 entries)
    wi: Vec<u32>,
    ws: Vec<(u8, f32)>,
    groups: Vec<Vec<PickSupport>>,
    pub cpu: MeshCpu,
}

impl PosedMesh {
    /// `mode`: MODE_BLEND (weights per vertex) or a forearm segment (9 / 10: rigid, but the grip bends / twists it)
    pub fn new(p: &BodyPose, src: &MeshCpu, mode: u32) -> PosedMesh {
        let n = src.pos.len() / 3;
        let mut rest = Vec::with_capacity(3 * n);
        let mut wi = Vec::with_capacity(n + 1);
        let mut ws = Vec::with_capacity(2 * n);
        for v in src.pos.chunks_exact(3) {
            let x = [src.origin.x + v[0] as f64, src.origin.y + v[1] as f64, src.origin.z + v[2] as f64];
            rest.extend_from_slice(&x);
            wi.push(ws.len() as u32);
            if (mode as usize) < N_SEG {
                ws.push((mode as u8, 1.0));
                continue;
            }
            for (k, w) in p.weights(x).iter().enumerate() {
                if *w > 1e-9 {
                    ws.push((k as u8, *w as f32));
                }
            }
        }
        wi.push(ws.len() as u32);
        let cpu = MeshCpu { origin: src.origin, bmin: src.bmin, bmax: src.bmax, pos: src.pos.clone(), idx: src.idx.clone(), bvh: src.bvh.clone() };
        let mut mesh = PosedMesh { mode, theta: f64::NAN, rest, wi, ws, cpu, groups: vec![] };
        mesh.groups = src.idx.chunks(3 * 128).map(|indices| mesh.supports(p, indices)).collect();
        mesh
    }
    fn supports(&self, pose: &BodyPose, indices: &[u32]) -> Vec<PickSupport> {
        let mut lower = [[f64::MAX; 3]; N_SEG];
        let mut upper = [[f64::MIN; 3]; N_SEG];
        for &index in indices {
            let vertex = index as usize;
            let point = [self.rest[3 * vertex], self.rest[3 * vertex + 1], self.rest[3 * vertex + 2]];
            for &(key, _) in &self.ws[self.wi[vertex] as usize..self.wi[vertex + 1] as usize] {
                let segment = key as usize;
                let local = if segment == 9 || segment == 10 { pose.hand(segment - 9, point, None).0 } else { point };
                for axis in 0..3 {
                    lower[segment][axis] = lower[segment][axis].min(local[axis]);
                    upper[segment][axis] = upper[segment][axis].max(local[axis]);
                }
            }
        }
        (0..N_SEG).filter(|&segment| lower[segment][0] <= upper[segment][0]).map(|segment| PickSupport {
            segment,
            centre: std::array::from_fn(|axis| (upper[segment][axis] + lower[segment][axis]) * 0.5),
            radius: std::array::from_fn(|axis| (upper[segment][axis] - lower[segment][axis]) * 0.5),
        }).collect()
    }
    /// Seed the inverse at a neighbouring vertex on this exact BVH.
    /// Called only on entry into a moving structure.
    pub fn rest_seed(&self, hit: V3) -> Option<[f64; 3]> {
        let p = hit - self.cpu.origin;
        let mut best = f64::INFINITY;
        let mut seed = None;
        for (i, v) in self.cpu.pos.chunks_exact(3).enumerate() {
            let d = (p.x - v[0] as f64).powi(2) + (p.y - v[1] as f64).powi(2) + (p.z - v[2] as f64).powi(2);
            if d < best {
                seed = Some([self.rest[3*i],self.rest[3*i+1],self.rest[3*i+2]]);
                best = d;
            }
        }
        seed
    }

    pub fn might_hit(&self, transforms: &[Affine; N_SEG], origin: V3, direction: V3, limit: f64) -> bool {
        self.groups.iter().any(|group| PickSupport::intersects(group, transforms, origin, direction, limit))
    }

    pub fn pose(&mut self, p: &BodyPose, rel: &[Affine; N_SEG], theta: f64) {
        self.pose_with_muscle(p, rel, theta, None)
    }

    pub fn pose_with_muscle(&mut self, p: &BodyPose, rel: &[Affine; N_SEG], theta: f64, muscle: Option<(&crate::muscles::MuscleEntry, f64)>) {
        let o = self.cpu.origin;
        let (mut lo, mut hi) = ([f64::MAX; 3], [f64::MIN; 3]);
        for v in 0..self.wi.len() - 1 {
            let x = [self.rest[3 * v], self.rest[3 * v + 1], self.rest[3 * v + 2]];
            let x = match muscle {
                Some((entry, stretch)) => crate::muscles::deform_belly(x, entry.p0, entry.axis, entry.length_m, stretch, None).0,
                None => x,
            };
            let mut q = [0.0f64; 3];
            if p.live.is_some() {
                q = p.warp(x, self.mode).apply(x);
            } else {
            for &(k, w) in &self.ws[self.wi[v] as usize..self.wi[v + 1] as usize] {
                let xk = if k == 9 || k == 10 { p.hand(k as usize - 9, x, None).0 } else { x };
                let y = rel[k as usize].apply(xk);
                for j in 0..3 {
                    q[j] += w as f64 * y[j];
                }
            }
            }
            for j in 0..3 {
                lo[j] = lo[j].min(q[j]);
                hi[j] = hi[j].max(q[j]);
            }
            self.cpu.pos[3 * v] = (q[0] - o.x) as f32;
            self.cpu.pos[3 * v + 1] = (q[1] - o.y) as f32;
            self.cpu.pos[3 * v + 2] = (q[2] - o.z) as f32;
        }
        crate::meshproc::refit_bvh(&self.cpu.pos, &self.cpu.idx, &mut self.cpu.bvh);
        self.cpu.bmin = v3(lo[0], lo[1], lo[2]);
        self.cpu.bmax = v3(hi[0], hi[1], hi[2]);
        self.theta = theta;
    }
}
