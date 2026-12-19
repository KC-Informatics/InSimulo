//! Interactive, landmark-driven poses. tools/motion/articulation.py is authoritative.
//! Slots 11,12/13 and 14/15 are head, wrists and pre-pronation forearms.
//! They are internal dual quaternion indices, independent of anatomy node IDs.
use super::*;
use crate::muscles::{MaterialFrame, MuscleSample};

#[derive(Clone, Debug, Deserialize)]
pub struct Config {
    pub lower: P3,
    pub atlas: P3,
    pub rule: Rule,
    pub limits: [[f64; 2]; 25],
    pub modes: HashMap<String, u32>,
}
type Q = [f64; 4];
fn mul(a: Q, b: Q) -> Q {
    let [x, y, z, w] = a;
    let [i, j, k, l] = b;
    [
        w * i + x * l + y * k - z * j,
        w * j - x * k + y * l + z * i,
        w * k + x * j - y * i + z * l,
        w * l - x * i - y * j - z * k,
    ]
}
fn xyz([x, y, z, _]: Q) -> P3 {
    [x, y, z]
}
fn rot(a: P3, deg: f64) -> Q {
    let (s, c) = (deg.to_radians() * 0.5).sin_cos();
    let [x, y, z] = scale(unit(a), s);
    [x, y, z, c]
}
fn matrix(q: Q) -> M3 {
    let [x, y, z, w] = q;
    [
        [
            1. - 2. * (y * y + z * z),
            2. * (x * y - z * w),
            2. * (x * z + y * w),
        ],
        [
            2. * (x * y + z * w),
            1. - 2. * (x * x + z * z),
            2. * (y * z - x * w),
        ],
        [
            2. * (x * z - y * w),
            2. * (y * z + x * w),
            1. - 2. * (x * x + y * y),
        ],
    ]
}
#[derive(Debug, Clone, Copy)]
pub struct Rig {
    pub frames: [Affine; 16],
    real: [Q; 16],
    dual: [Q; 16],
    pub(super) lift: [f64; 2],
    pub(super) axilla: [f64; 2],
}
impl Rig {
    pub fn new(p: &BodyPose, values: &[f64]) -> Option<Self> {
        let cfg = p.articulation.as_ref()?;
        if values.len() != 25 || !values.iter().all(|x| x.is_finite()) {
            return None;
        }
        let q: [f64; 25] =
            std::array::from_fn(|i| values[i].clamp(cfg.limits[i][0], cfg.limits[i][1]));
        let [x, y, z] = I3;
        let mut r = Self {
            frames: [Affine::ID; 16],
            real: [[0., 0., 0., 1.]; 16],
            dual: [[0.; 4]; 16],
            axilla: [4, 15].map(|i| sstep(15.,37.,q[i])),
            lift: [3, 14].map(|i| sstep(0.,32.,q[i].abs().max(-3.*q[i+1]))),
        };
        let mut joint = |i: usize, parent: usize, pivot: P3, turn: Q| {
            r.real[i] = mul(r.real[parent], turn);
            r.frames[i] = r.frames[parent].compose(&Affine::about(matrix(turn), pivot, pivot));
        };
        let neck = |a: f64, b: f64, c: f64| {
            mul(mul(rot(y, a * q[0]), rot(x, b * q[1])), rot(z, -c * q[2]))
        };
        joint(11, 0, cfg.lower, neck(0.45, 0.72, 0.8));
        joint(11, 11, cfg.atlas, neck(0.55, 0.28, 0.2));
        for i in 0..2 {
            let sg = 1. - 2. * i as f64;
            let (a, l) = (p.arm(i), p.leg(i));
            let v = &q[3 + 11 * i..];
            let limb = |axis, j: usize| {
                mul(
                    mul(rot(x, -v[j]), rot(z, sg * v[j + 1])),
                    rot(axis, sg * v[j + 2]),
                )
            };
            joint(7 + i, 0, a.shoulder, limb(sub(a.elbow, a.shoulder), 0));
            joint(14 + i, 7 + i, a.elbow, rot(x, -v[3]));
            joint(
                9 + i,
                14 + i,
                a.elbow,
                rot(sub(a.wrist, a.elbow), sg * v[4]),
            );
            joint(12 + i, 9 + i, a.wrist, rot(x, -v[5]));
            joint(1 + i, 0, l.hip, limb(sub(l.knee, l.hip), 6));
            joint(3 + i, 1 + i, l.knee, rot(x, v[9]));
            joint(5 + i, 3 + i, l.ankle, rot(x, -v[10]));
        }
        for i in 0..16 {
            let [a, b, c] = r.frames[i].t;
            r.dual[i] = mul([a, b, c, 0.], r.real[i]).map(|x| x * 0.5);
        }
        Some(r)
    }
    pub fn rows(&self, cfg: &Config, rows: &mut [[f32; 4]; GPU_ROWS]) {
        for i in 0..16 {
            rows[60 + i * 2] = self.real[i].map(|v| v as f32);
            rows[61 + i * 2] = self.dual[i].map(|v| v as f32);
        }
        rows[93] = [self.lift[0] as f32,self.lift[1] as f32,self.axilla[0] as f32,self.axilla[1] as f32];
        rows[92] = [
            cfg.lower[1] as f32,
            cfg.atlas[1] as f32,
            cfg.atlas[2] as f32,
            1.,
        ];
    }
}

impl BodyPose {
    pub fn set_angles(&mut self, values: &[f64]) -> bool {
        let Some(r) = Rig::new(self, values) else {
            return false;
        };
        self.live = Some(r);
        true
    }
    pub fn warp(&self, v: P3, mode: u32) -> Affine {
        let Some(r) = &self.live else {
            return Affine::ID;
        };
        if mode <= 8 || mode == 11 {
            return r.frames[mode as usize];
        }
        let cfg = self.articulation.as_ref().unwrap();
        let mut w = [0.; 16];
        if mode == MODE_BLEND {
            w[..12].copy_from_slice(&self.weights(v));
            let t = sstep(
                cfg.lower[1] - 0.012,
                cfg.atlas[1] - 0.021,
                v[1] + 0.28 * (v[2] - cfg.atlas[2]).max(0.),
            );
            w[11] = w[0] * t;
            w[0] -= w[11];
        } else if mode == 9 || mode == 10 {
            w[mode as usize] = 1.;
        } else {
            return Affine::ID;
        }
        for i in 0..2 {
            let u = w[9 + i];
            if u == 0. {
                continue;
            }
            let a = self.arm(i);
            let d = sub(a.wrist, a.elbow);
            let t = dot(sub(v, a.elbow), d) / dot(d, d);
            w[14 + i] = u * (1. - sstep(0.12, 0.92, t));
            w[12 + i] = u * sstep(0.91, 1.09, t);
            w[9 + i] -= w[14 + i] + w[12 + i];
        }
        let (mut q, mut d) = ([0.; 4], [0.; 4]);
        for (i, &a) in w.iter().enumerate() {
            if a == 0. {
                continue;
            }
            for j in 0..4 {
                q[j] += a * r.real[i][j];
                d[j] += a * r.dual[i][j];
            }
        }
        let n = q.iter().map(|x| x * x).sum::<f64>();
        let t = scale(xyz(mul(d, [-q[0], -q[1], -q[2], q[3]])), 2. / n);
        let mut result = Affine { r: matrix(q.map(|a| a / n.sqrt())), t };
        if mode == MODE_BLEND {
            // Post-blend axillary support. Its vertical derivative is
            // positive, and it is shared by picking and material_at.
            let y = result.apply(v);
            let i = usize::from(y[0] < 0.);
            let shoulder = self.arm(i).shoulder;
            let d = y[0].abs() - shoulder[0].abs();
            let h = shoulder[1] - y[1];
            let span = sstep(-0.021,0.055,d)*(1.-sstep(0.056,0.193,d));
            result.t[1] += 0.106*r.axilla[i]*span*sstep(0.012,0.235,h)*(1.-sstep(0.235,0.375,h));
        }
        result
    }
    /// Local differential maps the generated cell neighbourhood. Reject singular folds.
    pub fn material_at(&self, p: P3, mode: u32) -> Option<MaterialFrame> {
        self.live.as_ref()?;
        let f = |v| self.warp(v, mode).apply(v);
        // Rigid head and upper-arm packages have an exact differential.
        // For the neck, forearm and skin use the complete blended map,
        // including the post-blend shoulder displacement.
        let columns = if mode <= 8 || mode == 11 {
            let r = self.warp(p,mode).r;
            std::array::from_fn(|i| std::array::from_fn(|j| r[j][i]))
        } else { I3.map(|u| {
            let d = scale(u, 1e-6);
            scale(sub(f(add(p, d)), f(sub(p, d))), 5e5)
        }) };
        let cross = |[a, b, c]: P3, [x, y, z]: P3| [b * z - c * y, c * x - a * z, a * y - b * x];
        let cof: [P3; 3] =
            std::array::from_fn(|i| cross(columns[(i + 1) % 3], columns[(i + 2) % 3]));
        let det = dot(columns[0], cof[0]);
        if !det.is_finite() || det <= 1e-6 {
            return None;
        }
        Some(MaterialFrame {
            centre: f(p),
            columns,
            inverse: cof.map(|v| scale(v, 1. / det)),
            // No muscle activation or sarcomere estimate in free articulation.
            state: MuscleSample {
                lam_long: 1.,
                ls_um: 0.,
                lf_mm: 0.,
                act: 0.,
                penn_deg: 0.,
                a_band_frac: 0.,
                axis: I3[1],
            },
        })
    }
    pub fn unpose(&self, target: P3, mode: u32) -> Option<P3> {
        let r = self.live.as_ref()?;
        // Try inverse rigid frames as seeds, then invert the same smooth warp.
        let mut x = target;
        let mut best = f64::INFINITY;
        // A raised hand is often in empty space in the rest mesh. There
        // the identity has zero residual too. Prefer distal frames on ties.
        for a in r.frames.iter().rev() {
            let u = a.inverse().apply(target);
            let err = norm(sub(self.warp(u, mode).apply(u), target));
            if err + 1e-9 < best {
                x = u;
                best = err;
            }
        }
        self.unpose_near(target, mode, x)
    }

    /// Inverse near a hit on the posed mesh, to disambiguate folds and
    /// overlapping segments at the same world position.
    pub fn unpose_near(&self, target: P3, mode: u32, mut x: P3) -> Option<P3> {
        self.live.as_ref()?;
        for _ in 0..12 {
            let f = self.material_at(x, mode)?;
            let delta = sub(target, f.centre);
            if norm(delta) < 1e-8 {
                return Some(x);
            }
            x = add(x, f.rest_vector(delta));
        }
        None
    }
}
