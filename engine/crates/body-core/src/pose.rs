//! A body seated on the generic exercise bike (docs/MOTION.md step 3): segment transforms and the soft-tissue blend rule.
//!
//! Port of `tools/motion/pose.py` (the master copy); reads `data/routes/motion/<subject>_pose.json` (written by
//! `pose.py --export`). `tests/pose_parity.rs` checks this port against points posed by the Python within 0.1 mm, and
//! `body-view/src/common.wgsl` (`pose_body`, `pose_dir`) does the same arithmetic on the GPU from `gpu_rows`.
//!
//! Frames: the viewer draws in the TRUNK frame - the trunk (with every organ) does not move; legs, arms and the bike
//! are placed relative to it: `rel(theta) = inverse(trunk world) o world(theta)`. Segments (= pose mode of a rigid
//! package): 0 trunk, 1 thigh_l, 2 thigh_r, 3 shank_l, 4 shank_r, 5 foot_l, 6 foot_r, 7 upperarm_l, 8 upperarm_r,
//! 9 forearm_l, 10 forearm_r, 11 crank; mode 12 = blend (weights by the rule), 13 = bike (fixed in the world).
use serde::Deserialize;
use std::collections::HashMap;

pub mod pick;
pub mod articulation;

pub const N_SEG: usize = 12;
pub const MODE_BLEND: u32 = 12;
pub const MODE_BIKE: u32 = 13;
/// rows of vec4 handed to the shader (see `gpu_rows`)
pub const GPU_ROWS: usize = 94;

pub type M3 = [[f64; 3]; 3];
pub type P3 = [f64; 3];

#[derive(Clone, Copy, Debug)]
pub struct Affine {
    pub r: M3,
    pub t: P3,
}

fn mv(r: &M3, v: P3) -> P3 {
    [r[0][0] * v[0] + r[0][1] * v[1] + r[0][2] * v[2], r[1][0] * v[0] + r[1][1] * v[1] + r[1][2] * v[2], r[2][0] * v[0] + r[2][1] * v[1] + r[2][2] * v[2]]
}
fn mm(a: &M3, b: &M3) -> M3 {
    let mut o = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            o[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
        }
    }
    o
}
fn tr(a: &M3) -> M3 {
    [[a[0][0], a[1][0], a[2][0]], [a[0][1], a[1][1], a[2][1]], [a[0][2], a[1][2], a[2][2]]]
}
fn add(a: P3, b: P3) -> P3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn sub(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn scale(a: P3, s: f64) -> P3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn norm(a: P3) -> f64 {
    dot(a, a).sqrt()
}
fn unit(a: P3) -> P3 {
    scale(a, 1.0 / norm(a))
}
const I3: M3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

impl Affine {
    pub const ID: Affine = Affine { r: I3, t: [0.0; 3] };
    pub fn apply(&self, p: P3) -> P3 {
        add(mv(&self.r, p), self.t)
    }
    pub fn rotate(&self, n: P3) -> P3 {
        mv(&self.r, n)
    }
    /// self o b
    pub fn compose(&self, b: &Affine) -> Affine {
        Affine { r: mm(&self.r, &b.r), t: add(mv(&self.r, b.t), self.t) }
    }
    pub fn inverse(&self) -> Affine {
        let rt = tr(&self.r);
        Affine { r: rt, t: scale(mv(&rt, self.t), -1.0) }
    }
    /// v -> r (v - c) + c_new
    pub fn about(r: M3, c: P3, c_new: P3) -> Affine {
        Affine { r, t: sub(c_new, mv(&r, c)) }
    }
}

/// turn by a (rad) in the (z, y) plane, counter-clockwise from +z towards +y (x fixed); rows in (x, y, z) order
pub fn rx(a: f64) -> M3 {
    let (s, c) = a.sin_cos();
    [[1.0, 0.0, 0.0], [0.0, c, s], [0.0, -s, c]]
}

pub fn sstep(e0: f64, e1: f64, x: f64) -> f64 {
    let t = ((x - e0) / (e1 - e0)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

fn dseg(p: P3, a: P3, b: P3) -> f64 {
    let ab = sub(b, a);
    let t = (dot(sub(p, a), ab) / dot(ab, ab)).clamp(0.0, 1.0);
    norm(sub(p, add(a, scale(ab, t))))
}

#[derive(Deserialize, Clone, Debug)]
pub struct Rule {
    pub hip_band: f64,
    pub knee_band: f64,
    pub ankle_band: f64,
    pub gate: f64,
    pub gate_soft: f64,
    pub mid_soft: f64,
    pub arm_gate: f64,
    pub arm_gate_soft: f64,
    pub shoulder_band: f64,
    pub shoulder_offset: f64,
    pub elbow_band: f64,
    /// gate round the hand (wrist - finger tip); absent = the arm gate (rule before the hand gate)
    #[serde(default)]
    pub hand_gate: Option<f64>,
}

#[derive(Deserialize, Clone, Debug)]
pub struct Trunk {
    #[serde(rename = "R_lean")]
    pub r_lean: M3,
    pub axis_point: P3,
    pub raise_m: f64,
    pub lean_deg: f64,
}

#[derive(Deserialize, Clone, Debug)]
pub struct Leg {
    pub hip: P3,
    pub knee: P3,
    pub ankle: P3,
    pub spindle_rest: P3,
    #[serde(default)]
    pub sole_pitch_deg: f64,
    /// per crank sample of the LEFT crank: d_thigh, d_shank, d_foot (deg)
    pub angles_deg: Vec<[f64; 3]>,
}

#[derive(Deserialize, Clone, Debug)]
pub struct Arm {
    pub shoulder: P3,
    pub elbow: P3,
    pub wrist: P3,
    pub tip: P3,
    #[serde(rename = "R_upper")]
    pub r_upper: M3,
    #[serde(rename = "R_fore")]
    pub r_fore: M3,
    pub elbow_posed: P3,
    /// the grip (tools/motion/pose.py GRIP, PROVISIONAL): fingers curled round the bar, forearm pronation twist
    #[serde(default)]
    pub hand: Option<Hand>,
}

/// See tools/motion/pose.py `Pose.hand`: rest-frame deformation inside the forearm segment, before its transform.
#[derive(Deserialize, Clone, Debug)]
pub struct Hand {
    pub knuckles: P3,
    pub palm_normal: P3,
    pub finger_dir: P3,
    #[serde(default)]
    pub opposition: bool,
    #[serde(default)]
    pub wrist_rotvec: P3,
    pub curl_radius_m: f64,
    pub curl_max_deg: f64,
    pub twist_deg: f64,
    pub twist_from: f64,
    pub twist_to: f64,
    /// the bend fades out from [0] to [1] (m) off the palm plane / either side of the knuckles' middle
    pub hand_slab_m: [f64; 2],
    pub hand_half_m: [f64; 2],
}

fn cross(a: P3, b: P3) -> P3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// v turned about the unit axis k by a (rad), Rodrigues (as pose.py `turn`)
fn turn(v: P3, k: P3, a: f64) -> P3 {
    let (c, s) = (a.cos(), a.sin());
    add(add(scale(v, c), scale(cross(k, v), s)), scale(k, dot(v, k) * (1.0 - c)))
}

#[derive(Deserialize, Clone, Debug)]
pub struct Sides<T> {
    pub l: T,
    pub r: T,
}

#[derive(Deserialize, Clone, Debug)]
pub struct Crank {
    pub centre_world: P3,
    pub length_m: f64,
    pub cadence_rpm: f64,
    pub right_offset_deg: f64,
}

#[derive(Deserialize, Clone, Debug)]
pub struct Bike {
    pub seat_tube_deg: f64,
    pub bottom_bracket_height_m: f64,
    pub saddle_top_world: P3,
    pub handlebar_centre_world: P3,
    pub handlebar_half_width_m: f64,
}

#[derive(Deserialize, Clone, Debug, Default)]
pub struct Labels {
    #[serde(default)]
    pub arms: String,
    #[serde(default)]
    pub angles: String,
    #[serde(default)]
    pub cells: String,
}

#[derive(Deserialize, Clone, Debug)]
pub struct Running {
    pub stride_m: f64,
    pub bounce_m: Vec<f64>,
    pub toe_off_deg: f64,
    pub arm_swing_deg: f64,
}

#[derive(Deserialize, Clone, Debug)]
pub struct BodyPose {
    #[serde(default)]
    pub run: Option<Running>,
    #[serde(default)]
    pub articulation: Option<articulation::Config>,
    #[serde(skip)]
    pub live: Option<articulation::Rig>,
    pub subject: String,
    pub segments: Vec<String>,
    pub rule: Rule,
    pub trunk: Trunk,
    pub legs: Sides<Leg>,
    pub arms: Sides<Arm>,
    pub crank: Crank,
    pub bike: Bike,
    #[serde(default)]
    pub labels: Labels,
    /// package id -> pose mode (packages not listed stay with the trunk)
    pub packages: HashMap<String, u32>,
}

impl BodyPose {
    pub fn parse(json: &str) -> Result<BodyPose, String> {
        let p: BodyPose = serde_json::from_str(json).map_err(|e| format!("pose.json: {e}"))?;
        if p.segments.len() != N_SEG {
            return Err(format!("pose.json: {} segments, expected {N_SEG}", p.segments.len()));
        }
        if p.legs.l.angles_deg.is_empty() || p.legs.l.angles_deg.len() != p.legs.r.angles_deg.len() {
            return Err("pose.json: leg angle tables missing or unequal".into());
        }
        if let Some(run) = &p.run {
            if run.bounce_m.len()!=360 || p.legs.l.angles_deg.len()!=360 || run.stride_m<=0.0 {
                return Err("invalid treadmill gait".into());
            }
        }
        Ok(p)
    }

    pub fn mode_of(&self, package: &str) -> Option<u32> {
        if self.live.is_some() {
            if let Some(&m) = self.articulation.as_ref()?.modes.get(package) { return Some(m); }
        }
        self.packages.get(package).copied()
    }

    fn leg(&self, s: usize) -> &Leg {
        if s == 0 {
            &self.legs.l
        } else {
            &self.legs.r
        }
    }
    fn arm(&self, s: usize) -> &Arm {
        if s == 0 {
            &self.arms.l
        } else {
            &self.arms.r
        }
    }

    /// d_thigh, d_shank, d_foot (rad) of leg `s` (0 left, 1 right) at the LEFT crank angle `theta_deg`
    pub fn leg_angles(&self, s: usize, theta_deg: f64) -> [f64; 3] {
        let a = &self.leg(s).angles_deg;
        let n = a.len();
        let x = theta_deg.rem_euclid(360.0) / (360.0 / n as f64);
        let i = x.floor();
        let f = x - i;
        let i = i as usize;
        let (a0, a1) = (a[i % n], a[(i + 1) % n]);
        let mut o = [0.0; 3];
        for k in 0..3 {
            let d = (a1[k] - a0[k] + 180.0).rem_euclid(360.0) - 180.0;
            o[k] = (a0[k] + f * d).to_radians();
        }
        o
    }

    pub fn trunk_world(&self) -> Affine {
        let c = self.trunk.axis_point;
        Affine::about(self.trunk.r_lean, c, add(c, [0.0, self.trunk.raise_m, 0.0]))
    }

    /// world transforms of the 12 segments at the left crank angle `theta_deg`
    pub fn world(&self, theta_deg: f64) -> [Affine; N_SEG] {
        let mut rv = [0.0, self.trunk.raise_m, 0.0];
        let mut trunk = self.trunk_world();
        if let Some(run) = &self.run {
            let a = theta_deg.rem_euclid(360.);
            let i = a.floor() as usize % 360;
            let dy = run.bounce_m[i]*(1.-a.fract()) + run.bounce_m[(i+1)%360]*a.fract();
            rv[1] += dy;
            trunk.t[1] += dy;
        }
        let mut t = [Affine::ID; N_SEG];
        t[0] = trunk;
        for s in 0..2 {
            let l = self.leg(s);
            let [dt, ds, df] = self.leg_angles(s, theta_deg);
            let (rt, rs, rf) = (rx(dt), rx(ds), rx(df));
            let kn = add(add(l.hip, mv(&rt, sub(l.knee, l.hip))), rv);
            let an = add(kn, mv(&rs, sub(l.ankle, l.knee)));
            t[1 + s] = Affine::about(rt, l.hip, add(l.hip, rv));
            t[3 + s] = Affine::about(rs, l.knee, kn);
            t[5 + s] = Affine::about(rf, l.ankle, an);
            let a = self.arm(s);
            if let Some(run) = &self.run {
                let swing = -run.arm_swing_deg*(theta_deg+180.*s as f64).to_radians().cos();
                let turn = rx(swing.to_radians());
                let upper = Affine::about(mm(&turn,&a.r_upper),a.shoulder,a.shoulder);
                let fore = Affine::about(mm(&turn,&a.r_fore),a.elbow,upper.apply(a.elbow));
                t[7+s] = trunk.compose(&upper);
                t[9+s] = trunk.compose(&fore);
            } else {
                t[7 + s] = trunk.compose(&Affine::about(a.r_upper, a.shoulder, a.shoulder));
                t[9 + s] = trunk.compose(&Affine::about(a.r_fore, a.elbow, a.elbow_posed));
            }
        }
        let c = self.crank.centre_world;
        // Running has no crank. Reuse its rigid slot for the moving torso.
        t[11] = if self.run.is_some() { trunk } else { Affine::about(rx(-theta_deg.to_radians()), c, c) };
        t
    }

    /// transforms in the trunk frame (what the viewer draws with), and the bike's (world -> trunk frame)
    pub fn rel(&self, theta_deg: f64) -> ([Affine; N_SEG], Affine) {
        if let Some(r) = &self.live {
            return (std::array::from_fn(|i| r.frames[i]), Affine::ID);
        }
        let w = self.world(theta_deg);
        let inv = if self.run.is_some() { self.trunk_world().inverse() } else { w[0].inverse() };
        let mut o = [Affine::ID; N_SEG];
        if self.run.is_some() { o[0] = inv.compose(&w[0]); }
        for k in 1..N_SEG {
            o[k] = inv.compose(&w[k]);
        }
        (o, inv)
    }

    /// blend weights of a rest point (body space, m) over the 12 segments
    pub fn weights(&self, v: P3) -> [f64; N_SEG] {
        let r = match (&self.live, &self.articulation) {
            (Some(_), Some(cfg)) => &cfg.rule,
            _ => &self.rule,
        };
        let mut w = [0.0; N_SEG];
        for s in 0..2 {
            let sg = if s == 0 { 1.0 } else { -1.0 };
            let band = if self.live.is_some() {
                r.mid_soft + 0.05*sstep(self.leg(s).knee[1],self.leg(s).hip[1]-0.075,v[1])
            } else { r.mid_soft };
            let side = sstep(-band, band, v[0] * sg);
            let l = self.leg(s);
            let nh = unit(sub(l.knee, l.hip));
            let nk = unit(sub(l.ankle, l.knee));
            let w1 = sstep(-r.hip_band, r.hip_band, dot(sub(v, l.hip), nh));
            let w2 = sstep(-r.knee_band, r.knee_band, dot(sub(v, l.knee), nk)).min(w1);
            let w3 = sstep(-r.ankle_band, r.ankle_band, dot(sub(v, l.ankle), nk)).min(w2);
            let dax = dseg(v, l.hip, l.knee).min(dseg(v, l.knee, l.ankle));
            let mut near = sstep(r.gate + r.gate_soft, r.gate - r.gate_soft, dax);
            if v[1] < l.knee[1] {
                near = 1.0;
            }
            let g = side * near;
            w[1 + s] = (w1 - w2) * g;
            w[3 + s] = (w2 - w3) * g;
            w[5 + s] = w3 * g;
            let a = self.arm(s);
            let nu = unit(sub(a.elbow, a.shoulder));
            let nf = unit(sub(a.wrist, a.elbow));
            let wu = sstep(-r.shoulder_band, r.shoulder_band, dot(sub(v, a.shoulder), nu) - r.shoulder_offset);
            let wf = sstep(-r.elbow_band, r.elbow_band, dot(sub(v, a.elbow), nf)).min(wu);
            let da = dseg(v, a.shoulder, a.elbow).min(dseg(v, a.elbow, a.wrist));
            let dh = dseg(v, a.wrist, a.tip);
            let hg = r.hand_gate.unwrap_or(r.arm_gate);
            let mut ga = side * sstep(r.arm_gate + r.arm_gate_soft, r.arm_gate - r.arm_gate_soft, da).max(sstep(hg + r.arm_gate_soft, hg - r.arm_gate_soft, dh));
            // Same lateral axillary transition as pose.py and common.wgsl.
            let along = ((a.shoulder[1]-v[1])/(a.shoulder[1]-a.elbow[1])).clamp(0.,1.);
            let outward = (a.elbow[0]-a.shoulder[0]).abs()*along;
            let lateral = sg*(v[0]-a.shoulder[0]);
            let (upper, across) = if let Some(rig) = &self.live {
                let abd = rig.axilla[s];
                let fold = abd*sstep(0.025,0.110,a.shoulder[1]-v[1]);
                let margin = (a.shoulder[0].abs()-0.167).max(0.)*sstep(0.119,0.260,a.shoulder[1]-v[1]);
                (abd.max(rig.lift[s])*sstep(a.elbow[1]-0.103,a.elbow[1]+0.017,v[1]),
                 (1.-fold)*sstep(-0.048,0.040,lateral) + fold*sstep(0.152,0.221,sg*v[0]-margin))
            } else {
                (sstep(a.elbow[1]-0.130,a.elbow[1]+0.012,v[1]),
                 sstep(-0.138,0.167,lateral-0.10*outward))
            };
            ga = upper*side*across + (1.-upper)*ga;
            for k in [1,3,5] { w[k+s] *= 1.0 - wu * ga; }
            w[7 + s] = (wu - wf) * ga;
            w[9 + s] = wf * ga;
        }
        let limb: f64 = w[1..].iter().sum();
        if limb > 1.0 {
            for x in w[1..].iter_mut() {
                *x /= limb;
            }
        }
        w[0] = 1.0 - w[1..].iter().sum::<f64>();
        w
    }

    /// a rest point (body space, m) posed in the trunk frame at the left crank angle `theta_deg`, with its normal
    /// (length kept: the skin's normal length carries its body sites)
    /// Side `s`'s forearm-segment point (and normal) with the grip and the pronation twist applied (pose.py `Pose.hand`).
    pub fn hand(&self, s: usize, v: P3, n: Option<P3>) -> (P3, Option<P3>) {
        let a = self.arm(s);
        let h = match &a.hand {
            Some(h) => h,
            None => return (v, n),
        };
        let (g, npl, nh, rho) = (h.knuckles, h.palm_normal, h.finger_dir, h.curl_radius_m);
        let thmax = h.curl_max_deg.to_radians();
        let d = sub(v, g);
        let (mut t, mut hh) = (dot(d, nh), dot(d, npl));
        let mut v = v;
        if h.opposition {
            let slope = 0.28 * t.max(0.);
            hh -= slope;
            let back = (1.65 * (hh - 0.012)).clamp(0., 0.040) * sstep(-0.090, 0., t);
            v = sub(sub(v, scale(npl, slope)), scale(nh, back));
            t -= back;
        }
        let (mut x, mut n) = (v, n);
        let kk = cross(nh, npl);
        let b = sstep(h.hand_slab_m[1], h.hand_slab_m[0], hh.abs()) * sstep(h.hand_half_m[1], h.hand_half_m[0], dot(d, kk).abs());
        if t > 0.0 && b > 0.0 {
            let th = (t / rho).clamp(0.0, thmax);
            let ex = (t - thmax * rho).max(0.0);
            let (c, sn) = (th.cos(), th.sin());
            let base = add(sub(sub(v, scale(nh, t)), scale(npl, hh)), scale(npl, rho));
            let bent = add(add(base, scale(sub(scale(nh, sn), scale(npl, c)), rho - hh)), scale(add(scale(nh, c), scale(npl, sn)), ex));
            x = add(v, scale(sub(bent, v), b));
            n = n.map(|n| turn(n, kk, b * th));
        }
        let fl = norm(sub(a.wrist, a.elbow));
        let fa = scale(sub(a.wrist, a.elbow), 1.0 / fl);
        let tau = dot(sub(x, a.elbow), fa) / fl;
        let ang = h.twist_deg.to_radians() * sstep(h.twist_from, h.twist_to, tau);
        x = add(a.elbow, turn(sub(x, a.elbow), fa, ang));
        n = n.map(|n| turn(n, fa, ang));
        let size = norm(h.wrist_rotvec);
        if size > 1e-10 {
            let axis = scale(h.wrist_rotvec, 1. / size);
            let bend = size * sstep(-0.045, 0.045, dot(sub(x, a.wrist), fa));
            x = add(a.wrist, turn(sub(x, a.wrist), axis, bend));
            n = n.map(|n| turn(n, axis, bend));
        }
        (x, n)
    }

    /// Conservative rest-frame box of what `hand(s, ..)` makes of the box `lo`..`hi`: any point with nonzero bend
    /// weight `b` lies within `hand_slab_m[1]` of the palm plane and `hand_half_m[1]` of the knuckle midline, so its
    /// bent position lies within `hand_half_m[1] + hand_slab_m[1] + 2*rho + max(0, tmax - thmax*rho)` of `knuckles`,
    /// and the linear blend `v + b*(bent - v)` stays inside the hull of `lo..hi` and that ball. The twist keeps each
    /// point's place along and distance from the forearm axis (a cylinder round it).
    pub fn hand_box(&self, s: usize, lo: P3, hi: P3) -> (P3, P3) {
        let a = self.arm(s);
        let h = match &a.hand {
            Some(h) => h,
            None => return (lo, hi),
        };
        let corners = |lo: P3, hi: P3| (0..8).map(move |c| [if c & 1 == 0 { lo[0] } else { hi[0] }, if c & 2 == 0 { lo[1] } else { hi[1] }, if c & 4 == 0 { lo[2] } else { hi[2] }]);
        let (mut ul, mut uh) = (lo, hi);
        let tmax = corners(lo, hi).map(|c| dot(sub(c, h.knuckles), h.finger_dir)).fold(f64::NEG_INFINITY, f64::max);
        // Bound both pre-curl shears independently of the circular bend.
        if h.opposition {
            for k in 0..3 {
                let pad = 0.28*tmax.max(0.)*h.palm_normal[k].abs() + 0.040*h.finger_dir[k].abs();
                ul[k] -= pad;
                uh[k] += pad;
            }
        }
        if tmax > 0.0 {
            let ex_max = (tmax - h.curl_max_deg.to_radians() * h.curl_radius_m).max(0.0);
            let r = h.hand_half_m[1] + h.hand_slab_m[1] + 2.0 * h.curl_radius_m + ex_max;
            for k in 0..3 {
                ul[k] = ul[k].min(h.knuckles[k] - r);
                uh[k] = uh[k].max(h.knuckles[k] + r);
            }
        }
        let fa = unit(sub(a.wrist, a.elbow));
        let (mut amin, mut amax, mut rmax) = (f64::MAX, f64::MIN, 0.0f64);
        for c in corners(ul, uh) {
            let d = sub(c, a.elbow);
            let ax = dot(d, fa);
            amin = amin.min(ax);
            amax = amax.max(ax);
            rmax = rmax.max(norm(sub(d, scale(fa, ax))));
        }
        let (mut bl, mut bh) = ([0.0; 3], [0.0; 3]);
        for k in 0..3 {
            let e = rmax * (1.0 - fa[k] * fa[k]).max(0.0).sqrt();
            bl[k] = a.elbow[k] + (amin * fa[k]).min(amax * fa[k]) - e;
            bh[k] = a.elbow[k] + (amin * fa[k]).max(amax * fa[k]) + e;
        }
        // A wrist swing moves a point by at most its chord length.
        let reach = corners(bl,bh).map(|c| norm(sub(c,a.wrist))).fold(0.,f64::max);
        let pad = 2.*reach*(0.5*norm(h.wrist_rotvec)).sin().abs();
        (bl.map(|x|x-pad),bh.map(|x|x+pad))
    }

    /// The forearm roll and wrist swing both preserve radius about the wrist.
    /// Bound that radius before either rotation to avoid stacking loose boxes.
    fn wrist_radius(&self, s: usize, lo: P3, hi: P3) -> f64 {
        let a = self.arm(s);
        let Some(h) = &a.hand else {return f64::INFINITY};
        let mut radius = 0.0_f64;
        let mut t = 0.0_f64;
        for i in 0..8 {
            let x = std::array::from_fn(|k| if i & (1<<k) == 0 {lo[k]} else {hi[k]});
            radius = radius.max(norm(sub(x,a.wrist)));
            t = t.max(dot(sub(x,h.knuckles),h.finger_dir));
        }
        if h.opposition {
            radius += (t*0.28).hypot(0.040);
        }
        // The shear can only decrease the longitudinal coordinate.
        if t > 0. {
            let rho = h.curl_radius_m;
            let extra = (t - rho*h.curl_max_deg.to_radians()).max(0.);
            let r = h.hand_half_m[1].hypot(h.hand_slab_m[1]+rho).hypot(extra);
            radius = radius.max(norm(sub(h.knuckles,a.wrist))+rho+r);
        }
        radius + 1e-6
    }

    /// `posed_box` with the forearms' grip / twist taken into account (see `hand_box`).
    pub fn posed_box(&self, t: &[Affine; N_SEG], bike: &Affine, mode: u32, mask: u16, lo: P3, hi: P3) -> (P3, P3) {
        let fore = (1u16 << 9) | (1u16 << 10);
        let mut out = posed_box(t, bike, mode, mask & !fore, lo, hi);
        let mut any = mode == MODE_BIKE || mask & !fore != 0;
        if mode != MODE_BIKE {
            let pad = self.rule.arm_gate.max(self.rule.hand_gate.unwrap_or(self.rule.arm_gate))
                + self.rule.arm_gate_soft + self.rule.elbow_band;
            for s in 0..2 {
                if mask & (1 << (9 + s)) != 0 {
                    // For blended meshes (e.g. whole-body skin), only vertices inside the forearm/hand support box have
                    // nonzero forearm weight; clipping `lo..hi` prevents spinning head/feet corners around the forearm axis.
                    let (mut cl, mut ch) = (lo, hi);
                    if mode == MODE_BLEND {
                        let arm = self.arm(s);
                        for k in 0..3 {
                            let fl = arm.elbow[k].min(arm.wrist[k]).min(arm.tip[k]) - pad;
                            let fh = arm.elbow[k].max(arm.wrist[k]).max(arm.tip[k]) + pad;
                            cl[k] = cl[k].max(fl);
                            ch[k] = ch[k].min(fh);
                        }
                        if cl[0] > ch[0] || cl[1] > ch[1] || cl[2] > ch[2] {
                            continue;
                        }
                    }
                    let (l2, h2) = self.hand_box(s, cl, ch);
                    let (mut a, mut b) = posed_box(t, bike, 9 + s as u32, 1 << (9 + s), l2, h2);
                    let centre = t[9+s].apply(self.arm(s).wrist);
                    let radius = self.wrist_radius(s,cl,ch);
                    for k in 0..3 {
                        a[k] = a[k].max(centre[k]-radius);
                        b[k] = b[k].min(centre[k]+radius);
                    }
                    if any {
                        for k in 0..3 {
                            out.0[k] = out.0[k].min(a[k]);
                            out.1[k] = out.1[k].max(b[k]);
                        }
                    } else {
                        out = (a, b);
                        any = true;
                    }
                }
            }
        }
        out
    }

    pub fn pose_point(&self, v: P3, n: Option<P3>, mode: u32, theta_deg: f64) -> (P3, Option<P3>) {
        if self.live.is_some() {
            let a = self.warp(v, mode);
            return (a.apply(v), n.map(|n| a.rotate(n)));
        }
        let (t, bike) = self.rel(theta_deg);
        match mode {
            MODE_BIKE => (bike.apply(v), n.map(|n| bike.rotate(n))),
            MODE_BLEND => {
                let w = self.weights(v);
                let mut p = [0.0; 3];
                let mut q = [0.0; 3];
                for k in 0..N_SEG {
                    if w[k] == 0.0 {
                        continue;
                    }
                    let (vk, nk) = if k == 9 || k == 10 { self.hand(k - 9, v, n) } else { (v, n) };
                    p = add(p, scale(t[k].apply(vk), w[k]));
                    if let Some(nk) = nk {
                        q = add(q, scale(t[k].rotate(nk), w[k]));
                    }
                }
                (p, n.map(|n| scale(q, norm(n) / norm(q).max(1e-12))))
            }
            m if (m as usize) < N_SEG => {
                let a = &t[m as usize];
                let (v, n) = if m == 9 || m == 10 { self.hand(m as usize - 9, v, n) } else { (v, n) };
                (a.apply(v), n.map(|n| a.rotate(n)))
            }
            _ => (v, n),
        }
    }

    /// The shader's view of the pose at `theta_deg` (rows of vec4, f32; layout mirrored in common.wgsl):
    ///   0..36   12 segment transforms in the trunk frame, 3 rows each: (R row i, t_i)
    ///   36..39  the bike's transform (world -> trunk frame), same layout
    ///   39..53  per side l then r: hip, knee, ankle, shoulder, elbow, wrist, finger tip (xyz, w unused)
    ///   53      hip_band, knee_band, ankle_band, gate
    ///   54      gate_soft, mid_soft, arm_gate, arm_gate_soft
    ///   55      shoulder_band, shoulder_offset, elbow_band, 1 (= posed)
    ///   56      hand_gate
    ///   56.yz   hand_half_m[0] (l, r); 56.w hand_half_m[1] - [0]
    ///   57, 58  per side: knuckles (xyz), twist_to; the rest of the grip in the joint rows' w (see below)
    ///   59      hand_slab_m l (xy), r (zw)
    pub fn gpu_rows(&self, theta_deg: f64) -> [[f32; 4]; GPU_ROWS] {
        let mut rows = [[0.0f32; 4]; GPU_ROWS];
        let (t, bike) = self.rel(theta_deg);
        let put = |rows: &mut [[f32; 4]; GPU_ROWS], at: usize, a: &Affine| {
            for i in 0..3 {
                rows[at + i] = [a.r[i][0] as f32, a.r[i][1] as f32, a.r[i][2] as f32, a.t[i] as f32];
            }
        };
        for (k, a) in t.iter().enumerate() {
            put(&mut rows, 3 * k, a);
        }
        put(&mut rows, 36, &bike);
        for s in 0..2 {
            let l = self.leg(s);
            let a = self.arm(s);
            for (j, p) in [l.hip, l.knee, l.ankle, a.shoulder, a.elbow, a.wrist, a.tip].iter().enumerate() {
                rows[39 + 7 * s + j] = [p[0] as f32, p[1] as f32, p[2] as f32, 0.0];
            }
            // the grip in the spare w's: palm normal (hip, knee, ankle .w), twist from (shoulder.w), twist (elbow.w, rad),
            // curl radius (wrist.w; 0 = no grip), curl max (tip.w, rad); knuckles + twist to in row 57 + side; the hand's
            // slab / half width fades in row 59 (l: xy, r: zw)
            if let Some(h) = &a.hand {
                // Grip data and the manual rig are mutually exclusive.
                let [x,y,z] = h.wrist_rotvec.map(|v|v as f32);
                rows[60+s] = [x,y,z,if h.opposition {1.} else {0.}];
                rows[59][2 * s] = h.hand_slab_m[0] as f32;
                rows[59][2 * s + 1] = h.hand_slab_m[1] as f32;
                rows[56][1 + s] = h.hand_half_m[0] as f32;
                rows[56][3] = (h.hand_half_m[1] - h.hand_half_m[0]) as f32;
                for j in 0..3 {
                    rows[39 + 7 * s + j][3] = h.palm_normal[j] as f32;
                }
                rows[39 + 7 * s + 3][3] = h.twist_from as f32;
                rows[39 + 7 * s + 4][3] = h.twist_deg.to_radians() as f32;
                rows[39 + 7 * s + 5][3] = h.curl_radius_m as f32;
                rows[39 + 7 * s + 6][3] = h.curl_max_deg.to_radians() as f32;
                rows[57 + s] = [h.knuckles[0] as f32, h.knuckles[1] as f32, h.knuckles[2] as f32, h.twist_to as f32];
            }
        }
        let r = match (&self.live, &self.articulation) {
            (Some(_), Some(cfg)) => &cfg.rule,
            _ => &self.rule,
        };
        if let (Some(rig), Some(config)) = (&self.live, &self.articulation) {
            rig.rows(config, &mut rows);
        }
        rows[53] = [r.hip_band as f32, r.knee_band as f32, r.ankle_band as f32, r.gate as f32];
        rows[54] = [r.gate_soft as f32, r.mid_soft as f32, r.arm_gate as f32, r.arm_gate_soft as f32];
        rows[55] = [r.shoulder_band as f32, r.shoulder_offset as f32, r.elbow_band as f32, 1.0];
        rows[56][0] = r.hand_gate.unwrap_or(r.arm_gate) as f32;
        rows
    }

    /// The crank centre in the trunk frame and the generic bike's key points (world), for drawing the bike.
    pub fn crank_centre_world(&self) -> P3 {
        self.crank.centre_world
    }

    /// Bit k set = segment k can move some point of the rest box `lo`..`hi` under `mode` (conservative: a blended box
    /// gets a limb's segments when the box comes within the limb's gate of its axis, the rule's soft edges included).
    pub fn seg_mask(&self, mode: u32, lo: P3, hi: P3) -> u16 {
        match mode {
            MODE_BLEND => {}
            m if (m as usize) < N_SEG => return 1 << m,
            _ => return 0,
        }
        let r = match (&self.live, &self.articulation) {
            (Some(_), Some(cfg)) => &cfg.rule,
            _ => &self.rule,
        };
        let near = |pts: &[P3], g: f64| {
            let mut a = [f64::MAX; 3];
            let mut b = [f64::MIN; 3];
            for p in pts {
                for k in 0..3 {
                    a[k] = a[k].min(p[k] - g);
                    b[k] = b[k].max(p[k] + g);
                }
            }
            (0..3).all(|k| hi[k] >= a[k] && lo[k] <= b[k])
        };
        let mut m = 1u16;
        for s in 0..2 {
            let sg = if s == 0 { 1.0 } else { -1.0 };
            // the side weight is 0 once x * sg <= -mid_soft for every point of the box
            let reach = if sg > 0.0 { hi[0] } else { -lo[0] };
            if reach <= -r.mid_soft {
                continue;
            }
            let l = self.leg(s);
            if lo[1] < l.knee[1] || near(&[l.hip, l.knee, l.ankle], r.gate + r.gate_soft) {
                m |= (1 << (1 + s)) | (1 << (3 + s)) | (1 << (5 + s));
            }
            let a = self.arm(s);
            // The lateral upper-arm gate extends beyond the radial envelope.
            if (hi[1] >= a.elbow[1]-0.130 && reach >= sg*a.shoulder[0]-0.138)
                || near(&[a.shoulder, a.elbow, a.wrist, a.tip], r.arm_gate.max(r.hand_gate.unwrap_or(r.arm_gate)) + r.arm_gate_soft) {
                m |= (1 << (7 + s)) | (1 << (9 + s));
            }
        }
        m
    }
}

/// Box around everything the transforms in `mask` make of the rest box `lo`..`hi` (`t[0]`, the trunk, is the identity
/// in the trunk frame). A blended point is a convex mix of its segments' images, so it lies inside this box too.
pub fn posed_box(t: &[Affine; N_SEG], bike: &Affine, mode: u32, mask: u16, lo: P3, hi: P3) -> (P3, P3) {
    let mut a = [f64::MAX; 3];
    let mut b = [f64::MIN; 3];
    let mut take = |x: &Affine| {
        for c in 0..8 {
            let p = x.apply([if c & 1 == 0 { lo[0] } else { hi[0] }, if c & 2 == 0 { lo[1] } else { hi[1] }, if c & 4 == 0 { lo[2] } else { hi[2] }]);
            for k in 0..3 {
                a[k] = a[k].min(p[k]);
                b[k] = b[k].max(p[k]);
            }
        }
    };
    if mode == MODE_BIKE {
        take(bike);
    } else {
        for (k, x) in t.iter().enumerate() {
            if mask & (1 << k) != 0 {
                take(x);
            }
        }
    }
    if a[0] > b[0] {
        return (lo, hi);
    }
    (a, b)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rx_turns_forward_up() {
        // +z (forward) turned counter-clockwise by 90 deg goes to +y (up)
        let p = mv(&rx(std::f64::consts::FRAC_PI_2), [0.0, 0.0, 1.0]);
        assert!((p[1] - 1.0).abs() < 1e-12 && p[2].abs() < 1e-12);
    }

    #[test]
    fn affine_inverse_round_trip() {
        let a = Affine::about(rx(0.3), [0.1, 0.2, 0.3], [0.0, 0.5, -0.2]);
        let b = a.inverse().compose(&a);
        let p = b.apply([0.4, -0.7, 1.1]);
        assert!((p[0] - 0.4).abs() < 1e-12 && (p[1] + 0.7).abs() < 1e-12 && (p[2] - 1.1).abs() < 1e-12);
    }

    #[test]
    fn sstep_reversed_edges_is_a_falling_step() {
        assert_eq!(sstep(0.2, 0.1, 0.05), 1.0);
        assert_eq!(sstep(0.2, 0.1, 0.25), 0.0);
        assert!((sstep(0.2, 0.1, 0.15) - 0.5).abs() < 1e-12);
    }
}
