//! The generic upright exercise bike the seated body rides (docs/MOTION.md step 3), built in code from the pose data
//! (`pose::BodyPose`): crank centre and length, seat-tube angle, saddle top, handlebar. Not a measured machine.
//!
//! Every part carries the pose mode it moves with: the frame, saddle, handlebar and flywheel are fixed in the world
//! (mode 13, `MODE_BIKE`); the crank arms, axle and pedal axles turn with the crank (mode 11, built at crank angle 0 =
//! left crank straight up); each pedal platform and shoe sole is drawn in the rest coordinates of its foot (modes 5 / 6),
//! so it stays under the sole whatever the ankle does. Positions are body-frame metres before the pose is applied.
use crate::pose::{BodyPose, MODE_BIKE, P3};

/// shoe sole under the foot (m); tools/motion/bike.py SHOE_SOLE_M
pub const SHOE_SOLE_M: f64 = 0.010;
/// pedal top surface above the spindle axis (m); tools/motion/bike.py PEDAL_STACK_M
pub const PEDAL_STACK_M: f64 = 0.012;
/// crank arm offset from the bike's midline (m): a typical bottom-bracket half width
pub const CRANK_X_M: f64 = 0.075;

pub struct Part {
    pub name: &'static str,
    pub mode: u32,
    pub colour: [f32; 3],
    /// vertex positions relative to `origin` (m), normals (unit), triangles
    pub origin: P3,
    pub pos: Vec<f32>,
    pub nrm: Vec<f32>,
    pub idx: Vec<u32>,
}

#[derive(Default)]
struct Mb {
    p: Vec<P3>,
    n: Vec<P3>,
    i: Vec<u32>,
}

fn add(a: P3, b: P3) -> P3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn sub(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn mul(a: P3, s: f64) -> P3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
fn cross(a: P3, b: P3) -> P3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn unit(a: P3) -> P3 {
    let l = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt().max(1e-12);
    mul(a, 1.0 / l)
}

impl Mb {
    fn quad(&mut self, a: P3, b: P3, c: P3, d: P3, n: P3) {
        let k = self.p.len() as u32;
        for q in [a, b, c, d] {
            self.p.push(q);
            self.n.push(n);
        }
        self.i.extend_from_slice(&[k, k + 1, k + 2, k, k + 2, k + 3]);
    }
    /// box with centre `c` and half-axis vectors `ex`, `ey`, `ez` (mutually perpendicular)
    fn boxv(&mut self, c: P3, ex: P3, ey: P3, ez: P3) {
        for (u, v, w) in [(ex, ey, ez), (ey, ez, ex), (ez, ex, ey)] {
            for s in [1.0, -1.0] {
                let f = add(c, mul(w, s));
                let (u2, v2) = if s > 0.0 { (u, v) } else { (v, u) };
                self.quad(sub(sub(f, u2), v2), add(sub(f, v2), u2), add(add(f, u2), v2), add(sub(f, u2), v2), unit(mul(w, s)));
            }
        }
    }
    /// closed cylinder from `a` to `b`, radius `r`, `n` sides
    fn tube(&mut self, a: P3, b: P3, r: f64, n: usize) {
        let ax = unit(sub(b, a));
        let h = if ax[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
        let u = unit(cross(ax, h));
        let v = cross(ax, u);
        let ring = |k: usize| {
            let t = k as f64 / n as f64 * std::f64::consts::TAU;
            add(mul(u, t.cos()), mul(v, t.sin()))
        };
        for k in 0..n {
            let (d0, d1) = (ring(k), ring(k + 1));
            let kk = self.p.len() as u32;
            for (p, nn) in [(add(a, mul(d0, r)), d0), (add(a, mul(d1, r)), d1), (add(b, mul(d1, r)), d1), (add(b, mul(d0, r)), d0)] {
                self.p.push(p);
                self.n.push(nn);
            }
            self.i.extend_from_slice(&[kk, kk + 1, kk + 2, kk, kk + 2, kk + 3]);
            // caps
            for (c, s) in [(a, -1.0), (b, 1.0)] {
                let kc = self.p.len() as u32;
                let nn = mul(ax, s);
                for p in [c, add(c, mul(d0, r)), add(c, mul(d1, r))] {
                    self.p.push(p);
                    self.n.push(nn);
                }
                if s > 0.0 {
                    self.i.extend_from_slice(&[kc, kc + 1, kc + 2]);
                } else {
                    self.i.extend_from_slice(&[kc, kc + 2, kc + 1]);
                }
            }
        }
    }
    fn part(self, name: &'static str, mode: u32, colour: [f32; 3]) -> Part {
        let (mut lo, mut hi) = ([f64::MAX; 3], [f64::MIN; 3]);
        for p in &self.p {
            for k in 0..3 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        let o = mul(add(lo, hi), 0.5);
        Part {
            name,
            mode,
            colour,
            origin: o,
            pos: self.p.iter().flat_map(|p| [(p[0] - o[0]) as f32, (p[1] - o[1]) as f32, (p[2] - o[2]) as f32]).collect(),
            nrm: self.n.iter().flat_map(|n| [n[0] as f32, n[1] as f32, n[2] as f32]).collect(),
            idx: self.i,
        }
    }
}

/// Where the seat tube, saddle, handlebar and flywheel go (world, m): exposed for the tests and the page's labels.
pub struct Layout {
    pub bb: P3,
    pub seat_top: P3,
    pub saddle: P3,
    pub bar: P3,
    pub head_low: P3,
    pub fly: P3,
    pub fly_r: f64,
    pub rear_z: f64,
    pub front_z: f64,
}

pub fn layout(p: &BodyPose) -> Layout {
    let bb = p.crank.centre_world;
    let s = p.bike.saddle_top_world;
    let bar = p.bike.handlebar_centre_world;
    let a = p.bike.seat_tube_deg.to_radians();
    // seat tube up and back at the seat-tube angle until 9 cm under the saddle top, then the post to the saddle
    let k = ((s[1] - 0.09) - bb[1]) / a.sin();
    let seat_top = [0.0, s[1] - 0.09, bb[2] - k * a.cos()];
    let head_low = [0.0, bar[1] - 0.32, bar[2] - 0.12];
    let fly_r = 0.22;
    let fly = [0.0, fly_r + 0.10, bb[2] + 0.40];
    Layout { bb, seat_top, saddle: s, bar, head_low, fly, fly_r, rear_z: s[2] - 0.20, front_z: fly[2] + 0.16 }
}

/// Stage furniture uses the same solid, indexed geometry as the deck.
pub fn support_box(c: P3, size: P3, colour: [f32; 3]) -> Part {
    let mut mesh = Mb::default();
    mesh.boxv(c, [size[0]*0.5,0.,0.], [0.,size[1]*0.5,0.], [0.,0.,size[2]*0.5]);
    mesh.part("support", 0, colour)
}

/// Fixed horizontal deck, side rails and end rollers. The repeating
/// tread is a separate instance translated from the current stride phase.
fn deck(stride: f64) -> Vec<Part> {
    let mut frame = Mb::default();
    let mut surface = Mb::default();
    let mut rails = Mb::default();
    let mut tread = Mb::default();
    let mut accents = Mb::default();
    let end = 0.5*stride;
    let rect = |m: &mut Mb, c: P3, x: f64,y: f64,z: f64| {
        m.boxv(c,[x,0.,0.],[0.,y,0.],[0.,0.,z]);
    };
    rect(&mut frame,[0.,-0.066,0.],0.40,0.052,end);
    rect(&mut surface,[0.,-0.009,0.],0.349,0.009,end);
    for s in [-1.,1.] {
        rect(&mut rails,[s*0.376,-0.028,0.],0.027,0.031,end);
        rect(&mut accents,[s*0.363,0.004,0.],0.0035,0.001,end);
        frame.tube([-0.40,-0.059,s*end],[0.40,-0.059,s*end],0.058,32);
        for x in [-0.36,0.36] {
            rect(&mut frame,[x,-0.132,s*end*0.85],0.043,0.014,0.068);
        }
    }
    for i in 0..16 {
        rect(&mut tread,[0.,0.00015,-end+stride*i as f64/16.],0.345,0.00015,0.003);
    }
    vec![frame.part("deck",MODE_BIKE,[0.10,0.13,0.16]),
        surface.part("belt",MODE_BIKE,[0.045,0.065,0.09]),
        rails.part("rails",MODE_BIKE,[0.28,0.34,0.40]),
        accents.part("edge",MODE_BIKE,[0.03,0.65,0.61]),
        tread.part("tread",MODE_BIKE,[0.28,0.36,0.42])]
}

/// The bike's parts, in the coordinates their pose mode expects (see the module notes).
pub fn parts(p: &BodyPose) -> Vec<Part> {
    if let Some(run) = &p.run {
        return deck(run.stride_m);
    }
    let l = layout(p);
    let bb = l.bb;
    let frame_c = [0.18, 0.19, 0.21];
    let mut out = vec![];
    // frame: base beam, rear and front feet, BB column, seat tube and post, top tube, front column and stem
    let mut f = Mb::default();
    let fy = 0.035;
    f.tube([0.0, fy, l.rear_z], [0.0, fy, l.front_z], 0.025, 12);
    f.tube([-0.26, 0.02, l.rear_z], [0.26, 0.02, l.rear_z], 0.022, 12);
    f.tube([-0.26, 0.02, l.front_z], [0.26, 0.02, l.front_z], 0.022, 12);
    f.tube([0.0, fy, bb[2] - 0.06], [0.0, bb[1] - 0.03, bb[2] - 0.02], 0.026, 12);
    f.tube(bb, l.seat_top, 0.022, 12);
    f.tube(l.seat_top, [0.0, l.saddle[1] - 0.039, l.saddle[2]], 0.011, 10);
    f.tube(add(bb, mul(sub(l.seat_top, bb), 0.62)), l.head_low, 0.022, 12);
    f.tube([0.0, fy, l.fly[2] + 0.10], l.head_low, 0.026, 12);
    // Seat the stem on the bar axis. The transverse clamp encloses both
    // the 18 mm stem cap and the 12 mm bar without moving either grip.
    f.tube(l.head_low, l.bar, 0.018, 12);
    let clamp = [0.024, 0., 0.];
    f.tube(sub(l.bar, clamp), add(l.bar, clamp), 0.021, 16);
    // bottom-bracket shell and the flywheel guard hub
    f.tube([-0.045, bb[1], bb[2]], [0.045, bb[1], bb[2]], 0.026, 16);
    f.tube(bb, [0.0, l.fly[1], l.fly[2]], 0.016, 10);
    out.push(f.part("frame", MODE_BIKE, frame_c));
    // flywheel: a disc on the midline in front of the cranks
    let mut w = Mb::default();
    w.tube([-0.022, l.fly[1], l.fly[2]], [0.022, l.fly[1], l.fly[2]], l.fly_r, 40);
    out.push(w.part("flywheel", MODE_BIKE, [0.42, 0.43, 0.45]));
    // A contoured, short-nose exercise saddle. Sections in mm relative
    // to the original seat datum: z, half-width, centre, half-radius and
    // outside heights. Fitted against the two moving skin envelopes.
    let mut s = Mb::default();
    let sections: [[i32;5];15] = [
        [-111, 36, -9, -11, -15],
        [-103, 58, -4, -6, -11],
        [-94, 70, 0, -3, -10],
        [-84, 74, 0, -6, -14],
        [-72, 74, 0, -12, -25],
        [-60, 69, -1, -20, -37],
        [-48, 61, -6, -26, -45],
        [-36, 50, -11, -31, -48],
        [-23, 36, -16, -31, -45],
        [-12, 27, -21, -33, -42],
        [0, 19, -24, -32, -40],
        [14, 14, -23, -29, -36],
        [29, 11, -22, -26, -32],
        [42, 9, -22, -25, -31],
        [53, 6, -24, -28, -32],
    ];
    let mut rows = Vec::new();
    for (i, [_,_,h,m,e]) in sections.into_iter().enumerate() {
        let lift = if (3..=6).contains(&i) { if p.subject=="female_ref" {4} else {1} } else {0};
        rows.push([e+lift,m+lift,h,m+lift,e+lift].map(|level| level as f64));
    }
    let at = |i:usize,j:usize,depth:f64| {
        let x = sections[i][1] as f64 * (j as f64 * 0.5 - 1.);
        add(l.saddle,mul([x,rows[i][j]-depth,sections[i][0] as f64],0.001))
    };
    let mut patch = |a,b,c,d| s.quad(a,b,c,d,unit(cross(sub(b,a),sub(d,a))));
    let last = sections.len()-1;
    let thick = 20.;
    for i in 0..last {
        for j in 0..4 {
            patch(at(i,j,0.),at(i+1,j,0.),at(i+1,j+1,0.),at(i,j+1,0.));
            patch(at(i,j,thick),at(i,j+1,thick),at(i+1,j+1,thick),at(i+1,j,thick));
        }
        patch(at(i,0,0.),at(i,0,thick),at(i+1,0,thick),at(i+1,0,0.));
        patch(at(i,4,0.),at(i+1,4,0.),at(i+1,4,thick),at(i,4,thick));
    }
    for j in 0..4 {
        patch(at(0,j,0.),at(0,j+1,0.),at(0,j+1,thick),at(0,j,thick));
        patch(at(last,j,0.),at(last,j,thick),at(last,j+1,thick),at(last,j+1,0.));
    }
    out.push(s.part("saddle", MODE_BIKE, [0.05, 0.05, 0.055]));
    // handlebar across the grips (a little wider than the hands), grips black
    let hw = p.bike.handlebar_half_width_m;
    let b = l.bar;
    let mut h = Mb::default();
    // Recess the core inside each rubber end cap. Coplanar cap triangles
    // otherwise alternate metal and rubber at close range.
    let core_end = hw + 0.050 - 0.003;
    h.tube([-core_end, b[1], b[2]], [core_end, b[1], b[2]], 0.012, 14);
    out.push(h.part("handlebar", MODE_BIKE, [0.60, 0.61, 0.63]));
    let mut g = Mb::default();
    for sg in [1.0, -1.0] {
        g.tube([sg * (hw - 0.06), b[1], b[2]], [sg * (hw + 0.05), b[1], b[2]], 0.017, 14);
    }
    out.push(g.part("grips", MODE_BIKE, [0.04, 0.04, 0.045]));
    // crank (turns, mode 11), at crank angle 0: left arm up, right arm down; axle; pedal axles out to each foot's spindle
    let cl = p.crank.length_m;
    let mut c = Mb::default();
    c.tube([-CRANK_X_M - 0.01, bb[1], bb[2]], [CRANK_X_M + 0.01, bb[1], bb[2]], 0.011, 12);
    for (sg, up, sp) in [(1.0, 1.0, p.legs.l.spindle_rest), (-1.0, -1.0, p.legs.r.spindle_rest)] {
        let x = sg * CRANK_X_M;
        let end = [x, bb[1] + up * cl, bb[2]];
        c.boxv(add(mul(add([x, bb[1], bb[2]], end), 0.5), [0.0, 0.0, 0.0]), [0.008, 0.0, 0.0], [0.0, up * (cl * 0.5 + 0.012), 0.0], [0.0, 0.0, 0.017]);
        // pedal axle from the crank arm end to the far side of the pedal (the CT feet stand where they stand: not moved in)
        c.tube(end, [sp[0] + sg * 0.05, end[1], end[2]], 0.007, 10);
    }
    // chainring on the right
    c.tube([-CRANK_X_M + 0.012, bb[1], bb[2]], [-CRANK_X_M + 0.004, bb[1], bb[2]], 0.095, 32);
    out.push(c.part("crank", 11, [0.70, 0.71, 0.73]));
    for (mode, leg) in [(5u32, &p.legs.l), (6u32, &p.legs.r)] {
        let sp = leg.spindle_rest;
        let (sin_pitch, cos_pitch) = leg.sole_pitch_deg.to_radians().sin_cos();
        let up = [0.0, cos_pitch, sin_pitch];
        let forward = [0.0, -sin_pitch, cos_pitch];
        let mut pd = Mb::default();
        pd.boxv(add(sp, mul(up, PEDAL_STACK_M - 0.011)), [0.045, 0.0, 0.0], mul(up, 0.011), mul(forward, 0.050));
        out.push(pd.part(if mode == 5 { "pedal_l" } else { "pedal_r" }, mode, [0.10, 0.10, 0.11]));
        let mut so = Mb::default();
        // from behind the heel (ankle centre - 7 cm) to past the ball (spindle + 9 cm), 10 mm thick, on the pedal top
        let ankle_delta = sub(leg.ankle, sp);
        let heel = ankle_delta[1] * forward[1] + ankle_delta[2] * forward[2] - 0.07;
        let toe = 0.09;
        let sole = add(add(sp, mul(up, PEDAL_STACK_M + 0.5 * SHOE_SOLE_M)), mul(forward, 0.5 * (toe + heel)));
        so.boxv(sole, [0.048, 0.0, 0.0], mul(up, 0.5 * SHOE_SOLE_M), mul(forward, 0.5 * (toe - heel)));
        out.push(so.part(if mode == 5 { "sole_l" } else { "sole_r" }, mode, [0.30, 0.31, 0.33]));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pose::{Affine, BodyPose};

    fn pose(subject: &str) -> BodyPose {
        let p = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join(format!("../../../data/routes/motion/{subject}_pose.json"));
        BodyPose::parse(&std::fs::read_to_string(p).unwrap()).unwrap()
    }

    fn world_of(part: &Part, w: &[Affine; 12], k: usize) -> P3 {
        let v = [part.origin[0] + part.pos[3 * k] as f64, part.origin[1] + part.pos[3 * k + 1] as f64, part.origin[2] + part.pos[3 * k + 2] as f64];
        match part.mode {
            MODE_BIKE => v,
            m => w[m as usize].apply(v),
        }
    }

    #[test]
    fn pedals_stay_on_the_crank_and_the_bike_stays_on_the_floor() {
        for subject in ["female_ref", "male_ref"] {
            let p = pose(subject);
            let parts = parts(&p);
            assert!(parts.iter().all(|x| x.idx.len() % 3 == 0 && x.pos.len() == x.nrm.len() && !x.idx.is_empty()));
            let crank = parts.iter().find(|x| x.name == "crank").unwrap();
            for k in 0..144 {
                let th = k as f64 * 2.5;
                let w = p.world(th);
                // each foot's spindle point (pedal centre) against the end of its crank arm, both in the world
                for (s, sp) in [(0usize, p.legs.l.spindle_rest), (1usize, p.legs.r.spindle_rest)] {
                    let foot = w[5 + s].apply(sp);
                    let up = if s == 0 { 1.0 } else { -1.0 };
                    let end = w[11].apply([foot[0], p.crank.centre_world[1] + up * p.crank.length_m, p.crank.centre_world[2]]);
                    let d = ((foot[1] - end[1]).powi(2) + (foot[2] - end[2]).powi(2)).sqrt();
                    assert!(d < 0.0005, "{subject} theta {th} side {s}: pedal {:.3} mm off its crank arm", d * 1e3);
                }
                // nothing of the bike goes below the floor or through the crank centre's height wrongly
                for part in &parts {
                    for v in 0..part.pos.len() / 3 {
                        let q = world_of(part, &w, v);
                        assert!(q[1] > -0.005, "{subject} {} below the floor at theta {th}: {:?}", part.name, q);
                    }
                }
                let _ = crank;
            }
            // the saddle's top is the pose's saddle top, the bar's centre the pose's bar centre
            let l = layout(&p);
            assert_eq!(l.saddle, p.bike.saddle_top_world);
            assert!(l.seat_top[2] < l.bb[2], "{subject}: seat tube leans back");
        }
    }

    #[test]
    fn stem_cap_reaches_the_bar_axis_inside_the_clamp() {
        for subject in ["female_ref", "male_ref"] {
            let pieces = parts(&pose(subject));
            let frame = pieces.iter().find(|p| p.name == "frame").unwrap();
            let bar = pieces.iter().find(|p| p.name == "handlebar").unwrap();
            // Use the actual mesh centres, including the end cap of the upright.
            // A horizontal clamp alone only contributes vertices away from x=0.
            let local = |v: &[f32]| -> P3 {
                std::array::from_fn(|i| frame.origin[i] + v[i] as f64 - bar.origin[i])
            };
            let at_joint = frame.pos.chunks_exact(3).map(local).any(|p| {
                p.iter().all(|x| x.abs() < 1e-6)
            });
            assert!(at_joint, "{subject}: stem stops short of handlebar");
            for sign in [-1., 1.] {
                let sleeve = frame.pos.chunks_exact(3).map(local).any(|[x, y, z]| {
                    (sign * x - 0.024).abs() < 1e-6 && y.hypot(z) > 0.019
                });
                assert!(sleeve, "{subject}: missing clamp at side {sign}");
            }
        }
    }


    #[test]
    fn grip_end_caps_cover_the_bar_core() {
        for subject in ["female_ref", "male_ref"] {
            let pieces = parts(&pose(subject));
            for sign in [-1.0, 1.0] {
                let end = |name: &str| {
                    let part = pieces.iter().find(|p| p.name == name).unwrap();
                    part.pos.chunks_exact(3)
                        .map(|v| sign * (part.origin[0] + v[0] as f64))
                        .fold(f64::NEG_INFINITY, f64::max)
                };
                assert!((end("grips") - end("handlebar") - 0.003).abs() < 1e-6);
            }
        }
    }

    #[test]
    fn pedal_top_and_sole_share_the_measured_support_plane() {
        for subject in ["female_ref", "male_ref"] {
            let pose = pose(subject);
            let pieces = parts(&pose);
            let path = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join(format!("../../../data/routes/motion/{subject}_bike.json"));
            let data: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
            for (side, leg) in [("l", &pose.legs.l), ("r", &pose.legs.r)] {
                let pedal = pieces.iter().find(|part| part.name == format!("pedal_{side}")).unwrap();
                let sole = pieces.iter().find(|part| part.name == format!("sole_{side}")).unwrap();
                let contacts = data["legs"][side]["sole_contacts"].as_array().unwrap();
                for row in data["legs"][side]["rows"].as_array().unwrap() {
                    let world = pose.world(row["crank_deg"].as_f64().unwrap());
                    let foot = &world[pedal.mode as usize];
                    let centre = foot.apply(leg.spindle_rest);
                    let pitch = row["pedal_toe_down_deg"].as_f64().unwrap().to_radians();
                    let height = |point: P3| (point[1] - centre[1]) * pitch.cos() + (point[2] - centre[2]) * pitch.sin();
                    for (part, low, high) in [(pedal, -0.010, PEDAL_STACK_M), (sole, PEDAL_STACK_M, PEDAL_STACK_M + SHOE_SOLE_M)] {
                        let heights = (0..part.pos.len() / 3).map(|index| height(world_of(part, &world, index)));
                        assert!((heights.clone().fold(f64::INFINITY, f64::min) - low).abs() < 1e-6);
                        assert!((heights.fold(f64::NEG_INFINITY, f64::max) - high).abs() < 1e-6);
                    }
                    for point in contacts {
                        let rest = std::array::from_fn(|axis| point[axis].as_f64().unwrap());
                        assert!((height(foot.apply(rest)) - PEDAL_STACK_M - SHOE_SOLE_M).abs() < 2e-6);
                    }
                }
            }
        }
    }
}
