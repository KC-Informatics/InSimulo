//! Shared mitres for the retinal L4 graph. See tools/retina_turns.py.
//! Each sector is the part of a cylinder for which the outgoing ray
//! maximises dot(x, ray). Adjacent rings meet on that bisector, without
//! interior end walls. Subdivide each common arc in equal angles.
use super::{cross, dot, norm, sub, Batch, VSTRIDE};
use crate::gen::batch::TubeJoint;
use crate::gen::kidney_tissue::{add, mul, V3};
use std::collections::HashMap;
use std::f64::consts::TAU;

struct Surface {
    v: Vec<f32>,
    idx: Vec<u32>,
    ids: HashMap<[u32; 3], u32>,
}
impl Surface {
    fn vertex(&mut self, p: V3, n: V3, class: f32) -> u32 {
        let x = p.map(|v| v as f32);
        *self.ids.entry(x.map(f32::to_bits)).or_insert_with(|| {
            let id = (self.v.len() / VSTRIDE) as u32;
            self.v.extend(x);
            self.v.extend(n.map(|v| v as f32));
            self.v.extend([class, -1., -1., 0.]);
            id
        })
    }
    fn face(&mut self, a: u32, b: u32, c: u32) {
        if a != b && b != c && a != c {
            self.idx.extend([a, b, c]);
        }
    }
    fn ring(&mut self, node: &TubeJoint, r: f64, n: usize, u: V3, v: V3, class: f32) -> Vec<(f64, u32)> {
        let a = node.dirs[0];
        let other = &node.dirs[1..];
        let angle = |p| dot(p, v).atan2(dot(p, u));
        let mut cuts = Vec::with_capacity(6);
        match other {
            [] => cuts.push(0.),
            [b] => {
                let h = cross(a, *b);
                cuts.push(if dot(h, h) > 1e-24 { angle(h) } else { 0. });
            }
            _ => {
                // A corner is equidistant from at least three incident axes.
                for (i, &b) in other.iter().enumerate() {
                    for &c in &other[i + 1..] {
                        let m = norm(cross(sub(a, b), sub(a, c)));
                        for d in [m, mul(m, -1.)] {
                            if other.iter().all(|&z| dot(z, d) <= dot(a, d) + 1e-12) {
                                cuts.push(angle(d));
                            }
                        }
                    }
                }
            }
        }
        cuts.sort_unstable_by(f64::total_cmp);
        let mut out = Vec::with_capacity(n + cuts.len());
        for (i, &lo) in cuts.iter().enumerate() {
            let width = cuts.get(i + 1).copied().unwrap_or(cuts[0] + TAU) - lo;
            if width < 1e-12 {
                continue;
            }
            let steps = ((n as f64 * width / TAU - 1e-10).ceil() as usize).max(1);
            for j in 0..steps {
                let theta = lo + width * j as f64 / steps as f64;
                let (s, c) = theta.sin_cos();
                let radial = add(mul(u, c), mul(v, s));
                // dot(x,a) = dot(x,b), x = radial + t*a
                let t = other.iter().map(|&b| dot(radial, b) / (1. - dot(a, b))).reduce(f64::max).unwrap_or(0.);
                let x = add(radial, mul(a, t));
                let mut normal = radial;
                for &b in other {
                    if (dot(b, x) - t).abs() < 1e-10 {
                        normal = add(normal, sub(x, mul(b, t)));
                    }
                }
                // Compute corner identity in the joint frame, before f32 tile-local
                // conversion. 1/32768 of 3 um exceeds three 320 um coordinate ulps,
                // avoiding zero-length edges at nearly coplanar four-way meetings.
                let snapped = x.map(|c| (c * 32768.).round_ties_even() / 32768.);
                let id = self.vertex(add(node.center, mul(snapped, r)), norm(normal), class);
                out.push((theta.rem_euclid(TAU), id));
            }
        }
        out.sort_unstable_by(|l, r| l.0.total_cmp(&r.0));
        out
    }
}

pub(super) fn expand(b: &Batch, sides: usize) -> (Vec<f32>, Vec<u32>) {
    let n = sides + (sides & 1);
    let cap = 2 * b.count * (n + 3);
    let mut s = Surface {
        v: Vec::with_capacity(cap * VSTRIDE),
        idx: Vec::with_capacity(cap * 3),
        ids: HashMap::with_capacity(cap),
    };
    for (pi, ends) in b.tube_joints.iter().enumerate() {
        let axis = ends[0].dirs[0];
        let u = norm(cross(axis, if axis[0].abs() < 0.9 { [1., 0., 0.] } else { [0., 1., 0.] }));
        let v = cross(axis, u);
        let r = b.points[b.index[pi] as usize * 4 + 3] as f64;
        let color = b.params[pi * 4];
        let a = s.ring(&ends[0], r, n, u, v, color);
        let z = s.ring(&ends[1], r, n, u, v, color);
        // March in common azimuth. Every triangle spans at most one
        // division about the axis, even if the two ends differ in valence.
        let (mut i, mut j) = (0, 0);
        let (mut l, mut h) = (a.last().unwrap().1, z.last().unwrap().1);
        while i < a.len() || j < z.len() {
            if j == z.len() || (i < a.len() && a[i].0 <= z[j].0) {
                s.face(l, a[i].1, h);
                l = a[i].1;
                i += 1;
            } else {
                s.face(l, z[j].1, h);
                h = z[j].1;
                j += 1;
            }
        }
        for (q, ring) in [a, z].iter().enumerate() {
            // Only true degree-one terminations get a disk. The flow
            // inset at a free end holds the moving cup clear of its face.
            if ends[q].dirs.len() == 1 {
                let c = s.vertex(ends[q].center, mul(ends[q].dirs[0], -1.), color);
                for k in 0..n {
                    let (x, y) = (ring[k].1, ring[(k + 1) % n].1);
                    if q == 0 {
                        s.face(c, y, x)
                    } else {
                        s.face(c, x, y)
                    }
                }
            }
        }
    }
    (s.v, s.idx)
}
