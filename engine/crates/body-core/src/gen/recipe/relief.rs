//! Local geometry around real parent centres. All pieces use the same world
//! parametrisation in adjacent tiles; a tile owns a start, never a clip plane.
use super::super::kidney_tissue::tube_batch;
use super::*;
use serde::Deserialize;

#[derive(Clone, Debug, Deserialize)]
pub(super) struct Path {
    kind: String,
    radius_um: f64,
    rgb: V3,
    path_um: Vec<V3>,
}
#[derive(Clone, Debug, Deserialize)]
pub(super) struct Chart {
    origin: V3,
    axis: V3,
    normal: V3,
    span: [f64; 2],
    angles_deg: [f64; 2],
}

impl Chart {
    fn axes(&self, z: f64) -> (V3, V3) {
        let t = ((z - self.span[0]) / (self.span[1] - self.span[0])).clamp(0., 1.);
        let angle = self.angles_deg[0] * (1. - t) + self.angles_deg[1] * t;
        let a = rot_about(self.axis, self.normal, angle.to_radians());
        (a, cross(self.normal, a))
    }

    pub(super) fn weave(
        &self,
        recipe: &Recipe,
        m: &Motif,
        pr: &Probe,
        tile: [i64; 3],
        out: &mut Vec<Batch>,
    ) {
        let (lo, hi) = tile_box(tile, recipe.edge);
        let mut muscle = tube_batch("myocardial_bundle", recipe.child.as_deref());
        let mut bed = tube_batch("capillary", recipe.child.as_deref());
        let ctr = mul(add(lo, hi), 0.5);
        let z0 = dot(sub(ctr, self.origin), self.normal);
        let axis = self.axes(z0).0;
        muscle.fibre = Some(axis);
        muscle.axis = Some(axis);
        bed.axis = Some(axis);
        let pitch = m.pitch;
        let seg = m.seg;
        let seed = recipe.lseed(&m.lattice);
        let range = |c: f64, step: f64| {
            let reach = recipe.edge * 0.87;
            ((c - reach) / step).floor() as i64 - 1..=((c + reach) / step).ceil() as i64 + 1
        };
        let inside = |p: V3| pr.depth(p) >= m.d0;
        for j in range(z0, pitch) {
            let z = (j as f64 + 0.5) * pitch;
            let (a, b) = self.axes(z);
            let org = add(self.origin, mul(self.normal, z));
            let offset = sub(ctr, org);
            let wave = |t: f64| (TAU * t / 0.0027 + j as f64 * 0.48).sin();
            // A sheet shares a gentle displacement so adjacent lanes
            // cannot exchange order. A staggered Y bridge joins neighbours.
            let point =
                |i: f64, t: f64| add(org, add(mul(a, t), mul(b, pitch * (i + 0.34 * wave(t)))));
            for i in range(dot(offset, b), pitch) {
                for k in range(dot(offset, a), seg) {
                    let lane = i as f64;
                    let t = k as f64 * seg;
                    let sd = seed.cell(i, j, k);
                    let rank = u(sd, 5);
                    let class = class_of([0.62 + 0.18 * u(seed.cell(i, j, 0), 2), 0.175, 0.205]);
                    let draw = |batch: &mut Batch, pts: Vec<V3>, r: f64, cls: f64| {
                        if pts.iter().copied().all(inside) {
                            push_tube(batch, &pts, r, lo, [cls, 0., 0., 0.], rank);
                            batch.mark_tube_ends(0);
                        }
                    };
                    let line =
                        |f: f64| (0..=8).map(|s| point(f, t + seg * s as f64 / 8.)).collect();
                    if owned(point(lane, t), tile, recipe.edge) {
                        draw(&mut muscle, line(lane), m.radius, class);
                        if u(sd, 1) < 0.42 {
                            let path = (0..=8)
                                .map(|s| {
                                    let q = s as f64 / 8.;
                                    point(lane + q * q * (3. - 2. * q), t + seg * (0.12 + 0.76 * q))
                                })
                                .collect();
                            draw(&mut muscle, path, m.radius * 0.53, class);
                        }
                    }
                    if owned(point(lane + 0.5, t), tile, recipe.edge) {
                        let red = class_of([0.82, 0.08, 0.13]);
                        draw(&mut bed, line(lane + 0.5), 3.5e-6, red);
                        if u(sd, 2) < 0.33 {
                            // Cross the muscle lane in the interlaminar gap.
                            let path = (0..=10)
                                .map(|s| {
                                    let q = s as f64 / 10.;
                                    let lift = pitch * 0.49 * (std::f64::consts::PI * q).sin();
                                    add(
                                        point(
                                            lane + 0.5 + q * q * (3. - 2. * q),
                                            t + seg * q * 0.5,
                                        ),
                                        mul(self.normal, lift),
                                    )
                                })
                                .collect();
                            draw(&mut bed, path, 3.5e-6, red);
                        }
                    }
                }
            }
        }
        out.extend([muscle, bed]);
    }
}

// Capsule exclusion. The normal to the mean axis separates the two
// projected fingers only if the complete interval clears both radii.
fn crowded(a: &Inst, b: &Inst) -> bool {
    let d = sub(a.c, b.c);
    let sum = add(a.z, b.z);
    let axis = sub(d, mul(sum, dot(d, sum) / dot(sum, sum).max(1e-20)));
    let extent = 0.5 * (a.s[0] + b.s[0]) + 5e-6;
    let bound = 0.5 * (a.s[2] + b.s[2]) + extent;
    if dot(d, d) > bound * bound {
        return false;
    }
    let l = dot(axis, axis).sqrt();
    l <= extent
        || l * l - 0.5 * (dot(a.z, axis).abs() * a.s[2] + dot(b.z, axis).abs() * b.s[2])
            < extent * l
}

pub(super) fn spaced(mut samples: Vec<Inst>, lo: V3, hi: V3) -> Vec<Inst> {
    let all = samples.clone();
    samples.retain(|a| {
        (0..3).all(|d| a.c[d] >= lo[d] && a.c[d] <= hi[d])
            && !all.iter().any(|b| b.seed < a.seed && crowded(a, b))
    });
    samples
}

pub(super) fn cores(m: &Motif, inst: &Inst, corner: V3, out: &mut [Batch]) {
    let foot = sub(inst.c, mul(inst.z, inst.s[2] * 0.5));
    for (path, batch) in m.paths.iter().zip(out) {
        let pts: Vec<_> = path
            .path_um
            .iter()
            .map(|&[x, y, z]| {
                add(
                    foot,
                    mul(
                        add(add(mul(inst.x, x), mul(inst.y, y)), mul(inst.z, z)),
                        1e-6,
                    ),
                )
            })
            .collect();
        push_tube(
            batch,
            &pts,
            path.radius_um * 1e-6,
            corner,
            [class_of(path.rgb), 0., 0., 0.],
            u(inst.seed, 13),
        );
        batch.mark_tube_ends(if path.kind == "lacteal" { 2 } else { 0 });
    }
}

pub(super) fn path_batch(path: &Path) -> Batch {
    tube_batch(&path.kind, None)
}

// Paired acini have one short intercalated duct. Derive parity from
// the scatter grid, including the neighbour across the tile boundary.
// Do not invent a duct endpoint in an islet or outside the organ.
pub(super) fn ducts(recipe: &Recipe, m: &Motif, pr: &Probe, tile: [i64; 3], out: &mut Vec<Batch>) {
    use std::collections::HashMap;
    let (lo, hi) = tile_box(tile, recipe.edge);
    let pad = [1.5 * m.pitch; 3];
    let parents = recipe.instances(m, pr, sub(lo, pad), add(hi, pad));
    let grid = |p: V3| p.map(|x| (x / m.pitch).floor() as i64);
    let by_grid: HashMap<_, _> = parents.iter().map(|a| (grid(a.c), a)).collect();
    let mut duct = tube_batch("intercalated_duct", None);
    for a in &parents {
        if !owned(a.c, tile, recipe.edge) {
            continue;
        }
        let [x, y, z] = grid(a.c);
        if x.rem_euclid(2) != 0 {
            continue;
        }
        let Some(b) = by_grid.get(&[x + 1, y, z]) else {
            continue;
        };
        let mid = mul(add(a.c, b.c), 0.5);
        if pr.depth(mid) < m.duct {
            continue;
        }
        let points = [
            a.c,
            mul(add(a.c, mid), 0.5),
            mid,
            mul(add(b.c, mid), 0.5),
            b.c,
        ];
        push_tube_var(
            &mut duct,
            &points,
            &[0.6 * m.duct, m.duct, m.duct, m.duct, 0.6 * m.duct],
            lo,
            [class_of([0.89, 0.70, 0.53]), 0., 0., 0.],
            u(a.seed, 13),
        );
        duct.mark_tube_ends(0);
    }
    out.push(duct);
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn angles_and_shared_points() {
        let c = Chart {
            origin: [0.; 3],
            axis: [1., 0., 0.],
            normal: [0., 0., 1.],
            span: [-1., 1.],
            angles_deg: [-60., 60.],
        };
        for (z, a) in [(-1., -60.), (0., 0.), (1., 60.)] {
            let (v, b) = c.axes(z);
            assert!((v[1].atan2(v[0]).to_degrees() - a).abs() < 1e-10);
            assert!(dot(v, b).abs() < 1e-12);
        }
        let finger = |x, z, seed| Inst {
            c: [x, 0., 0.],
            x: [1., 0., 0.],
            y: [0., 1., 0.],
            z,
            s: [110e-6, 110e-6, 650e-6],
            seed,
            var: 0,
        };
        let a = finger(0., [0., 0., 1.], 1);
        assert!(crowded(&a, &finger(125e-6, norm([-0.1, 0., 1.]), 2)));
        assert!(!crowded(&a, &finger(225e-6, [0., 0., 1.], 3)));
    }
}
