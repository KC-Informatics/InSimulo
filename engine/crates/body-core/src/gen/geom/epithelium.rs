//! Display-only rounding of packed epithelial cells. Keep the generator's
//! positions, types, markers, biochemical coordinates and pick spheres intact.
use super::{dot, norm, sub, Batch, VSTRIDE};

#[derive(Clone, Debug)]
pub(crate) struct Profile {
    pub material: u8,
    pub crypts: Vec<[f64; 3]>,
}

type Point = [f64; 3];

fn offset(a: Point, b: Point, scale: f64) -> Point {
    std::array::from_fn(|i| a[i] + scale * b[i])
}

// Reserve negative class codes below -65536 for the epithelial shader.
// Exact integers in f32. Material and stain are constant per cell, axial
// distance and radial coordinate become interpolants in vs_geom.
fn code(kind: u8, seed: u32, axial: f64, radius: f64) -> f32 {
    let quant = |v: f64| (v.clamp(0., 1.) * 31.).round() as u32;
    -(((kind as u32) << 16 | (seed & 63) << 10 | quant(axial) << 5 | quant(radius)) as f32)
}

pub(super) fn expand(b: &Batch, profile: &Profile) -> (Vec<f32>, Vec<u32>) {
    let kind = profile.material;
    let mut verts = Vec::with_capacity(b.points.len() * 5);
    let mut idx = Vec::with_capacity(b.index.len() * 2);
    let pt = |i: usize| std::array::from_fn(|j| b.points[i * 4 + j] as f64);
    for i in 0..b.count {
        let first = b.params[4 * i + 2] as usize;
        let nv = b.params[4 * i + 3] as usize;
        if nv < 8 || nv % 2 != 0 || first + nv > b.points.len() / 4 {
            continue;
        }
        let k = (nv - 2) / 2;
        let cap = pt(first + 2 * k);
        let base = pt(first + 2 * k + 1);
        let z = norm(sub(cap, base));
        let h = dot(sub(pt(first), base), z);
        if h < 1e-9 {
            continue;
        }
        let centre = offset(base, z, h);
        let seed = (b.params[i * 4 + 1] * 63.).round() as u32;
        // Remove padding corners without rounding away the shared footprint.
        let mut rim = Vec::with_capacity(k);
        for j in 0..k {
            let p = pt(first + j);
            if !rim.contains(&p) {
                rim.push(p);
            }
        }
        if rim.len() < 3 {
            continue;
        }
        let n = rim.len() as u32;
        let xi = b.drug_xi.get(i).copied().unwrap_or(-1.);
        let mut cursor = (verts.len() / VSTRIDE) as u32;
        let mut emit = |p: Point, normal: Point, material: f32, src: usize| {
            let o = if b.o2_coord.len() == b.points.len() / 4 {
                src
            } else {
                i
            };
            let ox = b.o2_coord.get(o).copied().unwrap_or([-1., 0.]);
            verts.extend_from_slice(&[
                p[0] as f32,
                p[1] as f32,
                p[2] as f32,
                normal[0] as f32,
                normal[1] as f32,
                normal[2] as f32,
                material,
                xi,
                ox[0],
                ox[1],
            ]);
        };
        // The oral recipe samples three sentinel depths, the vaginal recipe
        // already samples intermediate layers. Fill the intervening space
        // only on the tissue side, never across the lumen. The visual strata
        // are illustrative and don't contribute to the census.
        let (tiers, span) = match kind {
            1 => (8, 105e-6),
            2 => (12, 185e-6),
            3 => (2, 42e-6),
            4 => (2, 20e-6),
            // A thin connective-tissue bed under the basal/columnar
            // layer. It contributes no counted cells or analyte signal.
            5..=7 => (2, h + 14e-6),
            _ => (1, h),
        };
        let mut start = 0.;
        for tier in 0..tiers {
            let height = if tier == 0 && tiers > 1 {
                h
            } else {
                (span - start) / (tiers - tier) as f64
            };
            let style = if tier == 0 {
                kind
            } else if kind >= 5 {
                9
            } else {
                8
            };
            let tint = seed + 23 * tier;
            let crown = match style {
                1 => 1.85e-6,
                3 => 3.7e-6,
                6 => 7.9e-6,
                7 => 8.2e-6,
                _ => height * 0.12,
            };
            // Stagger the seams through the sheet. Along each stratum the
            // shift is shared by neighbouring cells and independent of tile.
            let a = tier as f64 * 2.4;
            let drift = if style == 8 {
                [a.cos() * 2e-6, a.sin() * 2e-6, 0.]
            } else {
                [0.; 3]
            };
            let origin = offset(
                offset(centre, z, -start),
                offset(drift, z, -dot(drift, z)),
                1.,
            );
            let mut vertex = |v: Point, normal: Point, t: f64, r: f64, src: usize| {
                // The shallow crypt neck follows the L3 crypt axes.
                let mut a = 0f64;
                if style != 9 && !profile.crypts.is_empty() && t < 0.25 {
                    for &c in &profile.crypts {
                        let d = sub(v, c);
                        let rr = (dot(d, d) - dot(d, z).powi(2)).max(0.);
                        a = a.max((1. - rr / (16e-6_f64).powi(2)).max(0.).powi(2));
                    }
                }
                let down = if t < 0.25 { a * 10e-6 } else { 0. };
                emit(offset(v, z, -down), normal, code(style, tint, t, r), src);
            };
            let first_out = cursor;
            cursor += 2 + 5 * n;
            vertex(offset(origin, z, crown), z, 0., 0., first + 2 * k);
            vertex(
                offset(origin, z, -height),
                z.map(|v| -v),
                1.,
                0.,
                first + 2 * k + 1,
            );
            // Rings march apical to basal. Restore the 4% Voronoi gutter
            // at the shared wall and round into each neighbouring dome.
            let rings = [
                (0.69, 0.63 * crown, 0.48, 0.03),
                (0.97, -0.03 * height, 0.89, 0.13),
                (1.042, -0.41 * height, 1.0, 0.41),
                (1.025, -0.90 * height, 1.0, 0.90),
                (0.82, -height, 0.54, 1.0),
            ];
            for (ring, (scale, lift, blend, t)) in rings.into_iter().enumerate() {
                let a = first_out + 2 + ring as u32 * n;
                for (j, &q) in rim.iter().enumerate() {
                    let delta = sub(q, centre);
                    let u = norm(delta);
                    let nn = norm(offset(
                        z.map(|v| v * if ring < 3 { 1. - blend } else { blend - 1. }),
                        u,
                        blend,
                    ));
                    vertex(
                        offset(offset(origin, delta, scale), z, lift),
                        nn,
                        t,
                        scale,
                        first + j + if ring < 3 { 0 } else { k },
                    );
                    let l = a + j as u32;
                    let r = a + (j as u32 + 1) % n;
                    if ring == 0 {
                        idx.extend([first_out, l, r]);
                    } else {
                        idx.extend([l - n, l, r - n, r - n, l, r]);
                    }
                    if ring + 1 == rings.len() {
                        idx.extend([first_out + 1, r, l]);
                    }
                }
            }
            start += height;
        }
    }
    (verts, idx)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gen::batch::{Prim, Tier};

    #[test]
    fn bevel_has_closed_faces_unit_normals_and_unchanged_solute_channels() {
        let mut b = Batch::new(Prim::Sheet, None, Tier::Illustrative, "human", None);
        b.count = 1;
        b.params = vec![1234., 0.5, 0., 10.];
        for z in [0., -5.] {
            for (x, y) in [(-8., -8.), (8., -8.), (8., 8.), (-8., 8.)] {
                b.points.extend([x * 1e-6, y * 1e-6, z * 1e-6, 0.]);
            }
        }
        b.points.extend([0., 0., 1e-6, 0., 0., 0., -5e-6, 0.]);
        b.drug_xi.push(0.2);
        b.o2_coord.push([0.25, 0.75]);
        for material in 1..=7 {
            let (v, i) = expand(
                &b,
                &Profile {
                    material,
                    crypts: Vec::new(),
                },
            );
            let mut edges = std::collections::HashMap::new();
            assert!(!i.is_empty());
            for p in v.chunks_exact(VSTRIDE) {
                assert!(p.iter().all(|x| x.is_finite()));
                assert!((p[3..6].iter().map(|x| x * x).sum::<f32>() - 1.).abs() < 1e-5);
                assert_eq!(&p[7..], &[0.2, 0.25, 0.75]);
                assert!((1..=9).contains(&((-p[6] as u32) >> 16)));
            }
            for tri in i.chunks_exact(3) {
                for j in 0..3 {
                    let (u, w) = (tri[j], tri[(j + 1) % 3]);
                    assert_ne!(u, w);
                    assert!((u as usize) < v.len() / VSTRIDE);
                    *edges.entry((u, w)).or_insert(0) += 1;
                }
            }
            for (&(a, c), &times) in &edges {
                assert_eq!(times, 1);
                assert_eq!(edges.get(&(c, a)), Some(&1));
            }
        }
    }
}
