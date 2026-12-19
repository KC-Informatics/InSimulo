//! Intersections of two Voronoi diagrams. Each capillary lies on an
//! actual nearest-sac face. The second, independent set of sites cuts it
//! into irregular polygons; their sides join the neighbouring septa at
//! the same 3D bisectors. Python oracle: tools/septal_reference.py.
use super::*;

#[derive(Clone, Copy)]
struct Corner {
    p: V3,
    // Site across incoming side (None for clipping box or sac boundary).
    neighbour: Option<usize>,
}

fn clip(
    poly: &mut Vec<Corner>,
    buf: &mut Vec<Corner>,
    normal: V3,
    limit: f64,
    peer: Option<usize>,
) -> bool {
    let Some(&mut_last) = poly.last() else { return false };
    let mut a = mut_last.p;
    let mut da = dot(normal, a) - limit;
    let mut clipped = false;
    buf.clear();
    for b in poly.iter() {
        let db = dot(normal, b.p) - limit;
        if (da > 0.) != (db > 0.) {
            clipped = true;
            buf.push(Corner {
                p: add(a, mul(sub(b.p, a), da / (da - db))),
                neighbour: if da > 0. { peer } else { b.neighbour },
            });
        }
        if db <= 0. {
            buf.push(*b);
        } else {
            clipped = true;
        }
        a = b.p;
        da = db;
    }
    std::mem::swap(poly, buf);
    clipped
}

fn d2(p: V3) -> f64 {
    dot(p, p)
}
fn near(p: V3, lo: V3, hi: V3) -> f64 {
    let delta: V3 = std::array::from_fn(|i| (lo[i] - p[i]).max(p[i] - hi[i]).max(0.));
    d2(delta)
}

pub(super) fn links(
    sites: &[(V3, u64)],
    radius: f64,
    pitch: f64,
    jitter: f64,
    ls: LatticeSeed,
    lo: V3,
    hi: V3,
    mut emit: impl FnMut(V3, V3, u64),
) {
    let centre = mul(add(lo, hi), 0.5);
    // Every point in a cube is within q of its own site's jittered
    // position. Hence an owned side is shorter than 2q, and only sites
    // within 2q of this tile can bound either endpoint.
    let q = 3f64.sqrt() * (0.5 + jitter) * pitch;
    let half = 0.5 * (hi[0] - lo[0]) + 1.01 * q;
    let macro_sites: Vec<_> = sites
        .iter()
        .filter(|(p, _)| near(*p, lo, hi) <= (radius + 1.01 * q).powi(2))
        .map(|&(p, id)| (sub(p, centre), id))
        .collect();
    let mut micro = Vec::new();
    let r = |i: usize| {
        ((lo[i] - 2.1 * q) / pitch).floor() as i64..((hi[i] + 2.1 * q) / pitch).ceil() as i64
    };
    for i in r(0) {
        for j in r(1) {
            for k in r(2) {
                let seed = ls.cell(i, j, k);
                let p: V3 = std::array::from_fn(|d| {
                    ([i, j, k][d] as f64 + 0.5 + jitter * (2. * u(seed, d as i64 + 1) - 1.)) * pitch
                });
                if near(p, lo, hi) <= (2.05 * q).powi(2) {
                    micro.push((sub(p, centre), seed));
                }
            }
        }
    }
    let mut face = Vec::with_capacity(16);
    let mut poly = Vec::with_capacity(16);
    let mut buf = Vec::with_capacity(16);
    let mut active = Vec::new();
    for (i, &(a, sa)) in macro_sites.iter().enumerate() {
        for (j, &(b, sb)) in macro_sites.iter().enumerate().skip(i + 1) {
            let ab = sub(b, a);
            if d2(ab) > 4. * radius * radius || d2(ab) < 1e-22 {
                continue;
            }
            let n = norm(ab);
            let h = dot(n, mul(add(a, b), 0.5));
            if h.abs() > half * (n[0].abs() + n[1].abs() + n[2].abs()) {
                continue;
            }
            let t = perp(n);
            let v = cross(n, t);
            face.clear();
            for (x, y) in [(-1., -1.), (1., -1.), (1., 1.), (-1., 1.)] {
                face.push(Corner {
                    p: add(mul(n, h), add(mul(t, x * 2. * half), mul(v, y * 2. * half))),
                    neighbour: None,
                });
            }
            for axis in 0..3 {
                let mut dir = [0.; 3];
                dir[axis] = 1.;
                clip(&mut face, &mut buf, dir, half, None);
                clip(&mut face, &mut buf, mul(dir, -1.), half, None);
            }
            for (k, &(c, _)) in macro_sites.iter().enumerate() {
                if face.is_empty() {
                    break;
                }
                if k != i && k != j {
                    clip(&mut face, &mut buf, sub(c, a), 0.5 * (d2(c) - d2(a)), None);
                }
            }
            if face.len() < 3 {
                continue;
            }
            let mut low = face[0].p;
            let mut high = low;
            for c in &face {
                for d in 0..3 {
                    low[d] = low[d].min(c.p[d]);
                    high[d] = high[d].max(c.p[d]);
                }
            }
            active.clear();
            active.extend(
                micro
                    .iter()
                    .copied()
                    .filter(|&(p, _)| (dot(p, n) - h).abs() <= q && near(p, low, high) <= q * q),
            );
            let face_seed = mix(sa, sb as i64);
            let q2_4 = 4. * q * q;
            for (u, &(seed_pos, id)) in active.iter().enumerate() {
                poly.clear();
                poly.extend_from_slice(&face);
                let seed_r2 = d2(seed_pos);
                // Track tightest bounding radius of current Voronoi polygon around seed_pos.
                // Any site `other` with |other - seed_pos|^2 > 4.0001 * max_r2 cannot possibly cut `poly`
                // (bisector plane lies strictly outside the bounding ball), preserving exact clip order.
                let mut max_r2 = poly.iter().map(|c| d2(sub(c.p, seed_pos))).fold(0.0f64, f64::max);
                let mut cut_r2 = (4.0001 * max_r2).min(q2_4);
                for (v, &(other, _)) in active.iter().enumerate() {
                    if poly.is_empty() {
                        break;
                    }
                    if u == v {
                        continue;
                    }
                    let d = sub(other, seed_pos);
                    if d2(d) <= cut_r2 {
                        if clip(
                            &mut poly,
                            &mut buf,
                            d,
                            0.5 * (d2(other) - seed_r2),
                            Some(v),
                        ) {
                            max_r2 = poly.iter().map(|c| d2(sub(c.p, seed_pos))).fold(0.0f64, f64::max);
                            cut_r2 = (4.0001 * max_r2).min(q2_4);
                        }
                    }
                }
                for (idx, c) in poly.iter().enumerate() {
                    let Some(v) = c.neighbour else { continue };
                    if u >= v {
                        continue;
                    }
                    let p = poly[(idx + poly.len() - 1) % poly.len()].p;
                    let start = add(p, centre);
                    let end = add(c.p, centre);
                    let midpoint = mul(add(start, end), 0.5);
                    // Beyond the organ surface a missing sac may leave an
                    // unbounded cell. Don't connect remote fictitious walls.
                    if d2(sub(p, a)) > radius * radius || d2(sub(c.p, a)) > radius * radius {
                        continue;
                    }
                    if (0..3).all(|d| midpoint[d] >= lo[d] && midpoint[d] < hi[d]) {
                        emit(
                            start,
                            end,
                            mix(mix(face_seed, id as i64), active[v].1 as i64),
                        );
                    }
                }
            }
        }
    }
}
