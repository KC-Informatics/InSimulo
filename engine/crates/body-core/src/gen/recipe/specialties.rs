//! Display profiles for spinal and cerebral tracts. Continue the same
//! underlying axon through an exposed node, without adding naked tube ends.
//! Dimensions and hues are illustrative. No tractography is inferred.
use super::super::kidney_tissue::{mesh_batch, tube_batch};
use super::*;

const U: f64 = 1e-6;
fn neural(f: &str) -> bool {
    matches!(f, "tissue.spinal_cord" | "tissue.white_matter")
}

pub fn prepare(spec: &mut crate::gen::spec::GenSpec) {
    let Some((family, _)) = spec.id.rsplit_once('.') else {
        return;
    };
    if !neural(family) {
        return;
    }
    let Some(rows) = spec
        .recipe
        .as_mut()
        .and_then(|r| r["motifs"].as_array_mut())
    else {
        return;
    };
    for m in rows {
        let name = m["name"].as_str().unwrap_or_default().to_owned();
        if m["kind"] == "fibre" {
            m["continuous"] = true.into();
            // Restrict centroid jitter to allow room for the sheath.
            m["jitter"] = 0.2.into();
            m["size_jitter"] = 0.12.into();
        } else if m["kind"] == "scatter"
            && (name.starts_with("arteriole") || name.starts_with("venule"))
        {
            m["levels"] = serde_json::json!([]);
        } else if matches!(name.as_str(), "oligodendrocyte" | "astrocyte") {
            // The glial domain includes branches, not a 45 um solid cell body.
            let d = if name == "astrocyte" { 13. } else { 10. };
            m["size_m"] = serde_json::json!([d * U, d * U, d * U]);
            m["rgb"] = serde_json::json!([0.71, 0.44, 0.56]);
        }
    }
}

fn paint(rgb: V3) -> [f64; 4] {
    [class_of(rgb), 0., 0., 0.]
}

// Absolute axial distance and a per-column phase, independent of the tile
// owner. Insert the node and both paranodes even between coarse samples.
fn nodal(a: f64, b: f64, seed: u64) -> Vec<(f64, f64)> {
    let period = (260. + 170. * u(seed, 20)) * U;
    let phase = period * u(seed, 21);
    let centre = |t: f64| phase + ((t - phase) / period).round() * period;
    let radius = |t: f64| 0.66 + 0.34 * (((t - centre(t)).abs() / U - 0.6) / 3.0).clamp(0., 1.);
    let mut knots = vec![(a, radius(a))];
    // Address by integer node ID so splitting a polyline never changes
    // knots through accumulated floating-point increments.
    let first = ((a - phase - 3.6 * U) / period).ceil() as i64;
    let last = ((b - phase + 3.6 * U) / period).floor() as i64;
    for index in first..=last {
        let x = phase + (index as f64) * period;
        for d in [-3.6, -0.6, 0.6, 3.6] {
            let t = x + d * U;
            if a + 1e-11 < t && t < b - 1e-11 {
                knots.push((t, radius(t)))
            }
        }
    }
    knots.push((b, radius(b)));
    knots
}

pub(super) fn tract(
    batch: &mut Batch,
    run: &[V3],
    r: f64,
    corner: V3,
    axis: V3,
    seed: u64,
    rank: f64,
    level: u32,
    caps: u8,
) {
    let x = perp(axis);
    let y = cross(axis, x);
    let a = dot(run[0], axis);
    let origin = sub(run[0], mul(axis, a));
    let phase = TAU * u(seed, 31);
    let direction = |p: f64| add(mul(x, p.cos()), mul(y, p.sin()));
    let warm = u(seed, 32);
    if level == 3 {
        // Six sub-bundles round a smaller central one, all inside the parent envelope.
        for k in 0..7 {
            let offset = if k == 0 { 0. } else { 0.65 * r };
            let line: Vec<_> = run
                .iter()
                .map(|q| {
                    let ang =
                        phase + TAU * k as f64 / 6. + 0.18 * (dot(*q, axis) * 2300. + phase).sin();
                    add(*q, mul(direction(ang), offset))
                })
                .collect();
            let h = u(seed, 42 + k);
            push_tube(
                batch,
                &line,
                r * 0.28,
                corner,
                paint([0.88 + 0.10 * h, 0.67 + 0.19 * h, 0.54 + 0.17 * h]),
                rank,
            );
            batch.mark_tube_ends(caps);
        }
    } else {
        let b = dot(*run.last().unwrap(), axis);
        let knots = nodal(a, b, seed);
        let mut pts = Vec::new();
        let mut radii = Vec::new();
        for (pos, fraction) in knots {
            pts.push(add(origin, mul(axis, pos)));
            radii.push(r * fraction);
        }
        push_tube_var(
            batch,
            &pts,
            &radii,
            corner,
            paint([0.82 + 0.16 * warm, 0.65 + 0.19 * warm, 0.46 + 0.24 * warm]),
            rank,
        );
        batch.mark_tube_ends(caps);
    }
}

pub(super) fn glia(r: &Recipe, tile: [i64; 3], out: &mut Vec<Batch>) {
    if r.level != 4 || !neural(&r.family) {
        return;
    }
    let mut nuc = mesh_batch("ball", Some("nucleus"), None);
    let mut processes = tube_batch("astrocyte", None);
    let lo = tile_box(tile, r.edge).0;
    for b in &*out {
        let kind = b
            .kind
            .as_deref()
            .unwrap_or_default()
            .rsplit('#')
            .next()
            .unwrap_or("");
        if !matches!(kind, "astrocyte" | "oligodendrocyte") {
            continue;
        }
        for (i, t) in b.transforms.chunks_exact(12).enumerate() {
            let p = add(lo, [t[3] as f64, t[7] as f64, t[11] as f64]);
            let rank = b.rank[i];
            let d = if kind == "astrocyte" { 7. } else { 6. };
            push_mesh(
                &mut nuc,
                [d * U, 0., 0.],
                [0., d * U, 0.],
                [0., 0., d * U],
                p,
                lo,
                paint([0.28, 0.12, 0.38]),
                rank,
            );
            if kind == "astrocyte" {
                let seed = rank.to_bits();
                for j in 0..7 {
                    let h = 2. * (j as f64 + 0.5) / 7. - 1.;
                    let a = j as f64 * 2.4 + rank * TAU;
                    let v = (1. - h * h).sqrt();
                    let z = [v * a.cos(), v * a.sin(), h];
                    let side = perp(z);
                    let q = add(p, mul(z, 12. * U));
                    let tip = add(q, mul(z, (6. + 6. * u(seed, j)) * U));
                    for sign in [-1., 1.] {
                        let end = add(tip, mul(side, sign * 4. * U));
                        let line = if sign < 0. {
                            vec![p, q, end]
                        } else {
                            vec![q, end]
                        };
                        let rad: &[f64] = if sign < 0. {
                            &[1.8 * U, 0.91 * U, 0.29 * U]
                        } else {
                            &[0.75 * U, 0.29 * U]
                        };
                        push_tube_var(
                            &mut processes,
                            &line,
                            rad,
                            lo,
                            paint([0.68, 0.37, 0.49]),
                            rank,
                        );
                        processes.mark_tube_ends(2);
                    }
                }
            }
        }
    }
    if nuc.count > 0 {
        out.push(nuc)
    }
    if processes.count > 0 {
        out.push(processes)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn sheath_joins() {
        for seed in 0..256 {
            let x = nodal(-160. * U, 0., seed);
            let y = nodal(0., 160. * U, seed);
            assert_eq!(x.last(), y.first());
            let z = nodal(-160. * U, 160. * U, seed);
            assert!(z.windows(2).all(|q| q[0].0 < q[1].0));
            assert!(z.iter().all(|q| (0.66..=1.).contains(&q.1)));
            assert!(z.iter().all(|q| x.contains(q) || y.contains(q)));
        }
    }
    #[test]
    fn bundle_endpoints_match() {
        for level in [3, 4] {
            let tube = |from: f64, to: f64| {
                let mut b = tube_batch("axon", None);
                tract(
                    &mut b,
                    &[[0., 0., from], [0., 0., to]],
                    3. * U,
                    [0.; 3],
                    [0., 0., 1.],
                    8,
                    0.5,
                    level,
                    0,
                );
                b
            };
            let a = tube(-160. * U, 0.);
            let b = tube(0., 160. * U);
            for (i, &start) in b.index.iter().enumerate() {
                let end = a
                    .index
                    .get(i + 1)
                    .map_or(a.points.len(), |j| *j as usize * 4);
                let head = start as usize * 4;
                assert_eq!(&a.points[end - 4..end], &b.points[head..head + 4]);
            }
        }
    }
}
