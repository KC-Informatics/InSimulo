//! L3 overview. Each visible cord stands for a sheaf of plates, each
//! channel for a group of sinusoids. No L4 cells, volumes or flow samples
//! are inferred from this illustration. Use the same clipped Voronoi
//! polygon, central vein and corner tracts as the quantitative bed.
use super::*;

pub(super) fn fan(
    out: &mut [Batch],
    poly: &[[f64; 2]],
    origin: V3,
    axes: [V3; 3],
    r: f64,
    thickness: f64,
    seed: u64,
    corner: V3,
) {
    let [x, y, z] = axes;
    const N: usize = 18;
    let off = TAU * u(seed, 3);
    let sweep = 0.16 * (2. * u(seed, 8) - 1.);
    // Intersect the ray with every supporting half-plane of the
    // clipped polygon. Repeated corners contribute no constraint.
    let polar = |j: f64, t: f64| {
        let theta = off + j * TAU / (N as f64) + sweep * t;
        let (s, c) = theta.sin_cos();
        let mut edge = f64::INFINITY;
        for i in 0..poly.len() {
            let a = poly[i];
            let b = poly[(i + 1) % poly.len()];
            let nx = b[1] - a[1];
            let ny = a[0] - b[0];
            let den = nx * c + ny * s;
            if den > 1e-15 {
                edge = edge.min((nx * a[0] + ny * a[1]) / den);
            }
        }
        let radius = r + (edge - r) * t;
        add(origin, add(mul(x, c * radius), mul(y, s * radius)))
    };
    let mut channels = [[origin; 5]; N];
    for (i, line) in channels.iter_mut().enumerate() {
        let j = i as f64;
        let sd = mix(seed, i as i64);
        let elev = thickness * (0.15 * (off + 2. * j).sin() + 0.08);
        // Rounded sheaves in staggered axial strata. Their diameter
        // increases outwards with local arc length. A gentle modulation
        // of the radius suggests the succession of hepatocyte profiles.
        for row in -1..=1 {
            let phase = TAU * u(sd, 21 + row);
            let tint = u(sd, 15 + row);
            let cls = class_of([0.61 + 0.29 * tint, 0.25 + 0.20 * tint, 0.25 + 0.12 * tint]);
            let mut cord = [origin; 9];
            let mut widths = [0.; 9];
            for k in 0..9 {
                let t = k as f64 / 8.;
                let a = j + 0.50 + 0.11 * (phase + 4. * t).sin();
                let q = polar(a, 0.014 + 0.916 * t);
                let dist = dot(sub(q, origin), sub(q, origin)).sqrt();
                let h = thickness * (0.31 * row as f64 + 0.067 * (phase + 5. * t).cos());
                cord[k] = add(q, mul(z, h));
                widths[k] =
                    (dist * 0.132).clamp(6e-6, 46e-6) * (0.88 + 0.23 * (phase + 21. * t).sin());
            }
            push_tube_var(
                &mut out[8],
                &cord,
                &widths,
                corner,
                [cls, tint, 0., 0.],
                tint,
            );
            out[8].mark_tube_ends(3);
            if row == 0 {
                // A narrower strand branches from the same node and
                // fans towards the next stratum at its outside edge.
                let mut fork = [cord[3]; 5];
                for (k, q) in fork.iter_mut().enumerate().skip(1) {
                    let t = k as f64 / 4.;
                    let loc = polar(j + 0.34 + 0.08 * (t * 6. + phase).cos(), 0.35 + t * 0.56);
                    *q = add(
                        loc,
                        mul(z, thickness * (0.205 * t + 0.045 * (t * 6. + phase).sin())),
                    );
                }
                push_tube_var(
                    &mut out[8],
                    &fork,
                    &[13e-6, 17e-6, 23e-6, 20e-6, 27e-6],
                    corner,
                    [class_of([0.92, 0.49 + 0.08 * tint, 0.35]), tint, 0., 0.],
                    tint,
                );
                out[8].mark_tube_ends(2);
            }
        }
        for (k, p) in line.iter_mut().enumerate() {
            let t = k as f64 / 4.;
            *p = add(
                polar(j, t * 0.98),
                mul(z, elev + 0.000018 * (j + 5. * t).sin()),
            );
        }
        push_tube_var(
            &mut out[2],
            line,
            &[9e-6, 11e-6, 13e-6, 14e-6, 11e-6],
            corner,
            [class_of([0.52, 0.085, 0.19]), 0., 0., 0.],
            u(sd, 11),
        );
    }
    // The sinusoid network is sampled at a lower axial density than L4.
    // Connect actual nodes on neighbouring radial paths instead of
    // scattering independent short tubes through the section.
    for i in (0..N).step_by(2) {
        let j = i as f64;
        let k = if u(seed, i as i64) > 0.5 { 2 } else { 3 };
        let a = channels[i][k];
        let b = channels[(i + 1) % N][k];
        let crest = add(polar(j + 0.5, k as f64 * 0.25), mul(z, thickness * 0.22));
        push_tube(
            &mut out[2],
            &[a, crest, b],
            7e-6,
            corner,
            [class_of([0.69, 0.12, 0.21]), 0., 0., 0.],
            u(seed, i as i64),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn fan_spokes_meet_the_vein_and_crosslinks_share_nodes() {
        let mut out: Vec<_> = super::super::lobule::LOB_BATCHES
            .iter()
            .map(|(_, tpl, p)| Batch::new(*p, *tpl, Tier::Illustrative, "human", None))
            .collect();
        out[8].prim = Prim::Tube;
        let poly: Vec<_> = (0..6)
            .map(|i| {
                let a = i as f64 * TAU / 6.;
                [0.0005 * a.cos(), 0.0005 * a.sin()]
            })
            .collect();
        fan(
            &mut out,
            &poly,
            [0.; 3],
            [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
            35e-6,
            0.0004,
            54,
            [0.; 3],
        );
        let b = &out[2];
        let points: Vec<_> = b.points.chunks_exact(4).collect();
        assert_eq!(out[8].count, 72);
        assert_eq!(b.count, 27);
        for i in 0..18 {
            let p = points[b.index[i] as usize];
            assert!((p[0].hypot(p[1]) - 35e-6).abs() < 1e-10);
        }
        for i in 18..27 {
            for k in [0, 2] {
                let p = points[b.index[i] as usize + k];
                assert!(points[..90].iter().any(|x| x[..3] == p[..3]));
            }
        }
    }
}
