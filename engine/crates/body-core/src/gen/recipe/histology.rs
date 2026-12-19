//! Illustrative adult sections. Geometry uses metres and global lattice keys.
//! Vessels, nuclei and cells are constructed from the parent geometry, before
//! the existing oxygen indexing pass. Section colours are anatomy-only.
use super::*;

// Keep survey vessels continuous and out of the capillary oxygen index.
pub(super) fn survey_vessel(m: &Motif) -> Motif {
    let mut v = m.clone();
    v.tier = Tier::Illustrative;
    v.kind = Kind::Network;
    v.prob = 1.;
    v.along = 0.86;
    v.cross = 0.40;
    v.bend = 0.17;
    v.radius = m.size[1] * 0.5;
    v.jitter = 0.19;
    v.orient = Orient::Axis;
    v
}

fn batch(name: &str, tube: bool) -> Batch {
    let mut b = Batch::new(
        if tube { Prim::Tube } else { Prim::Mesh },
        if tube { None } else { Some("ball") },
        Tier::Illustrative,
        "human",
        None,
    );
    b.kind = Some(kind_of(name));
    b
}
fn cell(b: &mut Batch, c: V3, axis: V3, axial: f64, width: f64, rgb: V3, mark: f64, q: f64) {
    let y = perp(axis);
    push_mesh(
        b,
        mul(y, width),
        mul(cross(axis, y), width),
        mul(axis, axial),
        c,
        [0.; 3],
        [class_of(rgb), q, 0., mark],
        q,
    );
}
fn line(b: &mut Batch, pts: &[V3], radius: f64, lo: V3, rgb: V3, q: f64) {
    push_tube(b, pts, radius, lo, [class_of(rgb), 0., 0., 0.], q);
}
fn name(b: &Batch) -> &str {
    b.kind
        .as_deref()
        .unwrap_or("")
        .rsplit('#')
        .next()
        .unwrap_or("")
}
fn centre(t: &[f32]) -> V3 {
    [t[3] as f64, t[7] as f64, t[11] as f64]
}
fn ray(x: V3, y: V3, a: f64) -> V3 {
    add(mul(x, a.cos()), mul(y, a.sin()))
}
fn distance(a: V3, b: V3) -> f64 {
    dot(sub(a, b), sub(a, b)).sqrt()
}

// Preserve both measured profiles and add coaxial lamellae in their local
// frames. Each ring scales with its own osteon's radius. Perforating canals
// between adjacent columns are keyed to an axial plane, even at L4.
fn bone(r: &Recipe, pr: &Probe, tile: [i64; 3], out: &mut Vec<Batch>) {
    let Some(m) = r.motifs.iter().find(|m| m.name == "osteon") else {
        return;
    };
    let (lo, hi) = tile_box(tile, r.edge);
    if !out
        .iter()
        .any(|b| b.count > 0 && matches!(name(b), "osteon" | "osteocyte"))
        && (pr.depth(mul(add(lo, hi), 0.5)) - 0.001325).abs() > 0.0012 + r.edge
    {
        return;
    }
    let mut bands = batch("concentric_lamella", true);
    let mut matrix = batch("interstitial_bone_matrix", false);
    let mut bridges = batch("volkmann_canal", true);
    let mut vessels = batch("intracanal_vessel", true);
    let mut lac = batch("osteocyte_lacuna", false);
    let mut canaliculi = batch("canaliculus", true);
    let a = pr.axis0();
    let x = perp(a);
    let y = cross(a, x);
    for b in out.iter() {
        if name(b) == "osteon" {
            for (i, &ix) in b.index.iter().enumerate().take(b.count) {
                let end = b
                    .index
                    .get(i + 1)
                    .map_or(b.points.len() / 4, |k| *k as usize);
                let pts = &b.points[ix as usize * 4..end * 4];
                if pts.len() < 8 {
                    continue;
                }
                let path: Vec<_> = pts
                    .chunks_exact(4)
                    .map(|p| [p[0] as f64, p[1] as f64, p[2] as f64])
                    .collect();
                if r.level == 3 {
                    // Bound this exact clipped interval for end-on sections.
                    let dir = sub(*path.last().unwrap(), path[0]);
                    let axis_len = dot(dir, dir).sqrt();
                    if axis_len > 1e-9 {
                        cell(
                            &mut matrix,
                            add(path[0], mul(dir, 0.5)),
                            a,
                            axis_len * 2.2,
                            pts[3] as f64 * 2.92,
                            [0.89, 0.71, 0.51],
                            116.,
                            b.rank[i],
                        );
                    }
                }
                for j in 0..10 {
                    let factor = 0.96 - 0.071 * j as f64;
                    let tint = if j % 2 == 0 {
                        [0.76, 0.48, 0.31]
                    } else {
                        [0.98, 0.79, 0.56]
                    };
                    line(
                        &mut bands,
                        &path,
                        pts[3] as f64 * factor,
                        [0.; 3],
                        tint,
                        0.5,
                    );
                }
                if r.level == 3 {
                    line(&mut vessels, &path, 5e-6, [0.; 3], [0.73, 0.08, 0.11], 0.3);
                }
            }
        }
        if name(b) == "osteocyte" {
            for (j, t) in b.transforms.chunks_exact(12).enumerate() {
                let c = centre(t);
                let sd = crate::genseed::mix(r.seed as u64, j as i64);
                let tangent = norm([t[0] as f64, t[4] as f64, t[8] as f64]);
                // A lacuna encloses the cell. Anchored narrow processes
                // extend from its equator into the interlamellar matrix.
                cell(
                    &mut lac,
                    c,
                    tangent,
                    26e-6,
                    12e-6,
                    [0.34, 0.18, 0.16],
                    104.,
                    u(sd, 5),
                );
                for k in 0..9 {
                    let dir = ray(x, y, (k as f64 + u(sd, 2)) * TAU / 9.);
                    let end = add(c, mul(dir, 14e-6 + u(sd, k + 9) * 6e-6));
                    let mid = add(mul(add(c, end), 0.5), mul(a, (u(sd, k + 23) - 0.5) * 5e-6));
                    if pr.depth(add(end, lo)) > m.d0 {
                        line(
                            &mut canaliculi,
                            &[c, mid, end],
                            0.24e-6,
                            [0.; 3],
                            [0.38, 0.22, 0.18],
                            u(sd, k + 50),
                        );
                    }
                }
            }
        }
    }
    let p = m.pitch;
    let seed = r.lseed(&m.lattice);
    let col = |i: i64, j: i64| {
        let s = seed.cell(i, j, 0);
        add(
            mul(x, (i as f64 + 0.5 + m.jitter * (2. * u(s, 1) - 1.)) * p),
            mul(y, (j as f64 + 0.5 + m.jitter * (2. * u(s, 2) - 1.)) * p),
        )
    };
    // A neighbour may be inside the field while its column was clipped
    // at one of the two adjacent samples. Require a drawn segment at
    // each proposed junction, using the longitudinal generator's grid.
    let drawn = |i, j, z: f64| {
        let origin = col(i, j);
        let seg = m.seg.min(r.edge);
        let off = u(seed.cell(i, j, 0), 3) * seg;
        let start = ((z - off) / seg).floor() * seg + off;
        let length = seg * if m.continuous { 1. } else { 0.985 };
        let step = length / 6.;
        let k = ((z - start) / step).floor();
        k < 6.
            && [k, k + 1.].iter().all(|idx| {
                (m.d0..=m.d1).contains(&pr.depth(add(origin, mul(a, start + step * idx))))
            })
    };
    let mid = mul(add(lo, hi), 0.5);
    let range = |v: V3, h: f64| {
        let t = dot(mid, v) / h;
        let e = 0.87 * r.edge / h + 1.5;
        (t - e).floor() as i64..=(t + e).ceil() as i64
    };
    for i in range(x, p) {
        for j in range(y, p) {
            for k in range(a, 0.00082) {
                let s = seed.cell(i, j, k);
                if u(s, 31) > 0.62 {
                    continue;
                }
                let (di, dj) = if u(s, 32) < 0.5 { (1, 0) } else { (0, 1) };
                let z = (k as f64 + u(s, 33)) * 0.00082;
                let start = add(col(i, j), mul(a, z));
                let end = add(col(i + di, j + dj), mul(a, z + 0.00011 * (u(s, 34) - 0.5)));
                if !drawn(i, j, z) || !drawn(i + di, j + dj, dot(end, a)) {
                    continue;
                }
                let point = |t: f64| add(start, mul(sub(end, start), t));
                if !(0..=6).all(|q| (m.d0..m.d1).contains(&pr.depth(point(q as f64 / 6.)))) {
                    continue;
                }
                for j in 0..6 {
                    if !owned(point((j as f64 + 0.5) / 6.), tile, r.edge) {
                        continue;
                    }
                    let pts = [point(j as f64 / 6.), point((j + 1) as f64 / 6.)];
                    line(&mut bridges, &pts, 12e-6, lo, [0.56, 0.31, 0.22], 0.4);
                    line(&mut vessels, &pts, 3.8e-6, lo, [0.73, 0.08, 0.11], 0.4);
                }
            }
        }
    }
    // Compact matrix between the osteons. Use independent cut-only
    // ellipsoids on a registered 3D grid. A real cross-section should
    // not look through intact bone to distant, unrelated canals.
    if r.level == 3 {
        for i in 0..6 {
            for j in 0..6 {
                for k in 0..6 {
                    let c = [i, j, k].map(|h| (h as f64 + 0.5) * r.edge / 6.);
                    if (m.d0..m.d1).contains(&pr.depth(add(lo, c))) {
                        cell(
                            &mut matrix,
                            c,
                            a,
                            0.00068,
                            0.00068,
                            [0.91, 0.75, 0.56],
                            118.,
                            0.,
                        );
                    }
                }
            }
        }
    }
    out.extend([bands, bridges, vessels, lac, canaliculi, matrix]);
}

// A smooth common transverse displacement preserves neighbouring lumen
// order. Both levels evaluate the same global centreline at axial z.
fn wave(z: f64, base: V3, a: V3, x: V3, y: V3) -> V3 {
    let t = TAU * z / 0.00163;
    add(
        add(base, mul(a, z)),
        add(
            mul(x, 0.000126 * t.sin()),
            mul(y, 0.000082 * (1.37 * t).cos()),
        ),
    )
}
fn testis(r: &Recipe, pr: &Probe, tile: [i64; 3], out: &mut Vec<Batch>) {
    let Some(m) = r.motifs.iter().find(|m| m.name == "seminiferous") else {
        return;
    };
    let (lo, hi) = tile_box(tile, r.edge);
    let a = pr.axis0();
    let x = perp(a);
    let y = cross(a, x);
    let mid = mul(add(lo, hi), 0.5);
    let step = if r.level == 3 { 0.00047 } else { 14e-6 };
    let range = |v: V3, h: f64, pad: f64| {
        let t = dot(mid, v) / h;
        let e = (0.87 * r.edge + pad) / h;
        (t - e).floor() as i64..=(t + e).ceil() as i64
    };
    let mut wall = batch("seminiferous_tubule", true);
    let mut epithelium = batch("seminiferous_epithelium", false);
    let mut lumen = batch("seminiferous_lumen", true);
    let mut cap = batch("capillary", true);
    let mut germ = batch("germinal_epithelium", true);
    let mut layers = [
        "spermatogonium",
        "primary_spermatocyte",
        "spermatid",
        "sertoli_cell",
        "leydig_cell",
    ]
    .map(|k| batch(k, false));
    let seed = r.lseed(&m.lattice);
    for i in range(x, m.pitch, 0.00029) {
        for j in range(y, m.pitch, 0.00029) {
            let sd = seed.cell(i, j, 0);
            let base = add(
                mul(
                    x,
                    (i as f64 + 0.5 + m.jitter * (2. * u(sd, 1) - 1.)) * m.pitch,
                ),
                mul(
                    y,
                    (j as f64 + 0.5 + m.jitter * (2. * u(sd, 2) - 1.)) * m.pitch,
                ),
            );
            let pt = |z| wave(z, base, a, x, y);
            for k in range(a, step, if r.level == 3 { step } else { 0.00015 }) {
                let z = (k as f64 + 0.5) * step;
                let c = pt(z);
                if !((0..3).all(|i| c[i] >= lo[i] - 0.0002 && c[i] < hi[i] + 0.0002)) {
                    continue;
                }
                if !(m.d0..m.d1).contains(&pr.depth(c)) {
                    continue;
                }
                let s = crate::genseed::mix(sd, k);
                let q = u(s, 1);
                if r.level == 3 {
                    if !owned(c, tile, r.edge) {
                        continue;
                    }
                    let path: Vec<_> = (0..=7)
                        .map(|h| pt((k * 7 + h) as f64 * step / 7.))
                        .collect();
                    if !path.iter().all(|&p| pr.depth(p) > 0.00011) {
                        continue;
                    }
                    for w in path.windows(2) {
                        let dir = sub(w[1], w[0]);
                        let mid = sub(mul(add(w[1], w[0]), 0.5), lo);
                        cell(
                            &mut epithelium,
                            mid,
                            norm(dir),
                            dot(dir, dir).sqrt() * 2.2,
                            m.radius * 2.6,
                            [0.80, 0.43, 0.64],
                            117.,
                            u(sd, 44),
                        );
                    }
                    line(&mut wall, &path, m.radius, lo, [0.48, 0.29, 0.57], q);
                    line(&mut germ, &path, 79e-6, lo, [0.78, 0.50, 0.68], q);
                    line(&mut germ, &path, 54e-6, lo, [0.63, 0.39, 0.64], q);
                    line(&mut lumen, &path, 32e-6, lo, [0.99, 0.86, 0.71], q);
                    continue;
                }
                let ax = norm(sub(pt(z + 1e-6), pt(z - 1e-6)));
                let j0 = norm(cross(ax, x));
                let i0 = cross(j0, ax);
                // Radii follow the parent recipe. Sertoli cells span the
                // epithelium, with their nuclei on the basal side.
                for (layer, (radius, count, w, l, rgb)) in [
                    (89., 40, 12., 13., [0.45, 0.31, 0.67]),
                    (68., 28, 15., 17., [0.68, 0.45, 0.72]),
                    (48., 31, 9., 11., [0.83, 0.61, 0.80]),
                    (66., 6, 10., 64., [0.49, 0.72, 0.77]),
                ]
                .into_iter()
                .enumerate()
                {
                    for h in 0..count {
                        let t = u(s, 51 * layer as i64 + h + 22);
                        let angle = TAU * (h as f64 + 0.5 * q + 0.19 * t) / count as f64;
                        let dir = ray(i0, j0, angle);
                        let pos = add(
                            c,
                            add(
                                mul(dir, (radius + 3. * (t - 0.5)) * 1e-6),
                                mul(ax, 4e-6 * (u(s, 236 + h) - 0.5)),
                            ),
                        );
                        if owned(pos, tile, r.edge) {
                            cell(
                                &mut layers[layer],
                                sub(pos, lo),
                                dir,
                                l * 1e-6,
                                w * 1e-6,
                                rgb,
                                105. + layer as f64,
                                t,
                            );
                        }
                    }
                }
                let cap_point = |t| add(pt(t), add(mul(x, 0.5 * m.pitch), mul(y, 0.5 * m.pitch)));
                if owned(cap_point(z), tile, r.edge) {
                    let pts = [cap_point(k as f64 * step), cap_point((k + 1) as f64 * step)];
                    if pts.iter().all(|&p| pr.depth(p) > m.d0) {
                        line(&mut cap, &pts, 3.5e-6, lo, [0.74, 0.12, 0.19], q);
                    }
                }
                if k.rem_euclid(5) == 0 {
                    let p = add(c, add(mul(x, 0.5 * m.pitch), mul(y, 0.5 * m.pitch)));
                    for h in 0..6 {
                        let centre = add(p, mul(ray(x, y, h as f64 * TAU / 6.), 19e-6));
                        if owned(centre, tile, r.edge) && pr.depth(centre) > m.d0 {
                            cell(
                                &mut layers[4],
                                sub(centre, lo),
                                ax,
                                18e-6,
                                17e-6,
                                [0.99, 0.65, 0.34],
                                109.,
                                u(s, 340 + h),
                            );
                        }
                    }
                }
            }
        }
    }
    out.extend([wall, germ, lumen, cap, epithelium]);
    out.extend(layers);
}

fn ovary(r: &Recipe, pr: &Probe, tile: [i64; 3], out: &mut Vec<Batch>) {
    let (lo, hi) = tile_box(tile, r.edge);
    for b in out.iter_mut() {
        let mark = match name(b) {
            "ovarian_follicle" => 101.,
            "oocyte" => 102.,
            "granulosa_cell" => 103.,
            _ => continue,
        };
        for p in b.params.chunks_exact_mut(4) {
            p[3] = mark;
        }
    }
    let Some(m) = r.motifs.iter().find(|m| m.name == "follicle") else {
        return;
    };
    if r.level == 3 {
        // Small stromal aggregates support the follicles and are kept
        // outside the granulosa. They are not individual cell counts.
        let mut stroma = batch("ovarian_stromal_aggregate", false);
        if let Some(src) = r.motifs.iter().find(|m| m.name == "stroma") {
            let mut profile = src.clone();
            profile.pitch = 0.000185;
            profile.size = [0.000246, 0.000124, 0.000121];
            let follicles = r.instances(m, pr, sub(lo, [0.0003; 3]), add(hi, [0.0003; 3]));
            for f in r.instances(&profile, pr, lo, hi) {
                if !owned(f.c, tile, r.edge)
                    || follicles.iter().any(|x| distance(f.c, x.c) < 0.0002)
                {
                    continue;
                }
                let q = u(f.seed, 150);
                cell(
                    &mut stroma,
                    sub(f.c, lo),
                    f.x,
                    profile.size[0],
                    profile.size[1],
                    [0.66 + 0.22 * q, 0.39 + 0.17 * q, 0.54 + 0.13 * q],
                    115.,
                    q,
                );
            }
        }
        out.push(stroma);
    }
    let mut zona = batch("zona_pellucida", false);
    let mut inner = batch("theca_interna", false);
    let mut outer = batch("theca_externa", false);
    let halo = [0.00015; 3];
    for f in r.instances(m, pr, sub(lo, halo), add(hi, halo)) {
        let scale = f.s[0] / m.size[0];
        if r.level == 4 && owned(f.c, tile, r.edge) {
            cell(
                &mut zona,
                sub(f.c, lo),
                f.z,
                105e-6 * scale,
                105e-6 * scale,
                [1., 0.83, 0.53],
                110.,
                u(f.seed, 12),
            );
        }
        for layer in 0..2 {
            let n = match (r.level, layer) {
                (3, 0) => 22,
                (3, _) => 18,
                (_, 0) => 562,
                _ => 465,
            };
            for k in 0..n {
                let h = 2. * (k as f64 + 0.5) / n as f64 - 1.;
                let theta = k as f64 * 2.39996323;
                let radial = add(mul(ray(f.x, f.y, theta), (1. - h * h).sqrt()), mul(f.z, h));
                let t = ray(f.x, f.y, theta + TAU / 4.);
                let q = u(f.seed, k + 2000 * layer + 20);
                let pos = add(
                    f.c,
                    mul(radial, (107. + layer as f64 * 12. + q * 2.) * scale * 1e-6),
                );
                if !owned(pos, tile, r.edge) {
                    continue;
                }
                if layer == 0 {
                    let w = if r.level == 3 { 36e-6 } else { 14e-6 };
                    cell(
                        &mut inner,
                        sub(pos, lo),
                        radial,
                        13e-6,
                        w,
                        [0.92, 0.46 + 0.15 * q, 0.43],
                        if r.level == 3 { 0. } else { 109. },
                        q,
                    );
                } else {
                    let w = if r.level == 3 { 27e-6 } else { 9e-6 };
                    cell(
                        &mut outer,
                        sub(pos, lo),
                        t,
                        w * 3.2,
                        w,
                        [0.58, 0.34, 0.47],
                        0.,
                        q,
                    );
                }
            }
        }
    }
    out.extend([zona, inner, outer]);
}

// Oxyntic mucosa. Centre the lattice on the neck, with the apical
// endpoint towards the stomach lumen (increasing depth in this SDF).
fn glands(r: &Recipe, pr: &Probe, tile: [i64; 3]) -> Vec<Inst> {
    let (lo, hi) = tile_box(tile, r.edge);
    if (pr.depth(mul(add(lo, hi), 0.5)) - 0.00370).abs() > 0.00039 + 0.87 * r.edge {
        return vec![];
    }
    let Some(mut m) = r.motifs.iter().find(|m| m.name == "gastric_gland").cloned() else {
        return vec![];
    };
    m.at = 0.00370;
    m.size[2] = 0.;
    m.tilt = 0.;
    m.pitch = 94e-6;
    m.jitter = 0.09;
    let pad = [0.000435; 3];
    let all = r.instances(&m, pr, sub(lo, pad), add(hi, pad));
    // Competing seeds on an oblique isosurface can project to the same
    // patch. Select the lower key using a halo, independently of the tile.
    let mut keep = Vec::new();
    for f in &all {
        if (0..3).any(|i| f.c[i] < lo[i] - 0.000365 || f.c[i] > hi[i] + 0.000365) {
            continue;
        }
        if all
            .iter()
            .any(|g| g.seed < f.seed && distance(f.c, g.c) < 73e-6)
        {
            continue;
        }
        if (pr.depth(f.c) - m.at).abs() < 20e-6 {
            keep.push(*f);
        }
    }
    keep
}
fn column(f: &Inst, t: f64) -> V3 {
    add(
        f.c,
        add(
            mul(f.z, t),
            mul(f.x, 4e-6 * (TAU * t / 0.00043 + u(f.seed, 1) * TAU).sin()),
        ),
    )
}
fn gastric_wall(t: f64) -> (f64, f64) {
    let pit = ((t - 0.00012) / 0.00018).clamp(0., 1.);
    let outer = (27. + 9. * pit + 2. * (t * 19000.).cos()) * 1e-6;
    (outer, (6. + 14. * pit * pit) * 1e-6)
}
fn loop_point(f: &Inst, i: i64) -> V3 {
    let h = if i <= 10 { i } else { 21 - i };
    let t = (-297. + h as f64 * 55.) * 1e-6;
    let side = if i <= 10 { 1. } else { -1. };
    let phase = (h as f64) * 0.23 + side * 0.45;
    add(column(f, t), mul(ray(f.x, f.y, phase), 40e-6))
}
pub(super) fn mucosal_loops(
    r: &Recipe,
    pr: &Probe,
    tile: [i64; 3],
    rad: f64,
    mut emit: impl FnMut(&[V3], V3, f64, u64, usize),
) {
    // Ascending and descending limbs with a shared apex. Split by
    // global arc index so L4 never needs an unloaded distant root.
    for f in glands(r, pr, tile) {
        let path = |i: i64| loop_point(&f, i);
        for i in 0..=21 {
            let a = path(i);
            let b = path((i + 1) % 22);
            if owned(mul(add(a, b), 0.5), tile, r.edge)
                && pr.depth(a) < 0.004
                && pr.depth(b) < 0.004
            {
                emit(
                    &[a, b],
                    sub(b, a),
                    rad,
                    crate::genseed::mix(f.seed, 217 + i),
                    0,
                );
            }
        }
    }
}
fn stomach(r: &Recipe, pr: &Probe, tile: [i64; 3], out: &mut Vec<Batch>) {
    let lo = tile_box(tile, r.edge).0;
    let units = glands(r, pr, tile);
    if units.is_empty() {
        return;
    }
    for b in out.iter_mut().filter(|b| name(b) == "surface_mucous_cell") {
        let keep: Vec<_> = b
            .transforms
            .chunks_exact(12)
            .map(|t| {
                let pos = add(centre(t), lo);
                units
                    .iter()
                    .all(|f| distance(pos, column(f, 287e-6)) > 31e-6)
            })
            .collect();
        *b = b.select(&keep);
    }
    let mut gland = batch("gastric_gland", true);
    let mut cavity = batch("gastric_pit", true);
    let mut foveola = batch("foveolar_epithelium", true);
    let mut fundus = batch("zymogenic_gland_base", true);
    let mut plexus = batch("periglandular_plexus", true);
    let mut mouths = batch("foveolar_rim", false);
    let mut shells =
        ["surface_mucous_cell", "parietal_cell", "chief_cell"].map(|n| batch(n, false));
    for f in units {
        if r.level == 3 {
            if !owned(f.c, tile, r.edge) {
                continue;
            }
            let mut pts = vec![];
            let mut outer = vec![];
            let mut inner = vec![];
            for j in 0..=12 {
                let t = (j as f64 - 6.) * 50e-6;
                let (radius, hole) = gastric_wall(t);
                pts.push(column(&f, t));
                outer.push(radius);
                inner.push(hole);
            }
            let q = u(f.seed, 3);
            push_tube_var(
                &mut gland,
                &pts,
                &outer,
                lo,
                [class_of([0.91, 0.38 + 0.21 * q, 0.45]), 0., 0., 0.],
                q,
            );
            push_tube_var(
                &mut cavity,
                &pts[1..],
                &inner[1..],
                lo,
                [class_of([0.43, 0.19, 0.27]), 0., 0., 0.],
                q,
            );
            // Separate basal, oxyntic and pit compartments. All share
            // knots and the same lumen as the fine epithelial rings.
            let jacket: Vec<f64> = outer.iter().map(|x| x + 0.7e-6).collect();
            push_tube_var(
                &mut fundus,
                &pts[..4],
                &jacket[..4],
                lo,
                [class_of([0.42, 0.34, 0.67]), 0., 0., 0.],
                q,
            );
            push_tube_var(
                &mut foveola,
                &pts[9..],
                &jacket[9..],
                lo,
                [class_of([0.47, 0.77, 0.76]), 0., 0., 0.],
                q,
            );
            fundus.mark_tube_ends(1);
            cell(
                &mut mouths,
                sub(pts[12], lo),
                f.z,
                27e-6,
                90e-6,
                [0.68, 0.87, 0.80],
                114.,
                q,
            );
            if u(f.seed, 113) < 0.35 {
                let vessel: Vec<_> = (0..=22).map(|i| loop_point(&f, i % 22)).collect();
                line(&mut plexus, &vessel, 3.5e-6, lo, [0.72, 0.08, 0.16], q);
            }
            gland.mark_tube_ends(1);
            cavity.mark_tube_ends(1);
            continue;
        }
        for k in 0..38 {
            let t = (k as f64 - 18.5) * 15.6e-6;
            let c = column(&f, t);
            let (outer, hole) = gastric_wall(t);
            if (0..3).any(|i| c[i] < lo[i] - outer || c[i] > lo[i] + r.edge + outer) {
                continue;
            }
            let n = if k >= 28 { 13 } else { 8 };
            for j in 0..n {
                let q = u(f.seed, 70 + k * 16 + j);
                let dir = ray(
                    f.x,
                    f.y,
                    TAU * (j as f64 + 0.1 * (q - 0.5) + 0.12 * k as f64) / n as f64,
                );
                let p = add(c, mul(dir, (outer + hole) * 0.5));
                if !owned(p, tile, r.edge) || pr.depth(p) > 0.004 {
                    continue;
                }
                let (kind, rgb) = if t >= 120e-6 {
                    (0, [0.56, 0.81, 0.79])
                } else if t < -140e-6 && q > 0.12 || t < -65e-6 && q > 0.69 {
                    (2, [0.34, 0.39, 0.71])
                } else {
                    (1, [0.94, 0.37 + 0.13 * q, 0.41])
                };
                cell(
                    &mut shells[kind],
                    sub(p, lo),
                    dir,
                    outer - hole,
                    16.7e-6,
                    rgb,
                    111. + kind as f64,
                    q,
                );
            }
        }
    }
    out.extend([gland, cavity, foveola, fundus, plexus, mouths]);
    out.extend(shells);
}
pub(super) fn decorate(r: &Recipe, pr: &Probe, tile: [i64; 3], out: &mut Vec<Batch>) {
    match r.family.as_str() {
        "tissue.bone" => bone(r, pr, tile, out),
        "tissue.testis" => testis(r, pr, tile, out),
        "tissue.ovary" => ovary(r, pr, tile, out),
        "tissue.stomach" => stomach(r, pr, tile, out),
        _ => (),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gen::batch::enforce_budget;
    use crate::gen::spec::GenSpec;
    use std::collections::BTreeSet;
    struct Wall(f64);
    impl BodyQuery for Wall {
        fn field(&self, n: &str, p: V3) -> Option<V3> {
            match n {
                "signed_distance" => Some([-self.0 - p[2], 0., 0.]),
                "tissue_axis" | "tissue_axis0" => Some([0., 0., 1.]),
                _ => None,
            }
        }
        fn inside(&self, p: V3) -> bool {
            p[2] + self.0 > 0.
        }
    }
    fn model(family: &str, level: u32, sid: &str) -> Recipe {
        let file = format!(
            "{}/../../../generators/tissue.{}.l4/generator.json",
            env!("CARGO_MANIFEST_DIR"),
            family
        );
        let spec = GenSpec::parse(&std::fs::read_to_string(file).unwrap()).unwrap();
        Recipe {
            id: format!("tissue.{family}.l{level}"),
            level,
            edge: if level == 3 { 0.002 } else { 0.00016 },
            sid: sid.into(),
            motifs: parse_motifs(spec.recipe.as_ref().unwrap()).unwrap(),
            seed: 0,
            child: None,
            family: format!("tissue.{family}"),
        }
    }
    fn present(bs: &[Batch]) -> BTreeSet<&str> {
        bs.iter().filter(|q| q.count > 0).map(name).collect()
    }
    #[test]
    fn cortical_dimensions_and_canaliculi() {
        for sid in ["femur_l", "femur_r"] {
            let r = model("bone", 3, sid);
            let mut bs = r.region(&Wall(0.00025), [0; 3]);
            assert!(!enforce_budget(&mut bs, 4000, 900000));
            for (kind, lo, hi) in [("osteon", 159., 266.), ("haversian_canal", 18.5, 88.4)] {
                let tube = bs.iter().find(|b| name(b) == kind && b.count > 0).unwrap();
                assert!(tube
                    .points
                    .chunks_exact(4)
                    .all(|p| (lo..=hi).contains(&(p[3] * 2e6))));
            }
            let ks = present(&bs);
            assert!(ks.contains("concentric_lamella") && ks.contains("volkmann_canal"));
            let r = model("bone", 4, sid);
            let mut b = r.region(&Wall(0.001), [0; 3]);
            assert!(!enforce_budget(&mut b, 6000, 900000));
            let cells = b
                .iter()
                .find(|b| name(b) == "osteocyte" && b.count > 0)
                .unwrap();
            let arms = b.iter().find(|b| name(b) == "canaliculus").unwrap();
            assert_eq!(arms.count, 9 * cells.count);
            for (i, t) in cells.transforms.chunks_exact(12).enumerate() {
                for &j in &arms.index[i * 9..i * 9 + 9] {
                    let p = &arms.points[j as usize * 4..];
                    assert_eq!(centre(t), [p[0] as f64, p[1] as f64, p[2] as f64]);
                }
            }
        }
    }
    #[test]
    fn gastric_pit_and_basal_gland_share_axis_and_avoid_lumen() {
        let wall = Wall(0.0037);
        let r = model("stomach", 3, "stomach");
        let mut b = r.region(&wall, [0; 3]);
        assert!(!enforce_budget(&mut b, 4000, 900000));
        let g = b
            .iter()
            .find(|b| name(b) == "gastric_gland" && b.count > 0)
            .unwrap();
        let p = b
            .iter()
            .find(|b| name(b) == "gastric_pit" && b.count > 0)
            .unwrap();
        assert_eq!(g.count, p.count);
        for (wall, pit) in g.points.chunks_exact(52).zip(p.points.chunks_exact(48)) {
            assert!(pit[47] > pit[3]);
            for (a, b) in wall[4..].chunks_exact(4).zip(pit.chunks_exact(4)) {
                assert_eq!(&a[..3], &b[..3]);
                assert!(a[3] > b[3]);
            }
        }
        let r = model("stomach", 4, "stomach");
        for (k, n) in [
            (-2, "chief_cell"),
            (-1, "parietal_cell"),
            (1, "surface_mucous_cell"),
        ] {
            let mut b = r.region(&wall, [0, 0, k]);
            assert!(!enforce_budget(&mut b, 6000, 900000));
            let kinds = present(&b);
            assert!(kinds.contains(n), "{n} {kinds:?}");
            assert!(kinds.contains("capillary"));
        }
    }
    #[test]
    fn matched_follicle_and_ordered_tubule_layers() {
        let wall = Wall(0.00065);
        for sid in ["ovary_l", "ovary_r"] {
            let r = model("ovary", 3, sid);
            let b = r.region(&wall, [0; 3]);
            let f = b
                .iter()
                .find(|b| name(b) == "ovarian_follicle" && b.count > 0)
                .unwrap();
            let c = centre(&f.transforms);
            let r = model("ovary", 4, sid);
            let tile = c.map(|x| (x / r.edge).floor() as i64);
            let origin = tile_box(tile, r.edge).0;
            let mut b = r.region(&wall, tile);
            assert!(!enforce_budget(&mut b, 6000, 900000));
            for n in ["oocyte", "zona_pellucida"] {
                assert!(b.iter().filter(|b| name(b) == n).any(|b| b
                    .transforms
                    .chunks_exact(12)
                    .any(|t| distance(add(centre(t), origin), c) < 1e-8)));
            }
            let kinds = present(&b);
            for n in ["theca_interna", "theca_externa", "granulosa_cell"] {
                assert!(kinds.contains(n), "{n}");
            }
        }
        for sid in ["testis_l", "testis_r"] {
            let r = model("testis", 3, sid);
            let mut b = r.region(&wall, [0; 3]);
            assert!(!enforce_budget(&mut b, 4000, 900000));
            let kinds = present(&b);
            assert!(kinds.contains("seminiferous_lumen") && kinds.contains("seminiferous_tubule"));
            let r = model("testis", 4, sid);
            let mut all = BTreeSet::new();
            for x in -1..=1 {
                for y in -1..=1 {
                    let mut b = r.region(&wall, [x, y, 0]);
                    assert!(!enforce_budget(&mut b, 6000, 900000));
                    all.extend(present(&b).into_iter().map(str::to_owned));
                }
            }
            for n in [
                "spermatogonium",
                "primary_spermatocyte",
                "spermatid",
                "sertoli_cell",
                "leydig_cell",
                "capillary",
            ] {
                assert!(all.contains(n), "{n}");
            }
        }
    }
}
