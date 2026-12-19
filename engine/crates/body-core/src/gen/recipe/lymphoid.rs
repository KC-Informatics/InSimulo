//! Illustrative histological context for the existing immune motifs.
//! Retain the parent cells, capillary graph and identities. Added profiles
//! are not counted as individual B/T cells or assigned expression data.
use super::*;

pub(super) fn overview(m: &Motif) -> Motif {
    let mut profile = m.clone();
    profile.tier = Tier::Illustrative;
    if m.name == "follicle" {
        // The centroid and radius remain stable across tile ownership.
        profile.pitch = 0.00086;
        profile.size = [0.00059; 3];
        profile.size_jit = 0.16;
        profile.jitter = 0.12;
        profile.prob = 0.81;
        profile.d0 = 0.00033;
    } else {
        profile.kind = Kind::Network;
        profile.radius = m.size[1] * 0.5;
        profile.pitch = if m.name == "arteriole" {
            0.00073
        } else {
            0.00092
        };
        profile.orient = Orient::Axis;
        profile.prob = 1.;
        profile.along = 0.9;
        profile.cross = 0.35;
        profile.bend = 0.155;
        profile.jitter = 0.22;
    }
    profile
}

fn layer(name: &str, tube: bool) -> Batch {
    let mut b = if tube {
        Batch::new(Prim::Tube, None, Tier::Illustrative, "human", None)
    } else {
        Batch::new(Prim::Mesh, Some("ball"), Tier::Illustrative, "human", None)
    };
    b.kind = Some(kind_of(name));
    b
}

fn center(t: &[f32]) -> V3 {
    [t[3] as f64, t[7] as f64, t[11] as f64]
}
fn column(t: &[f32], i: usize) -> V3 {
    [t[i] as f64, t[i + 4] as f64, t[i + 8] as f64]
}
fn paint(rgb: V3) -> [f64; 4] {
    [class_of(rgb), 0., 0., 0.]
}
fn egg(b: &mut Batch, p: V3, axis: V3, l: f64, w: f64, rgb: V3, rank: f64) {
    let n = perp(axis);
    push_mesh(
        b,
        mul(axis, l),
        mul(n, w),
        mul(cross(axis, n), w),
        p,
        [0.; 3],
        paint(rgb),
        rank,
    );
}

pub(super) fn weave(r: &Recipe, pr: &Probe, corner: V3, out: &mut Vec<Batch>) {
    let spleen = r.family == "tissue.spleen";
    if r.level == 4 {
        let mut nuclei = layer("lymphocyte_nucleus", false);
        let mut phagocyte = layer("macrophage_nucleus", false);
        let mut lining = layer("sinusoidal_lining", false);
        for b in out.iter_mut() {
            match b
                .kind
                .as_deref()
                .and_then(|v| v.rsplit('#').next())
                .unwrap_or("")
            {
                "lymphocyte" if b.prim == Prim::Mesh => {
                    for (t, a) in b
                        .transforms
                        .chunks_exact(12)
                        .zip(b.params.chunks_exact_mut(4))
                    {
                        let q = a[1] as f64;
                        a[0] = class_of([0.61 + 0.2 * q, 0.48 + 0.16 * q, 0.78 + 0.13 * q]) as f32;
                        // Keep some cells intact. This leaves room for the
                        // immune network and circulating cells before thinning.
                        if !spleen && q > 0.65 {
                            a[0] = class_of([0.51, 0.30 + 0.18 * q, 0.68]) as f32;
                            continue;
                        }
                        // Recess the near membrane to expose the eccentric nucleus.
                        a[3] = 40.;
                        if !spleen {
                            push_mesh(
                                &mut nuclei,
                                mul(column(t, 0), 0.78),
                                mul(column(t, 1), 0.74),
                                mul(column(t, 2), 0.8),
                                add(center(t), mul(column(t, 0), 0.07)),
                                [0.; 3],
                                paint([0.30 + 0.20 * q, 0.16 + 0.14 * q, 0.44 + 0.22 * q]),
                                q,
                            );
                        }
                    }
                }
                "macrophage" if spleen && b.prim == Prim::Mesh => {
                    for (t, a) in b
                        .transforms
                        .chunks_exact(12)
                        .zip(b.params.chunks_exact_mut(4))
                    {
                        let q = a[1] as f64;
                        a[3] = 40.;
                        egg(
                            &mut phagocyte,
                            add(center(t), mul(column(t, 0), 0.14)),
                            norm(column(t, 1)),
                            9.5e-6,
                            7e-6,
                            [0.51, 0.22 + 0.14 * q, 0.43],
                            q,
                        );
                    }
                }
                "lymphocyte_nucleus" => {
                    for a in b.params.chunks_exact_mut(4) {
                        a[0] = class_of([0.33 + 0.2 * a[1] as f64, 0.16, 0.49 + 0.17 * a[1] as f64])
                            as f32;
                    }
                }
                "erythrocyte" if spleen && b.prim == Prim::Mesh && b.rbc_flow.is_empty() => {
                    for a in b.params.chunks_exact_mut(4) {
                        let q = a[1] as f64;
                        a[0] = class_of([0.65 + 0.31 * q, 0.10 + 0.16 * q, 0.15 + 0.11 * q]) as f32;
                    }
                }
                "sinusoid" if spleen && b.prim == Prim::Tube => {
                    // Longitudinal stave cells tangent to each actual wall.
                    for (i, &start) in b.index.iter().enumerate() {
                        let end = b
                            .index
                            .get(i + 1)
                            .map(|v| *v as usize)
                            .unwrap_or(b.points.len() / 4);
                        let pts = &b.points[start as usize * 4..end * 4];
                        for pair in pts.windows(8).step_by(4) {
                            let p = [pair[0] as f64, pair[1] as f64, pair[2] as f64];
                            let q = [pair[4] as f64, pair[5] as f64, pair[6] as f64];
                            let len = dot(sub(q, p), sub(q, p)).sqrt();
                            if len < 8e-6 {
                                continue;
                            }
                            let ax = norm(sub(q, p));
                            let n = perp(ax);
                            for k in 0..3 {
                                let a = TAU * (b.rank[i] + k as f64 / 3.);
                                let offset = add(mul(n, a.cos()), mul(cross(ax, n), a.sin()));
                                let mid = add(
                                    mul(add(p, q), 0.5),
                                    mul(offset, (pair[3] + pair[7]) as f64 * 0.5),
                                );
                                if pr.depth(add(corner, mid)) > 2e-6 {
                                    egg(
                                        &mut lining,
                                        mid,
                                        ax,
                                        16e-6f64.min(len * 0.88),
                                        3.3e-6,
                                        [0.76, 0.37, 0.47],
                                        b.rank[i],
                                    );
                                }
                            }
                        }
                    }
                }
                _ => {}
            }
        }
        out.extend([nuclei, phagocyte, lining]);
        return;
    }
    let mut core = layer("germinal_centre", false);
    let mut mantle = layer("mantle_zone", false);
    let mut pals = layer("periarteriolar_lymphoid_sheath", false);
    let mut artery = layer("central_arteriole", true);
    let mut sinuses = layer("splenic_sinus", true);
    let mut subcapsular = layer("subcapsular_sinus", true);
    let mut trab = layer("trabecula", true);
    for b in out.iter_mut().filter(|b| b.prim == Prim::Mesh) {
        let name = b
            .kind
            .as_deref()
            .unwrap_or("")
            .rsplit('#')
            .next()
            .unwrap_or("");
        if name == "red_pulp_cord" {
            for (t, a) in b
                .transforms
                .chunks_exact(12)
                .zip(b.params.chunks_exact_mut(4))
            {
                let u = a[1] as f64;
                a[0] = class_of([0.58 + 0.35 * u, 0.15 + 0.16 * u, 0.23 + 0.13 * u]) as f32;
                if u > 0.17 {
                    continue;
                }
                // The sinuses wind around the outside of their own cord.
                let mut path = Vec::new();
                for k in -2..=2 {
                    let s = k as f64 * 0.5;
                    let p = add(
                        center(t),
                        add(
                            mul(column(t, 0), 0.49 * s),
                            add(
                                mul(column(t, 1), 0.47 * (s * 1.8).cos()),
                                mul(column(t, 2), 0.47 * (s * 1.8).sin()),
                            ),
                        ),
                    );
                    path.push(p);
                }
                if path.iter().all(|p| pr.depth(add(*p, corner)) > 10e-6) {
                    push_tube(
                        &mut sinuses,
                        &path,
                        10e-6,
                        [0.; 3],
                        paint([0.47, 0.10, 0.25]),
                        u,
                    );
                    sinuses.mark_tube_ends(3);
                }
            }
        }
        if name != "white_pulp" && name != "lymphoid_follicle" {
            continue;
        }
        for (t, a) in b
            .transforms
            .chunks_exact(12)
            .zip(b.params.chunks_exact_mut(4))
        {
            let c = center(t);
            let phase = a[1] as f64;
            let x = column(t, 0);
            let y = column(t, 1);
            let z = column(t, 2);
            let size = dot(x, x).sqrt();
            a[0] = class_of([0.48, 0.29, 0.56]) as f32;
            a[3] = 40.;
            egg(
                &mut core,
                add(c, mul(x, 0.073)),
                norm(z),
                size * 0.46,
                size * 0.43,
                [0.91, 0.65, 0.63],
                phase,
            );
            // Recess the single opaque core and display pale proliferative
            // clusters at different depths within its own envelope.
            if !spleen {
                *core.params.last_mut().unwrap() = 40.;
            }
            for i in 0..28 {
                let angle = 2.39996322973 * i as f64 + TAU * phase;
                let d = (i as f64 + 0.5) / 14. - 1.;
                let rr = (1. - d * d).sqrt();
                let n = add(
                    mul(z, d),
                    add(mul(x, angle.cos() * rr), mul(y, angle.sin() * rr)),
                );
                let h = (angle * 1.9).cos();
                let loc = add(add(c, mul(x, 0.073)), mul(n, 0.16 + 0.05 * h));
                if pr.depth(add(loc, corner)) > size * 0.085 {
                    egg(
                        &mut core,
                        loc,
                        norm(n),
                        size * 0.17,
                        size * 0.138,
                        [0.81 + 0.094 * h, 0.54 + 0.09 * h, 0.65 + 0.065 * h],
                        (h + 1.) * 0.5,
                    );
                }
            }
            // Aggregate mantle islands on an equal-area spiral, staggered
            // radially so there is no uniform opaque shell over the centre.
            for i in 0..58 {
                let h = (i as f64 + 0.5) / 29. - 1.;
                let ang = 2.39996322973 * i as f64 + phase * TAU;
                let rr = (1. - h * h).sqrt();
                let n = add(
                    mul(z, h),
                    add(mul(x, rr * ang.cos()), mul(y, rr * ang.sin())),
                );
                let f = (ang * 5.7).sin();
                let p = add(c, mul(n, 0.395 + 0.028 * f));
                if pr.depth(add(corner, p)) < size * 0.06 {
                    continue;
                }
                egg(
                    &mut mantle,
                    p,
                    norm(n),
                    size * 0.152,
                    size * (0.132 + 0.022 * f),
                    [0.48 + 0.10 * f, 0.29 + 0.063 * f, 0.62 + 0.07 * f],
                    (f + 1.) * 0.5,
                );
            }
            if spleen {
                // Eccentric arteriole, with a cuff of lymphatic tissue.
                let mut path = Vec::new();
                for i in -6..=6 {
                    let s = i as f64 / 6.;
                    let p = add(
                        c,
                        add(
                            mul(z, s * 0.64),
                            add(
                                mul(x, -0.28 + 0.045 * (3. * s).sin()),
                                mul(y, 0.06 * (2. * s).cos()),
                            ),
                        ),
                    );
                    path.push(p);
                }
                if path.iter().all(|p| pr.depth(add(*p, corner)) > 22e-6) {
                    push_tube(
                        &mut artery,
                        &path,
                        19e-6,
                        [0.; 3],
                        paint([0.98, 0.24, 0.18]),
                        phase,
                    );
                    artery.mark_tube_ends(3);
                    for p in &path[1..12] {
                        egg(
                            &mut pals,
                            *p,
                            norm(z),
                            size * 0.15,
                            size * 0.19,
                            [0.42, 0.23, 0.53],
                            phase,
                        );
                        *pals.params.last_mut().unwrap() = 40.;
                    }
                }
            }
        }
    }
    if !spleen {
        // At this scale a reticular cord represents a cluster of
        // lymphocytes in the interfollicular stroma. Reuse the same
        // follicle seeds (including the halo) to leave the centres clear.
        let mut stroma = layer("interfollicular_tissue", false);
        if let Some(m) = r.motifs.iter().find(|m| m.name == "follicle") {
            let pad = [0.00045; 3];
            let follicles = r.instances(
                &overview(m),
                pr,
                sub(corner, pad),
                add(corner, [r.edge + pad[0]; 3]),
            );
            let step = r.edge / 9.;
            let lat = r.lseed("interfollicular");
            for i in 0..729 {
                let ijk = [i % 9, (i / 9) % 9, i / 81];
                let idx: [i64; 3] =
                    std::array::from_fn(|j| (corner[j] / step).round() as i64 + ijk[j]);
                let sd = lat.cell(idx[0], idx[1], idx[2]);
                let p: V3 =
                    std::array::from_fn(|j| step * (ijk[j] as f64 + 0.20 + 0.60 * u(sd, j as i64)));
                let q = add(p, corner);
                if !(pr.depth(q) > 0.00013)
                    || follicles
                        .iter()
                        .any(|f| dot(sub(q, f.c), sub(q, f.c)) < (0.54 * f.s[0] + 45e-6).powi(2))
                {
                    continue;
                }
                let tint = u(sd, 4);
                egg(
                    &mut stroma,
                    p,
                    rand_dir(sd, 5),
                    0.000225,
                    0.00012,
                    [0.55 + 0.20 * tint, 0.29 + 0.08 * tint, 0.47 + 0.12 * tint],
                    tint,
                );
            }
        }
        out.push(stroma);
    }
    if !spleen && r.sid.ends_with("capsule_of_lymph_node") {
        capsule(pr, corner, r.edge, &mut subcapsular, &mut trab);
    }
    // Optional sinus profiles thin before the arterial cuff and centres.
    out.extend([core, pals, artery, subcapsular, trab, mantle, sinuses]);
}

// Trace arcs across the signed-distance field immediately below the
// capsule. Project each sample again to follow the curved node surface.
fn capsule(pr: &Probe, corner: V3, edge: f64, sinus: &mut Batch, trab: &mut Batch) {
    let pitch = edge / 5.;
    for i in 0..125 {
        let p = add(
            corner,
            [(i % 5) as f64, (i / 5 % 5) as f64, (i / 25) as f64].map(|x| (x + 0.5) * pitch),
        );
        let d = pr.depth(p);
        if !(0.0..pitch).contains(&d) {
            continue;
        }
        let Some(n) = pr.normal(p) else {
            continue;
        };
        let v = perp(n);
        let mut path = vec![];
        for j in -3..=3 {
            let q = add(p, mul(v, j as f64 * pitch / 5.));
            let Some(m) = pr.normal(q) else {
                break;
            };
            let near = add(q, mul(m, pr.depth(q) - 0.000095));
            if !(0.000045..0.000155).contains(&pr.depth(near)) {
                break;
            }
            path.push(sub(near, corner));
        }
        if path.len() != 7 {
            continue;
        }
        let q = i as f64 / 125.;
        push_tube(sinus, &path, 34e-6, [0.; 3], paint([0.87, 0.61, 0.57]), q);
        sinus.mark_tube_ends(3);
        if i % 4 == 0 {
            let mut beam = vec![path[3]];
            for j in 1..=4 {
                let pos = add(
                    path[3],
                    add(
                        mul(n, -0.00016 * j as f64),
                        mul(v, 0.000013 * (j * j) as f64),
                    ),
                );
                if pr.depth(add(pos, corner)) < 40e-6 {
                    break;
                }
                beam.push(pos);
            }
            if beam.len() > 2 {
                push_tube(trab, &beam, 36e-6, [0.; 3], paint([0.77, 0.44, 0.39]), q);
                trab.mark_tube_ends(3);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gen::batch::checksum;
    struct Sphere;
    impl BodyQuery for Sphere {
        fn field(&self, key: &str, p: V3) -> Option<V3> {
            match key {
                "signed_distance" => Some([dot(p, p).sqrt() - 0.0033, 0., 0.]),
                "tissue_axis" | "tissue_axis0" => Some([0., 0., 1.]),
                _ => None,
            }
        }
        fn inside(&self, p: V3) -> bool {
            dot(p, p).sqrt() < 0.0033
        }
    }
    #[test]
    fn layered_immune_sections() {
        for (family, base, src) in [
            (
                "tissue.spleen",
                "diaphragmatic_surface_of_spleen",
                include_str!("../../../../../../generators/tissue.spleen.l3/generator.json"),
            ),
            (
                "tissue.lymphoid",
                "capsule_of_lymph_node",
                include_str!("../../../../../../generators/tissue.lymphoid.l3/generator.json"),
            ),
        ] {
            for prefix in ["", "yao_"] {
                let sid = format!("{prefix}{base}");
                let s: Value = serde_json::from_str(src).unwrap();
                for level in [3, 4] {
                    let r = Recipe {
                        family: family.into(),
                        id: format!("{family}.l{level}"),
                        level,
                        edge: if level == 3 { 0.002 } else { 0.00016 },
                        sid: sid.clone(),
                        motifs: parse_motifs(&s["recipe"]).unwrap(),
                        seed: 0,
                        child: None,
                    };
                    let mut kinds = std::collections::HashSet::new();
                    for tile in [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [-1, -1, -1]] {
                        let b = r.region(&Sphere, tile);
                        if tile == [0, 0, 0] {
                            assert_eq!(
                                checksum(&b, r.edge),
                                checksum(&r.region(&Sphere, tile), r.edge)
                            );
                        }
                        for x in &b {
                            assert!(x.transforms.iter().chain(&x.points).all(|v| v.is_finite()));
                            assert_eq!(x.params.len(), 4 * x.count);
                            assert_eq!(x.rank.len(), x.count);
                            kinds.insert(
                                x.kind
                                    .as_deref()
                                    .unwrap()
                                    .rsplit('#')
                                    .next()
                                    .unwrap()
                                    .to_string(),
                            );
                        }
                    }
                    let expected: &[&str] = match (level, family == "tissue.spleen") {
                        (3, true) => &[
                            "germinal_centre",
                            "central_arteriole",
                            "periarteriolar_lymphoid_sheath",
                            "splenic_sinus",
                        ],
                        (3, false) => &[
                            "germinal_centre",
                            "mantle_zone",
                            "trabecula",
                            "subcapsular_sinus",
                        ],
                        (4, true) => &["sinusoidal_lining", "erythrocyte"],
                        _ => &["lymphocyte", "lymphocyte_nucleus", "capillary"],
                    };
                    for k in expected {
                        assert!(
                            kinds.contains(*k),
                            "{sid} L{level}: missing {k} in {kinds:?}"
                        );
                    }
                }
            }
        }
    }
}
