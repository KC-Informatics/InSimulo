//! Illustrative sections of skeletal muscle, cartilage and adult salivary
//! glands. Lengths in metres. Section materials 141..158 in detail.wgsl.
//! Cell-type keys are kept separate from the illustrative matrix layers.
use super::*;

fn layer(name: &str, tube: bool) -> Batch {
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
fn oval(b: &mut Batch, c: V3, z: V3, h: f64, w: f64, v: f64, rgb: V3, mark: f64, q: f64) {
    let x = perp(z);
    push_mesh(
        b,
        mul(x, w),
        mul(cross(z, x), v),
        mul(z, h),
        c,
        [0.; 3],
        [class_of(rgb), q, 0., mark],
        q,
    );
}
fn cord(b: &mut Batch, points: &[V3], rad: f64, lo: V3, colour: V3, q: f64) {
    push_tube(b, points, rad, lo, [class_of(colour), 0., 0., 0.], q);
}
fn ray(x: V3, y: V3, t: f64) -> V3 {
    add(mul(x, t.cos()), mul(y, t.sin()))
}
fn label(b: &Batch) -> &str {
    b.kind
        .as_deref()
        .unwrap_or("")
        .rsplit('#')
        .next()
        .unwrap_or("")
}
fn len(d: V3) -> f64 {
    dot(d, d).sqrt()
}
pub(super) fn special(r: &Recipe, m: &Motif) -> bool {
    match r.family.as_str() {
        "tissue.salivary" => matches!(m.name.as_str(), "lobule" | "acinus" | "acinar_cell"),
        "tissue.cartilage" if !fibrous(&r.sid) => {
            !m.name.starts_with("outer_coat_") || !coat(&r.sid)
        }
        _ => false,
    }
}
pub(super) fn decorate(r: &Recipe, pr: &Probe, tile: [i64; 3], out: &mut Vec<Batch>) {
    match r.family.as_str() {
        "tissue.skeletal_muscle" => muscle(r, pr, tile, out),
        "tissue.cartilage" if !fibrous(&r.sid) => cartilage(r, pr, tile, out),
        "tissue.salivary" => salivary(r, pr, tile, out, None),
        _ => {}
    }
}

// The actual fibre and capillary batches are read-only. Bound each
// longitudinal interval by one analytic section, registered to its own
// sarcomere phase, and seat nuclei just under the surface.
fn muscle(r: &Recipe, pr: &Probe, tile: [i64; 3], out: &mut Vec<Batch>) {
    let survey = r.level == 3;
    let mut section = layer(
        if survey {
            "perimysial_section"
        } else {
            "myofibril_section"
        },
        false,
    );
    let mut nuclei = layer("myonucleus", false);
    let mut septum = layer("perimysium", true);
    let mut peripheral = layer("subsarcolemmal_sheath", true);
    let parent = if survey {
        "muscle_fascicle"
    } else {
        "skeletal_muscle_fibre"
    };
    for b in out.iter().filter(|b| label(b) == parent) {
        for (j, &index) in b.index.iter().enumerate() {
            let first = index as usize;
            let stop = b
                .index
                .get(j + 1)
                .map_or(b.points.len() / 4, |&k| k as usize);
            if stop < first + 2 {
                continue;
            }
            let point = |k: usize| {
                let t = &b.points[4 * k..];
                [t[0] as f64, t[1] as f64, t[2] as f64]
            };
            let start = point(first);
            let end = point(stop - 1);
            let axis = sub(end, start);
            let length = len(axis);
            if length < 1e-8 {
                continue;
            }
            let z = norm(axis);
            let x = perp(z);
            let y = cross(z, x);
            let rad = b.points[4 * first + 3] as f64;
            let q = b.rank[j];
            let phase = if survey {
                q
            } else {
                (-2. - b.drug_xi[first] as f64).rem_euclid(1.)
            };
            // Slice-only envelope with a shared perimysial border.
            push_mesh(
                &mut section,
                mul(x, rad * 3.4),
                mul(y, rad * 3.4),
                mul(z, length * 2.3),
                mul(add(start, end), 0.5),
                [0.; 3],
                [
                    class_of([0.75, 0.22, 0.28]),
                    phase,
                    length / 2.4e-6,
                    if survey { 141. } else { 142. },
                ],
                q,
            );
            if survey {
                // Long collagen bundles stay registered to their parent
                // across tile boundaries. No independently seeded rods.
                for k in 0..15 {
                    let dir = ray(x, y, k as f64 * TAU / 15.);
                    let off = mul(dir, rad * 1.007);
                    cord(
                        &mut septum,
                        &[add(start, off), add(end, off)],
                        9e-6,
                        [0.; 3],
                        [0.96, 0.76, 0.61],
                        q,
                    );
                }
            } else {
                let steps = (length / 65e-6).round().clamp(1., 4.) as usize;
                for k in 0..steps {
                    let f = (k as f64 + 0.33 + 0.34 * q) / steps as f64;
                    let dir = ray(x, y, TAU * q + 2.399963 * k as f64);
                    let c = add(add(start, mul(axis, f)), mul(dir, rad - 1.65e-6));
                    let side = cross(z, dir);
                    push_mesh(
                        &mut nuclei,
                        mul(side, 5.4e-6),
                        mul(dir, 3.8e-6),
                        mul(z, 15e-6),
                        c,
                        [0.; 3],
                        [class_of([0.25, 0.12, 0.42]), q, 0., 143.],
                        q,
                    );
                }
                // Two fine longitudinal edges give the striated surface
                // relief without changing fibre length, radius or phase.
                for k in 0..2 {
                    let off = mul(ray(x, y, k as f64 * TAU * 0.5), rad);
                    cord(
                        &mut peripheral,
                        &[add(start, off), add(end, off)],
                        0.34e-6,
                        [0.; 3],
                        [0.96, 0.65, 0.52],
                        q,
                    );
                }
            }
        }
    }
    if survey {
        // Close the cut through the intervening connective tissue so it
        // does not look through a fascicle to unrelated organs.
        let lo = tile_box(tile, r.edge).0;
        let mut matrix = layer("perimysial_matrix", false);
        for i in 0..5 {
            for j in 0..5 {
                for k in 0..5 {
                    let c = [i, j, k].map(|v| (v as f64 + 0.5) * r.edge / 5.);
                    if pr.depth(add(lo, c)) > 0. {
                        oval(
                            &mut matrix,
                            c,
                            [0., 0., 1.],
                            0.00081,
                            0.00081,
                            0.00081,
                            [0.87, 0.63, 0.51],
                            156.,
                            0.,
                        );
                    }
                }
            }
        }
        out.push(matrix);
    }
    out.extend([section, nuclei, septum, peripheral]);
}

fn elastic(id: &str) -> bool {
    id.starts_with("epiglot") || id.starts_with("corniculate_")
}
fn fibrous(id: &str) -> bool {
    id.contains("intervertebral")
        || id.starts_with("nucleus_pulposus")
        || id.starts_with("meniscus")
}
fn coat(id: &str) -> bool {
    !id.starts_with("articular_cartilage") && !id.contains("perichondular_surface")
}

// The survey sites are replayed at L4. A finer lattice fills the
// intervening matrix and leaves room for those same representative sites.
fn cartilage(r: &Recipe, pr: &Probe, tile: [i64; 3], out: &mut Vec<Batch>) {
    let survey = r.level == 3;
    let el = elastic(&r.sid);
    let (lo, hi) = tile_box(tile, r.edge);
    let mut lac = layer("lacuna", false);
    let mut nuclei = layer("chondrocyte_nucleus", false);
    let mut ch = layer("chondrocyte", false);
    let mut domain = layer("isogenous_group", false);
    let mut matrix = layer("interterritorial_matrix", false);
    let mut collagen = layer("perichondrium", false);
    let mut fibres = layer("elastic_fibre", true);
    let Some(m) = r.motifs.iter().find(|m| m.name == "isogenous_group") else {
        return;
    };
    let band = if coat(&r.sid) { 50e-6 } else { 0. };
    let mut src = m.clone();
    src.d0 = band + 28e-6;
    src.jitter = 0.20;
    src.pitch = 0.000165;
    src.prob = 0.84;
    // Include every nest that can displace either endpoint of a strand
    // even if the endpoint belongs to the neighbouring tile.
    let reach = if survey { 0.00049 } else { 0.00016 };
    let halo = [if el { reach + 65e-6 } else { 0.000081 }; 3];
    let primary = r.instances(&src, pr, sub(lo, halo), add(hi, halo));
    let mut seeds = primary.clone();
    if !survey {
        src.lattice = "chondro".into();
        src.pitch = 70e-6;
        src.prob = 1.;
        src.jitter = 0.14;
        let pad = [if el { reach } else { 0. }; 3];
        for f in r.instances(&src, pr, sub(lo, pad), add(hi, pad)) {
            if primary.iter().all(|b| len(sub(b.c, f.c)) > 57e-6) {
                seeds.push(f);
            }
        }
    }
    let radius = if survey { 32e-6 } else { 23e-6 };
    let mut near = std::collections::HashMap::<[i64; 3], Vec<V3>>::new();
    let bucket = |p: V3| p.map(|x| (x / (radius * 3.)).floor() as i64);
    if el {
        for f in &seeds {
            let a = bucket(sub(f.c, [radius; 3]));
            let b = bucket(add(f.c, [radius; 3]));
            for i in a[0]..=b[0] {
                for j in a[1]..=b[1] {
                    for k in a[2]..=b[2] {
                        near.entry([i, j, k]).or_default().push(f.c);
                    }
                }
            }
        }
    }
    for f in seeds {
        if !owned(f.c, tile, r.edge) {
            continue;
        }
        let c = sub(f.c, lo);
        let q = u(f.seed, 10);
        let count = if q < 0.55 { 2 } else { 4 };
        let z = if count == 2 { f.x } else { f.z };
        if survey {
            oval(
                &mut domain,
                c,
                z,
                57e-6,
                49e-6,
                43e-6,
                [0.41, 0.42, 0.72],
                144.,
                q,
            );
        } else {
            oval(
                &mut domain,
                c,
                z,
                if count == 2 { 51e-6 } else { 34e-6 },
                if count == 2 { 33e-6 } else { 50e-6 },
                if count == 2 { 33e-6 } else { 50e-6 },
                [0.35, 0.39, 0.67],
                145.,
                q,
            );
            for k in 0..count {
                let offset = if count == 2 {
                    mul(f.x, if k == 0 { -9e-6 } else { 9e-6 })
                } else {
                    mul(ray(f.x, f.y, k as f64 * TAU / 4.), 12e-6)
                };
                let pos = add(c, offset);
                let seed = u(f.seed, k + 81);
                oval(
                    &mut lac,
                    pos,
                    f.z,
                    18e-6,
                    17e-6,
                    17e-6,
                    [0.78, 0.87, 0.94],
                    146.,
                    seed,
                );
                oval(
                    &mut ch,
                    pos,
                    f.z,
                    14e-6,
                    13.5e-6,
                    13.5e-6,
                    [0.65, 0.49 + 0.15 * seed, 0.76],
                    147.,
                    seed,
                );
                oval(
                    &mut nuclei,
                    pos,
                    f.z,
                    6e-6,
                    6e-6,
                    5e-6,
                    [0.24, 0.14, 0.39],
                    0.,
                    seed,
                );
            }
        }
    }
    let n = if survey { 7 } else { 3 };
    let step = r.edge / n as f64;
    for i in 0..n {
        for j in 0..n {
            for k in 0..n {
                let pos = [i, j, k].map(|h| (h as f64 + 0.5) * step);
                if pr.depth(add(pos, lo)) >= band {
                    let w = 2.12 * step;
                    oval(
                        &mut matrix,
                        pos,
                        [0., 0., 1.],
                        w,
                        w,
                        w,
                        [0.49, 0.68, 0.80],
                        148.,
                        if el { 1. } else { 0. },
                    );
                }
            }
        }
    }
    if coat(&r.sid) {
        let mut shell = src.clone();
        shell.kind = Kind::Sheet;
        shell.at = 24e-6;
        shell.size = [0.; 3];
        shell.pitch = if survey { 148e-6 } else { 22e-6 };
        shell.lattice = "perichondrium".into();
        shell.orient = Orient::Random;
        shell.tilt = 0.;
        for f in r.instances(&shell, pr, lo, hi) {
            if !owned(f.c, tile, r.edge) {
                continue;
            }
            let width = if survey { 180e-6 } else { 27e-6 };
            push_mesh(
                &mut collagen,
                mul(f.x, width * 2.4),
                mul(f.y, width),
                mul(f.z, if survey { 44e-6 } else { 11e-6 }),
                f.c,
                lo,
                [class_of([0.91, 0.75, 0.68]), u(f.seed, 80), 0., 149.],
                0.5,
            );
        }
    }
    if el {
        // The elastic network uses a common global grid. No vessels in
        // the avascular cartilage. Sample each curved link at both ends.
        let h = if survey { 0.000255 } else { 0.000073 };
        let keys = r.lseed("elastic");
        let range = |a: usize| (lo[a] / h).floor() as i64 - 1..=(hi[a] / h).ceil() as i64;
        let node = |v: [i64; 3]| {
            let s = keys.cell(v[0], v[1], v[2]);
            std::array::from_fn(|i| (v[i] as f64 + 0.5 + 0.64 * (u(s, 10 + i as i64) - 0.5)) * h)
        };
        for i in range(0) {
            for j in range(1) {
                for k in range(2) {
                    let v = [i, j, k];
                    let p = node(v);
                    let s = keys.cell(i, j, k);
                    if !owned(p, tile, r.edge) || pr.depth(p) <= band {
                        continue;
                    }
                    for axis in 0..3 {
                        let mut w = v;
                        w[axis] += 1;
                        let end = node(w);
                        if pr.depth(end) <= band {
                            continue;
                        }
                        let mut prev = v;
                        prev[axis] -= 1;
                        let mut next = w;
                        next[axis] += 1;
                        let a0 = mul(sub(end, node(prev)), 0.5);
                        let a1 = mul(sub(node(next), p), 0.5);
                        // Cubic Hermite links share a position and tangent.
                        let mut curve = Vec::with_capacity(11);
                        for j in 0..=10 {
                            let t = j as f64 / 10.;
                            let blend = t * t * (3. - 2. * t);
                            let mut pt = add(
                                add(mul(p, 1. - blend), mul(end, blend)),
                                add(mul(a0, t * (1. - t).powi(2)), mul(a1, t * t * (t - 1.))),
                            );
                            if let Some(centres) = near.get(&bucket(pt)) {
                                for &c in centres {
                                    let delta = sub(pt, c);
                                    if len(delta) < radius {
                                        let unit = if len(delta) > 1e-12 {
                                            norm(delta)
                                        } else {
                                            [1., 0., 0.]
                                        };
                                        pt = add(c, mul(unit, radius));
                                    }
                                }
                            }
                            curve.push(pt);
                        }
                        if curve.iter().all(|&p| pr.depth(p) > band) {
                            cord(
                                &mut fibres,
                                &curve,
                                if survey { 3.4e-6 } else { 0.85e-6 },
                                lo,
                                [0.49, 0.25, 0.16],
                                u(s, axis as i64),
                            );
                        }
                    }
                }
            }
        }
    }
    out.extend([matrix, domain, lac, ch, nuclei, collagen, fibres]);
}

// Salivary serous vs mucous assignment is illustrative, not a cell
// fraction measurement. Keep the parotid serous. The sublingual is
// predominantly mucous and the submandibular predominantly serous.
fn mucous(sid: &str, q: f64) -> bool {
    if sid.starts_with("parotid") {
        false
    } else if sid.starts_with("sublingual") {
        q < 0.85
    } else {
        q < 0.27
    }
}

fn ring(
    b: &mut Batch,
    lo: V3,
    c: V3,
    axis: V3,
    radius: f64,
    depth: f64,
    w: f64,
    colour: V3,
    mark: f64,
    q: f64,
    count: i64,
    tile: [i64; 3],
    edge: f64,
) {
    let x = perp(axis);
    let y = cross(axis, x);
    for k in 0..count {
        let n = ray(x, y, TAU * (k as f64 + q) / count as f64);
        let p = add(c, mul(n, radius));
        if !owned(p, tile, edge) {
            continue;
        }
        let t = cross(axis, n);
        // z points towards the basal lamina, x is circumferential.
        push_mesh(
            b,
            mul(t, w),
            mul(axis, 1.12 * w),
            mul(n, depth),
            p,
            lo,
            [class_of(colour), q, 0., mark],
            q,
        );
    }
}

type Link<'a> = dyn FnMut(&[V3], V3, f64, u64, usize) + 'a;
pub(super) fn plexus(
    r: &Recipe,
    pr: &Probe,
    tile: [i64; 3],
    rad: f64,
    mut emit: impl FnMut(&[V3], V3, f64, u64, usize),
) {
    salivary(r, pr, tile, &mut Vec::new(), Some((rad, &mut emit)));
}

fn salivary(
    r: &Recipe,
    pr: &Probe,
    tile: [i64; 3],
    out: &mut Vec<Batch>,
    mut plexus: Option<(f64, &mut Link<'_>)>,
) {
    let survey = r.level == 3;
    let mut clusters = layer("gland_lobule", false);
    let mut acini = layer("acinus", false);
    let mut secretory = layer("acinar_cell", false);
    let mut small = layer("intercalated_duct", true);
    let mut main = layer("striated_duct", true);
    let mut lumen = layer("salivary_lumen", true);
    let mut myo = layer("myoepithelial_cell", false);
    let mut arms = layer("myoepithelial_process", true);
    let mut low = layer("intercalated_duct_cell", false);
    let mut tall = layer("striated_duct_cell", false);
    let (lo, hi) = tile_box(tile, r.edge);
    let mid = mul(add(lo, hi), 0.5);
    let axis = pr.axis0();
    let x = perp(axis);
    let y = cross(axis, x);
    let pitch = 0.000349;
    let step = 0.000184;
    let keys = r.lseed("intralobular");
    let range = |n: V3, h: f64| {
        let t = dot(mid, n) / h;
        let e = (r.edge * 0.87 + 0.00022) / h;
        (t - e).floor() as i64..=(t + e).ceil() as i64
    };
    for i in range(x, pitch) {
        for j in range(y, pitch) {
            let seed = keys.cell(i, j, 0);
            let base = add(
                mul(x, (i as f64 + 0.5 + 0.085 * (u(seed, 1) - 0.5)) * pitch),
                mul(y, (j as f64 + 0.5 + 0.085 * (u(seed, 2) - 0.5)) * pitch),
            );
            let phase = u(seed, 3);
            let duct = |t: f64| {
                add(
                    add(base, mul(axis, step * (t + phase))),
                    mul(ray(x, y, t * 0.66 + phase * TAU), 12e-6),
                )
            };
            for k in range(axis, step) {
                let s = keys.cell(i, j, k);
                let point = |l: i64| duct(l as f64 / 12.);
                let c = point(12 * k + 6);
                if (0..3).any(|h| c[h] < lo[h] - 0.000178 || c[h] > hi[h] + 0.000178) {
                    continue;
                }
                if pr.depth(c) < 22e-6 {
                    continue;
                }
                let q = u(s, 1);
                let p0 = point(12 * k);
                let p1 = point(12 * k + 12);
                if !(pr.depth(p0) > 0. && pr.depth(p1) > 0.) {
                    continue;
                }
                if plexus.is_none() {
                    if survey {
                        if owned(c, tile, r.edge) {
                            cord(&mut main, &[p0, c, p1], 24e-6, lo, [0.85, 0.36, 0.30], q);
                        }
                    } else {
                        for l in 0..12 {
                            let u0 = point(12 * k + l);
                            let u1 = point(12 * k + l + 1);
                            let o = mul(add(u0, u1), 0.5);
                            if owned(o, tile, r.edge) {
                                cord(&mut lumen, &[u0, u1], 9e-6, lo, [0.99, 0.84, 0.65], q);
                            }
                            ring(
                                &mut tall,
                                lo,
                                o,
                                norm(sub(u1, u0)),
                                17e-6,
                                17e-6,
                                14e-6,
                                [0.95, 0.48, 0.38],
                                153.,
                                q,
                                9,
                                tile,
                                r.edge,
                            );
                        }
                    }
                }
                for arm in 0..3 {
                    let key = crate::genseed::mix(s, 80 + arm);
                    let angle = (phase + 0.333333333333 * arm as f64 + 0.11 * k as f64) * TAU;
                    let n = ray(x, y, angle);
                    let tangent = cross(axis, n);
                    let hub = add(c, mul(n, 96e-6));
                    if pr.depth(hub) < 74e-6 {
                        continue;
                    }
                    // Trace the periacinar side of each secretory
                    // cluster, on the basal side of the basket. Shared
                    // endpoints on successive axial intervals ensure a
                    // continuous vascular rail. Native blood-cell emission
                    // and oxygen indexing operate on the same geometry.
                    if let Some((rad, emit)) = plexus.as_mut() {
                        let mut send = |p: V3, b: V3, idx| {
                            if owned(mul(add(p, b), 0.5), tile, r.edge)
                                && pr.depth(p) > *rad
                                && pr.depth(b) > *rad
                            {
                                emit(&[p, b], sub(b, p), *rad, crate::genseed::mix(key, idx), 0);
                            }
                        };
                        let pole = |l: i64| {
                            let phi = (phase + arm as f64 / 3. + 0.11 * (l as f64 - 0.5)) * TAU;
                            add(point(12 * l), mul(ray(x, y, phi), 46e-6))
                        };
                        let ring = |k: i64| {
                            add(
                                add(hub, mul(n, -31e-6)),
                                mul(
                                    ray(tangent, axis, TAU * k.rem_euclid(10) as f64 / 10.),
                                    44e-6,
                                ),
                            )
                        };
                        for i in 0..10 {
                            send(ring(i), ring(i + 1), i);
                        }
                        send(pole(k), ring(8), 11);
                        send(ring(2), pole(k + 1), 12);
                        continue;
                    }
                    let muc = mucous(&r.sid, u(key, 15));
                    let colour = if muc {
                        [0.64, 0.86, 0.80]
                    } else {
                        [0.65, 0.43, 0.69]
                    };
                    if survey {
                        if owned(c, tile, r.edge) {
                            cord(&mut small, &[c, hub], 10e-6, lo, [0.83, 0.46, 0.56], q);
                        }
                        if owned(hub, tile, r.edge) {
                            oval(
                                &mut clusters,
                                sub(hub, lo),
                                axis,
                                159e-6,
                                130e-6,
                                133e-6,
                                colour,
                                if muc { 151. } else { 150. },
                                u(key, 3),
                            );
                        }
                        continue;
                    }
                    // Common outlet at the striated duct, five blind acini.
                    let along = |t: f64| add(c, mul(n, t * 96e-6));
                    if owned(along(0.5), tile, r.edge) {
                        cord(
                            &mut lumen,
                            &[along(0.09), hub],
                            3.8e-6,
                            lo,
                            [1., 0.87, 0.69],
                            q,
                        );
                    }
                    for m in 2..9 {
                        ring(
                            &mut low,
                            lo,
                            along((m as f64 + 0.5) / 9.),
                            n,
                            7.6e-6,
                            8e-6,
                            10.1e-6,
                            [0.79, 0.54, 0.65],
                            152.,
                            q,
                            6,
                            tile,
                            r.edge,
                        );
                    }
                    for h in 0..5 {
                        let dir = if h == 4 {
                            n
                        } else {
                            ray(tangent, axis, TAU * (h as f64 + 0.35) / 4.)
                        };
                        let ac = add(hub, mul(dir, 44e-6));
                        if pr.depth(ac) < 27e-6 {
                            continue;
                        }
                        let v = u(key, 300 + h);
                        if owned(mul(add(hub, ac), 0.5), tile, r.edge) {
                            cord(&mut small, &[hub, ac], 5.8e-6, lo, [0.88, 0.53, 0.62], v);
                            cord(&mut lumen, &[hub, ac], 2.9e-6, lo, [1., 0.86, 0.66], v);
                        }
                        for j in 0..2 {
                            let pos = add(hub, mul(dir, (7. + 9. * j as f64) * 1e-6));
                            ring(
                                &mut low,
                                lo,
                                pos,
                                dir,
                                6.3e-6,
                                6.6e-6,
                                8.4e-6,
                                [0.79, 0.49, 0.63],
                                152.,
                                v,
                                5,
                                tile,
                                r.edge,
                            );
                        }
                        if owned(ac, tile, r.edge) {
                            oval(
                                &mut acini,
                                sub(ac, lo),
                                dir,
                                13e-6,
                                13e-6,
                                13e-6,
                                [0.99, 0.82, 0.63],
                                0.,
                                v,
                            );
                        }
                        let tx = perp(dir);
                        let ty = cross(dir, tx);
                        // A basal nucleus and apical granules or mucin on each
                        // pyramidal cell. Leave a patent pole at the outlet.
                        for j in 0..17 {
                            let z = 1. - 1.84 * (j as f64 + 0.5) / 17.;
                            let outward = add(
                                mul(dir, z),
                                mul(
                                    ray(tx, ty, 2.399963 * j as f64 + TAU * v),
                                    (1. - z * z).sqrt(),
                                ),
                            );
                            let cell = add(ac, mul(outward, 16e-6));
                            if owned(cell, tile, r.edge) {
                                oval(
                                    &mut secretory,
                                    sub(cell, lo),
                                    outward,
                                    19e-6,
                                    15e-6,
                                    15e-6,
                                    colour,
                                    if muc { 155. } else { 154. },
                                    u(key, h * 36 + j),
                                );
                            }
                        }
                        let pole = add(ac, mul(dir, 25e-6));
                        if owned(pole, tile, r.edge) {
                            oval(
                                &mut myo,
                                sub(pole, lo),
                                dir,
                                4.8e-6,
                                12e-6,
                                10e-6,
                                [0.37, 0.21, 0.49],
                                0.,
                                v,
                            );
                            for branch in 0..4 {
                                let spoke = ray(tx, ty, TAU * (branch as f64 / 4. + v));
                                let pts: Vec<_> = (0..=5)
                                    .map(|t| {
                                        let a = t as f64 * 0.43;
                                        add(
                                            ac,
                                            mul(add(mul(dir, a.cos()), mul(spoke, a.sin())), 25e-6),
                                        )
                                    })
                                    .collect();
                                cord(&mut arms, &pts, 0.92e-6, lo, [0.44, 0.25, 0.52], v);
                            }
                        }
                    }
                }
            }
        }
    }
    out.extend([
        clusters, acini, secretory, small, main, lumen, myo, arms, low, tall,
    ]);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gen::batch::enforce_budget;
    use crate::gen::spec::GenSpec;
    use std::collections::{BTreeMap, BTreeSet};

    struct Plane(f64);
    impl BodyQuery for Plane {
        fn field(&self, k: &str, p: V3) -> Option<V3> {
            match k {
                "signed_distance" => Some([-self.0 - p[2], 0., 0.]),
                "tissue_axis" | "tissue_axis0" => Some([0., 0., 1.]),
                _ => None,
            }
        }
        fn inside(&self, p: V3) -> bool {
            p[2] + self.0 > 0.
        }
    }
    fn recipe(f: &str, l: u32, id: &str) -> Recipe {
        let path = format!(
            "{}/../../../generators/tissue.{f}.l4/generator.json",
            env!("CARGO_MANIFEST_DIR")
        );
        let spec = GenSpec::parse(&std::fs::read_to_string(path).unwrap()).unwrap();
        Recipe {
            id: format!("tissue.{f}.l{l}"),
            level: l,
            edge: if l == 3 { 0.002 } else { 0.00016 },
            sid: id.into(),
            motifs: parse_motifs(spec.recipe.as_ref().unwrap()).unwrap(),
            seed: 0,
            child: None,
            family: format!("tissue.{f}"),
        }
    }
    fn get<'a>(b: &'a [Batch], k: &str) -> &'a Batch {
        b.iter()
            .find(|a| label(a) == k && a.count > 0)
            .unwrap_or_else(|| panic!("no {k}"))
    }
    fn mid(t: &[f32]) -> V3 {
        [t[3] as f64, t[7] as f64, t[11] as f64]
    }
    #[test]
    fn fibre_sections_use_the_actual_phase_and_nuclei_are_peripheral() {
        for id in ["vastus_lateralis_l", "vastus_lateralis_r"] {
            let r = recipe("skeletal_muscle", 4, id);
            let mut count = 0;
            for i in -3..=3 {
                let b = r.region(&Plane(0.008), [i, 0, 0]);
                if !b.iter().any(|a| label(a) == "skeletal_muscle_fibre") {
                    continue;
                }
                let fibre = get(&b, "skeletal_muscle_fibre");
                let sections = get(&b, "myofibril_section");
                assert_eq!(sections.count, fibre.count);
                let nuclei = get(&b, "myonucleus");
                assert!(nuclei.count >= fibre.count);
                for (j, &first) in fibre.index.iter().enumerate() {
                    let phase = (-2. - fibre.drug_xi[first as usize]).rem_euclid(1.);
                    assert!((sections.params[j * 4 + 1] - phase).abs() < 1e-4);
                    let k = first as usize * 4;
                    let f = &fibre.points[k..k + 4];
                    let sep = nuclei
                        .transforms
                        .chunks_exact(12)
                        .filter(|t| {
                            let p = mid(t);
                            let d = ((p[0] - f[0] as f64).powi(2) + (p[1] - f[1] as f64).powi(2))
                                .sqrt();
                            (f[3] as f64 - d - 1.65e-6).abs() < 1e-9
                        })
                        .count();
                    assert!(sep >= 1);
                    count += 1;
                }
            }
            assert!(count > 0);
        }
    }
    #[test]
    fn cartilage_ownership_and_coat_match_the_site() {
        for sid in [
            "cricoid_cartilage",
            "epiglotic_cartilage",
            "epiglottic_cartilage",
            "articular_cartilage_of_knee_l",
        ] {
            let l3 = recipe("cartilage", 3, sid);
            let mut b = l3.region(&Plane(0.), [0; 3]);
            assert!(!enforce_budget(&mut b, 4000, 900000), "{sid}");
            let g = get(&b, "isogenous_group");
            let some = |s| b.iter().any(|a| label(a) == s);
            assert_eq!(some("perichondrium"), !sid.starts_with("articular"));
            assert_eq!(some("elastic_fibre"), sid.starts_with("epiglot"));
            let l4 = recipe("cartilage", 4, sid);
            for f in g.transforms.chunks_exact(12).take(6) {
                let p = mid(f);
                let tile = p.map(|x| (x / l4.edge).floor() as i64);
                let lo = tile_box(tile, l4.edge).0;
                let b = l4.region(&Plane(0.), tile);
                let domains = get(&b, "isogenous_group");
                assert!(domains
                    .transforms
                    .chunks_exact(12)
                    .any(|t| len(sub(p, add(mid(t), lo))) < 1e-8));
                let cells = get(&b, "chondrocyte");
                assert_eq!(cells.count, get(&b, "lacuna").count);
                assert!((domains.count * 2..=domains.count * 4).contains(&cells.count));
            }
        }
        assert!(fibrous("meniscus_l"));
    }
    #[test]
    fn acinar_outlets_baskets_and_polarized_ducts() {
        let slab = Plane(0.009);
        for sid in [
            "parotid_gland_l",
            "submandibular_gland_r",
            "sublingual_gland_l",
        ] {
            let r = recipe("salivary", 3, sid);
            let mut b = r.region(&slab, [0; 3]);
            assert!(!enforce_budget(&mut b, 4000, 900000), "{sid}");
            let g = get(&b, "gland_lobule");
            let duct = get(&b, "intercalated_duct");
            let key = |p: V3| p.map(|x| (x * 1e8).round() as i64);
            let outlets: BTreeSet<_> = duct
                .points
                .chunks_exact(8)
                .map(|q| key([q[4] as f64, q[5] as f64, q[6] as f64]))
                .collect();
            let mut seen = BTreeMap::new();
            for (t, a) in g.transforms.chunks_exact(12).zip(g.params.chunks_exact(4)) {
                let c = mid(t);
                if c.iter().all(|x| *x > 0.00012 && *x < 0.00188) {
                    assert!(outlets.contains(&key(c)));
                    *seen.entry(a[3] as i32).or_insert(0) += 1;
                }
            }
            assert!(seen.contains_key(&150));
            assert_eq!(seen.contains_key(&151), !sid.starts_with("parotid"));
            let r = recipe("salivary", 4, sid);
            let mut fields = BTreeSet::new();
            let mut arms = 0;
            let mut myo = 0;
            for i in -1..=1 {
                for j in -1..=1 {
                    let mut bs = r.region(&slab, [i, j, 0]);
                    assert!(!enforce_budget(&mut bs, 6000, 900000));
                    for b in bs {
                        if label(&b) == "myoepithelial_cell" {
                            myo += b.count;
                        }
                        if label(&b) == "myoepithelial_process" {
                            arms += b.count;
                        }
                        fields.insert(label(&b).to_owned());
                    }
                }
            }
            assert!(myo > 0);
            assert_eq!(arms, 4 * myo);
            for k in [
                "intercalated_duct_cell",
                "striated_duct_cell",
                "acinar_cell",
                "salivary_lumen",
            ] {
                assert!(fields.contains(k), "{sid} {k}");
            }
        }
    }

    #[test]
    fn periacinar_plexus_links_have_one_owner_and_no_dangling_interior_ends() {
        let wall = Plane(0.008);
        let pr = Probe {
            body: &wall,
            h: 2.5e-4,
        };
        let key = |p: V3| p.map(|a| (a * 1e10).round() as i64);
        for id in [
            "parotid_gland_r",
            "submandibular_gland_l",
            "sublingual_gland_r",
        ] {
            let r = recipe("salivary", 4, id);
            let mut edges = BTreeSet::new();
            let mut ends = BTreeMap::new();
            for i in -2..=2 {
                for j in -2..=2 {
                    for k in -2..=2 {
                        let tile = [i, j, k];
                        plexus(&r, &pr, tile, 3.5e-6, |p, _, _, _, _| {
                            assert!(owned(mul(add(p[0], p[1]), 0.5), tile, r.edge));
                            let a = key(p[0]);
                            let b = key(p[1]);
                            assert_ne!(a, b);
                            assert!(edges.insert((a.min(b), a.max(b))));
                            for t in [a, b] {
                                *ends.entry(t).or_insert(0) += 1;
                            }
                        });
                    }
                }
            }
            let mut interior = 0;
            for (p, n) in ends {
                if p.iter().all(|&v| v.abs() < 1900000) {
                    interior += 1;
                    assert!(n >= 2, "{id} dangling knot {p:?}");
                }
            }
            assert!(interior > 15);
        }
    }
}
