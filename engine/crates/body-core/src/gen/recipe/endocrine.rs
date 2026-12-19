//! Illustrative microarchitecture. Distances are metres. The original
//! follicle / medullary lattice is shared by the survey and cellular views.
//! Marks 91..98 affect anatomical shading only (detail.wgsl).
use super::*;

fn layer(kind: &str, tube: bool) -> Batch {
    let mut b = Batch::new(
        if tube { Prim::Tube } else { Prim::Mesh },
        if tube { None } else { Some("ball") },
        Tier::Illustrative,
        "human",
        None,
    );
    b.kind = Some(kind_of(kind));
    b
}

fn oval(b: &mut Batch, c: V3, x: V3, l: f64, w: f64, rgb: V3, mark: f64, seed: f64) {
    let y = perp(x);
    push_mesh(
        b,
        mul(x, l),
        mul(y, w),
        mul(cross(x, y), w),
        c,
        [0.; 3],
        [class_of(rgb), seed, 0., mark],
        seed,
    );
}

/// Exchange a cloud of free-ended survey vessels for a seeded network.
/// These are feeding vessels, excluded from the oxygen capillary lookup.
pub(super) fn profile(m: &Motif) -> Motif {
    let mut q = m.clone();
    q.tier = Tier::Illustrative;
    q.kind = Kind::Network;
    q.prob = 1.;
    q.along = 0.88;
    q.cross = 0.35;
    q.jitter = 0.18;
    q.bend = 0.12;
    q.pitch = if m.name.starts_with("arteriole") {
        0.00077
    } else {
        0.00093
    };
    q.radius = m.size[1] * 0.5;
    q.orient = Orient::Axis;
    q
}

fn fol_point(c: V3, j: i64, k: i64) -> V3 {
    let lat = k as f64 * TAU / 16.;
    let lon = j.rem_euclid(12) as f64 * TAU / 12.;
    add(
        c,
        mul(
            [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()],
            106e-6,
        ),
    )
}

/// A closed, anastomosing capillary basket, with the same flow and
/// erythrocyte emission path as other recipe capillaries. Arc midpoints
/// keep the wall off the epithelium. Each link has one world-space owner.
pub(super) fn baskets(
    r: &Recipe,
    pr: &Probe,
    tile: [i64; 3],
    radius: f64,
    mut emit: impl FnMut(&[V3], V3, f64, u64, usize),
) {
    let Some(m) = r.motifs.iter().find(|m| m.name == "follicle") else {
        return;
    };
    let (lo, hi) = tile_box(tile, r.edge);
    let pad = [0.0002; 3];
    let units = r.instances(m, pr, sub(lo, pad), add(hi, pad));
    for f in &units {
        if pr.depth(f.c) < 110e-6 {
            continue;
        }
        let send =
            |p: V3, q: V3, s: u64, arc: bool, emit: &mut dyn FnMut(&[V3], V3, f64, u64, usize)| {
                let mut mid = mul(add(p, q), 0.5);
                if arc {
                    mid = add(f.c, mul(norm(sub(mid, f.c)), 106e-6));
                }
                if !owned(mid, tile, r.edge) || (pr.depth(mid) < radius) {
                    return;
                }
                let pts = [p, mid, q];
                emit(&pts, sub(q, p), radius, s, 0);
            };
        for j in 0..12 {
            for k in -3..=3 {
                let a = fol_point(f.c, j, k);
                let s = mix(f.seed, 300 + j * 32 + (k + 3) * 2);
                send(a, fol_point(f.c, j + 1, k), s, true, &mut emit);
                if k < 3 {
                    send(a, fol_point(f.c, j, k + 1), mix(s, 1), true, &mut emit);
                }
            }
        }
        // Cardinal links join neighbouring baskets, rather than independent
        // rings. Positive directions prevent duplication across the seam.
        for nb in &units {
            let delta = sub(nb.c, f.c);
            for axis in 0..3 {
                if delta[axis] < 0.8 * m.pitch
                    || delta[axis] > 1.2 * m.pitch
                    || (0..3).any(|i| i != axis && delta[i].abs() > 0.18 * m.pitch)
                {
                    continue;
                }
                if pr.depth(nb.c) < 110e-6 {
                    continue;
                }
                let (a, b) = match axis {
                    0 => ((0, 0), (6, 0)),
                    1 => ((3, 0), (9, 0)),
                    _ => ((0, 3), (0, -3)),
                };
                send(
                    fol_point(f.c, a.0, a.1),
                    fol_point(nb.c, b.0, b.1),
                    mix(f.seed, 900 + axis as i64),
                    false,
                    &mut emit,
                );
            }
        }
    }
}

fn center(t: &[f32]) -> V3 {
    [t[3] as f64, t[7] as f64, t[11] as f64]
}
fn col(t: &[f32], j: usize) -> V3 {
    [t[j] as f64, t[4 + j] as f64, t[8 + j] as f64]
}

fn thyroid(r: &Recipe, out: &mut Vec<Batch>) {
    let mut caps = layer("perifollicular_plexus", true);
    for b in out.iter_mut().filter(|b| b.prim == Prim::Mesh) {
        let name = b
            .kind
            .as_deref()
            .unwrap_or("")
            .rsplit('#')
            .next()
            .unwrap_or("");
        for (t, a) in b
            .transforms
            .chunks_exact_mut(12)
            .zip(b.params.chunks_exact_mut(4))
        {
            let q = a[1] as f64;
            match name {
                "thyroid_follicle" if r.level == 3 => {
                    a[3] = 91.;
                    // Two intersecting survey hoops per follicle. The
                    // complete fine basket is generated at cell scale.
                    let c = center(t);
                    for j in [0, 1] {
                        let x = norm(col(t, j));
                        let y = norm(col(t, 2));
                        let mut line = Vec::new();
                        for i in 0..=16 {
                            let v = TAU * (i % 16) as f64 / 16.;
                            line.push(add(
                                c,
                                add(mul(x, 106e-6 * v.cos()), mul(y, 106e-6 * v.sin())),
                            ));
                        }
                        push_tube(
                            &mut caps,
                            &line,
                            3.5e-6,
                            [0.; 3],
                            [class_of([0.64, 0.11, 0.21]), 0., 0., 0.],
                            q,
                        );
                    }
                }
                "colloid" => a[3] = 92.,
                "thyroid_follicular_cell" => a[3] = 93.,
                "parafollicular_cell" => {
                    // Basal location. Leave the colloid-facing margin clear.
                    for i in 0..3 {
                        t[i * 4 + 3] += 0.18 * t[i * 4 + 2];
                        t[i * 4 + 2] *= 0.68;
                    }
                    a[0] = class_of([0.53, 0.64, 0.91]) as f32;
                    a[3] = 93.;
                }
                _ => {}
            }
        }
    }
    out.push(caps);
}

fn corpuscles(f: &Inst, pr: &Probe) -> Vec<(V3, f64, f64)> {
    let mut points = Vec::new();
    for (id, [x, y, z]) in [
        [0., 0., 0.],
        [0.25, 0.14, -0.12],
        [-0.19, -0.22, 0.14],
        [0.08, -0.19, -0.26],
        [-0.28, 0.15, -0.06],
    ]
    .into_iter()
    .enumerate()
    {
        let c = add(
            f.c,
            add(
                mul(f.x, f.s[0] * x),
                add(mul(f.y, f.s[1] * y), mul(f.z, f.s[2] * z)),
            ),
        );
        if pr.depth(c) > 65e-6 {
            let phase = u(f.seed, 900 + id as i64);
            points.push((c, 33e-6 + phase * 14e-6, phase));
        }
    }
    points
}

pub(super) fn medullary_obstacles(r: &Recipe, pr: &Probe, lo: V3, hi: V3) -> Vec<(V3, f64)> {
    if r.family != "tissue.thymus" || r.level != 4 {
        return vec![];
    }
    let Some(m) = r.motifs.iter().find(|m| m.name == "medulla") else {
        return vec![];
    };
    let pad = [0.00055; 3];
    r.instances(m, pr, sub(lo, pad), add(hi, pad))
        .iter()
        .flat_map(|s| corpuscles(s, pr))
        .map(|(c, r, _)| (c, r))
        .collect()
}

// Warp the polyline *before* making erythrocytes and oxygen coordinates.
// Each shared endpoint has a unique image regardless of its owner tile.
// Insert knots for acute turns so no chord cuts through the keratin core.
pub(super) fn bypass(pts: &mut Vec<V3>, sites: &[(V3, f64)], rad: f64) {
    for &(c, r) in sites {
        let limit = r + rad + 4e-6;
        let guard = limit + 22e-6;
        if !pts
            .iter()
            .any(|&p| dot(sub(p, c), sub(p, c)) < guard * guard)
        {
            continue;
        }
        for p in pts.iter_mut() {
            let d = sub(*p, c);
            let len = dot(d, d).sqrt();
            if len < guard {
                let unit = if len > 1e-14 {
                    mul(d, 1. / len)
                } else {
                    [0., 1., 0.]
                };
                *p = add(c, mul(unit, limit + (guard - limit) * len / guard));
            }
        }
        let mut i = 1;
        while i < pts.len() {
            let a = sub(pts[i - 1], c);
            let b = sub(pts[i], c);
            let edge = sub(b, a);
            let len2 = dot(edge, edge);
            // A collision may occur off-centre on an asymmetric chord.
            let t = (-dot(a, edge) / len2.max(1e-24)).clamp(0., 1.);
            let closest = add(a, mul(edge, t));
            let d2 = dot(closest, closest);
            if d2 < (limit - 1e-10).powi(2) && len2 > 1e-16 {
                let dir = if d2 < 1e-18 {
                    perp(norm(a))
                } else {
                    norm(closest)
                };
                pts.insert(i, add(c, mul(dir, limit + 3e-6)));
            } else {
                i += 1;
            }
        }
    }
}

/// Thymic medullary centres are reused at L4 with a halo. At L3 the
/// aggregates represent groups of cortical thymocytes, not cell counts.
fn thymus(r: &Recipe, pr: &Probe, tile: [i64; 3], out: &mut Vec<Batch>) {
    let (corner, hi) = tile_box(tile, r.edge);
    let Some(m) = r.motifs.iter().find(|m| m.name == "medulla") else {
        return;
    };
    let halo = [0.00051; 3];
    let islands = r.instances(m, pr, sub(corner, halo), add(hi, halo));
    let mut cortex = layer("thymic_cortex", false);
    let mut whorl = layer("hassall_corpuscle", false);
    let mut cells = layer("keratinised_thymic_epithelium", false);
    let mut centres = vec![];
    for f in islands {
        let pos = |x: f64, y: f64, z: f64| {
            add(
                f.c,
                add(
                    mul(f.x, f.s[0] * x),
                    add(mul(f.y, f.s[1] * y), mul(f.z, f.s[2] * z)),
                ),
            )
        };
        if r.level == 3 && owned(f.c, tile, r.edge) {
            for k in 0..224 {
                let h = (k as f64 + 0.5) / 112. - 1.;
                let a = 2.39996323 * k as f64;
                let rho = (1. - h * h).sqrt();
                let uv = 0.65 + 0.033 * (3. * a).sin() + 0.04 * u(f.seed, 490 + k);
                let p = pos(uv * rho * a.cos(), uv * rho * a.sin(), uv * h);
                let q = u(f.seed, 701 + k);
                if pr.depth(p) > 70e-6 {
                    oval(
                        &mut cortex,
                        sub(p, corner),
                        norm(sub(p, f.c)),
                        0.000319,
                        0.000164 + q * 42e-6,
                        [0.23 + 0.20 * q, 0.11 + 0.13 * q, 0.40 + 0.20 * q],
                        97.,
                        q,
                    );
                }
            }
        }
        for (c, radius, phase) in corpuscles(&f, pr) {
            centres.push((sub(c, corner), radius));
            if !owned(c, tile, r.edge) {
                continue;
            }
            // Nested cellular layers around a keratin core. A cut through
            // the inner sphere resolves finer lamellae in the shader.
            oval(
                &mut whorl,
                sub(c, corner),
                f.z,
                1.62 * radius,
                1.8 * radius,
                [0.97, 0.51, 0.27],
                98.,
                phase,
            );
            if r.level == 4 {
                for k in 0..92 {
                    let h = (k as f64 + 0.5) / 46. - 1.;
                    let a = k as f64 * 2.39996323;
                    let rho = (1. - h * h).sqrt();
                    let n = add(
                        mul(f.z, h),
                        add(mul(f.x, rho * a.cos()), mul(f.y, rho * a.sin())),
                    );
                    let p = add(sub(c, corner), mul(n, radius * 0.93));
                    oval(
                        &mut cells,
                        p,
                        n,
                        0.135 * radius,
                        0.365 * radius,
                        [0.95, 0.48 + 0.16 * u(f.seed, 1000 + k), 0.33],
                        0.,
                        u(f.seed, k),
                    );
                }
            }
        }
    }
    for b in out.iter_mut().filter(|b| b.prim == Prim::Mesh) {
        let kind = b
            .kind
            .as_deref()
            .unwrap_or("")
            .rsplit('#')
            .next()
            .unwrap_or("");
        match kind {
            "thymic_medulla" => {
                for a in b.params.chunks_exact_mut(4) {
                    a[0] = class_of([0.88, 0.66, 0.70]) as f32;
                    a[3] = 97.;
                }
            }
            "thymocyte" | "thymocyte_nucleus" | "thymic_epithelial_cell" => {
                let keep: Vec<bool> = b
                    .transforms
                    .chunks_exact(12)
                    .map(|t| {
                        let p = center(t);
                        centres
                            .iter()
                            .all(|&(c, r)| dot(sub(p, c), sub(p, c)) > (r + 4e-6).powi(2))
                    })
                    .collect();
                if keep.contains(&false) {
                    *b = b.select(&keep);
                }
            }
            _ => {}
        }
    }
    out.extend([whorl, cells, cortex]);
}

/// L3 fascicles run from the outer cortex towards the reticularis.
/// Walk the *local* signed-distance gradient so that the columns curve
/// with each gland, instead of imposing a single radial centre.
pub(super) fn radial(r: &Recipe, m: &Motif, pr: &Probe, tile: [i64; 3], b: &mut Batch) {
    let (lo, hi) = tile_box(tile, r.edge);
    let mut seeds = m.clone();
    seeds.d1 = seeds.d0 + 0.00014;
    seeds.pitch = 0.00014;
    let pad = [0.00025; 3];
    for s in r.instances(&seeds, pr, sub(lo, pad), add(hi, pad)) {
        let Some(n) = pr.normal(s.c) else { continue };
        let p = add(s.c, mul(n, pr.depth(s.c) - m.d0));
        if !owned(p, tile, r.edge) || (pr.depth(p) - m.d0).abs() > 0.00006 {
            continue;
        }
        let mut pts = vec![p];
        let mut widths = vec![29e-6];
        let mut last = p;
        for k in 1..=15 {
            let Some(ax) = pr.normal(last) else {
                break;
            };
            let next = sub(last, mul(ax, 0.000069));
            let z = pr.depth(next);
            if !(z > pr.depth(last) && z <= m.d1) {
                break;
            }
            pts.push(next);
            widths.push(29e-6 + 12e-6 * u(s.seed, k));
            last = next;
        }
        if pts.len() > 2 {
            let q = u(s.seed, 50);
            push_tube_var(
                b,
                &pts,
                &widths,
                lo,
                [
                    class_of([0.88 + 0.10 * q, 0.59 + 0.19 * q, 0.31 + 0.14 * q]),
                    0.,
                    0.,
                    0.,
                ],
                q,
            );
            b.mark_tube_ends(3);
        }
    }
}

fn adrenal(r: &Recipe, pr: &Probe, tile: [i64; 3], out: &mut Vec<Batch>) {
    let (corner, _) = tile_box(tile, r.edge);
    let mut arch = layer("glomerulosa_arch", false);
    for b in out.iter_mut().filter(|b| b.prim == Prim::Mesh) {
        let name = b
            .kind
            .as_deref()
            .unwrap_or("")
            .rsplit('#')
            .next()
            .unwrap_or("");
        for (t, a) in b
            .transforms
            .chunks_exact_mut(12)
            .zip(b.params.chunks_exact_mut(4))
        {
            let p = center(t);
            let phase = a[1] as f64;
            match name {
                "zona_glomerulosa" => {
                    let Some(n) = pr.normal(add(corner, p)) else {
                        continue;
                    };
                    let x = rot_about(perp(n), n, TAU * phase);
                    for k in -2..=2 {
                        let theta = k as f64 * 0.72;
                        let v = add(mul(n, theta.cos()), mul(x, theta.sin()));
                        let loc = add(p, mul(v, 43e-6));
                        if (0.0001..0.00025).contains(&pr.depth(add(corner, loc))) {
                            oval(
                                &mut arch,
                                loc,
                                v,
                                49e-6,
                                37e-6,
                                [0.81, 0.38 + 0.18 * phase, 0.39],
                                97.,
                                phase,
                            );
                        }
                    }
                    a[0] = class_of([0.67, 0.31, 0.38]) as f32;
                }
                "chromaffin_nest" => {
                    a[0] = class_of([0.55 + phase * 0.19, 0.31, 0.49]) as f32;
                    a[3] = 97.;
                }
                "zona_glomerulosa_cell" => {
                    a[0] = class_of([0.85, 0.47 + 0.11 * phase, 0.43]) as f32;
                    a[3] = 94.;
                }
                "spongiocyte" => {
                    a[0] = class_of([0.97, 0.71 + 0.15 * phase, 0.44]) as f32;
                    a[3] = 95.;
                }
                "zona_reticularis_cell" => {
                    a[0] = class_of([0.70 + 0.19 * phase, 0.31, 0.25]) as f32;
                    a[3] = 96.;
                }
                "chromaffin_cell" => {
                    a[0] = class_of([0.60 + 0.15 * phase, 0.39, 0.63]) as f32;
                    a[3] = 96.;
                }
                _ => {}
            }
        }
    }
    if r.level == 3 {
        out.push(arch);
        let Some(m) = r.motifs.iter().find(|m| m.name == "fasciculata_cord") else {
            return;
        };
        for (name, d0, d1, pitch, radius, colour) in [
            (
                "zona_reticularis",
                0.0013,
                0.0016,
                0.000117,
                21e-6,
                [0.76, 0.29, 0.22],
            ),
            (
                "medullary_sinusoid",
                0.0016,
                0.02,
                0.000273,
                14e-6,
                [0.65, 0.095, 0.17],
            ),
        ] {
            let mut q = profile(m);
            q.lattice = name.into();
            q.pitch = pitch;
            q.d0 = d0;
            q.d1 = d1;
            q.radius = radius;
            q.orient = Orient::Random;
            q.prob = 0.85;
            q.variants[0].class = class_of(colour);
            let ix = out.len();
            out.push(layer(name, true));
            r.network(&q, pr, tile, out, ix, None, None, corner);
        }
    }
}

pub(super) fn decorate(r: &Recipe, pr: &Probe, tile: [i64; 3], out: &mut Vec<Batch>) {
    match r.family.as_str() {
        "tissue.thyroid" => thyroid(r, out),
        "tissue.thymus" => thymus(r, pr, tile, out),
        "tissue.adrenal" => adrenal(r, pr, tile, out),
        _ => {}
    }
}

// At a section the old box cap lay *inside* an open sinusoid. Reserve
// the actual polyline before applying lipid/nucleus shading. This is a
// display envelope, not a new cell type, vessel path or flow calibration.
pub(super) struct Clearance {
    bins: Vec<Vec<usize>>,
    segments: Vec<(V3, V3, f64)>,
    edge: f64,
    reach: f64,
}
impl Clearance {
    pub(super) fn new(r: &Recipe, m: &Motif) -> Option<Self> {
        if r.level != 4 || r.family != "tissue.adrenal" || m.name != "capillary_100um" {
            return None;
        }
        let cell = r.motifs.iter().find(|c| c.name == "fasciculata_cell")?;
        // Radius enclosing the largest jittered box + largest vessel radius.
        let reach = 0.5 * dot(cell.size, cell.size).sqrt() * (1. + cell.size_jit.abs())
            + 1.6 * m.radius * (1. + m.size_jit.abs());
        Some(Self {
            bins: vec![vec![]; 512],
            segments: Vec::new(),
            edge: r.edge,
            reach,
        })
    }
    fn bin(&self, x: f64) -> usize {
        ((x / self.edge * 8.).floor() as usize).min(7)
    }
    pub(super) fn reach(&self) -> f64 {
        self.reach
    }
    pub(super) fn add(&mut self, pts: &[V3], rad: f64, corner: V3) {
        for pair in pts.windows(2) {
            let a = sub(pair[0], corner);
            let b = sub(pair[1], corner);
            if (0..3)
                .any(|i| a[i].min(b[i]) > self.edge + self.reach || a[i].max(b[i]) < -self.reach)
            {
                continue;
            }
            let span = |i: usize| {
                self.bin(a[i].min(b[i]) - self.reach)..=self.bin(a[i].max(b[i]) + self.reach)
            };
            let (x, y, z) = (span(0), span(1), span(2));
            let index = self.segments.len();
            self.segments.push((a, b, rad));
            for i in x {
                for j in y.clone() {
                    for k in z.clone() {
                        self.bins[(i * 8 + j) * 8 + k].push(index);
                    }
                }
            }
        }
    }
    fn clip(&self, t: &mut [f32]) -> bool {
        let p = center(t);
        let seg = &self.bins[(self.bin(p[0]) * 8 + self.bin(p[1])) * 8 + self.bin(p[2])];
        let v = [col(t, 0), col(t, 1), col(t, 2)];
        let dir = v.map(norm);
        let mut hi = v.map(|x| 0.5 * dot(x, x).sqrt());
        let mut lo = hi.map(|x| -x);
        // For each chord enclosing its capsule in cell axes gives six
        // separating planes. Keep the largest of the remaining pieces.
        'link: for &index in seg {
            let (a, b, r) = self.segments[index];
            let (a, b) = (sub(a, p), sub(b, p));
            let mut best = 0.;
            let mut face = 0;
            let mut plane = 0.;
            let mut upper = false;
            for i in 0..3 {
                let (s, e) = (dot(a, dir[i]), dot(b, dir[i]));
                let (l, h) = (s.min(e) - r, s.max(e) + r);
                if l >= hi[i] || h <= lo[i] {
                    continue 'link;
                }
                let len = hi[i] - lo[i];
                for (f, bound, top) in [((l - lo[i]) / len, l, true), ((hi[i] - h) / len, h, false)]
                {
                    if f > best {
                        best = f;
                        face = i;
                        plane = bound;
                        upper = top;
                    }
                }
            }
            if best == 0. {
                return false;
            }
            if upper {
                hi[face] = plane;
            } else {
                lo[face] = plane;
            }
        }
        let mut c = p;
        for i in 0..3 {
            c = add(c, mul(dir[i], 0.5 * (lo[i] + hi[i])));
            for j in 0..3 {
                t[j * 4 + i] = (dir[i][j] * (hi[i] - lo[i])) as f32;
            }
        }
        for j in 0..3 {
            t[4 * j + 3] = c[j] as f32;
        }
        true
    }
    // Called after the recipe has emitted the cortical cells. No cell
    // can be retained where the vessel consumes its whole box.
    pub(super) fn apply(&self, out: &mut [Batch]) {
        for b in out
            .iter_mut()
            .filter(|b| b.kind.as_deref().unwrap_or("").ends_with("#spongiocyte"))
        {
            let keep: Vec<_> = b
                .transforms
                .chunks_exact_mut(12)
                .map(|t| self.clip(t))
                .collect();
            if keep.contains(&false) {
                *b = b.select(&keep);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gen::batch::enforce_budget;
    use std::collections::BTreeSet;

    struct Slab(f64);
    impl BodyQuery for Slab {
        fn field(&self, key: &str, p: V3) -> Option<V3> {
            match key {
                "signed_distance" => Some([-self.0 - p[2], 0., 0.]),
                "tissue_axis" | "tissue_axis0" => Some([0., 1., 0.]),
                _ => None,
            }
        }
        fn inside(&self, p: V3) -> bool {
            p[2] + self.0 > 0.
        }
    }

    fn recipe(k: &str, l: u32, sid: &str) -> Recipe {
        let s = match k {
            "thyroid" => {
                include_str!("../../../../../../generators/tissue.thyroid.l4/generator.json")
            }
            "adrenal" => {
                include_str!("../../../../../../generators/tissue.adrenal.l4/generator.json")
            }
            "thymus" => {
                include_str!("../../../../../../generators/tissue.thymus.l4/generator.json")
            }
            _ => unreachable!(),
        };
        let v: Value = serde_json::from_str(s).unwrap();
        Recipe {
            id: format!("tissue.{k}.l{l}"),
            level: l,
            edge: if l == 3 { 0.002 } else { 0.00016 },
            sid: sid.into(),
            motifs: parse_motifs(&v["recipe"]).unwrap(),
            seed: 0,
            child: None,
            family: format!("tissue.{k}"),
        }
    }
    #[test]
    fn bends_round_the_corpuscle_keep_shared_endpoints() {
        let sites = [([0.; 3], 42e-6)];
        let mut p = vec![
            [-77e-6, 0., 0.],
            [-4e-6, 0., 0.],
            [4e-6, 0., 0.],
            [77e-6, 0., 0.],
        ];
        let mut q = vec![p[1], [-34e-6, -44e-6, 0.]];
        bypass(&mut p, &sites, 4e-6);
        bypass(&mut q, &sites, 4e-6);
        assert_eq!(q[0], p[1]);
        for pair in p.windows(2) {
            for k in 0..=32 {
                let m = add(pair[0], mul(sub(pair[1], pair[0]), k as f64 / 32.));
                assert!(dot(m, m).sqrt() >= 50e-6 - 1e-10);
            }
        }
    }
    #[test]
    fn capillary_basket_has_one_owner_and_meets_the_lining() {
        let r = recipe("thyroid", 4, "thyroid_gland");
        let slab = Slab(0.004);
        let pr = Probe {
            body: &slab,
            h: 0.00025,
        };
        let mut seen = BTreeSet::new();
        let mut ends = std::collections::BTreeMap::new();
        let key = |v: V3| v.map(|x| (x * 1e10).round() as i64);
        for i in -2..=2 {
            for j in -2..=2 {
                for k in -2..=2 {
                    let tile = [i, j, k];
                    baskets(&r, &pr, tile, 3.5e-6, |pts, _, _, _, _| {
                        assert!(owned(pts[1], tile, r.edge));
                        let a = key(pts[0]);
                        let b = key(pts[2]);
                        assert!(seen.insert((a.min(b), a.max(b))));
                        for q in [a, b] {
                            *ends.entry(q).or_insert(0) += 1;
                        }
                    });
                }
            }
        }
        let mut interior = 0;
        for (pt, degree) in ends {
            if pt.iter().all(|x| x.abs() < 1600000) {
                assert!(degree >= 3, "dangling link at {pt:?}");
                interior += 1;
            }
        }
        assert!(interior > 40);
        for k in -3..=3 {
            let a = fol_point([0.; 3], 0, k);
            let b = fol_point([0.; 3], 1, k);
            let mid = mul(norm(add(a, b)), 106e-6);
            let p = mul(add(mid, a), 0.5);
            assert!(dot(p, p).sqrt() - 3.5e-6 > 100e-6);
        }
    }
    #[test]
    fn chromaffin_nests_and_all_three_cortical_zones() {
        for sid in ["adrenal_gland_l", "adrenal_gland_r"] {
            let r = recipe("adrenal", 3, sid);
            let b = r.region(&Slab(0.), [0, 0, 0]);
            let kinds: Vec<_> = b
                .iter()
                .map(|q| q.kind.as_deref().unwrap().rsplit('#').next().unwrap())
                .collect();
            for k in [
                "glomerulosa_arch",
                "zona_fasciculata",
                "zona_reticularis",
                "chromaffin_nest",
                "medullary_sinusoid",
            ] {
                assert!(kinds.contains(&k), "{k} {sid}");
            }
            let r = recipe("adrenal", 4, sid);
            for (depth, kind) in [
                (0.00011, "zona_glomerulosa_cell"),
                (0.0007, "spongiocyte"),
                (0.00134, "zona_reticularis_cell"),
                (0.0022, "chromaffin_cell"),
            ] {
                let b = r.region(&Slab(depth), [0, 0, 0]);
                assert!(
                    b.iter()
                        .any(|q| q.kind.as_deref().unwrap().ends_with(kind) && q.count > 0),
                    "{sid} {kind}"
                );
            }
        }
    }
    #[test]
    fn spongiocytes_clear_local_and_neighbouring_capillaries() {
        // Independently check region outputs at tile boundaries, including
        // capillaries whose midpoint or first junction is in another tile.
        for sid in ["adrenal_gland_l", "adrenal_gland_r"] {
            let r = recipe("adrenal", 4, sid);
            let slab = Slab(0.0007);
            let mut cells = vec![];
            let mut chords = vec![];
            for x in -1..=1 {
                for y in -1..=1 {
                    for z in -1..=1 {
                        let tile = [x, y, z];
                        let (c, _) = tile_box(tile, r.edge);
                        for b in r.region(&slab, tile) {
                            let name = b.kind.as_deref().unwrap_or("");
                            if name.ends_with("#spongiocyte") && tile == [0; 3] {
                                cells.extend(b.transforms.chunks_exact(12).map(|t| t.to_vec()));
                            }
                            if !name.ends_with("#capillary") {
                                continue;
                            }
                            for (i, &begin) in b.index.iter().enumerate() {
                                let end = b
                                    .index
                                    .get(i + 1)
                                    .map(|&v| v as usize)
                                    .unwrap_or(b.points.len() / 4);
                                for j in begin as usize..end - 1 {
                                    let pt = |k: usize| {
                                        add(c, std::array::from_fn(|d| b.points[4 * k + d] as f64))
                                    };
                                    let (a, bp) = (pt(j), pt(j + 1));
                                    if (0..3).all(|i| {
                                        a[i].max(bp[i]) >= -25e-6
                                            && a[i].min(bp[i]) <= r.edge + 25e-6
                                    }) {
                                        chords.push((tile, a, bp, b.points[4 * j + 3] as f64));
                                    }
                                }
                            }
                        }
                    }
                }
            }
            assert!(!cells.is_empty() && chords.iter().any(|c| c.0 != [0; 3]));
            let mut raw = recipe("adrenal", 4, sid);
            // Negative control: retain the same lattice, omit the display clipping.
            raw.motifs
                .iter_mut()
                .find(|m| m.name == "capillary_100um")
                .unwrap()
                .name = "unclipped".into();
            let original = raw.region(&slab, [0; 3]);
            let raw_cells = original
                .iter()
                .find(|b| b.kind.as_deref().unwrap_or("").ends_with("#spongiocyte"))
                .unwrap();
            let original_boxes: Vec<_> = raw_cells
                .transforms
                .chunks_exact(12)
                .map(|t| t.to_vec())
                .collect();
            assert!(!original_boxes.is_empty());
            for (control, cells) in [(true, &original_boxes), (false, &cells)] {
                let mut failures = [0usize; 2];
                let mut sizes = vec![];
                for t in cells {
                    let p = center(t);
                    let axes = [col(t, 0), col(t, 1), col(t, 2)];
                    let h = axes.map(|u| 0.5 * dot(u, u).sqrt());
                    let unit = axes.map(norm);
                    sizes.push(8. * h[0] * h[1] * h[2] * 1e18);
                    for &(owner, a, b, rad) in &chords {
                        if (0..3)
                            .any(|i| p[i] < a[i].min(b[i]) - 25e-6 || p[i] > a[i].max(b[i]) + 25e-6)
                        {
                            continue;
                        }
                        // Distance of a swept centreline to the oriented box
                        // at both ends and three interior samples per chord.
                        if (0..=4).any(|j| {
                            let q = sub(add(a, mul(sub(b, a), j as f64 / 4.)), p);
                            (0..3)
                                .map(|i| (dot(q, unit[i]).abs() - h[i]).max(0.).powi(2))
                                .sum::<f64>()
                                < (rad - 1e-9).powi(2)
                        }) {
                            failures[(owner != [0; 3]) as usize] += 1;
                        }
                    }
                }
                eprintln!("{sid} {} cells, {} chords, virtual box volume {} um3, intersecting pairs {failures:?}",cells.len(),chords.len(),sizes.iter().sum::<f64>());
                if control {
                    assert!(failures[0] > 0 && failures[1] > 0);
                } else {
                    assert_eq!(failures, [0, 0]);
                }
            }
        }
    }

    #[test]
    fn corpuscle_is_registered_at_both_scales() {
        let slab = Slab(0.009);
        for sid in ["thymus_lobe_l", "thymus_lobe_r"] {
            let r = recipe("thymus", 3, sid);
            let b = r.region(&slab, [0, 0, 0]);
            let b = b
                .iter()
                .find(|b| b.kind.as_deref().unwrap().ends_with("hassall_corpuscle"))
                .unwrap();
            let c = center(&b.transforms);
            let r = recipe("thymus", 4, sid);
            let tile = c.map(|x| (x / r.edge).floor() as i64);
            let mut fine = r.region(&slab, tile);
            assert!(!enforce_budget(&mut fine, 6000, 900000));
            let o = tile_box(tile, r.edge).0;
            let shell = fine
                .iter()
                .find(|b| b.kind.as_deref().unwrap().ends_with("hassall_corpuscle"))
                .unwrap();
            assert!(shell.transforms.chunks_exact(12).any(|m| {
                let d = sub(add(o, center(m)), c);
                dot(d, d) < 1e-16
            }));
            assert!(fine.iter().any(|b| b
                .kind
                .as_deref()
                .unwrap()
                .ends_with("keratinised_thymic_epithelium")
                && b.count >= 92));
        }
    }
}
