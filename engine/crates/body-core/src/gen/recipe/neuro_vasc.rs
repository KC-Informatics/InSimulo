//! Illustrative histology drawn on the existing subject fields. Architectural
//! glyphs are subsamples, not stereology, transport or subregion annotations.
//! Morphology references: human pyramidal arbors PMC4635923, airway/alveoli
//! NCBI Bookshelf NBK534789, vessel coats NBK553217. Sketch densities,
//! contrast colours and helical pitch are illustrative rendering choices.
use super::*;

fn batch(kind: &str, template: Option<&str>) -> Batch {
    let mut b = Batch::new(
        if template.is_some() {
            Prim::Mesh
        } else {
            Prim::Tube
        },
        template,
        Tier::Illustrative,
        "human",
        None,
    );
    b.kind = Some(kind_of(kind));
    b
}
fn key(b: &Batch) -> &str {
    b.kind
        .as_deref()
        .unwrap_or("")
        .rsplit('#')
        .next()
        .unwrap_or("")
}
fn col(t: &[f32], i: usize) -> V3 {
    [t[i] as f64, t[4 + i] as f64, t[8 + i] as f64]
}
fn recolour(b: &mut Batch, rgb: V3) {
    for p in b.params.chunks_exact_mut(4) {
        p[0] = class_of(mul(rgb, 0.92 + 0.14 * (p[1] as f64).fract())) as f32;
    }
}
fn tag(rgb: V3, rank: f64) -> [f64; 4] {
    [class_of(rgb), rank, 0., 0.]
}
fn ball(b: &mut Batch, c: V3, axis: V3, l: f64, w: f64, rgb: V3, rank: f64) {
    let y = perp(axis);
    push_mesh(
        b,
        mul(axis, l),
        mul(y, w),
        mul(cross(axis, y), w),
        c,
        [0.; 3],
        tag(rgb, rank),
        rank,
    );
}

// The small-airway atlas is segmental. A sampled club-cell phenotype
// illustrates bronchiolar differentiation, not measured airway generation.
// Packed variants own the same Voronoi footprint, never an extra cell.
// Only variant zero receives a moving ciliary tuft.
pub(super) fn superseded(r: &Recipe, m: &Motif) -> bool {
    r.level == 3
        && matches!(
            (r.family.as_str(), m.name.as_str()),
            ("tissue.artery" | "tissue.vein", "media_bundle")
                | ("tissue.cortex", "penetrating_vessel" | "layer_iv_band")
                | (
                    "tissue.airway_small",
                    "smooth_muscle_bundle"
                        | "outer_coat_collagen"
                        | "arteriole_700um"
                        | "venule_700um"
                )
        )
}
pub(super) fn motif(r: &Recipe, m: &Motif) -> Option<Motif> {
    match (r.family.as_str(), r.level, m.name.as_str()) {
        ("tissue.airway_small", 4, "ciliated_cell") => {
            let mut q = m.clone();
            q.variants.push(Variant {
                template: Some("ball".into()),
                kind: "club_cell".into(),
                frac: 0.125,
                class: class_of([0.35, 0.72, 0.65]),
                size_mul: [1.; 3],
            });
            Some(q)
        }
        ("tissue.airway_small", 3, "mucosa")
        | ("tissue.vein", 3, "endothelium")
        | ("tissue.artery", 3, "internal_elastic_lamina") => {
            // A single tessellated surface in place of overlapping plate tiles.
            let mut q = m.clone();
            q.pack = true;
            q.pitch = 95e-6;
            q.dome = 0.;
            q.tilt = 0.;
            Some(q)
        }
        ("tissue.artery", 4, "internal_elastic_lamina") => {
            let mut q = m.clone();
            q.pitch = 13e-6;
            q.pack = true;
            q.dome = 0.;
            q.tilt = 0.;
            q.size = [14e-6, 14e-6, 2.5e-6];
            Some(q)
        }
        ("tissue.lung" | "tissue.cortex", 3, "arteriole" | "venule") => {
            let mut q = endocrine::profile(m);
            q.pitch = if m.name == "arteriole" {
                0.56e-3
            } else {
                0.71e-3
            };
            q.cross = 0.48;
            Some(q)
        }
        _ => None,
    }
}

fn cortex_survey(r: &Recipe, pr: &Probe, tile: [i64; 3], out: &mut Vec<Batch>) {
    let mut pyr = batch("pyramidal_neuron", Some("soma_pyr"));
    let mut granular = batch("spiny_stellate_neuron", Some("ball"));
    let mut stems = batch("dendrite", None);
    let (lo, _) = tile_box(tile, r.edge);
    let lat = r.lseed("cortical_survey");
    // Coarse somatodendritic landmarks show the change in laminar pattern.
    // Use the L4 depth bands rather than a screen-space or flat slice.
    let n = 8;
    for i in 0..n {
        for j in 0..n {
            for k in 0..n {
                let ijk = [i, j, k];
                let sd = lat.cell(tile[0] * n + i, tile[1] * n + j, tile[2] * n + k);
                let c = std::array::from_fn(|a| {
                    (ijk[a] as f64 + 0.12 + 0.76 * u(sd, 1 + a as i64)) * r.edge / n as f64
                });
                let p = add(c, lo);
                let d = pr.depth(p);
                if !(0.00025..0.0025).contains(&d) {
                    continue;
                }
                let Some(up) = pr.normal(p) else {
                    continue;
                };
                let rank = u(sd, 13);
                if (0.00115..0.0014).contains(&d) {
                    ball(&mut granular, c, up, 52e-6, 55e-6, [0.24, 0.38, 0.64], rank);
                    continue;
                }
                let (w, rgb) = if d < 0.00115 {
                    (56e-6, [0.62, 0.30, 0.38])
                } else if d < 0.002 {
                    (86e-6, [0.5, 0.17, 0.32])
                } else {
                    (52e-6, [0.42, 0.25, 0.48])
                };
                let x = rot_about(perp(up), up, TAU * rank);
                ball(&mut pyr, c, up, 1.45 * w, w, rgb, rank);
                let tip = add(c, mul(up, (3.4 + rank) * w));
                if pr.depth(add(lo, tip)) > 0. {
                    push_tube_var(
                        &mut stems,
                        &[
                            add(c, mul(up, 0.32 * w)),
                            add(c, mul(up, 1.4 * w)),
                            add(tip, mul(x, 0.32 * w)),
                        ],
                        &[0.15 * w, 0.08 * w, 0.022 * w],
                        [0.; 3],
                        tag(rgb, rank),
                        rank,
                    );
                    stems.mark_tube_ends(2);
                }
            }
        }
    }
    out.extend([pyr, granular, stems]);
}

fn cortex_cells(out: &mut Vec<Batch>) {
    // Accept a sleeve only when an emitted oligodendrocyte is
    // within one process length of this owned axonal chord.
    let glia: Vec<_> = out
        .iter()
        .filter(|b| key(b) == "oligodendrocyte")
        .flat_map(|b| b.transforms.chunks_exact(12).map(|t| col(t, 3)))
        .collect();
    let mut processes = batch("oligodendrocyte_process", None);
    let mut sheath = batch("myelinated_axon", None);
    let mut pads = batch("astrocyte_endfoot", None);
    for b in out.iter_mut() {
        match key(b) {
            "pyramidal_neuron" | "betz_like_pyramidal_neuron" => recolour(b, [0.78, 0.35, 0.20]),
            "cortical_interneuron" | "spiny_stellate_neuron" => recolour(b, [0.25, 0.55, 0.76]),
            "nucleus" => recolour(b, [0.22, 0.13, 0.35]),
            "dendrite" => recolour(b, [0.77, 0.44, 0.29]),
            "astrocyte" | "astrocyte_process" => recolour(b, [0.18, 0.58, 0.54]),
            "axon" | "astrocyte_endfoot" if b.prim == Prim::Tube => {
                let axon = key(b) == "axon";
                for (i, &first) in b.index.iter().enumerate() {
                    let end = b
                        .index
                        .get(i + 1)
                        .map_or(b.points.len() / 4, |v| *v as usize);
                    let pt = |j: usize| std::array::from_fn(|d| b.points[4 * j + d] as f64);
                    let rank = b.rank[i] as f64;
                    if axon {
                        // Internodal sleeves share the axonal centreline and owner. Leave
                        // nodes exposed. The selected subset is not a measured myelin map.
                        if rank > 0.42 {
                            continue;
                        }
                        for j in first as usize..end - 1 {
                            let a = pt(j);
                            let v = sub(pt(j + 1), a);
                            let l = dot(v, v).sqrt();
                            if l < 18e-6 {
                                continue;
                            }
                            let unit = mul(v, 1. / l);
                            let radius = b.points[4 * j + 3] as f64 * 1.55;
                            let mid = add(a, mul(v, 0.5));
                            let dist = |q: V3| {
                                let off = sub(q, mid);
                                dot(off, off)
                            };
                            let Some(&soma) =
                                glia.iter().min_by(|&&p, &&q| dist(p).total_cmp(&dist(q)))
                            else {
                                continue;
                            };
                            if dist(soma) > (32e-6f64).powi(2) || dist(soma) < (4e-6f64).powi(2) {
                                continue;
                            }
                            let root = add(soma, mul(norm(sub(mid, soma)), 3e-6));
                            let target = add(mid, mul(norm(sub(soma, mid)), radius * 0.75));
                            push_tube_var(
                                &mut processes,
                                &[root, mul(add(root, target), 0.5), target],
                                &[0.51e-6, 0.36e-6, 0.26e-6],
                                [0.; 3],
                                tag([0.33, 0.64, 0.68], rank),
                                rank,
                            );
                            processes.mark_tube_ends(0);
                            push_tube(
                                &mut sheath,
                                &[add(a, mul(unit, 0.7e-6)), sub(pt(j + 1), mul(unit, 0.7e-6))],
                                radius,
                                [0.; 3],
                                tag([0.88, 0.81, 0.53], rank),
                                rank,
                            );
                            sheath.mark_tube_ends(3);
                        }
                    } else if b.tube_caps.get(i).is_some_and(|c| c & 2 != 0)
                        && end >= first as usize + 2
                    {
                        // Continue the flared terminal around the junction it targeted.
                        let p = pt(end - 1);
                        let axis = norm(sub(p, pt(end - 2)));
                        let side = perp(axis);
                        let arc: Vec<_> = (-3..=3)
                            .map(|k| {
                                let a = k as f64 * 0.32;
                                add(
                                    p,
                                    add(
                                        mul(side, 4e-6 * a.sin()),
                                        mul(axis, 4e-6 * (1. - a.cos())),
                                    ),
                                )
                            })
                            .collect();
                        push_tube(
                            &mut pads,
                            &arc,
                            1.12e-6,
                            [0.; 3],
                            tag([0.10, 0.53, 0.45], rank),
                            rank,
                        );
                        pads.mark_tube_ends(3);
                    }
                }
            }
            _ => {}
        }
    }
    out.extend([sheath, pads, processes]);
}

// Intersect two piecewise-linear fields in each Freudenthal tetrahedron.
// The first is shell depth. The second winds around the airway (two-start
// spiral), or follows axial position for circumferential vascular lamellae.
// Faces, tessellation and phase all live in body coordinates. No per-tile
// centre estimate, camera inputs or open-ended, independently seeded rods.
type Key = [i64; 3];
#[derive(Clone, Copy)]
struct Vertex {
    p: V3,
    d: f64,
    h: f64,
    axial: f64,
    weave: f64,
}
fn face(a: Vertex, b: Vertex, c: Vertex, depth: f64) -> Option<Key> {
    let (x, y) = (b.d - a.d, c.d - a.d);
    let (u, v) = (b.h - a.h, c.h - a.h);
    let det = x * v - y * u;
    if det.abs() < 1e-20 {
        return None;
    }
    let i = ((depth - a.d) * v + y * a.h) / det;
    let j = (-x * a.h - u * (depth - a.d)) / det;
    if i >= 0. && j >= 0. && i + j <= 1. {
        let p = add(a.p, add(mul(sub(b.p, a.p), i), mul(sub(c.p, a.p), j)));
        Some(p.map(|v| (v * 1e9).round() as i64))
    } else {
        None
    }
}
pub(super) type Links = std::collections::BTreeMap<Key, Vec<Key>>;
/// Shared tetrahedral contour segment for the thin-wall display profiles.
pub(super) fn segment(edges: &mut Links, pts: [(V3, f64, f64); 4], depth: f64) {
    let [a,b,c,d] = pts.map(|(p,d,h)| Vertex{p,d,h,axial:0.,weave:0.});
    let mut hits = [face(a,b,c,depth),face(a,b,d,depth),face(a,c,d,depth),face(b,c,d,depth)]
        .into_iter().flatten();
    if let Some(p) = hits.next() {
        if let Some(q) = hits.find(|&q| q != p) { connect(edges,p,q); }
    }
}

fn connect(edges: &mut Links, a: Key, b: Key) {
    if a == b {
        return;
    }
    for (p, q) in [(a, b), (b, a)] {
        let v = edges.entry(p).or_default();
        if !v.contains(&q) {
            v.push(q);
        }
    }
}
pub(super) fn trace(edges: &mut Links, b: &mut Batch, lo: V3, rad: f64, rgb: V3) {
    // Stitch inside the tile and leave flush joints on its faces.
    let ends: Vec<_> = edges
        .iter()
        .filter(|(_, v)| v.len() == 1)
        .map(|(k, _)| *k)
        .collect();
    let mut ends = ends.into_iter();
    while !edges.is_empty() {
        let first = ends
            .find(|p| edges.contains_key(p))
            .unwrap_or_else(|| *edges.keys().next().unwrap());
        let mut path = vec![];
        let mut p = first;
        loop {
            path.push(p.map(|v| v as f64 * 1e-9));
            let Some(v) = edges.get_mut(&p) else {
                break;
            };
            let q = v.pop().unwrap();
            if v.is_empty() {
                edges.remove(&p);
            }
            let w = edges.get_mut(&q).unwrap();
            w.retain(|&x| x != p);
            if w.is_empty() {
                edges.remove(&q);
            }
            p = q;
        }
        push_tube(b, &path, rad, lo, tag(rgb, 0.5), 0.5);
        b.mark_tube_ends(0);
    }
}

fn coats(r: &Recipe, pr: &Probe, tile: Key, out: &mut Vec<Batch>) {
    let airway = r.family == "tissue.airway_small";
    let artery = r.family == "tissue.artery";
    let axis = pr.axis0();
    let side = perp(axis);
    let up = cross(axis, side);
    let (lo, _) = tile_box(tile, r.edge);
    // Radii and levels are contained within the existing wall bands.
    let layers: &[(f64, f64, V3)] = if airway {
        &[
            (80e-6, 48e-6, [0.77, 0.54, 0.40]),
            (203e-6, 45e-6, [0.85, 0.64, 0.52]),
            (355e-6, 46e-6, [0.82, 0.55, 0.43]),
            (570e-6, 91e-6, [0.67, 0.23, 0.25]),
        ]
    } else if artery {
        &[
            (45e-6, 23e-6, [0.81, 0.65, 0.47]),
            (112e-6, 14e-6, [0.68, 0.10, 0.13]),
            (222e-6, 64e-6, [0.55, 0.19, 0.26]),
            (358e-6, 64e-6, [0.76, 0.35, 0.34]),
            (496e-6, 63e-6, [0.62, 0.22, 0.29]),
        ]
    } else {
        &[
            (29e-6, 19e-6, [0.74, 0.59, 0.52]),
            (76e-6, 12e-6, [0.29, 0.13, 0.48]),
            (167e-6, 55e-6, [0.32, 0.19, 0.42]),
            (286e-6, 52e-6, [0.54, 0.29, 0.49]),
        ]
    };
    let n = 20usize;
    let stride = n + 1;
    let dx = r.edge / n as f64;
    let ix = |i, j, k| (i * stride + j) * stride + k;
    let mut grid = Vec::with_capacity(stride.pow(3));
    for i in 0..=n {
        for j in 0..=n {
            for k in 0..=n {
                let p =
                    std::array::from_fn(|a| (tile[a] * n as i64 + [i, j, k][a] as i64) as f64 * dx);
                let d = pr.depth(p);
                let mut phase = TAU * dot(p, axis) / (if airway { 435e-6 } else { 339e-6 }) + 0.31;
                if airway && (0.00032..0.00084).contains(&d) {
                    if let Some(normal) = pr.normal(p) {
                        phase -= dot(normal, up).atan2(dot(normal, side));
                    }
                }
                grid.push(Vertex {
                    p,
                    d,
                    h: phase.sin(),
                    // Longitudinal nutrient vessels and oblique collagen
                    // cross the media's rings in the outer coat.
                    axial: (TAU * (dot(p, side) / 560e-6 + dot(p, axis) / 2870e-6) + 0.6).sin(),
                    weave: (TAU * (dot(p, axis) / 430e-6 - dot(p, up) / 561e-6)).sin(),
                });
            }
        }
    }
    let mut rings: Vec<_> = layers.iter().map(|_| Links::new()).collect();
    let steps = [stride * stride, stride, 1];
    for i in 0..n {
        for j in 0..n {
            for k in 0..n {
                let v = ix(i, j, k);
                let a = grid[v];
                let d = grid[v + steps.iter().sum::<usize>()];
                if !a.d.is_finite()
                    || !d.d.is_finite()
                    || a.d.min(d.d) > layers.last().unwrap().0 + 2. * dx
                    || a.d.max(d.d) < layers[0].0 - 2. * dx
                {
                    continue;
                }
                for x in 0..3 {
                    for z in 0..3 {
                        if x == z {
                            continue;
                        }
                        let b = grid[v + steps[x]];
                        let c = grid[v + steps.iter().sum::<usize>() - steps[z]];
                        if !b.d.is_finite() || !c.d.is_finite() {
                            continue;
                        }
                        let min = a.d.min(b.d).min(c.d).min(d.d);
                        let max = a.d.max(b.d).max(c.d).max(d.d);
                        for (ring, &(depth, _, _)) in rings.iter_mut().zip(layers) {
                            if depth < min || depth > max {
                                continue;
                            }
                            let [a, b, c, d] = [a, b, c, d].map(|v| Vertex {
                                h: if depth < 60e-6 || (airway && depth < 450e-6) {
                                    v.weave
                                } else if depth < 150e-6 {
                                    v.axial
                                } else {
                                    v.h
                                },
                                ..v
                            });
                            if [b, c, d]
                                .iter()
                                .all(|q| q.h.is_sign_positive() == a.h.is_sign_positive())
                            {
                                continue;
                            }
                            // Ascending vertex order on every shared face.
                            let mut pts = [
                                face(a, b, c, depth),
                                face(a, b, d, depth),
                                face(a, c, d, depth),
                                face(b, c, d, depth),
                            ]
                            .into_iter()
                            .flatten();
                            if let Some(p) = pts.next() {
                                if let Some(q) = pts.find(|&q| q != p) {
                                    connect(ring, p, q);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    let mut muscle = batch("smooth_muscle_tissue", None);
    for (ring, &(depth, rad, rgb)) in rings.iter_mut().zip(layers) {
        if depth < 150e-6 || (airway && depth < 450e-6) {
            let mut coat = batch(
                if airway || depth < 60e-6 {
                    "collagen_bundle"
                } else {
                    "vasa_vasorum"
                },
                None,
            );
            trace(ring, &mut coat, lo, rad, rgb);
            out.push(coat);
        } else {
            trace(ring, &mut muscle, lo, rad, rgb);
        }
    }
    out.push(muscle);
}

// Align the cell and its matching nucleus on the same lamella. Shift both
// by the same amount instead of rotating structures about the tile centre.
fn media(b: &mut Batch, pr: &Probe, lo: V3, depth: f64, start: f64) {
    for t in b.transforms.chunks_exact_mut(12) {
        let p = add(lo, col(t, 3));
        let Some(n) = pr.normal(p) else {
            continue;
        };
        let d = pr.depth(p);
        let pitch = 12e-6;
        let target =
            (start + ((d - start) / pitch).floor() * pitch + pitch * 0.5).min(depth - pitch * 0.5);
        let offset = mul(n, d - target);
        for i in 0..3 {
            t[3 + 4 * i] += offset[i] as f32;
        }
    }
}

fn wall_detail(r: &Recipe, pr: &Probe, lo: V3, out: &mut Vec<Batch>) {
    let artery = r.family == "tissue.artery";
    let airway = r.family == "tissue.airway_small";
    let mut dome = batch("club_cell_apex", Some("ball"));
    for b in out.iter_mut() {
        match key(b) {
            "internal_elastic_lamina" if b.prim == Prim::Sheet => {
                // Fold depth is limited by the 15 µm interval to the endothelium.
                // The wave is sampled at each prism vertex in the shared body frame.
                let axis = pr.axis0();
                for v in b.points.chunks_exact_mut(4) {
                    let p = add(lo, [v[0] as f64, v[1] as f64, v[2] as f64]);
                    if let Some(n) = pr.normal(p) {
                        let h = 4.8e-6
                            * (TAU * dot(p, axis) / 64e-6
                                + 0.65 * (dot(p, perp(axis)) / 53e-6).sin())
                            .sin();
                        for i in 0..3 {
                            v[i] += (h * n[i]) as f32;
                        }
                    }
                }
                recolour(b, [0.90, 0.52, 0.14]);
            }
            "club_cell" if b.prim == Prim::Sheet => {
                for a in b.params.chunks_exact(4) {
                    let start = a[2] as usize;
                    let point =
                        |i: usize| std::array::from_fn(|j| b.points[4 * (start + i) + j] as f64);
                    let top = point(2 * PACK_K);
                    let axis = norm(sub(top, point(2 * PACK_K + 1)));
                    let rim = sub(point(0), top);
                    let c = add(top, mul(axis, dot(axis, rim)));
                    let w = (0..PACK_K)
                        .map(|i| {
                            let v = sub(point(i), c);
                            dot(v, v).sqrt()
                        })
                        .fold(4e-6, f64::min);
                    for j in 0..3 {
                        b.points[4 * (start + 2 * PACK_K) + j] = c[j] as f32;
                    }
                    ball(
                        &mut dome,
                        c,
                        axis,
                        2.25 * w,
                        2. * w,
                        [0.31, 0.72, 0.62],
                        a[1] as f64,
                    );
                }
            }
            "smooth_muscle_cell" | "smooth_muscle_cell_nucleus" => {
                let (d, s) = if airway {
                    (0.0007, 0.00045)
                } else if artery {
                    (0.00057, 0.00015)
                } else {
                    (0.00035, 0.0001)
                };
                media(b, pr, lo, d, s);
                if key(b) == "smooth_muscle_cell" {
                    recolour(
                        b,
                        if artery {
                            [0.75, 0.33, 0.34]
                        } else {
                            [0.50, 0.30, 0.49]
                        },
                    );
                }
            }
            "endothelial_cell" => recolour(b, [0.50, 0.67, 0.73]),
            "ciliated_cell" => recolour(b, [0.86, 0.50, 0.49]),
            _ => {}
        }
    }
    if dome.count > 0 {
        out.push(dome);
    }
}

pub(super) fn decorate(r: &Recipe, pr: &Probe, tile: Key, out: &mut Vec<Batch>) {
    let (lo, _) = tile_box(tile, r.edge);
    match (r.family.as_str(), r.level) {
        ("tissue.cortex", 3) => cortex_survey(r, pr, tile, out),
        ("tissue.cortex", 4) => cortex_cells(out),
        ("tissue.airway_small" | "tissue.artery" | "tissue.vein", 3) => coats(r, pr, tile, out),
        ("tissue.airway_small" | "tissue.artery" | "tissue.vein", 4) => wall_detail(r, pr, lo, out),
        ("tissue.lung", _) => {
            // Keep the air-space transforms, Voronoi faces, end flags, RBC paths
            // and counts intact. Give the two sides of the exchange surface contrast.
            for b in out.iter_mut() {
                match key(b) {
                    "pulmonary_alveolus" => recolour(b, [0.79, 0.49, 0.44]),
                    "type_i_pneumocyte" => recolour(b, [0.91, 0.67, 0.55]),
                    "type_ii_pneumocyte" => recolour(b, [0.31, 0.52, 0.68]),
                    "alveolar_macrophage" => recolour(b, [0.54, 0.24, 0.45]),
                    _ => {}
                }
            }
        }
        _ => {}
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;
    struct Tissue {
        cylinder: bool,
    }
    impl BodyQuery for Tissue {
        fn field(&self, name: &str, p: V3) -> Option<V3> {
            match name {
                "signed_distance" => Some([
                    if self.cylinder {
                        p[0].hypot(p[1]) - 0.00163
                    } else {
                        -p[2]
                    },
                    0.,
                    0.,
                ]),
                "tissue_axis" | "tissue_axis0" => Some([0., 0., 1.]),
                _ => None,
            }
        }
        fn inside(&self, p: V3) -> bool {
            self.field("signed_distance", p).unwrap()[0] < 0.
        }
    }
    fn model(family: &str, level: u32) -> Recipe {
        let text = match family {
            "artery" => {
                include_str!("../../../../../../generators/tissue.artery.l4/generator.json")
            }
            "vein" => include_str!("../../../../../../generators/tissue.vein.l4/generator.json"),
            "airway_small" => {
                include_str!("../../../../../../generators/tissue.airway_small.l4/generator.json")
            }
            "lung" => include_str!("../../../../../../generators/tissue.lung.l4/generator.json"),
            "cortex" => {
                include_str!("../../../../../../generators/tissue.cortex.l4/generator.json")
            }
            _ => unreachable!(),
        };
        let v: Value = serde_json::from_str(text).unwrap();
        Recipe {
            id: format!("tissue.{family}.l{level}"),
            family: format!("tissue.{family}"),
            level,
            edge: if level == 3 { 0.002 } else { 0.00016 },
            motifs: parse_motifs(&v["recipe"]).unwrap(),
            seed: 0,
            sid: "test_l".into(),
            child: None,
        }
    }
    #[test]
    fn muscle_contours_join_across_xy_tiles() {
        for name in ["artery", "vein", "airway_small"] {
            let r = model(name, 3);
            let mut ends = BTreeMap::<Key, usize>::new();
            for x in -1..=0 {
                for y in -1..=0 {
                    let tile = [x, y, 0];
                    let (lo, _) = tile_box(tile, r.edge);
                    let region = r.region(&Tissue { cylinder: true }, tile);
                    let muscle = region
                        .iter()
                        .find(|b| key(b) == "smooth_muscle_tissue")
                        .unwrap();
                    assert!(muscle.count > 0);
                    for (i, &first) in muscle.index.iter().enumerate() {
                        let last = muscle
                            .index
                            .get(i + 1)
                            .map_or(muscle.points.len() / 4, |k| *k as usize)
                            - 1;
                        for j in [first as usize, last] {
                            let p: V3 =
                                std::array::from_fn(|a| lo[a] + muscle.points[4 * j + a] as f64);
                            if p[2] > 1e-8 && p[2] < r.edge - 1e-8 {
                                *ends.entry(p.map(|v| (v * 1e8).round() as i64)).or_default() += 1;
                            }
                        }
                    }
                    if name != "airway_small" {
                        for k in ["collagen_bundle", "vasa_vasorum"] {
                            assert!(region.iter().any(|b| key(b) == k && b.count > 0));
                        }
                    }
                }
            }
            assert!(ends.len() > 10);
            assert!(
                ends.values().all(|v| v % 2 == 0),
                "{name}: {:?}",
                ends.iter()
                    .filter(|(_, v)| **v % 2 != 0)
                    .take(5)
                    .collect::<Vec<_>>()
            );
        }
    }
    #[test]
    fn clubs_are_non_ciliated_members_of_one_packed_sheet() {
        let r = model("airway_small", 4);
        let bs = r.region(&Tissue { cylinder: false }, [0, 0, 4]);
        let count = |k: &str, p: Prim| {
            bs.iter()
                .filter(|b| key(b) == k && b.prim == p)
                .map(|b| b.count)
                .sum::<usize>()
        };
        assert!(count("club_cell", Prim::Sheet) > 0);
        assert_eq!(
            count("club_cell", Prim::Sheet),
            count("club_cell_apex", Prim::Mesh)
        );
        assert_eq!(
            count("cilium", Prim::Mesh),
            count("ciliated_cell", Prim::Sheet)
        );
        assert!(count("cilium", Prim::Mesh) > 0);
    }
    #[test]
    fn cortical_landmarks_sleeves_and_endfeet() {
        for (l, z, kinds) in [
            (
                3,
                0,
                &["spiny_stellate_neuron", "pyramidal_neuron", "dendrite"][..],
            ),
            (
                4,
                10,
                &[
                    "myelinated_axon",
                    "astrocyte_endfoot",
                    "oligodendrocyte",
                    "dendrite",
                    "axon",
                    "capillary",
                ][..],
            ),
        ] {
            let r = model("cortex", l);
            let bs = r.region(&Tissue { cylinder: false }, [0, 0, z]);
            for &name in kinds {
                assert!(
                    bs.iter().any(|b| key(b) == name && b.count > 0),
                    "{l} {name}"
                );
            }
            assert!(bs.iter().all(|b| b
                .transforms
                .iter()
                .chain(b.points.iter())
                .all(|x| x.is_finite())));
        }
    }
    #[test]
    fn septal_graph_has_no_loose_interior_endpoints() {
        let r = model("lung", 4);
        let mut degree = BTreeMap::<Key, usize>::new();
        for i in -1..=1 {
            for j in -1..=1 {
                for k in 9..=11 {
                    let tile = [i, j, k];
                    let (lo, _) = tile_box(tile, r.edge);
                    for b in r.region(&Tissue { cylinder: false }, tile) {
                        if key(&b) != "capillary" {
                            continue;
                        }
                        for (s, &first) in b.index.iter().enumerate() {
                            let end = b
                                .index
                                .get(s + 1)
                                .map_or(b.points.len() / 4, |x| *x as usize);
                            for q in [first as usize, end - 1] {
                                let p: V3 =
                                    std::array::from_fn(|a| lo[a] + b.points[4 * q + a] as f64);
                                let id = p.map(|x| (x * 1e9).round() as i64);
                                if (0..3).all(|a| {
                                    id[a] > [0, 0, 1600000][a]
                                        && id[a] < [160000, 160000, 1760000][a]
                                }) {
                                    *degree.entry(id).or_default() += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
        assert!(!degree.is_empty());
        assert!(degree.values().all(|n| *n >= 2));
    }
}
