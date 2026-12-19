//! Display refinements after generation. No changes to physiological fields,
//! Python/Rust reference counts or the source of an expression lookup.
use body_core::field::Field;
use body_core::gen::{
    batch::{Batch, Prim},
    kidney_tissue::{
        add, cross, dot, mesh_batch, mul, norm, owned, perp_frame, push_mesh, push_tube,
        push_tube_var, sub, tile_box, tube_batch, V3,
    },
    BodyQuery,
};
use std::f64::consts::{PI, TAU};

pub const MEDULLA: &str = "tissue.renal_medulla.l4";
const UM: f64 = 1e-6;
fn colour(rgb: [u32; 3]) -> f64 {
    let [r, g, b] = rgb;
    (1000 + ((r * 31 / 255) << 11) + ((g * 63 / 255) << 5) + b * 31 / 255) as f64
}
fn unit(v: V3) -> Option<V3> {
    let d = dot(v, v);
    (d.is_finite() && d > 1e-28).then(|| norm(v))
}

fn noise(i: i64, j: i64, k: i64) -> f64 {
    use body_core::genseed::mix;
    let x = mix(mix(i as u64, j), k);
    (x >> 11) as f64 / 9007199254740992.
}

/// One frame per pyramid. Sample its own long axis once in the interior,
/// never independently in adjacent tiles. The connection pattern is
/// illustrative, not a tracing of any individual donor nephron.
#[derive(Clone, Copy)]
pub struct Pyramid {
    origin: V3,
    x: V3,
    y: V3,
    z: V3,
    depth: f64,
}
impl Pyramid {
    /// View the primary return bend side-on. Use the same local frame as
    /// generation and put the focal cut 12 µm in front of the thin limb.
    pub fn section(&self) -> Vec<f64> {
        let c = add(
            self.origin,
            add(mul(self.z, -69. * UM), mul(self.y, 20. * UM)),
        );
        [c, mul(self.z, -1.)].concat()
    }
    pub fn new(sd: &Field, axis: Option<&Field>) -> Option<Self> {
        let (lo, hi) = sd.bounds();
        let mut origin = [0.; 3];
        let mut depth = 0.;
        for i in 1..10 {
            for j in 1..10 {
                for k in 1..10 {
                    let p = std::array::from_fn(|d| {
                        lo[d] + (hi[d] - lo[d]) * [i, j, k][d] as f64 / 10.
                    });
                    let q = -sd.sample1(p);
                    if q > depth {
                        origin = p;
                        depth = q;
                    }
                }
            }
        }
        if depth <= 0. {
            return None;
        }
        let mut y = axis
            .and_then(|f| unit(f.sample(origin)))
            .unwrap_or([0., 1., 0.]);
        let hint = [origin[0].signum(), 0., 0.];
        if dot(y, hint) < 0. {
            y = mul(y, -1.)
        }
        let (x, z) = perp_frame(y);
        Some(Self {
            origin,
            x,
            y,
            z,
            depth: depth / UM,
        })
    }
    pub fn draw(&self, body: &dyn BodyQuery, tile: [i64; 3], edge: f64) -> Vec<Batch> {
        let (lo, hi) = tile_box(tile, edge);
        let rel = mul(sub(mul(add(lo, hi), 0.5), self.origin), 1. / UM);
        let [u, v, w] = [self.x, self.y, self.z].map(|d| dot(d, rel));
        let pad = edge / UM * 0.87 + 60.;
        let mut b: Vec<_> = [
            "thin_descending_limb_cell",
            "thick_ascending_limb_cell",
            "collecting_duct_principal_cell",
            "descending_vasa_recta_endothelial_cell",
            "ascending_vasa_recta_endothelial_cell",
        ]
        .into_iter()
        .map(|k| tube_batch(k, None))
        .collect();
        b.push(mesh_batch(
            "cell_box",
            Some("collecting_duct_principal_cell"),
            None,
        ));
        b.push(mesh_batch(
            "ball",
            Some("collecting_duct_principal_cell_nucleus"),
            None,
        ));
        let range = |a: f64| {
            (((a - pad) / 160.).floor() as i64 - 1)..=(((a + pad) / 160.).ceil() as i64 + 1)
        };
        for i in range(u) {
            for j in range(w) {
                let a = i as f64 * 160.;
                let c = j as f64 * 160.;
                if (a - u).abs() > pad + 72. || (c - w).abs() > pad + 72. {
                    continue;
                }
                let phase = noise(i, j, 0) * TAU;
                let point = |x: f64, t: f64, z: f64| {
                    // Modest common sweep keeps the transverse distances fixed.
                    let x = a + x + 3.5 * (t / 83. + phase).sin();
                    let z = c + z + 2.6 * (t / 108. + phase).cos();
                    add(
                        self.origin,
                        add(
                            mul(self.x, x * UM),
                            add(mul(self.y, t * UM), mul(self.z, z * UM)),
                        ),
                    )
                };
                let layer = |k| {
                    if i == 0 && j == 0 {
                        (k as f64 - 2.) * 11.
                    } else {
                        (noise(i, j, k) - 0.5) * self.depth * 1.8
                    }
                };
                let junction = layer(1);
                let mut emit = |idx: usize, pts: &[V3], radii: &[f64]| {
                    let m = pts[pts.len() / 2];
                    if !owned(m, tile, edge) || !body.inside(m) {
                        return;
                    }
                    push_tube_var(
                        &mut b[idx],
                        pts,
                        radii,
                        lo,
                        [51. + idx as f64, 0., 0., 0.],
                        phase / TAU,
                    );
                };
                // Descending and ascending sides belong to the SAME bundle.
                // There is exactly one return bend per pair, never a loop per tile.
                for (n, (cx, cz, rad, d0, d1)) in [
                    (-34., -44., 20., 7., 10.),
                    (40., -51., 15., 6., 8.),
                    (-55., 13., 9., 3.5, 4.),
                    (-28., 6., 9., 3.5, 4.),
                    (9., -15., 8., 3.5, 4.),
                    (50., -10., 9., 3.5, 4.),
                ]
                .into_iter()
                .enumerate()
                {
                    let at = layer(2 + n as i64);
                    let idx = if n < 2 { 0 } else { 3 };
                    if (v - at).abs() <= pad + rad {
                        let pts: Vec<_> = (0..=16)
                            .map(|k| {
                                let angle = k as f64 * PI / 16.;
                                point(cx - rad * angle.cos(), at - rad * angle.sin(), cz)
                            })
                            .collect();
                        let r: Vec<_> = (0..=16)
                            .map(|k| (d0 + (d1 - d0) * k as f64 / 16.) * UM)
                            .collect();
                        emit(idx, &pts[..9], &r[..9]);
                        emit(idx + 1, &pts[8..], &r[8..]);
                    }
                    for h in 0..2 {
                        let x = cx + if h == 0 { -rad } else { rad };
                        let r = if h == 0 { d0 } else { d1 } * UM;
                        for k in spans(v - at, pad) {
                            if k < 0 {
                                continue;
                            }
                            let t = at + k as f64 * 48.;
                            let pts = [0., 12., 24., 36., 48.].map(|q| point(x, t + q, cz));
                            emit(idx + h, &pts, &[r; 5]);
                        }
                    }
                }
                // Two smaller ducts converge on one papillary trunk. The lumen
                // stays open. Cell anchors and tube rings use the same centreline.
                let duct = |side: f64, t: f64| {
                    let q = ((t - junction) / 95.).clamp(0., 1.);
                    point(side * 34. * q * q * (3. - 2. * q), t, 46.)
                };
                for k in spans(v - junction, pad) {
                    for side in [-1., 0., 1.] {
                        if (k < 0) != (side == 0.) {
                            continue;
                        }
                        let radius = if k < 0 { 21. } else { 13.5 };
                        let t = junction + k as f64 * 48.;
                        let pts = [0., 12., 24., 36., 48.].map(|q| duct(side, t + q));
                        if owned(pts[2], tile, edge) && body.inside(pts[2]) {
                            push_tube(
                                &mut b[2],
                                &pts,
                                radius * UM,
                                lo,
                                [53., 0., 0., 0.],
                                phase / TAU,
                            );
                        }
                        for row in 0..4 {
                            let h = t + 6. + 12. * row as f64;
                            let p = duct(side, h);
                            if !owned(p, tile, edge) || !body.inside(p) {
                                continue;
                            }
                            let axis = norm(sub(duct(side, h + 1.), duct(side, h - 1.)));
                            let transverse = norm(cross(axis, self.x));
                            let across = cross(transverse, axis);
                            let count = if k < 0 { 14 } else { 10 };
                            for l in 0..count {
                                let theta = (l as f64 + 0.19 * (row % 2) as f64) * TAU
                                    / count as f64
                                    + phase;
                                let outward =
                                    add(mul(across, theta.cos()), mul(transverse, theta.sin()));
                                if k >= 0
                                    && side * dot(outward, self.x) < 0.
                                    && (h - junction) < 42.
                                {
                                    continue;
                                }
                                let tangent = cross(outward, axis);
                                let cell = add(p, mul(outward, (radius + 3.8) * UM));
                                let size = TAU * (radius + 3.8) / count as f64;
                                push_mesh(
                                    &mut b[5],
                                    mul(axis, 12.2 * UM),
                                    mul(tangent, size * UM),
                                    mul(outward, 9. * UM),
                                    cell,
                                    lo,
                                    [colour([200, 104, 103]), phase, 0., 72.],
                                    0.,
                                );
                                let nucleus = add(cell, mul(outward, 1.6 * UM));
                                push_mesh(
                                    &mut b[6],
                                    mul(axis, 5. * UM),
                                    mul(tangent, 5. * UM),
                                    mul(outward, 4.8 * UM),
                                    nucleus,
                                    lo,
                                    [colour([75, 42, 108]), phase, 0., 0.],
                                    0.,
                                );
                            }
                        }
                    }
                }
            }
        }
        b
    }
}
fn spans(v: f64, pad: f64) -> std::ops::RangeInclusive<i64> {
    ((v - pad) / 48.).floor() as i64..=((v + pad) / 48.).ceil() as i64
}

// Extra basal surfaces are drawn on each generator's existing centreline.
// Do not replace the reference recipes or modify kinds used by the RNA table.
pub fn display_recipe(s: &mut body_core::gen::spec::GenSpec) {
    body_core::gen::recipe::sections::prepare(s);
    body_core::gen::recipe::specialties::prepare(s);
    let anchor = match s.id.as_str() {
        "tissue.uterine_wall.l4" => "gland",
        "tissue.testis.l4" => "seminiferous",
        "tissue.lens.l4" => "lens_fibre",
        _ => return,
    };
    if let Some(motifs) = s.recipe.as_mut().and_then(|r| r["motifs"].as_array_mut()) {
        for motif in motifs.iter_mut() {
            if motif["name"] == anchor {
                motif["continuous"] = true.into();
                if anchor != "lens_fibre" {
                    motif["levels"] = serde_json::json!([3, 4]);
                    motif["seg_m"] = serde_json::json!(0.000064);
                }
            }
        }
    }
}

fn kind(b: &Batch) -> &str {
    b.kind
        .as_deref()
        .unwrap_or("")
        .rsplit('#')
        .next()
        .unwrap_or("")
}

/// A capsule conforming to the generator's parietal cell anchors, open at
/// the vascular and urinary poles. Each quad is owned by its centroid.
pub fn capsule(
    body: &dyn BodyQuery,
    spec: &body_core::gen::spec::GenSpec,
    sid: &str,
    tile: [i64; 3],
    batches: &mut Vec<Batch>,
) {
    use body_core::gen::{
        batch::Tier,
        kidney_tissue::{KPar, Tissue},
    };
    let Ok(k) = KPar::from_spec(spec) else { return };
    let tissue = Tissue::new(&k, body, 0, sid);
    let e = spec.tile_edge_m;
    let (lo, hi) = tile_box(tile, e);
    let mut shell = Batch::new(Prim::Sheet, None, Tier::Illustrative, "human", None);
    shell.kind = Some("capsule_basement_membrane".into());
    for n in tissue.corpuscles_near(lo, hi) {
        let point = |j: usize, l: usize| {
            let a = (l % 36) as f64 * TAU / 36.;
            let b = (-0.95f64).asin() + (0.85f64.asin() - (-0.95f64).asin()) * j as f64 / 20.;
            let around = add(mul(n.e1, a.cos()), mul(n.e2, a.sin()));
            add(
                n.c,
                mul(
                    add(mul(around, b.cos()), mul(n.a, b.sin())),
                    n.r_bc + 0.3 * UM,
                ),
            )
        };
        let mut ids = [u32::MAX; 21 * 36];
        let start = shell.points.len() / 4;
        for j in 0..20 {
            for l in 0..36 {
                let coords = [(j, l), (j, l + 1), (j + 1, l + 1), (j + 1, l)];
                let corners = coords.map(|(i, h)| point(i, h));
                if !owned(mul(corners.into_iter().fold([0.; 3], add), 0.25), tile, e) {
                    continue;
                }
                let verts = coords.map(|(i, h)| {
                    let key = i * 36 + h % 36;
                    if ids[key] == u32::MAX {
                        ids[key] = (shell.points.len() / 4) as u32;
                        let p = sub(point(i, h), lo);
                        shell
                            .points
                            .extend([p[0] as f32, p[1] as f32, p[2] as f32, 0.]);
                    }
                    ids[key]
                });
                let [a, b, c, d] = verts;
                shell.index.extend([a, b, c, c, d, a]);
            }
        }
        let count = shell.points.len() / 4 - start;
        if count > 0 {
            shell.count += 1;
            shell.rank.push(0.);
            shell.params.extend([
                colour([147, 103, 150]) as f32,
                0.,
                start as f32,
                count as f32,
            ]);
        }
    }
    if shell.count > 0 {
        batches.push(shell)
    }
}

/// Mark actual free ends only. The final half-ring tapers into the existing
/// ellipsoidal cap. Never put a round button at an internal tile join.
fn taper(b: &mut Batch) {
    let mut points = Vec::with_capacity(b.points.len() + 8 * b.count);
    let mut index = Vec::with_capacity(b.count);
    for (i, &first) in b.index.iter().enumerate() {
        let end = b
            .index
            .get(i + 1)
            .map_or(b.points.len() / 4, |v| *v as usize);
        let pts = &b.points[first as usize * 4..end * 4];
        index.push((points.len() / 4) as u32);
        let caps = b.tube_caps.get(i).copied().unwrap_or(0);
        if pts.len() < 8 || caps == 0 {
            points.extend_from_slice(pts);
            continue;
        }
        let k = pts.len() - 4;
        let inner = |a: usize, c: usize| {
            let mut p = [0.; 4];
            let length = (0..3)
                .map(|j| (pts[a + j] - pts[c + j]).powi(2))
                .sum::<f32>()
                .sqrt();
            let f = (pts[a + 3] / length.max(1e-12)).min(0.33);
            for j in 0..3 {
                p[j] = pts[a + j] + f * (pts[c + j] - pts[a + j]);
            }
            p[3] = pts[a + 3] * 0.9;
            p
        };
        points.extend_from_slice(&pts[..4]);
        if caps & 1 != 0 {
            points[index[i] as usize * 4 + 3] *= 0.56;
            points.extend(inner(0, 4))
        }
        points.extend_from_slice(&pts[4..k]);
        if caps & 2 != 0 {
            points.extend(inner(k, k - 4))
        }
        points.extend_from_slice(&pts[k..]);
        if caps & 2 != 0 {
            *points.last_mut().unwrap() *= 0.56;
        }
    }
    b.index = index;
    b.points = points;
}

pub fn surfaces(id: &str, batches: &mut [Batch]) {
    for b in batches {
        if matches!(id, "tissue.sclera.l4" | "tissue.lens.l4")
            && matches!(kind(b), "collagen_fibre_bundle" | "lens_fibre_cell")
        {
            taper(b);
        }
        if id == "tissue.lung.l4" && kind(b) == "capillary" {
            // The septal graph already meets at identical nm endpoints.
            // Close angular wedges at those junctions without moving any end.
            b.tube_caps = vec![3; b.count];
        }
        if !matches!(
            id,
            "tissue.testis.l4"
                | "tissue.uterine_wall.l4"
                | "tissue.uterus.l4"
                | "tissue.prostate_acini.l4"
                | "tissue.prostate.l4"
        ) {
            continue;
        }
        let mark = match kind(b) {
            "seminiferous_tubule" | "endometrial_gland" if b.prim == Prim::Tube => {
                for p in b.params.chunks_exact_mut(4) {
                    p[0] = -83.;
                }
                continue;
            }
            "spermatogonium" | "primary_spermatocyte" | "spermatid" | "leydig_cell" => 71.,
            "sertoli_cell"
            | "endometrial_glandular_cell"
            | "prostatic_secretory_cell"
            | "prostatic_basal_cell"
            | "endometrial_luminal_cell" => 72.,
            "smooth_muscle_cell" | "endometrial_stromal_cell" | "fibroblast" => 73.,
            _ => continue,
        };
        for p in b.params.chunks_exact_mut(4) {
            if p[3] == 0. {
                p[3] = mark;
            }
        }
    }
}

pub const FLORA: &str = "surface_commensals";
/// Cells are attached to the free faces of explicit epithelial profiles.
/// There is no random scatter through the volume. Colon's local wall
/// coordinate increases INTO lumen. The normal uses the opposite
/// convention on oral surfaces. Vaginal depth increases into its lumen. The renderer puts these behind all anatomical fragments.
pub fn flora(
    body: &dyn BodyQuery,
    id: &str,
    sid: &str,
    male: bool,
    tile: [i64; 3],
    edge: f64,
    batches: &mut Vec<Batch>,
) {
    let skin = id == "skin.l4.epidermis_cells" && sid == "skin";
    let colon = id == "tissue.colon.l4";
    let oral = id == "tissue.oral_mucosa.l4";
    let vaginal = !male && sid == "vagina" && id == "tissue.vaginal_wall.l4";
    if !(skin || colon || oral || vaginal) {
        return;
    }
    let origin = tile_box(tile, edge).0;
    let mut out = tube_batch(FLORA, None);
    out.species = "illustrative commensals".into();
    let sd = |p| body.field("signed_distance", p).map_or(f64::NAN, |q| q[0]);
    for b in batches.iter() {
        let host = match kind(b) {
            "corneocyte" if skin => true,
            "colonocyte" | "goblet_cell" if colon => true,
            "squamous_epithelial_cell" if oral || vaginal => true,
            _ => false,
        };
        if !host {
            continue;
        }
        for i in 0..b.count {
            // Mesh transforms carry the outer corneocyte frame. Packed
            // epithelia have a different layout: the two points following
            // their perimeter rings are the apical and basal centroids.
            let (p, z, x, lateral) = if b.prim == Prim::Mesh && skin {
                if b.params[i * 4 + 2] != 0. {
                    continue;
                }
                let t = &b.transforms[i * 12..][..12];
                let r = [t[0] as f64, t[4] as f64, t[8] as f64];
                (
                    add(origin, [t[3] as f64, t[7] as f64, t[11] as f64]),
                    [t[2] as f64, t[6] as f64, t[10] as f64],
                    r,
                    0.46 * dot(r, r).sqrt(),
                )
            } else if b.prim == Prim::Sheet && b.sheet_prisms && !skin {
                let first = b.params[4 * i + 2] as usize;
                let end = first + b.params[4 * i + 3] as usize;
                if end < first + 4 || end * 4 > b.points.len() {
                    continue;
                }
                let pt = |k: usize| std::array::from_fn(|j| b.points[k * 4 + j] as f64);
                let top = pt(end - 2);
                let base = pt(end - 1);
                let thickness = sub(top, base);
                if !colon && dot(thickness, thickness) > 8e-6_f64.powi(2) {
                    continue;
                }
                (
                    add(origin, mul(add(top, base), 0.5)),
                    thickness,
                    sub(pt(first), top),
                    0.,
                )
            } else {
                continue;
            };
            let Some(n) = unit(z) else { continue };
            let Some(x) = unit(sub(x, mul(n, dot(x, n)))) else {
                continue;
            };
            let y = cross(n, x);
            let seed = p.map(|v| (v / UM).round() as i64);
            let f = noise(seed[0], seed[1], seed[2]);
            if colon && f > 0.42 {
                continue;
            }
            let rim = add(p, mul(z, 0.5));
            // Outermost corneocyte tiers sit at the upper edge of the
            // epidermis. Seat the colony at a lateral corneocyte junction.
            let q = add(rim, mul(x, lateral));
            let target = if colon {
                -0.002008
            } else if vaginal {
                -0.001604
            } else {
                2.1 * UM
            };
            let residual = target - sd(q);
            if !(residual.abs() < if skin { 10. * UM } else { 15. * UM }) {
                continue;
            }
            let anchor = add(
                q,
                mul(
                    n,
                    if colon || vaginal {
                        -residual
                    } else {
                        residual
                    },
                ),
            );
            let k = if colon { 3 } else { 8 };
            for m in 0..k {
                let a = TAU * (m as f64 * 0.382 + f);
                let dir = add(mul(x, a.cos()), mul(y, a.sin()));
                let shift = if skin {
                    mul(y, (m as f64 - 3.5) * 1.85 * UM)
                } else {
                    mul(dir, (1. + m as f64 * 0.94) * UM)
                };
                let c = add(anchor, add(shift, mul(n, UM * 0.37 * (m % 3) as f64)));
                let depth = sd(c);
                if !(if colon {
                    (-0.002016..-0.002006).contains(&depth)
                } else if vaginal {
                    (-0.001610..-0.001601).contains(&depth)
                } else {
                    (0.85 * UM..6. * UM).contains(&depth)
                }) {
                    continue;
                }
                let rod = (m + seed[0]).rem_euclid(3) != 0;
                let stem = mul(dir, if rod { 0.54 * UM } else { 0.10 * UM });
                let radius = if rod { 0.35 * UM } else { 0.53 * UM };
                push_tube(
                    &mut out,
                    &[sub(c, stem), add(c, stem)],
                    radius,
                    origin,
                    [if rod { -81. } else { -82. }, 0., 0., 0.],
                    f,
                );
                out.mark_tube_ends(3);
            }
        }
    }
    if out.count > 0 {
        batches.push(out)
    }
}

#[cfg(test)]
mod checks {
    use super::*;
    use std::collections::HashMap;

    struct Slab(f64);
    impl BodyQuery for Slab {
        fn inside(&self, _: V3) -> bool { true }
        fn field(&self, _: &str, p: V3) -> Option<V3> {
            Some([self.0 + p[2],0.,0.])
        }
    }

    #[test]
    fn shared_bends_and_duct_bifurcations() {
        for theta in [0_f64, 0.67] {
            let (s,c)=theta.sin_cos();
            let p=Pyramid { origin:[0.;3],x:[c,s,0.], y:[-s,c,0.], z:[0.,0.,1.],depth:0.002 };
            let e=160.*UM;
            let mut ends=HashMap::new();
            for i in -2..2 { for j in -2..2 { for k in -2..2 {
                let t=[i,j,k];
                let origin=tile_box(t,e).0;
                for (n,b) in p.draw(&Slab(0.),t,e).iter().enumerate().take(5) {
                    let group=[0,0,1,2,2][n];
                    for (slot,&first) in b.index.iter().enumerate() {
                        let after=b.index.get(slot+1).map_or(b.points.len()/4,|v|*v as usize);
                        for ix in [first as usize,after-1] {
                            let xyz=std::array::from_fn::<_,3,_>(|j| ((origin[j]+b.points[4*ix+j] as f64)*1e9).round() as i64);
                            if xyz.iter().all(|x|x.abs()<220000) {
                                *ends.entry((group,xyz)).or_insert(0)+=1;
                            }
                        }
                    }
                }
            }}}
            for g in 0..3 {
                assert!(ends.keys().any(|(k,_)|*k==g));
            }
            assert!(ends.iter().any(|((k,_),&n)|*k==1 && n==3));
            // f32 tile origins can round to opposite sides of a nm boundary.
            for (&(k,xyz),&degree) in &ends {
                if degree==2 || (degree==3 && k==1) {continue;}
                assert_eq!(degree,1);
                let matches=ends.iter().filter(|((g,pos),_)| *g==k && xyz.iter().zip(pos).all(|(a,b)|(a-b).abs()<=1))
                    .map(|(_,n)|*n).sum::<usize>();
                assert!(matches==2 || (k==1 && matches==3),"{k} {xyz:?}: {matches}");
            }
        }
    }

    #[test]
    fn surface_host_and_size_gates() {
        for male in [true,false] {
            for (route,structure,signed,allow) in [
                ("tissue.vaginal_wall.l4","vagina",-0.0016,!male),
                ("tissue.vaginal_wall.l4","other",-0.0016,false),
                ("tissue.oral_mucosa.l4","buccal_mucosa",0.,true),
                ("tissue.oral_mucosa.l4","buccal_mucosa",-0.001,false),
                ("tissue.lung.l4","lung",0.,false),
                (MEDULLA,"renal_pyramid_a_l",0.,false),
            ] {
                let mut b=tube_batch("squamous_epithelial_cell",None);
                b.prim=Prim::Sheet;
                b.sheet_prisms=true;
                b.count=1;
                b.params=vec![0.,0.,0.,4.];
                b.points=vec![3e-6,0.,0.,0.,-3e-6,0.,0.,0.,0.,0.,0.,0.,0.,0.,if signed==0.{-4e-6}else{4e-6},0.];
                let mut batches=vec![b];
                flora(&Slab(signed),route,structure,male,[0;3],160.*UM,&mut batches);
                assert_eq!(batches.len()==2,allow,"{route} {male}");
                if allow {
                    let out=&batches[1];
                    assert_eq!(kind(out),FLORA);
                    assert!(out.count>0);
                    for line in out.points.chunks_exact(8) {
                        let size=(0..3).map(|i|(line[i]-line[i+4]).powi(2)).sum::<f32>().sqrt()+2.*line[3];
                        assert!((1e-6..=2e-6).contains(&size));
                    }
                }
            }
        }
    }
}
