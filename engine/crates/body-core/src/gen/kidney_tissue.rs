//! Port of `generators/kidney_tissue.py` (version 1): the shared construction behind the two kidney generators
//! (`kidney.l3.nephrons_and_vessels`, `kidney.l4.glomerulus_and_tubule_wall`), seeded with the L4 generator id so both
//! levels draw the SAME nephrons. Every step is scalar f64 in the reference's operation order (no fused multiply-add,
//! only + - * / sqrt floor and kcmath::sincos), so each value is the same f64 and the test vectors agree to the bit.
//!
//!  * lattice 1 (edge `nephron_cell_mm`): one candidate renal corpuscle per cell; it exists when the whole capsule is
//!    inside the kidney (signed_distance) and in the cortex (cortico_medullary_depth < cortex_max_depth). Its
//!    convoluted tubule is a self-avoiding walk (Warnsdorff's rule) over a sub_cells^3 grid of its own cell.
//!  * lattice 2 (edge `medulla_spacing_mm`): one straight medullary tubule segment per cell of medulla, along the
//!    gradient of cortico_medullary_depth.
use super::batch::{Batch, Prim, Tier};
use super::spec::GenSpec;
use super::BodyQuery;
use crate::genseed::{splitmix64, uniform, LatticeSeed};
use crate::kcmath;
use std::f64::consts::PI;

pub const L3_ID: &str = "kidney.l3.nephrons_and_vessels";
pub const L4_ID: &str = "kidney.l4.glomerulus_and_tubule_wall";
pub const KIDNEY_IDS: [&str; 2] = ["kidney_capsule_l", "kidney_capsule_r"];
pub const GOLDEN_ANGLE: f64 = 2.399963229728653;
pub const TWO_PI: f64 = 6.283185307179586;
pub const SPECIES: &str = "human";
pub const CT: &str = "data/routes/cells/cell_types.json#";
pub const CLASS_MED: f64 = 51.0;
const DIRS: [[i64; 3]; 6] = [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]];
const MED_KINDS: [&str; 5] = [
    "thin_descending_limb_cell",
    "thick_ascending_limb_cell",
    "collecting_duct_principal_cell",
    "descending_vasa_recta_endothelial_cell",
    "ascending_vasa_recta_endothelial_cell",
];

pub type V3 = [f64; 3];

// ---------------------------------------------------------------------------------------------------------------
// small scalar helpers (as the reference)
// ---------------------------------------------------------------------------------------------------------------
#[inline]
pub fn sub_seed(seed: u64, v: i64) -> u64 {
    splitmix64(seed ^ (v as u64))
}
#[inline]
pub fn u(seed: u64, n: i64) -> f64 {
    uniform(seed, n as u64)
}
#[inline]
pub fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
#[inline]
pub fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
#[inline]
pub fn mul(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
#[inline]
pub fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[inline]
pub fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
#[inline]
pub fn norm(a: V3) -> V3 {
    let s = dot(a, a).sqrt();
    [a[0] / s, a[1] / s, a[2] / s]
}

/// Random unit vector by rejection from the uniform stream (64 tries, then +z); with `avoid`, also rejects vectors whose
/// dot product with it exceeds `max_dot`.
pub fn unit_vec(seed: u64, n0: i64, avoid: Option<V3>, max_dot: f64) -> V3 {
    for t in 0..64i64 {
        let x = 2.0 * u(seed, n0 + 3 * t) - 1.0;
        let y = 2.0 * u(seed, n0 + 3 * t + 1) - 1.0;
        let z = 2.0 * u(seed, n0 + 3 * t + 2) - 1.0;
        let q = x * x + y * y + z * z;
        if 1e-4 < q && q <= 1.0 {
            let s = q.sqrt();
            let v = [x / s, y / s, z / s];
            match avoid {
                None => return v,
                Some(av) => {
                    if dot(v, av) <= max_dot {
                        return v;
                    }
                }
            }
        }
    }
    [0.0, 0.0, 1.0]
}

/// Two unit vectors orthogonal to unit z: x = norm(z x e) with e the axis of the smallest |z component|, y = z x x.
pub fn perp_frame(z: V3) -> (V3, V3) {
    let mut ax = 0;
    if z[1].abs() < z[ax].abs() {
        ax = 1;
    }
    if z[2].abs() < z[ax].abs() {
        ax = 2;
    }
    let e = [if ax == 0 { 1.0 } else { 0.0 }, if ax == 1 { 1.0 } else { 0.0 }, if ax == 2 { 1.0 } else { 0.0 }];
    let x = norm(cross(z, e));
    (x, cross(z, x))
}

pub fn chaikin(pts: &[V3]) -> Vec<V3> {
    if pts.len() < 3 {
        return pts.to_vec();
    }
    let mut out = Vec::with_capacity(2 * pts.len());
    out.push(pts[0]);
    for w in pts.windows(2) {
        let (a, b) = (w[0], w[1]);
        out.push([0.75 * a[0] + 0.25 * b[0], 0.75 * a[1] + 0.25 * b[1], 0.75 * a[2] + 0.25 * b[2]]);
        out.push([0.25 * a[0] + 0.75 * b[0], 0.25 * a[1] + 0.75 * b[1], 0.25 * a[2] + 0.75 * b[2]]);
    }
    out.push(pts[pts.len() - 1]);
    out
}

/// Uniform arc-length resample of a polyline keeping both endpoints exact.
pub fn resample(pts: &[V3], ds: f64) -> Vec<V3> {
    if pts.len() < 2 {
        return pts.to_vec();
    }
    let mut cum = Vec::with_capacity(pts.len());
    cum.push(0.0);
    for i in 0..pts.len() - 1 {
        let d = sub(pts[i + 1], pts[i]);
        cum.push(cum[i] + dot(d, d).sqrt());
    }
    let total = *cum.last().unwrap();
    if total < 1e-12 {
        return vec![pts[0], pts[pts.len() - 1]];
    }
    let nseg = ((total / ds + 0.5).floor() as usize).max(1);
    let step = total / nseg as f64;
    let mut out = Vec::with_capacity(nseg + 1);
    out.push(pts[0]);
    let mut j = 0usize;
    for k in 1..nseg {
        let target = k as f64 * step;
        while j + 1 < cum.len() - 1 && cum[j + 1] < target {
            j += 1;
        }
        let seg = cum[j + 1] - cum[j];
        let f = if seg > 1e-15 { (target - cum[j]) / seg } else { 0.0 };
        let (a, b) = (pts[j], pts[j + 1]);
        out.push([a[0] + (b[0] - a[0]) * f, a[1] + (b[1] - a[1]) * f, a[2] + (b[2] - a[2]) * f]);
    }
    out.push(pts[pts.len() - 1]);
    out
}

/// Fixed seeded 3D rotation (columns r0, r1, r2) of the nephron-cell lattice per kidney, tilted >= 31 deg from every axis.
fn kidney_rot(global_seed: i64, structure_id: &str) -> [V3; 3] {
    let rot_seed = LatticeSeed::new(global_seed, L4_ID, structure_id, 99).cell(0, 0, 0);
    let mut last = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for t in 0..64i64 {
        let r0 = unit_vec(rot_seed, 100 * t, None, 2.0);
        let v = unit_vec(rot_seed, 100 * t + 50, None, 2.0);
        let u1 = sub(v, mul(r0, dot(v, r0)));
        if dot(u1, u1) < 1e-4 {
            continue;
        }
        let r1 = norm(u1);
        let r2 = cross(r0, r1);
        last = [r0, r1, r2];
        let m = r0[0].abs().max(r0[1].abs()).max(r0[2].abs())
            .max(r1[0].abs()).max(r1[1].abs()).max(r1[2].abs())
            .max(r2[0].abs()).max(r2[1].abs()).max(r2[2].abs());
        if m <= 0.85 {
            return last;
        }
    }
    last
}

#[inline]
fn to_world(rot: &[V3; 3], v: V3) -> V3 {
    let (r0, r1, r2) = (rot[0], rot[1], rot[2]);
    [
        r0[0] * v[0] + r1[0] * v[1] + r2[0] * v[2],
        r0[1] * v[0] + r1[1] * v[1] + r2[1] * v[2],
        r0[2] * v[0] + r1[2] * v[1] + r2[2] * v[2],
    ]
}

#[inline]
fn to_lat(rot: &[V3; 3], x: V3) -> V3 {
    [dot(rot[0], x), dot(rot[1], x), dot(rot[2], x)]
}

#[inline]
pub fn owned(p: V3, tile: [i64; 3], edge: f64) -> bool {
    (0..3).all(|a| (p[a] / edge).floor() == tile[a] as f64)
}

/// Exact 15-axis SAT test between rotated cube (centre `wc`, orthonormal axes `rot`, half-edge `hg`)
/// and world-aligned box `[lo, hi]` padded by `pad`.
#[inline]
fn obb_overlaps_aabb(wc: V3, rot: &[V3; 3], hg: f64, lo: V3, hi: V3, pad: f64) -> bool {
    let bc = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.5 * (lo[2] + hi[2])];
    let be = [0.5 * (hi[0] - lo[0]) + pad, 0.5 * (hi[1] - lo[1]) + pad, 0.5 * (hi[2] - lo[2]) + pad];
    let t = [wc[0] - bc[0], wc[1] - bc[1], wc[2] - bc[2]];
    let (r0, r1, r2) = (rot[0], rot[1], rot[2]);
    // 3 world axes
    if t[0].abs() > be[0] + hg * (r0[0].abs() + r1[0].abs() + r2[0].abs()) { return false; }
    if t[1].abs() > be[1] + hg * (r0[1].abs() + r1[1].abs() + r2[1].abs()) { return false; }
    if t[2].abs() > be[2] + hg * (r0[2].abs() + r1[2].abs() + r2[2].abs()) { return false; }
    // 3 rotated cell axes
    for r in rot {
        if dot(t, *r).abs() > hg + be[0] * r[0].abs() + be[1] * r[1].abs() + be[2] * r[2].abs() {
            return false;
        }
    }
    // 9 edge cross products (e_i x r_j)
    for r in rot {
        // e0 x r = (0, -r[2], r[1])
        let ra = be[1] * r[2].abs() + be[2] * r[1].abs();
        let rb = hg * ((r0[2] * r[1] - r0[1] * r[2]).abs() + (r1[2] * r[1] - r1[1] * r[2]).abs() + (r2[2] * r[1] - r2[1] * r[2]).abs());
        if (t[2] * r[1] - t[1] * r[2]).abs() > ra + rb { return false; }
        // e1 x r = (r[2], 0, -r[0])
        let ra = be[0] * r[2].abs() + be[2] * r[0].abs();
        let rb = hg * ((r0[0] * r[2] - r0[2] * r[0]).abs() + (r1[0] * r[2] - r1[2] * r[0]).abs() + (r2[0] * r[2] - r2[2] * r[0]).abs());
        if (t[0] * r[2] - t[2] * r[0]).abs() > ra + rb { return false; }
        // e2 x r = (-r[1], r[0], 0)
        let ra = be[0] * r[1].abs() + be[1] * r[0].abs();
        let rb = hg * ((r0[1] * r[0] - r0[0] * r[1]).abs() + (r1[1] * r[0] - r1[0] * r[1]).abs() + (r2[1] * r[0] - r2[0] * r[1]).abs());
        if (t[1] * r[0] - t[0] * r[1]).abs() > ra + rb { return false; }
    }
    true
}

/// Neighbour table of an n^3 sub-cell grid (index (ia * n + ib) * n + ic), in the order of DIRS; `n*n*n` sentinel outside.
fn neighbours(n: usize) -> Vec<[u16; 6]> {
    let ni = n as i64;
    let sent = (n * n * n) as u16;
    (0..ni * ni * ni)
        .map(|m| {
            let (ia, ib, ic) = (m / (ni * ni), (m / ni) % ni, m % ni);
            let mut o = [sent; 6];
            for (di, dd) in DIRS.iter().enumerate() {
                let (ja, jb, jc) = (ia + dd[0], ib + dd[1], ic + dd[2]);
                if ja >= 0 && jb >= 0 && jc >= 0 && ja < ni && jb < ni && jc < ni {
                    o[di] = ((ja * ni + jb) * ni + jc) as u16;
                }
            }
            o
        })
        .collect()
}

/// Lattice indices (per axis, inclusive) of the cells of edge h that overlap [lo, hi].
fn cell_range(lo: V3, hi: V3, h: f64) -> [(i64, i64); 3] {
    let r = |a: usize| ((lo[a] / h).floor() as i64, (hi[a] / h).floor() as i64);
    [r(0), r(1), r(2)]
}

/// Region of a tile: lo = tile * edge, hi = (tile + 1) * edge.
pub fn tile_box(tile: [i64; 3], edge: f64) -> (V3, V3) {
    let lo = [tile[0] as f64 * edge, tile[1] as f64 * edge, tile[2] as f64 * edge];
    let hi = [(tile[0] + 1) as f64 * edge, (tile[1] + 1) as f64 * edge, (tile[2] + 1) as f64 * edge];
    (lo, hi)
}

/// Trilinear interpolation of 8 corner values (index ix * 4 + iy * 2 + iz) at fractions fx, fy, fz.
#[inline]
fn trilinear(v: &[f64; 8], fx: f64, fy: f64, fz: f64) -> f64 {
    let c00 = v[0] + (v[4] - v[0]) * fx;
    let c01 = v[1] + (v[5] - v[1]) * fx;
    let c10 = v[2] + (v[6] - v[2]) * fx;
    let c11 = v[3] + (v[7] - v[3]) * fx;
    let c0 = c00 + (c10 - c00) * fy;
    let c1 = c01 + (c11 - c01) * fy;
    c0 + (c1 - c0) * fz
}

/// Analytical gradient of trilinear(v, fx, fy, fz) with respect to (fx, fy, fz).
#[inline]
fn trilinear_grad(v: &[f64; 8], fx: f64, fy: f64, fz: f64) -> V3 {
    let (ox, oy, oz) = (1.0 - fx, 1.0 - fy, 1.0 - fz);
    let gx = ((v[4] - v[0]) * oy + (v[6] - v[2]) * fy) * oz + ((v[5] - v[1]) * oy + (v[7] - v[3]) * fy) * fz;
    let gy = ((v[2] - v[0]) * ox + (v[6] - v[4]) * fx) * oz + ((v[3] - v[1]) * ox + (v[7] - v[5]) * fx) * fz;
    let gz = ((v[1] - v[0]) * ox + (v[5] - v[4]) * fx) * oy + ((v[3] - v[2]) * ox + (v[7] - v[6]) * fx) * fy;
    [gx, gy, gz]
}

#[inline]
fn sample(body: &dyn BodyQuery, name: &str, p: V3) -> f64 {
    body.field(name, p).map(|v| v[0]).unwrap_or(f64::NAN)
}

// ---------------------------------------------------------------------------------------------------------------
// parameters (from the L4 generator.json)
// ---------------------------------------------------------------------------------------------------------------
#[derive(Clone, Debug)]
pub struct KPar {
    pub g: f64,
    pub nsub: usize,
    /// seeded walks per nephron; the longest is kept
    pub tries: i64,
    pub sub: f64,
    pub jit: f64,
    pub pjit: f64,
    pub r_lo: f64,
    pub r_hi: f64,
    pub bc_ratio: f64,
    pub margin: f64,
    pub cmax: f64,
    pub pt_r: f64,
    pub pt_wall: f64,
    pub dct_r: f64,
    pub dct_wall: f64,
    pub mv: f64,
    pub n_max: i64,
    pub n_dct: i64,
    pub pod_lo: i64,
    pub pod_hi: i64,
    pub par_lo: i64,
    pub par_hi: i64,
    pub n_loops: i64,
    pub cap_r: f64,
    pub loop_pts: usize,
    pub r_aff: f64,
    pub r_eff: f64,
    pub pt_ring: usize,
    pub dct_ring: usize,
    pub pitch: f64,
    pub h: f64,
    pub med_len: f64,
    pub med_bundle: f64,
    pub med_bthresh: f64,
    pub kind_cdf: [f64; 3],
    pub kind_r: [f64; 5],
    pub gstep: f64,
    /// neighbour of each sub-cell in the 6 DIRS (`nsub^3` sentinel outside the nephron cell), computed once
    pub nbr: Vec<[u16; 6]>,
}

impl KPar {
    pub fn from_spec(s: &GenSpec) -> Result<KPar, String> {
        let need = [
            "nephron_cell_mm", "sub_cells", "walk_tries", "corpuscle_jitter", "path_jitter", "tuft_radius_um_lo", "tuft_radius_um_hi",
            "capsule_radius_ratio", "capsule_margin_um", "cortex_max_depth", "pt_outer_diam_um", "pt_wall_um",
            "dct_outer_diam_um", "dct_wall_um", "microvillus_length_um", "pt_length_mm", "dct_length_mm",
            "capillary_loops_per_glomerulus", "capillary_radius_um", "loop_points", "afferent_diam_um", "efferent_diam_um",
            "pt_cells_per_ring", "dct_cells_per_ring", "ring_pitch_um", "medulla_spacing_mm", "medulla_seg_len_mm",
            "medulla_bundle_mm", "medulla_bundle_thresh", "thin_limb_outer_diam_um", "tal_outer_diam_um",
            "cd_outer_diam_um", "dvr_outer_diam_um", "avr_outer_diam_um", "gradient_step_mm",
        ];
        for k in need {
            if !s.par.contains_key(k) {
                return Err(format!("generator {}: parameter {k} missing in generator.json", s.id));
            }
        }
        for k in ["podocytes_iqr", "parietal_cells_iqr", "medulla_kind_cdf"] {
            if s.arr.get(k).map(|a| a.len()).unwrap_or(0) < 2 {
                return Err(format!("generator {}: array parameter {k} missing in generator.json", s.id));
            }
        }
        let cdf = s.a("medulla_kind_cdf");
        if cdf.len() != 3 {
            return Err(format!("generator {}: medulla_kind_cdf needs 3 values", s.id));
        }
        let g = s.p("nephron_cell_mm") * 1e-3;
        let nsub = s.p("sub_cells") as usize;
        let sub = g / nsub as f64;
        let (pod, parc) = (s.a("podocytes_iqr"), s.a("parietal_cells_iqr"));
        Ok(KPar {
            g,
            nsub,
            tries: s.p("walk_tries") as i64,
            sub,
            jit: s.p("corpuscle_jitter"),
            pjit: s.p("path_jitter"),
            r_lo: s.p("tuft_radius_um_lo") * 1e-6,
            r_hi: s.p("tuft_radius_um_hi") * 1e-6,
            bc_ratio: s.p("capsule_radius_ratio"),
            margin: s.p("capsule_margin_um") * 1e-6,
            cmax: s.p("cortex_max_depth"),
            pt_r: s.p("pt_outer_diam_um") * 0.5e-6,
            pt_wall: s.p("pt_wall_um") * 1e-6,
            dct_r: s.p("dct_outer_diam_um") * 0.5e-6,
            dct_wall: s.p("dct_wall_um") * 1e-6,
            mv: s.p("microvillus_length_um") * 1e-6,
            n_max: ((s.p("pt_length_mm") + s.p("dct_length_mm")) * 1e-3 / (0.87 * sub)).floor() as i64,
            n_dct: (s.p("dct_length_mm") * 1e-3 / (0.89 * sub) + 0.5).floor() as i64,
            pod_lo: pod[0] as i64,
            pod_hi: pod[1] as i64,
            par_lo: parc[0] as i64,
            par_hi: parc[1] as i64,
            n_loops: s.p("capillary_loops_per_glomerulus") as i64,
            cap_r: s.p("capillary_radius_um") * 1e-6,
            loop_pts: s.p("loop_points") as usize,
            r_aff: s.p("afferent_diam_um") * 0.5e-6,
            r_eff: s.p("efferent_diam_um") * 0.5e-6,
            pt_ring: s.p("pt_cells_per_ring") as usize,
            dct_ring: s.p("dct_cells_per_ring") as usize,
            pitch: s.p("ring_pitch_um") * 1e-6,
            h: s.p("medulla_spacing_mm") * 1e-3,
            med_len: s.p("medulla_seg_len_mm") * 1e-3,
            med_bundle: s.p("medulla_bundle_mm") * 1e-3,
            med_bthresh: s.p("medulla_bundle_thresh"),
            kind_cdf: [cdf[0], cdf[1], cdf[2]],
            kind_r: [
                s.p("thin_limb_outer_diam_um") * 0.5e-6,
                s.p("tal_outer_diam_um") * 0.5e-6,
                s.p("cd_outer_diam_um") * 0.5e-6,
                s.p("dvr_outer_diam_um") * 0.5e-6,
                s.p("avr_outer_diam_um") * 0.5e-6,
            ],
            gstep: s.p("gradient_step_mm") * 1e-3,
            nbr: neighbours(nsub),
        })
    }
}

// ---------------------------------------------------------------------------------------------------------------
// the tissue
// ---------------------------------------------------------------------------------------------------------------
#[derive(Clone, Debug)]
pub struct Nephron {
    pub key: [i64; 3],
    pub seed: u64,
    pub c: V3,
    pub r_t: f64,
    pub r_bc: f64,
    pub a: V3,
    pub e1: V3,
    pub e2: V3,
    pub n_pod: i64,
    pub n_par: i64,
    pub pt: Vec<V3>,
    pub dct: Vec<V3>,
}

/// One cell of a tubule wall: ring number q, position j in the ring, centre, axis t, tangential and radial unit vectors.
pub struct RingCell {
    pub q: i64,
    pub j: usize,
    pub p: V3,
    pub t: V3,
    pub tan: V3,
    pub rad: V3,
    pub w_out: f64,
}

pub struct MedSeg {
    pub seed: u64,
    pub kind: usize,
    pub p0: V3,
    pub p1: V3,
    pub r: f64,
}

pub struct Tissue<'a> {
    pub p: &'a KPar,
    body: &'a dyn BodyQuery,
    ls1: LatticeSeed,
    ls2: LatticeSeed,
    rot: [V3; 3],
}

impl<'a> Tissue<'a> {
    pub fn new(p: &'a KPar, body: &'a dyn BodyQuery, global_seed: i64, structure_id: &str) -> Tissue<'a> {
        Tissue {
            p,
            body,
            ls1: LatticeSeed::new(global_seed, L4_ID, structure_id, 1),
            ls2: LatticeSeed::new(global_seed, L4_ID, structure_id, 2),
            rot: kidney_rot(global_seed, structure_id),
        }
    }

    pub fn nephron(&self, i: i64, j: i64, k: i64) -> Option<Nephron> {
        self.nephron_inner(i, j, k, None, 0.0, true)
    }

    /// Build a nephron for L3 tile ownership: skips Chaikin/resample (and even the walk when `!draw_dct && !own_pt`)
    /// for polylines whose anchor `pts[0]` is not owned by `tile`, producing bit-identical L3 output.
    pub fn nephron_for_l3(&self, i: i64, j: i64, k: i64, tile: [i64; 3], edge: f64, draw_dct: bool) -> Option<Nephron> {
        self.nephron_inner(i, j, k, Some(tile), edge, draw_dct)
    }

    // Shared corpuscle geometry for the complete generator and guided search.
    fn corpuscle(&self, i: i64, j: i64, k: i64) -> Option<Nephron> {
        let p = self.p;
        let g = p.g;
        let rot = &self.rot;
        let seed = self.ls1.cell(i, j, k);
        let idx = [i, j, k];
        let mut c_lat = [0.0; 3];
        for a in 0..3 {
            c_lat[a] = (idx[a] as f64 + 0.5 + (u(seed, a as i64) - 0.5) * p.jit) * g;
        }
        let c = to_world(rot, c_lat);
        let r_t = p.r_lo + (p.r_hi - p.r_lo) * u(seed, 3);
        let r_bc = r_t * p.bc_ratio;
        if !(sample(self.body, "signed_distance", c) < -(r_bc + p.margin)) || !(sample(self.body, "cortico_medullary_depth", c) < p.cmax) {
            return None;
        }
        let ax = unit_vec(seed, 4, None, 2.0);
        let (e1, e2) = perp_frame(ax);
        let n_pod = (p.pod_lo + (u(seed, 200) * ((p.pod_hi - p.pod_lo + 1) as f64)).floor() as i64).min(p.pod_hi);
        let n_par = (p.par_lo + (u(seed, 201) * ((p.par_hi - p.par_lo + 1) as f64)).floor() as i64).min(p.par_hi);
        Some(Nephron { key: idx, seed, c, r_t, r_bc, a: ax, e1, e2, n_pod, n_par, pt: vec![], dct: vec![] })
    }

    fn nephron_inner(&self, i: i64, j: i64, k: i64, l3_tile: Option<[i64; 3]>, l3_edge: f64, draw_dct: bool) -> Option<Nephron> {
        let p = self.p;
        let g = p.g;
        let rot = &self.rot;
        let head = self.corpuscle(i,j,k)?;
        let Nephron { seed, c, r_t, r_bc, a: ax, e1, e2, n_pod, n_par, .. } = head;
        let s0 = sub(c, mul(ax, r_bc));
        let need_pt = l3_tile.map(|tl| owned(s0, tl, l3_edge)).unwrap_or(true);
        if !need_pt && !draw_dct {
            return Some(head);
        }

        // sub-cell grid of the rotated nephron cell (stack-allocated for n <= 7)
        let n = p.nsub;
        let n3 = n * n * n;
        let o = [i as f64 * g, j as f64 * g, k as f64 * g];
        let (mut vsd, mut vcm) = ([0.0f64; 8], [0.0f64; 8]);
        for ix in 0..2i64 {
            for iy in 0..2i64 {
                for iz in 0..2i64 {
                    let q = to_world(rot, [(i + ix) as f64 * g, (j + iy) as f64 * g, (k + iz) as f64 * g]);
                    let ci = (ix * 4 + iy * 2 + iz) as usize;
                    vsd[ci] = sample(self.body, "signed_distance", q);
                    vcm[ci] = sample(self.body, "cortico_medullary_depth", q);
                }
            }
        }
        let excl = r_bc + p.pt_r + 0.08 * p.sub;
        let excl2 = excl * excl;
        let up = sub(c, mul(ax, r_bc + 0.5 * p.sub));
        let nb = &p.nbr;

        // Stack-backed buffers for standard n = 7 (n3 = 343), Vec fallback if n > 7
        let mut cl_stack = [[0.0f64; 3]; 343];
        let mut cl_heap;
        let centres_lat: &mut [V3] = if n3 <= 343 {
            &mut cl_stack[..n3]
        } else {
            cl_heap = vec![[0.0; 3]; n3];
            &mut cl_heap
        };
        let mut free_stack = [false; 343];
        let mut free_heap;
        let free: &mut [bool] = if n3 <= 343 {
            &mut free_stack[..n3]
        } else {
            free_heap = vec![false; n3];
            &mut free_heap
        };
        let (mut start, mut best) = (-1i64, 0.0f64);
        let mut m = 0usize;
        for ia in 0..n {
            let fx = (ia as f64 + 0.5) / n as f64;
            let qx = o[0] + (ia as f64 + 0.5) * p.sub;
            for ib in 0..n {
                let fy = (ib as f64 + 0.5) / n as f64;
                let qy = o[1] + (ib as f64 + 0.5) * p.sub;
                for ic in 0..n {
                    let fz = (ic as f64 + 0.5) / n as f64;
                    let ql = [qx, qy, o[2] + (ic as f64 + 0.5) * p.sub];
                    centres_lat[m] = ql;
                    if trilinear(&vsd, fx, fy, fz) < -p.pt_r && trilinear(&vcm, fx, fy, fz) < p.cmax {
                        let qw = to_world(rot, ql);
                        let d = sub(qw, c);
                        if dot(d, d) >= excl2 {
                            free[m] = true;
                            let du = sub(qw, up);
                            let d2 = dot(du, du);
                            if start < 0 || d2 < best {
                                start = m as i64;
                                best = d2;
                            }
                        }
                    }
                    m += 1;
                }
            }
        }

        // Precompute initial Warnsdorff degree per sub-cell once per nephron:
        // valid unvisited free cells hold degree in 0..=6; blocked/visited/sentinel cells hold >= 194 (200 - up to 6).
        let mut bdeg_stack = [200u8; 344];
        let mut bdeg_heap;
        let base_deg: &mut [u8] = if n3 <= 343 {
            &mut bdeg_stack[..=n3]
        } else {
            bdeg_heap = vec![200u8; n3 + 1];
            &mut bdeg_heap
        };
        for idx_m in 0..n3 {
            if free[idx_m] {
                let mut d = 0u8;
                for &q in &nb[idx_m] {
                    let qu = q as usize;
                    if qu < n3 && free[qu] {
                        d += 1;
                    }
                }
                base_deg[idx_m] = d;
            }
        }

        let mut path_stack = [0usize; 343];
        let mut path_heap = Vec::new();
        let mut path_len = 0usize;
        let mut walk_stack = [0usize; 343];
        let mut walk_heap = if n3 > 343 { vec![0usize; n3] } else { Vec::new() };
        let mut deg_stack = [200u8; 344];
        let mut deg_heap = if n3 > 343 { vec![200u8; n3 + 1] } else { Vec::new() };

        // Branchless incremental-degree Warnsdorff walk (100% bit-identical; single L1-resident deg array, tie-only RNG)
        for t in 0..(if start >= 0 { p.tries } else { 0 }) {
            if path_len as i64 >= p.n_max {
                break;
            }
            let wseed = sub_seed(seed, 7 + 100 * t);
            let deg: &mut [u8] = if n3 <= 343 {
                deg_stack[..=n3].copy_from_slice(&base_deg[..=n3]);
                &mut deg_stack[..=n3]
            } else {
                deg_heap.copy_from_slice(base_deg);
                &mut deg_heap
            };
            let walk: &mut [usize] = if n3 <= 343 { &mut walk_stack[..n3] } else { &mut walk_heap };
            let mut cur = start as usize;
            deg[cur] = 200;
            for &q in &nb[cur] {
                deg[q as usize] = deg[q as usize].wrapping_sub(1);
            }
            deg[n3] = 200;
            walk[0] = cur;
            let mut wlen = 1usize;
            for step in 1..p.n_max {
                let mut min_deg = 7u8;
                let mut tie_mask = 0u8;
                let mut single_m = 0usize;
                let nbrs = nb[cur];
                for di in 0..6 {
                    let mu = nbrs[di] as usize;
                    let dm = deg[mu];
                    if dm < min_deg {
                        min_deg = dm;
                        tie_mask = 1u8 << di;
                        single_m = mu;
                    } else if dm == min_deg {
                        tie_mask |= 1u8 << di;
                    }
                }
                if tie_mask == 0 {
                    break;
                }
                let next_cur = if tie_mask & (tie_mask - 1) == 0 {
                    single_m
                } else {
                    let mut choice = 0usize;
                    let mut ckey = f64::INFINITY;
                    let base_d = min_deg as f64;
                    let mut mask = tie_mask;
                    while mask != 0 {
                        let di = mask.trailing_zeros() as usize;
                        mask &= mask - 1;
                        let key = base_d + 0.5 * u(wseed, step * 6 + di as i64);
                        if key < ckey {
                            ckey = key;
                            choice = nbrs[di] as usize;
                        }
                    }
                    choice
                };
                cur = next_cur;
                deg[cur] = 200;
                let cn = nb[cur];
                deg[cn[0] as usize] = deg[cn[0] as usize].wrapping_sub(1);
                deg[cn[1] as usize] = deg[cn[1] as usize].wrapping_sub(1);
                deg[cn[2] as usize] = deg[cn[2] as usize].wrapping_sub(1);
                deg[cn[3] as usize] = deg[cn[3] as usize].wrapping_sub(1);
                deg[cn[4] as usize] = deg[cn[4] as usize].wrapping_sub(1);
                deg[cn[5] as usize] = deg[cn[5] as usize].wrapping_sub(1);
                deg[n3] = 200;
                walk[wlen] = cur;
                wlen += 1;
            }
            if wlen > path_len {
                path_len = wlen;
                if n3 <= 343 {
                    path_stack[..wlen].copy_from_slice(&walk[..wlen]);
                } else {
                    path_heap.clear();
                    path_heap.extend_from_slice(&walk[..wlen]);
                }
            }
        }
        let path: &[usize] = if n3 <= 343 { &path_stack[..path_len] } else { &path_heap };
        let jseed = sub_seed(seed, 11);
        let npath = path.len();
        let nd = (p.n_dct.max(0) as usize).min(npath / 4);
        let npt = npath - nd;
        let ds = 0.5 * p.sub;

        let vert = |idx_w: usize| -> V3 {
            let mv = path[idx_w];
            let mut ql = centres_lat[mv];
            if idx_w > 0 && idx_w + 1 < npath {
                for a in 0..3 {
                    ql[a] = ql[a] + (u(jseed, 3 * mv as i64 + a as i64) - 0.5) * p.pjit * p.sub;
                }
            }
            to_world(rot, ql)
        };

        let need_dct = draw_dct && nd > 0 && npt >= 1 && match l3_tile {
            Some(tl) => owned(vert(npt - 1), tl, l3_edge),
            None => true,
        };

        let pt = if need_pt && npt >= 1 {
            let mut pt_raw = Vec::with_capacity(npt + 1);
            pt_raw.push(s0);
            for idx_w in 0..npt {
                pt_raw.push(vert(idx_w));
            }
            resample(&chaikin(&chaikin(&pt_raw)), ds)
        } else {
            vec![]
        };
        let dct = if need_dct {
            let mut dct_raw = Vec::with_capacity(npath - (npt - 1));
            for idx_w in (npt - 1)..npath {
                dct_raw.push(vert(idx_w));
            }
            resample(&chaikin(&chaikin(&dct_raw)), ds)
        } else {
            vec![]
        };

        Some(Nephron { key: [i, j, k], seed, c, r_t, r_bc, a: ax, e1, e2, n_pod, n_par, pt, dct })
    }

    pub fn nephrons_near(&self, lo: V3, hi: V3) -> Vec<Nephron> {
        self.nephrons_near_ex(lo, hi, self.p.pt_r, |i,j,k| self.nephron(i,j,k))
    }

    /// Locate the same seeded unit as L3 and L4. The query never walks from one
    /// tube to the nearest neighbouring tube. Python reference in tools/nephron_landmarks.py.
    pub fn landmarks(&self, point: V3) -> Option<serde_json::Value> {
        if !point.iter().all(|x| x.is_finite() && x.abs() < 10.) { return None; }
        let pad = [0.00035; 3];
        let d2 = |n: &Nephron| { let v = sub(n.c, point); dot(v, v) };
        let nearby = self.corpuscles_near(sub(point, pad), add(point, pad));
        let pick = nearby.iter().filter(|n| d2(n) <= 0.00035 * 0.00035)
            .min_by(|a,b| d2(a).total_cmp(&d2(b)).then(a.key.cmp(&b.key)))?;
        let [i,j,k] = pick.key;
        let n = self.nephron(i,j,k)?;
        let landmark = |points: &[V3], count: usize, r: f64, wall: f64| {
            let cells = self.rings(points, count, r, wall);
            let length = cells.len() / count;
            if length == 0 {return None;}
            let ring = |index: usize| &cells[index * count];
            let mid = (length/4..length-length/4).min_by_key(|&i| {
                let dir = ring(i).t;
                let cos = (i.saturating_sub(2)..(i+3).min(length))
                    .map(|j| dot(dir, ring(j).t)).fold(f64::INFINITY, f64::min);
                (-(((1.+cos)*1e6) as i64), (2*i+1).abs_diff(length), i)
            })?;
            let rc = ring(mid);
            let p = sub(rc.p, mul(rc.rad, r-0.5*wall));
            Some(serde_json::json!({"point":p,"axis":rc.t,"ring":rc.q,"rings":length,
                "cells_per_ring":count,"outer_um":2.*r*1e6,"wall_um":wall*1e6}))
        };
        Some(serde_json::json!({"key":n.key,"centre":n.c,"capsule_radius_um":n.r_bc*1e6,
            "pt":landmark(&n.pt,self.p.pt_ring,self.p.pt_r,self.p.pt_wall),
            "dct":landmark(&n.dct,self.p.dct_ring,self.p.dct_r,self.p.dct_wall)}))
    }

    pub fn corpuscles_near(&self, lo: V3, hi: V3) -> Vec<Nephron> {
        self.nephrons_near_ex(lo, hi, self.p.pt_r, |i,j,k| self.corpuscle(i,j,k))
    }

    /// L3-specific variant: `pad = 0.0` (all L3 anchors lie strictly inside their nephron cell) and lazy Chaikin/resample.
    pub fn nephrons_near_l3(&self, lo: V3, hi: V3, tile: [i64; 3], edge: f64, draw_dct: bool) -> Vec<Nephron> {
        self.nephrons_near_ex(lo, hi, 0.0, |i,j,k| self.nephron_for_l3(i,j,k,tile,edge,draw_dct))
    }

    fn nephrons_near_ex(&self, lo: V3, hi: V3, pad: f64, make: impl Fn(i64,i64,i64) -> Option<Nephron>) -> Vec<Nephron> {
        let rot = &self.rot;
        let mut u_lo = [1e30f64; 3];
        let mut u_hi = [-1e30f64; 3];
        for ix in 0..2 {
            for iy in 0..2 {
                for iz in 0..2 {
                    let q = to_lat(rot, [if ix != 0 { hi[0] } else { lo[0] }, if iy != 0 { hi[1] } else { lo[1] }, if iz != 0 { hi[2] } else { lo[2] }]);
                    for a in 0..3 {
                        if q[a] < u_lo[a] {
                            u_lo[a] = q[a];
                        }
                        if q[a] > u_hi[a] {
                            u_hi[a] = q[a];
                        }
                    }
                }
            }
        }
        let g = self.p.g;
        let hg = 0.5 * g;
        let rg = cell_range([u_lo[0] - pad, u_lo[1] - pad, u_lo[2] - pad], [u_hi[0] + pad, u_hi[1] + pad, u_hi[2] + pad], g);
        let mut out = vec![];
        for i in rg[0].0..=rg[0].1 {
            for j in rg[1].0..=rg[1].1 {
                for k in rg[2].0..=rg[2].1 {
                    let wc = to_world(rot, [(i as f64 + 0.5) * g, (j as f64 + 0.5) * g, (k as f64 + 0.5) * g]);
                    if !obb_overlaps_aabb(wc, rot, hg, lo, hi, pad) {
                        continue;
                    }
                    if let Some(n) = make(i,j,k) {
                        out.push(n);
                    }
                }
            }
        }
        out
    }

    /// Afferent (in, 18 um) and efferent (out, 13 um, narrower) arteriole stems leaving the corpuscle through the
    /// vascular pole: shared by L3 and L4. Stems taper smoothly at their inner tip.
    pub fn arterioles(&self, nph: &Nephron) -> [(u64, Vec<V3>, Vec<f64>); 2] {
        let p = self.p;
        let (c, a, e1, r_t, r_bc) = (nph.c, nph.a, nph.e1, nph.r_t, nph.r_bc);
        let z0 = 0.34 * r_t;
        let z1 = r_bc + 0.55 * p.sub;
        let n_stem = 8usize;
        let mut pts_aff = Vec::with_capacity(n_stem);
        let mut rad_aff = Vec::with_capacity(n_stem);
        let mut pts_eff = Vec::with_capacity(n_stem);
        let mut rad_eff = Vec::with_capacity(n_stem);
        for j in 0..n_stem {
            let s = j as f64 / (n_stem - 1) as f64;
            let z = z0 + (z1 - z0) * s;
            let flare = ((z - r_t) / (z1 - r_t)).max(0.0);
            let t_in = ((z - z0) / (0.22 * r_t)).clamp(0.0, 1.0);
            let taper = 0.60 + 0.40 * (t_in * t_in * (3.0 - 2.0 * t_in));
            let lat_aff = 1.15 * p.r_aff + 0.35 * r_t * flare * flare;
            let lat_eff = -1.35 * p.r_eff - 0.42 * r_t * flare * flare;
            pts_aff.push(add(c, add(mul(a, z), mul(e1, lat_aff))));
            rad_aff.push(p.r_aff * taper);
            pts_eff.push(add(c, add(mul(a, z), mul(e1, lat_eff))));
            rad_eff.push(p.r_eff * taper);
        }
        [(sub_seed(nph.seed, 900), pts_aff, rad_aff), (sub_seed(nph.seed, 901), pts_eff, rad_eff)]
    }

    /// The capillary loops of one tuft: 35 evenly distributed (Fibonacci-spaced) C1 cubic-Bezier meandering loops
    /// branching smoothly out of the afferent stem and back into the efferent stem with tapered junctions, joined at
    /// the far end by an 8-segment semicircular U-turn of radius hw.
    pub fn loops(&self, nph: &Nephron) -> Vec<(u64, Vec<V3>, Vec<f64>)> {
        let p = self.p;
        let (c, a, e1, e2, r_t) = (nph.c, nph.a, nph.e1, nph.e2, nph.r_t);
        let hw = 1.6 * p.cap_r;
        let rho_max = r_t - hw - p.cap_r;
        let l = p.loop_pts;
        let n_arc = 8usize;
        let az0 = TWO_PI * u(nph.seed, 902);
        let mut out = Vec::with_capacity(p.n_loops.max(0) as usize);
        for kk in 0..p.n_loops {
            let ls = sub_seed(nph.seed, 1000 + kk);
            let z_tip = (-0.88 + 1.24 * ((kk as f64 + 0.5) / p.n_loops as f64) + (u(ls, 0) - 0.5) * 0.10).clamp(-0.94, 0.42);
            let rr_tip = (1.0 - z_tip * z_tip).max(0.0).sqrt();
            let az = az0 + kk as f64 * GOLDEN_ANGLE + (u(ls, 1) - 0.5) * 0.35;
            let (sn_az, cs_az) = kcmath::sincos(az);
            let rad_perp = add(mul(e1, cs_az), mul(e2, sn_az));
            let d = add(mul(a, z_tip), mul(rad_perp, rr_tip));
            let rho_c = rho_max * (0.58 + 0.38 * u(ls, 200));
            let tip_c = add(c, mul(d, rho_c));
            let mut w = cross(d, a);
            if dot(w, w) < 1e-12 {
                w = cross(d, e1);
            }
            let mut w = norm(w);
            if dot(w, e1) < 0.0 {
                w = mul(w, -1.0);
            }
            let m = add(a, d);
            let mc = if dot(m, m) > 0.04 { add(c, mul(norm(m), rho_c)) } else { add(c, mul(w, rho_c)) };
            let f_aff = (kk as f64 + 0.5) / p.n_loops as f64;
            let f_eff = (((kk * 7) % p.n_loops) as f64 + 0.5) / p.n_loops as f64;
            let z_aff = r_t * (0.38 + 0.40 * f_aff);
            let z_eff = r_t * (0.38 + 0.40 * f_eff);
            let p_aff = add(c, add(mul(a, z_aff), add(mul(e1, 1.15 * p.r_aff), mul(rad_perp, 0.25 * p.r_aff))));
            let p_eff = add(c, add(mul(a, z_eff), add(mul(e1, -1.35 * p.r_eff), mul(rad_perp, 0.20 * p.r_eff))));
            let tm = sub(tip_c, mc);
            let t_end = if dot(tm, tm) > 1e-24 { norm(tm) } else { norm(sub(tip_c, p_aff)) };
            let q_out_end = add(tip_c, mul(w, hw));
            let q_ret_end = sub(tip_c, mul(w, hw));
            let do_v = sub(q_out_end, p_aff);
            let d_out = dot(do_v, do_v).sqrt();
            let c1_out = add(p_aff, mul(a, -0.36 * d_out));
            let c2_out = sub(q_out_end, mul(t_end, 0.36 * d_out));
            let dr_v = sub(q_ret_end, p_eff);
            let d_ret = dot(dr_v, dr_v).sqrt();
            let c1_ret = add(p_eff, mul(a, -0.36 * d_ret));
            let c2_ret = sub(q_ret_end, mul(t_end, 0.36 * d_ret));
            let periods = 1.0 + u(ls, 201);
            let phi = TWO_PI * u(ls, 202);
            let amp = 0.25 * hw;
            let mut leg_out: Vec<V3> = Vec::with_capacity(l);
            let mut leg_ret: Vec<V3> = Vec::with_capacity(l);
            let mut rad_out: Vec<f64> = Vec::with_capacity(l);
            let mut rad_ret: Vec<f64> = Vec::with_capacity(l);
            for t in 0..l {
                let s = t as f64 / (l - 1) as f64;
                let u1 = 1.0 - s;
                let b0 = u1 * u1 * u1;
                let b1 = 3.0 * u1 * u1 * s;
                let b2 = 3.0 * u1 * s * s;
                let b3 = s * s * s;
                let db0 = 3.0 * u1 * u1;
                let db1 = 6.0 * u1 * s;
                let db2 = 3.0 * s * s;
                let (sn_pi, _) = kcmath::sincos(PI * s);
                let env = sn_pi * sn_pi;
                let (sw, _) = kcmath::sincos(TWO_PI * periods * s + phi);
                let off_s = amp * env * sw;
                let rt_f = (s / 0.28).clamp(0.0, 1.0);
                let r_s = p.cap_r * (0.55 + 0.45 * (rt_f * rt_f * (3.0 - 2.0 * rt_f)));
                // outgoing leg
                let qo = [
                    b0 * p_aff[0] + b1 * c1_out[0] + b2 * c2_out[0] + b3 * q_out_end[0],
                    b0 * p_aff[1] + b1 * c1_out[1] + b2 * c2_out[1] + b3 * q_out_end[1],
                    b0 * p_aff[2] + b1 * c1_out[2] + b2 * c2_out[2] + b3 * q_out_end[2],
                ];
                let dqo = [
                    db0 * (c1_out[0] - p_aff[0]) + db1 * (c2_out[0] - c1_out[0]) + db2 * (q_out_end[0] - c2_out[0]),
                    db0 * (c1_out[1] - p_aff[1]) + db1 * (c2_out[1] - c1_out[1]) + db2 * (q_out_end[1] - c2_out[1]),
                    db0 * (c1_out[2] - p_aff[2]) + db1 * (c2_out[2] - c1_out[2]) + db2 * (q_out_end[2] - c2_out[2]),
                ];
                let to_v = if dot(dqo, dqo) > 1e-24 { norm(dqo) } else { t_end };
                let cro = cross(w, to_v);
                let vo = if dot(cro, cro) > 1e-24 { norm(cro) } else { e2 };
                leg_out.push(add(qo, mul(vo, off_s)));
                rad_out.push(r_s);
                // returning leg
                let qr = [
                    b0 * p_eff[0] + b1 * c1_ret[0] + b2 * c2_ret[0] + b3 * q_ret_end[0],
                    b0 * p_eff[1] + b1 * c1_ret[1] + b2 * c2_ret[1] + b3 * q_ret_end[1],
                    b0 * p_eff[2] + b1 * c1_ret[2] + b2 * c2_ret[2] + b3 * q_ret_end[2],
                ];
                let dqr = [
                    db0 * (c1_ret[0] - p_eff[0]) + db1 * (c2_ret[0] - c1_ret[0]) + db2 * (q_ret_end[0] - c2_ret[0]),
                    db0 * (c1_ret[1] - p_eff[1]) + db1 * (c2_ret[1] - c1_ret[1]) + db2 * (q_ret_end[1] - c2_ret[1]),
                    db0 * (c1_ret[2] - p_eff[2]) + db1 * (c2_ret[2] - c1_ret[2]) + db2 * (q_ret_end[2] - c2_ret[2]),
                ];
                let tr_v = if dot(dqr, dqr) > 1e-24 { norm(dqr) } else { t_end };
                let crr = cross(w, tr_v);
                let vr = if dot(crr, crr) > 1e-24 { norm(crr) } else { e2 };
                leg_ret.push(add(qr, mul(vr, off_s)));
                rad_ret.push(r_s);
            }
            let mut pts = Vec::with_capacity(2 * l + n_arc - 1);
            let mut rads = Vec::with_capacity(2 * l + n_arc - 1);
            pts.extend_from_slice(&leg_out);
            rads.extend_from_slice(&rad_out);
            for mi in 1..n_arc {
                let th = PI * mi as f64 / n_arc as f64;
                let (sn, cs) = kcmath::sincos(th);
                pts.push(add(tip_c, add(mul(w, hw * cs), mul(t_end, hw * sn))));
                rads.push(p.cap_r);
            }
            for &q in leg_ret.iter().rev() {
                pts.push(q);
            }
            for &r in rad_ret.iter().rev() {
                rads.push(r);
            }
            out.push((ls, pts, rads));
        }
        out
    }

    /// Fibonacci points on a sphere about the corpuscle, polar axis = vascular pole: (m, dir, pos) with skip_lo <= z <= skip_hi.
    pub fn sphere_cells(&self, nph: &Nephron, count: i64, radius: f64, skip_hi: f64, skip_lo: f64, phase: f64) -> Vec<(i64, V3, V3)> {
        let (c, a, e1, e2) = (nph.c, nph.a, nph.e1, nph.e2);
        let mut out = vec![];
        for m in 0..count {
            let z = 1.0 - 2.0 * (m as f64 + 0.5) / count as f64;
            if z > skip_hi || z < skip_lo {
                continue;
            }
            let rr = (1.0 - z * z).max(0.0).sqrt();
            let (s, co) = kcmath::sincos(m as f64 * GOLDEN_ANGLE + phase);
            let d = [
                a[0] * z + e1[0] * (rr * co) + e2[0] * (rr * s),
                a[1] * z + e1[1] * (rr * co) + e2[1] * (rr * s),
                a[2] * z + e1[2] * (rr * co) + e2[2] * (rr * s),
            ];
            out.push((m, d, add(c, mul(d, radius))));
        }
        out
    }

    /// Cells of a tubule wall along a polyline: rings every `pitch` of arc length, n_ring cells each.
    pub fn rings(&self, pts: &[V3], n_ring: usize, r_out: f64, wall: f64) -> Vec<RingCell> {
        self.rings_in_block(pts, n_ring, r_out, wall, [f64::NEG_INFINITY; 3], [f64::INFINITY; 3])
    }

    /// Keep arc length and phase even when a whole ring misses the requested
    /// block. Individual cells near the edge still use exact tile ownership.
    pub fn rings_in_block(&self, pts: &[V3], n_ring: usize, r_out: f64, wall: f64, lo: V3, hi: V3) -> Vec<RingCell> {
        let mut out = vec![];
        let r_mid = r_out - 0.5 * wall;
        let pad = r_mid.abs() + 1e-12;
        let w_out = TWO_PI * r_out / n_ring as f64;
        let mut s_next = 0.5 * self.p.pitch;
        let mut s0 = 0.0;
        let mut q: i64 = 0;
        for i in 0..pts.len().saturating_sub(1) {
            let (a, b) = (pts[i], pts[i + 1]);
            let d = sub(b, a);
            let ln = dot(d, d).sqrt();
            if ln < 1e-12 {
                continue;
            }
            let t = [d[0] / ln, d[1] / ln, d[2] / ln];
            let (nv, bv) = perp_frame(t);
            while s_next < s0 + ln {
                let f = (s_next - s0) / ln;
                let pp = add(a, mul(d, f));
                if (0..3).any(|k| pp[k] < lo[k] - pad || pp[k] > hi[k] + pad) {
                    q += 1;
                    s_next += self.p.pitch;
                    continue;
                }
                for j in 0..n_ring {
                    let th = TWO_PI * (j as f64 + 0.5 * (q & 1) as f64) / n_ring as f64;
                    let (s, co) = kcmath::sincos(th);
                    let rad = add(mul(nv, co), mul(bv, s));
                    let tan = sub(mul(bv, co), mul(nv, s));
                    out.push(RingCell { q, j, p: add(pp, mul(rad, r_mid)), t, tan, rad, w_out });
                }
                q += 1;
                s_next += self.p.pitch;
            }
            s0 += ln;
        }
        out
    }

    /// Packed centered medullary tubules and vasa recta bundles along grad(cortico_medullary_depth).
    /// Uses a global 0.5 mm macro-grid for trilinear (sd, cm, grad(cm)) so L3 (unclipped) and L4 (clipped to tile)
    /// draw bit-identical medullary rays and vascular bundles while skipping cortex tiles in microseconds.
    pub fn medulla(&self, lo: V3, hi: V3, tile: Option<[i64; 3]>, edge: f64, clip_to_tile: bool) -> Vec<MedSeg> {
        let p = self.p;
        let h = p.h;
        let med_len = p.med_len;
        let half_l = 0.5 * med_len;
        let mstep = 0.0005;
        let sd_lim = -0.5 * h;
        let cm_back_lim = p.cmax - 0.15;

        // Fast early-out on the macro-vertices enclosing [lo, hi] (or [lo - half_l, hi + half_l] for L3)
        let e_pad = if clip_to_tile { 0.0 } else { half_l };
        let e0 = [
            ((lo[0] - e_pad) / mstep).floor() as i64,
            ((lo[1] - e_pad) / mstep).floor() as i64,
            ((lo[2] - e_pad) / mstep).floor() as i64,
        ];
        let e1 = [
            ((hi[0] + e_pad) / mstep).floor() as i64 + 1,
            ((hi[1] + e_pad) / mstep).floor() as i64 + 1,
            ((hi[2] + e_pad) / mstep).floor() as i64 + 1,
        ];
        let cm_min = if clip_to_tile { p.cmax - 0.15 } else { p.cmax };
        let sd_max = if clip_to_tile { 0.002 } else { 0.0 };
        let mut any_med = false;
        'early: for ix in e0[0]..=e1[0] {
            for iy in e0[1]..=e1[1] {
                for iz in e0[2]..=e1[2] {
                    let pt = [ix as f64 * mstep, iy as f64 * mstep, iz as f64 * mstep];
                    let sd = sample(self.body, "signed_distance", pt);
                    let cm = sample(self.body, "cortico_medullary_depth", pt);
                    if cm >= cm_min && sd < sd_max {
                        any_med = true;
                        break 'early;
                    }
                }
            }
        }
        if !any_med {
            return vec![];
        }

        // Full macro-grid covering all marched endpoints
        let s_step = half_l / 4.0;
        let m_pad = if clip_to_tile { half_l + s_step + h } else { med_len + h };
        let mx0 = [
            ((lo[0] - m_pad) / mstep).floor() as i64,
            ((lo[1] - m_pad) / mstep).floor() as i64,
            ((lo[2] - m_pad) / mstep).floor() as i64,
        ];
        let mx1 = [
            ((hi[0] + m_pad) / mstep).floor() as i64 + 1,
            ((hi[1] + m_pad) / mstep).floor() as i64 + 1,
            ((hi[2] + m_pad) / mstep).floor() as i64 + 1,
        ];
        let (nx, ny, nz) = ((mx1[0] - mx0[0] + 1) as usize, (mx1[1] - mx0[1] + 1) as usize, (mx1[2] - mx0[2] + 1) as usize);
        let nyz = ny * nz;
        let mut msd = Vec::with_capacity(nx * nyz);
        let mut mcm = Vec::with_capacity(nx * nyz);
        for ix in mx0[0]..=mx1[0] {
            for iy in mx0[1]..=mx1[1] {
                for iz in mx0[2]..=mx1[2] {
                    let pt = [ix as f64 * mstep, iy as f64 * mstep, iz as f64 * mstep];
                    msd.push(sample(self.body, "signed_distance", pt));
                    mcm.push(sample(self.body, "cortico_medullary_depth", pt));
                }
            }
        }

        let macro_corners = |arr: &[f64], ix: i64, iy: i64, iz: i64| -> [f64; 8] {
            let b0 = (ix - mx0[0]) as usize * nyz + (iy - mx0[1]) as usize * nz + (iz - mx0[2]) as usize;
            let b1 = b0 + nyz;
            [arr[b0], arr[b0 + 1], arr[b0 + nz], arr[b0 + nz + 1], arr[b1], arr[b1 + 1], arr[b1 + nz], arr[b1 + nz + 1]]
        };
        let macro_sd_cm = |pt: V3| -> (f64, f64) {
            let ix = (pt[0] / mstep).floor() as i64;
            let iy = (pt[1] / mstep).floor() as i64;
            let iz = (pt[2] / mstep).floor() as i64;
            if ix < mx0[0] || ix >= mx1[0] || iy < mx0[1] || iy >= mx1[1] || iz < mx0[2] || iz >= mx1[2] {
                return (f64::NAN, f64::NAN);
            }
            let fx = pt[0] / mstep - ix as f64;
            let fy = pt[1] / mstep - iy as f64;
            let fz = pt[2] / mstep - iz as f64;
            (
                trilinear(&macro_corners(&msd, ix, iy, iz), fx, fy, fz),
                trilinear(&macro_corners(&mcm, ix, iy, iz), fx, fy, fz),
            )
        };

        let all_sd_inside = msd.iter().all(|&v| v < sd_lim);
        let all_cm_back_ok = mcm.iter().all(|&v| v >= cm_back_lim);
        let mcx = nx - 1;
        let mcy = ny - 1;
        let mcz = nz - 1;
        let mcyz = mcy * mcz;
        let mut macro_active = vec![false; mcx * mcyz];
        for ia in 0..mcx {
            for ib in 0..mcy {
                for ic in 0..mcz {
                    let b0 = ia * nyz + ib * nz + ic;
                    let b1 = b0 + nyz;
                    let idxs = [b0, b0 + 1, b0 + nz, b0 + nz + 1, b1, b1 + 1, b1 + nz, b1 + nz + 1];
                    let any_sd = idxs.iter().any(|&q| msd[q] < sd_lim);
                    let any_cm = idxs.iter().any(|&q| mcm[q] >= p.cmax);
                    macro_active[ia * mcyz + ib * mcz + ic] = any_sd && any_cm;
                }
            }
        }

        let rg = cell_range([lo[0] - half_l, lo[1] - half_l, lo[2] - half_l], [hi[0] + half_l, hi[1] + half_l, hi[2] + half_l], h);
        let tile_c = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.5 * (lo[2] + hi[2])];
        let max_r = half_l + 0.8660254037844386 * (edge + h);
        let max_r2 = max_r * max_r;

        let inv_b = TWO_PI / p.med_bundle;
        let min_clip = 2e-5 * edge;
        let mut out = vec![];
        for i in rg[0].0..=rg[0].1 {
            let hi_seed = self.ls2.cell_i(i);
            let dx = (i as f64 + 0.5) * h - tile_c[0];
            let ix_a = (((i as f64 + 0.09) * h) / mstep).floor() as i64;
            let ix_b = (((i as f64 + 0.91) * h) / mstep).floor() as i64;
            let same_ix = ix_a == ix_b && ix_a >= mx0[0] && ix_a < mx1[0];
            for j in rg[1].0..=rg[1].1 {
                let hij_seed = LatticeSeed::cell_ij(hi_seed, j);
                let dy = (j as f64 + 0.5) * h - tile_c[1];
                let dxy2 = dx * dx + dy * dy;
                if clip_to_tile && dxy2 > max_r2 {
                    continue;
                }
                let iy_a = (((j as f64 + 0.09) * h) / mstep).floor() as i64;
                let iy_b = (((j as f64 + 0.91) * h) / mstep).floor() as i64;
                let same_ixy = same_ix && iy_a == iy_b && iy_a >= mx0[1] && iy_a < mx1[1];
                let row_ma = if same_ixy { (ix_a - mx0[0]) as usize * mcyz + (iy_a - mx0[1]) as usize * mcz } else { 0 };
                for k in rg[2].0..=rg[2].1 {
                    if clip_to_tile {
                        let dz = (k as f64 + 0.5) * h - tile_c[2];
                        if dxy2 + dz * dz > max_r2 {
                            continue;
                        }
                    }
                    if same_ixy {
                        let iz_a = (((k as f64 + 0.09) * h) / mstep).floor() as i64;
                        let iz_b = (((k as f64 + 0.91) * h) / mstep).floor() as i64;
                        if iz_a == iz_b && iz_a >= mx0[2] && iz_a < mx1[2] && !macro_active[row_ma + (iz_a - mx0[2]) as usize] {
                            continue;
                        }
                    }
                    let seed = LatticeSeed::cell_k(hij_seed, k);
                    let pc = [
                        (i as f64 + 0.5 + (u(seed, 0) - 0.5) * 0.8) * h,
                        (j as f64 + 0.5 + (u(seed, 1) - 0.5) * 0.8) * h,
                        (k as f64 + 0.5 + (u(seed, 2) - 0.5) * 0.8) * h,
                    ];
                    let ix = (pc[0] / mstep).floor() as i64;
                    let iy = (pc[1] / mstep).floor() as i64;
                    let iz = (pc[2] / mstep).floor() as i64;
                    if ix < mx0[0] || ix >= mx1[0] || iy < mx0[1] || iy >= mx1[1] || iz < mx0[2] || iz >= mx1[2] {
                        continue;
                    }
                    if !macro_active[(ix - mx0[0]) as usize * mcyz + (iy - mx0[1]) as usize * mcz + (iz - mx0[2]) as usize] {
                        continue;
                    }
                    let fx = pc[0] / mstep - ix as f64;
                    let fy = pc[1] / mstep - iy as f64;
                    let fz = pc[2] / mstep - iz as f64;
                    let sd = if all_sd_inside {
                        sd_lim - 1.0
                    } else {
                        let vsd = macro_corners(&msd, ix, iy, iz);
                        let v = trilinear(&vsd, fx, fy, fz);
                        if !(v < sd_lim) {
                            continue;
                        }
                        v
                    };
                    let vcm = macro_corners(&mcm, ix, iy, iz);
                    let cm = trilinear(&vcm, fx, fy, fz);
                    if !(cm >= p.cmax) {
                        continue;
                    }
                    let gr = trilinear_grad(&vcm, fx, fy, fz);
                    let q = dot(gr, gr);
                    if !(q > 1e-30) {
                        continue;
                    }
                    let dvec = norm(gr);

                    let (mut t0, mut t1, back_stop, fwd_stop) = if clip_to_tile {
                        let (mut a0, mut a1) = (-half_l, half_l);
                        let mut hit = true;
                        for a in 0..3 {
                            let da = dvec[a];
                            if da.abs() < 1e-15 {
                                if pc[a] < lo[a] || pc[a] >= hi[a] {
                                    hit = false;
                                    break;
                                }
                            } else {
                                let inv_d = 1.0 / da;
                                let mut ta = (lo[a] - pc[a]) * inv_d;
                                let mut tb = (hi[a] - pc[a]) * inv_d;
                                if ta > tb {
                                    std::mem::swap(&mut ta, &mut tb);
                                }
                                if ta > a0 {
                                    a0 = ta;
                                }
                                if tb < a1 {
                                    a1 = tb;
                                }
                                if a1 <= a0 + min_clip {
                                    hit = false;
                                    break;
                                }
                            }
                        }
                        if !hit {
                            continue;
                        }
                        (a0, a1, if a0 < 0.0 { -a0 } else { 0.0 }, if a1 > 0.0 { a1 } else { 0.0 })
                    } else {
                        // Quick exact reject: p0 = pc - dvec * len_back (0 <= len_back <= half_l) must be inside [lo, hi]
                        let pb = sub(pc, mul(dvec, half_l));
                        if pc[0].max(pb[0]) < lo[0] || pc[0].min(pb[0]) >= hi[0]
                            || pc[1].max(pb[1]) < lo[1] || pc[1].min(pb[1]) >= hi[1]
                            || pc[2].max(pb[2]) < lo[2] || pc[2].min(pb[2]) >= hi[2]
                        {
                            continue;
                        }
                        (-half_l, half_l, half_l, half_l)
                    };

                    // Backward march (-dvec): stay inside kidney and near/inside medulla
                    let mut len_back = half_l;
                    if back_stop > 0.0 && !(all_sd_inside && all_cm_back_ok) {
                        let (mut prev_sd, mut prev_cm) = (sd, cm);
                        for st in 1..=4 {
                            let s_cur = st as f64 * s_step;
                            let (sd_cur, cm_cur) = macro_sd_cm(sub(pc, mul(dvec, s_cur)));
                            let bad_sd = !(sd_cur < sd_lim);
                            let bad_cm = !(cm_cur >= cm_back_lim);
                            if bad_sd || bad_cm {
                                let mut f = 1.0f64;
                                if bad_sd {
                                    if sd_cur == sd_cur && prev_sd < sd_lim && (sd_cur - prev_sd) > 1e-15 {
                                        f = f.min(((sd_lim - prev_sd) / (sd_cur - prev_sd)).clamp(0.0, 1.0));
                                    } else {
                                        f = 0.0;
                                    }
                                }
                                if bad_cm {
                                    if cm_cur == cm_cur && prev_cm >= cm_back_lim && (prev_cm - cm_cur) > 1e-15 {
                                        f = f.min(((prev_cm - cm_back_lim) / (prev_cm - cm_cur)).clamp(0.0, 1.0));
                                    } else {
                                        f = 0.0;
                                    }
                                }
                                len_back = ((st - 1) as f64 + f) * s_step;
                                break;
                            }
                            prev_sd = sd_cur;
                            prev_cm = cm_cur;
                            if s_cur >= back_stop {
                                break;
                            }
                        }
                    }
                    let mut p0_l3 = [0.0; 3];
                    if !clip_to_tile {
                        p0_l3 = sub(pc, mul(dvec, len_back));
                        if let Some(tl) = tile {
                            if !owned(p0_l3, tl, edge) {
                                continue;
                            }
                        }
                    }
                    // Forward march (+dvec): stay inside kidney
                    let mut len_fwd = half_l;
                    if fwd_stop > 0.0 && !all_sd_inside {
                        let mut prev_sd = sd;
                        for st in 1..=4 {
                            let s_cur = st as f64 * s_step;
                            let (sd_cur, _) = macro_sd_cm(add(pc, mul(dvec, s_cur)));
                            if !(sd_cur < sd_lim) {
                                if sd_cur == sd_cur && prev_sd < sd_lim && (sd_cur - prev_sd) > 1e-15 {
                                    let f = ((sd_lim - prev_sd) / (sd_cur - prev_sd)).clamp(0.0, 1.0);
                                    len_fwd = ((st - 1) as f64 + f) * s_step;
                                } else {
                                    len_fwd = (st - 1) as f64 * s_step;
                                }
                                break;
                            }
                            prev_sd = sd_cur;
                            if s_cur >= fwd_stop {
                                break;
                            }
                        }
                    }
                    if len_back + len_fwd < 0.05 * med_len {
                        continue;
                    }
                    let (p0, p1) = if clip_to_tile {
                        if -len_back > t0 {
                            t0 = -len_back;
                        }
                        if len_fwd < t1 {
                            t1 = len_fwd;
                        }
                        if t1 <= t0 + min_clip {
                            continue;
                        }
                        if t0 > -len_back {
                            t0 += (1e-5 * edge).min(0.01 * (t1 - t0));
                        }
                        let q0 = add(pc, mul(dvec, t0));
                        let q1 = add(pc, mul(dvec, t1));
                        if let Some(tl) = tile {
                            if !owned(q0, tl, edge) {
                                continue;
                            }
                        }
                        (q0, q1)
                    } else {
                        (p0_l3, add(pc, mul(dvec, len_fwd)))
                    };

                    // Vascular-bundle vs tubular-ray assignment in the plane perpendicular to dvec
                    let pd = dot(pc, dvec);
                    let qp = sub(pc, mul(dvec, pd));
                    let (_, cx) = kcmath::sincos(qp[0] * inv_b);
                    let (_, cy) = kcmath::sincos(qp[1] * inv_b);
                    let (_, cz) = kcmath::sincos(qp[2] * inv_b);
                    let s_bundle = cx + cy + cz;
                    let uk = u(seed, 3);
                    let kind = if s_bundle > p.med_bthresh {
                        if uk < 0.44 { 3 } else if uk < 0.88 { 4 } else { 0 }
                    } else if uk < p.kind_cdf[0] {
                        0
                    } else if uk < p.kind_cdf[1] {
                        1
                    } else {
                        2
                    };
                    out.push(MedSeg { seed, kind, p0, p1, r: p.kind_r[kind] });
                }
            }
        }
        out
    }
}

// ---------------------------------------------------------------------------------------------------------------
// batch helpers shared by both levels
// ---------------------------------------------------------------------------------------------------------------
pub fn kind_of(name: &str) -> String {
    format!("{CT}{name}")
}

/// Append one 3x4 row-major transform (columns x, y, z scaled axes, translation relative to the corner).
pub fn push_mesh(b: &mut Batch, x: V3, y: V3, z: V3, p: V3, corner: V3, params: [f64; 4], rank: f64) {
    for r in 0..3 {
        b.transforms.extend_from_slice(&[x[r] as f32, y[r] as f32, z[r] as f32, (p[r] - corner[r]) as f32]);
    }
    b.params.extend(params.iter().map(|v| *v as f32));
    b.rank.push(rank);
    b.count += 1;
}

/// Append one polyline of constant radius (points relative to the corner).
pub fn push_tube(b: &mut Batch, pts: &[V3], radius: f64, corner: V3, params: [f64; 4], rank: f64) {
    b.index.push((b.points.len() / 4) as u32);
    for q in pts {
        b.points.extend_from_slice(&[(q[0] - corner[0]) as f32, (q[1] - corner[1]) as f32, (q[2] - corner[2]) as f32, radius as f32]);
    }
    b.params.extend(params.iter().map(|v| *v as f32));
    b.rank.push(rank);
    b.count += 1;
}

/// Append one polyline with per-vertex radii (points relative to the corner).
pub fn push_tube_var(b: &mut Batch, pts: &[V3], rads: &[f64], corner: V3, params: [f64; 4], rank: f64) {
    b.index.push((b.points.len() / 4) as u32);
    for (q, &r) in pts.iter().zip(rads.iter()) {
        b.points.extend_from_slice(&[(q[0] - corner[0]) as f32, (q[1] - corner[1]) as f32, (q[2] - corner[2]) as f32, r as f32]);
    }
    b.params.extend(params.iter().map(|v| *v as f32));
    b.rank.push(rank);
    b.count += 1;
}

pub fn tube_batch(kind: &str, child: Option<&str>) -> Batch {
    let mut b = Batch::new(Prim::Tube, None, Tier::Illustrative, SPECIES, child);
    b.kind = Some(kind_of(kind));
    b
}

pub fn mesh_batch(template: &str, kind: Option<&str>, child: Option<&str>) -> Batch {
    let mut b = Batch::new(Prim::Mesh, Some(template), Tier::Illustrative, SPECIES, child);
    b.kind = kind.map(kind_of);
    b
}

/// Five tube batches (thin limbs, thick ascending limbs, collecting ducts, descending & ascending vasa recta)
/// of the medullary segments owned by the tile.
pub fn medulla_batches(tis: &Tissue, tile: [i64; 3], edge: f64, corner: V3, child: Option<&str>, clip_to_tile: bool) -> Vec<Batch> {
    let (lo, hi) = tile_box(tile, edge);
    let mut med: Vec<Batch> = MED_KINDS.iter().map(|k| tube_batch(k, child)).collect();
    for s in tis.medulla(lo, hi, Some(tile), edge, clip_to_tile) {
        if !owned(s.p0, tile, edge) {
            continue;
        }
        push_tube(&mut med[s.kind], &[s.p0, s.p1], s.r, corner, [CLASS_MED + s.kind as f64, s.kind as f64, 0.0, 0.0], u(s.seed, 4));
    }
    med
}

/// pi as the reference's `math.pi` (the same f64).
pub const KPI: f64 = PI;

/// Structure id check shared by both makers.
pub fn check_structure(spec: &GenSpec, structure_id: &str) -> Result<(), String> {
    if !KIDNEY_IDS.contains(&structure_id) && !spec.structure_ids.iter().any(|s| s == structure_id) {
        return Err(format!("generator {}: structure {structure_id} is not a kidney", spec.id));
    }
    Ok(())
}
