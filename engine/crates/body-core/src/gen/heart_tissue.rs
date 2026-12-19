//! Port of `generators/heart_tissue.py` (version 2): the shared tissue model behind the two heart generators
//! (`CHANGES.md` section 2 lists every float decision). The Python reference works on arrays; here every step is done per
//! element in the same operation order, so each value is the same f64 (no fused multiply-add: only + - * / sqrt floor
//! and the kcmath functions).
//!
//! Exact-output optimisations (the results are the same as the reference's):
//!  * only the occupied link candidates of a column are kept (inactive ones never satisfy the overlap test);
//!  * the cell march of a column stops at the first cell that starts beyond the query box (later cells cannot be
//!    owned by it and earlier cells do not depend on later ones);
//!  * when the tile (plus the capillary margin) lies inside ONE block, the raw cells of that block are computed for
//!    the tile box only: raw cells of the own block are never used outside the tile (priority and conflicts only look
//!    at cells of other blocks).
use super::spec::GenSpec;
use super::BodyQuery;
use crate::genseed::{splitmix64, uniform, LatticeSeed};
use crate::kcmath;
use std::collections::HashSet;

pub const L3_ID: &str = "heart.l3.myocardial_architecture";
pub const L4_ID: &str = "heart.l4.cardiomyocyte_and_capillary";
const GRAD_H: f64 = 0.0005;
const LINK_SEED: i64 = 1_000_000;
pub const EDGE_MARGIN: f64 = 1.0e-9;

pub type V3 = [f64; 3];

#[inline]
pub fn fibre(body: &dyn BodyQuery, p: V3) -> V3 {
    body.field("fibre_dir", p).unwrap_or([f64::NAN; 3])
}

#[inline]
pub fn wall_depth(body: &dyn BodyQuery, p: V3) -> f64 {
    body.field("wall_depth", p).map(|v| v[0]).unwrap_or(f64::NAN)
}

#[inline]
pub fn sub3(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub fn dot3(a: V3, b: V3) -> f64 {
    (a[0] * b[0] + a[1] * b[1]) + a[2] * b[2]
}

#[inline]
pub fn cross3(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

#[inline]
fn finite3(a: V3) -> bool {
    a[0].is_finite() && a[1].is_finite() && a[2].is_finite()
}

#[inline]
fn sub_seed(seed: u64, v: i64) -> u64 {
    splitmix64(seed ^ (v as u64))
}

#[inline]
pub fn sub_seed_pub(seed: u64, v: i64) -> u64 {
    sub_seed(seed, v)
}

#[inline]
pub fn in_box(p: V3, lo: V3, hi: V3) -> bool {
    p[0] >= lo[0] && p[0] < hi[0] && p[1] >= lo[1] && p[1] < hi[1] && p[2] >= lo[2] && p[2] < hi[2]
}

/// Region of a tile: lo = tile * edge, hi = (tile + 1) * edge (an exact integer times the edge, as the reference).
pub fn tile_box(tile: [i64; 3], edge: f64) -> (V3, V3) {
    let lo = [tile[0] as f64 * edge, tile[1] as f64 * edge, tile[2] as f64 * edge];
    let hi = [(tile[0] + 1) as f64 * edge, (tile[1] + 1) as f64 * edge, (tile[2] + 1) as f64 * edge];
    (lo, hi)
}

/// numpy's pairwise summation of a contiguous float64 array (`np.sum`).
pub fn np_sum(a: &[f64]) -> f64 {
    fn pw(a: &[f64]) -> f64 {
        let n = a.len();
        if n < 8 {
            let mut res = 0.0;
            for x in a {
                res += *x;
            }
            res
        } else if n <= 128 {
            let mut r = [a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7]];
            let mut i = 8;
            while i < n - (n % 8) {
                for j in 0..8 {
                    r[j] += a[i + j];
                }
                i += 8;
            }
            let mut res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
            while i < n {
                res += a[i];
                i += 1;
            }
            res
        } else {
            let mut n2 = n / 2;
            n2 -= n2 % 8;
            pw(&a[..n2]) + pw(&a[n2..])
        }
    }
    pw(a)
}

/// Local frame at a point (`frame_at`): fibre f, sheet direction s, sheet normal ns, outward transmural en.
pub struct Frame {
    pub f: V3,
    pub s: V3,
    pub ns: V3,
    pub en: V3,
    pub ok: bool,
}

pub fn frame_sc(body: &dyn BodyQuery, p: V3, sb: f64, cb: f64) -> Frame {
    let mut f = fibre(body, p);
    let mut g = [0.0f64; 3];
    for a in 0..3 {
        let mut pp = p;
        let mut pm = p;
        pp[a] += GRAD_H;
        pm[a] -= GRAD_H;
        g[a] = (wall_depth(body, pp) - wall_depth(body, pm)) / (2.0 * GRAD_H);
    }
    let mut en = [-g[0], -g[1], -g[2]];
    let mut ok = finite3(f) && finite3(en);
    if !ok {
        f = [1.0, 0.0, 0.0];
        en = [0.0, 0.0, 1.0];
    }
    let d = dot3(en, f);
    en = [en[0] - d * f[0], en[1] - d * f[1], en[2] - d * f[2]];
    let nn = dot3(en, en).sqrt();
    ok &= nn > 1e-12;
    let div = if nn > 1e-12 { nn } else { 1.0 };
    en = [en[0] / div, en[1] / div, en[2] / div];
    let t = cross3(f, en);
    let s = [cb * en[0] + sb * t[0], cb * en[1] + sb * t[1], cb * en[2] + sb * t[2]];
    let ns = cross3(f, s);
    Frame { f, s, ns, en, ok }
}

/// Parameters of the shared construction, read from the L4 generator.json (both heart generators use these).
#[derive(Clone, Debug)]
pub struct TPar {
    pub b: f64,
    pub sb: f64,
    pub cb: f64,
    pub m0: Vec<f64>,
    pub nb: usize,
    pub w0: f64,
    pub g_end: f64,
    pub py: Vec<f64>,
    pub pz: f64,
    pub p_cl: f64,
    pub g_cl: f64,
    pub lmin: f64,
    pub lmax: f64,
    pub lstub: f64,
    pub l0: f64,
    pub zmax: f64,
    pub delta: f64,
    pub r_lumen: f64,
    pub r_wall: f64,
    pub lam: f64,
    pub p_link: f64,
    pub h_link: f64,
    pub pad: f64,
    pub jb: i64,
    pub xext: f64,
    pub nq: i64,
    pub k: usize,
    pub reach: f64,
    pub rbc_spacing: f64,
    pub occ_epi: f64,
    pub occ_endo: f64,
    pub rbc_jitter: f64,
    pub node_max: usize,
    pub rbc_nk: usize,
}

impl TPar {
    pub fn from_spec(s: &GenSpec) -> Result<TPar, String> {
        for k in [
            "block_edge_m", "sheetlet_angle_deg", "cell_box_n_um", "cell_gap_um", "cell_end_gap_um", "cleavage_probability", "cleavage_gap_um",
            "cell_length_min_um", "cell_length_max_um", "cell_stub_min_um", "cell_length_um", "size_zmax", "node_length_um",
            "capillary_lumen_diameter_um", "capillary_wall_um", "link_spacing_um", "link_probability", "link_margin_um", "conflict_pad_um",
            "rbc_volume_um3", "capillary_tube_haematocrit_pct", "occupancy_epi", "occupancy_endo", "rbc_jitter_fraction",
        ] {
            if !s.par.contains_key(k) {
                return Err(format!("generator {}: parameter {k} missing in generator.json", s.id));
            }
        }
        if !s.arr.contains_key("bin_M0_um") {
            return Err(format!("generator {}: array parameter bin_M0_um missing in generator.json", s.id));
        }
        let b = s.p("block_edge_m");
        let (sb, cb) = kcmath::sincos(s.p("sheetlet_angle_deg") * (kcmath::PI / 180.0));
        let m0: Vec<f64> = s.a("bin_M0_um").iter().map(|x| x * 1e-6).collect();
        let nb = m0.len();
        let w0 = s.p("cell_box_n_um") * 1e-6;
        let g = s.p("cell_gap_um") * 1e-6;
        let g_end = s.p("cell_end_gap_um") * 1e-6;
        let py: Vec<f64> = m0.iter().map(|m| m + g).collect();
        let pz = w0 + g;
        let (lmin, lmax) = (s.p("cell_length_min_um") * 1e-6, s.p("cell_length_max_um") * 1e-6);
        let lstub = s.p("cell_stub_min_um") * 1e-6;
        let delta = s.p("node_length_um") * 1e-6;
        let r_lumen = s.p("capillary_lumen_diameter_um") * 0.5e-6;
        let r_wall = r_lumen + s.p("capillary_wall_um") * 1e-6;
        let lam = s.p("link_spacing_um") * 1e-6;
        let h_link = r_wall + s.p("link_margin_um") * 1e-6;
        let diag = 0.5 * b * 3.0f64.sqrt();
        let jb = (diag / pz).ceil() as i64 + 2;
        let xext = diag + 0.5 * lmax;
        let nq = (2.0 * diag / lam).ceil() as i64 + 2;
        let k = ((2.0 * xext + lmax) / (lstub + g_end)).ceil() as usize + 2;
        let m0max = m0.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let reach = 0.5 * ((lmax * lmax + m0max * m0max) + w0 * w0).sqrt();
        let vol = s.p("rbc_volume_um3") * 1e-18;
        let rbc_spacing = vol / (((s.p("capillary_tube_haematocrit_pct") * 0.01) * kcmath::PI * r_lumen) * r_lumen);
        let node_max = ((b * 3.0f64.sqrt()) / delta).ceil() as usize + 3;
        let rbc_nk = (b * 3.0f64.sqrt() / rbc_spacing).ceil() as usize + 2;
        Ok(TPar {
            b,
            sb,
            cb,
            m0,
            nb,
            w0,
            g_end,
            py,
            pz,
            p_cl: s.p("cleavage_probability"),
            g_cl: s.p("cleavage_gap_um") * 1e-6,
            lmin,
            lmax,
            lstub,
            l0: s.p("cell_length_um") * 1e-6,
            zmax: s.p("size_zmax"),
            delta,
            r_lumen,
            r_wall,
            lam,
            p_link: s.p("link_probability"),
            h_link,
            pad: s.p("conflict_pad_um") * 1e-6,
            jb,
            xext,
            nq,
            k,
            reach,
            rbc_spacing,
            occ_epi: s.p("occupancy_epi"),
            occ_endo: s.p("occupancy_endo"),
            rbc_jitter: s.p("rbc_jitter_fraction"),
            node_max,
            rbc_nk,
        })
    }
}

/// Rows of a block: row j = -JB..JB has centre z[j + JB]; boundary r (between rows j[r] and j[r] + 1, j[r] = r - JB)
/// has mid-plane zv[r], cleavage flag cl[r]; n[j + JB] = number of cleavage planes between row 0 and row j.
pub struct Rows {
    pub z: Vec<f64>,
    pub zv: Vec<f64>,
    pub cl: Vec<u8>,
    pub n: Vec<i64>,
}

/// One tissue block: key, centre, frame (rows e1 = fibre, e2 = sheet direction, e3 = sheet normal), depth bin, seeds.
pub struct Block {
    pub key: [i64; 3],
    pub c: V3,
    pub e: [V3; 3],
    pub ok: bool,
    pub u: f64,
    pub bin: usize,
    pub seed1: u64,
    pub seed2: u64,
    pub seed3: u64,
    pub occ: f64,
    pub rows: Rows,
}

#[derive(Clone, Debug)]
pub struct RawCell {
    pub pos: V3,
    pub l: f64,
    pub m: f64,
    pub w: f64,
    pub bin: usize,
    pub seed: u64,
    pub rank: f64,
    pub blk: usize,
    pub col_j: i64,
}

/// A capillary piece or link tube (`kind` 0 / 1).
#[derive(Clone, Debug)]
pub struct Piece {
    pub p: V3,
    pub q: V3,
    pub ordn: i64,
    pub m: i64,
    pub j: i64,
    pub block: [i64; 3],
    pub u: f64,
    pub seed: u64,
    pub kind: u8,
    pub ok: bool,
}

#[derive(Clone, Debug)]
pub struct Red {
    pub pos: V3,
    pub axis: V3,
    pub rs: u64,
    pub vseed: u64,
}

pub struct Lamina {
    pub c: V3,
    pub e: [V3; 3],
    pub r: f64,
    pub t: f64,
    pub rows: usize,
    pub key: [i64; 3],
    pub u: f64,
    pub label: i64,
    pub seed3: u64,
}

pub struct Chain {
    pub points: Vec<V3>,
    pub u: f64,
    pub vseed: u64,
}

struct Line {
    m: i64,
    j: i64,
    y: f64,
    z: f64,
    vseed: u64,
}

struct BLine {
    m: i64,
    j: i64,
    vseed: u64,
    p0: V3,
    tin: f64,
    tout: f64,
}

pub struct CellsOut {
    pub blocks: Vec<Block>,
    pub raw: Vec<RawCell>,
    /// indices into `raw` of the cells owned by the tile that survive the priority rule, in the reference's order
    pub kept: Vec<usize>,
    /// owned before the priority rule, and dropped by it
    pub raw_own: usize,
    pub dropped: usize,
    /// per block: range in `raw` and the bounding box of its raw cell centres
    pub ranges: Vec<(usize, usize, V3, V3)>,
}

pub struct Tissue<'a> {
    pub p: &'a TPar,
    pub body: &'a dyn BodyQuery,
    seed_l: [LatticeSeed; 3],
}

#[inline]
fn floor_i(x: f64) -> i64 {
    x.floor() as i64
}

#[inline]
fn lex_less(a: &[i64; 3], b: &[i64; 3]) -> bool {
    (a[0], a[1], a[2]) < (b[0], b[1], b[2])
}

impl<'a> Tissue<'a> {
    pub fn new(p: &'a TPar, body: &'a dyn BodyQuery, global_seed: i64, structure_id: &str) -> Tissue<'a> {
        Tissue {
            p,
            body,
            seed_l: [
                LatticeSeed::new(global_seed, L4_ID, structure_id, 1),
                LatticeSeed::new(global_seed, L4_ID, structure_id, 2),
                LatticeSeed::new(global_seed, L4_ID, structure_id, 3),
            ],
        }
    }

    #[inline]
    pub fn inside(&self, p: V3) -> bool {
        self.body.inside(p)
    }

    /// `inside` of every point of a polyline; runs of 16 points whose middle point is deeper inside than the run is long
    /// are answered at once (the body's `inside_margin`), the rest one by one.
    pub fn inside_points(&self, pts: &[V3]) -> Vec<bool> {
        const K: usize = 16;
        let mut ok = vec![false; pts.len()];
        let mut a = 0;
        while a < pts.len() {
            let b = (a + K).min(pts.len());
            let mid = pts[(a + b) / 2];
            let r = dot3(sub3(pts[a], mid), sub3(pts[a], mid)).sqrt().max(dot3(sub3(pts[b - 1], mid), sub3(pts[b - 1], mid)).sqrt());
            if b - a >= 4 && self.body.inside_margin(mid) > r {
                for o in ok[a..b].iter_mut() {
                    *o = true;
                }
            } else {
                for i in a..b {
                    ok[i] = self.body.inside(pts[i]);
                }
            }
            a = b;
        }
        ok
    }

    pub fn blocks_in(&self, lo: V3, hi: V3, margin: f64) -> Vec<[i64; 3]> {
        let b = self.p.b;
        let k0 = [floor_i((lo[0] - margin) / b), floor_i((lo[1] - margin) / b), floor_i((lo[2] - margin) / b)];
        let k1 = [floor_i((hi[0] + margin) / b), floor_i((hi[1] + margin) / b), floor_i((hi[2] + margin) / b)];
        let mut v = vec![];
        for x in k0[0]..=k1[0] {
            for y in k0[1]..=k1[1] {
                for z in k0[2]..=k1[2] {
                    v.push([x, y, z]);
                }
            }
        }
        v
    }

    pub fn block_info(&self, key: [i64; 3]) -> Block {
        let p = self.p;
        let c = [(key[0] as f64 + 0.5) * p.b, (key[1] as f64 + 0.5) * p.b, (key[2] as f64 + 0.5) * p.b];
        let fr = frame_sc(self.body, c, p.sb, p.cb);
        let u = wall_depth(self.body, c);
        let ok = fr.ok && u.is_finite();
        let ub = if ok { u.max(0.0).min(1.0) } else { 0.0 };
        let bin = ((ub * p.nb as f64).floor() as i64).min(p.nb as i64 - 1).max(0) as usize;
        let seed1 = self.seed_l[0].cell(key[0], key[1], key[2]);
        let seed2 = self.seed_l[1].cell(key[0], key[1], key[2]);
        let seed3 = self.seed_l[2].cell(key[0], key[1], key[2]);
        let occ = p.occ_epi + (p.occ_endo - p.occ_epi) * ub;
        let rows = if ok { self.rows(seed3) } else { Rows { z: vec![], zv: vec![], cl: vec![], n: vec![] } };
        Block { key, c, e: [fr.f, fr.s, fr.ns], ok, u: ub, bin, seed1, seed2, seed3, occ, rows }
    }

    fn rows(&self, seed3: u64) -> Rows {
        let p = self.p;
        let nr = (2 * p.jb) as usize;
        let mut cl = Vec::with_capacity(nr);
        for r in 0..nr {
            let j = r as i64 - p.jb;
            cl.push((uniform(sub_seed(seed3, j), 1) < p.p_cl) as u8);
        }
        // c = [0, cumsum(cl)]; N = c - c[JB]
        let mut cum = vec![0i64; nr + 1];
        for r in 0..nr {
            cum[r + 1] = cum[r] + cl[r] as i64;
        }
        let c_jb = cum[p.jb as usize];
        let n: Vec<i64> = cum.iter().map(|c| c - c_jb).collect();
        let z: Vec<f64> = (0..=nr).map(|r| (r as i64 - p.jb) as f64 * p.pz + p.g_cl * n[r] as f64).collect();
        let zv: Vec<f64> = (0..nr).map(|r| z[r] + 0.5 * (p.pz + p.g_cl * cl[r] as f64)).collect();
        Rows { z, zv, cl, n }
    }

    /// Range of the section of the box [qlo, qhi) with the block, in the block frame: ((a1, a2, a3), (b1, b2, b3)).
    fn proj_ranges(&self, b: &Block, qlo: V3, qhi: V3) -> Option<(V3, V3)> {
        let bs = self.p.b;
        let mut blo = [0.0; 3];
        let mut bhi = [0.0; 3];
        for a in 0..3 {
            blo[a] = qlo[a].max(b.key[a] as f64 * bs);
            bhi[a] = qhi[a].min((b.key[a] + 1) as f64 * bs);
        }
        if (0..3).any(|a| bhi[a] <= blo[a]) {
            return None;
        }
        let mut mn = [f64::INFINITY; 3];
        let mut mx = [f64::NEG_INFINITY; 3];
        for x in [blo[0], bhi[0]] {
            for y in [blo[1], bhi[1]] {
                for z in [blo[2], bhi[2]] {
                    let d = [x - b.c[0], y - b.c[1], z - b.c[2]];
                    for a in 0..3 {
                        let v = dot3(d, b.e[a]);
                        mn[a] = mn[a].min(v);
                        mx[a] = mx[a].max(v);
                    }
                }
            }
        }
        Some((mn, mx))
    }

    // ------------------------------------------------------------------------------------------------------
    // vertices, lines, links
    // ------------------------------------------------------------------------------------------------------
    #[inline]
    fn vertex_seed(&self, b: &Block, m: i64, bd: i64) -> u64 {
        sub_seed(sub_seed(b.seed1, m), bd)
    }

    #[inline]
    fn occupied(&self, b: &Block, vseed: u64) -> bool {
        uniform(vseed, 0) < b.occ
    }

    /// Active links on the segment (vertices m, m + 1) of boundary `bd`: pushes (ordinal index qi, x) with x metres from
    /// the block centre along e1.
    fn link_candidates(&self, b: &Block, m: i64, bd: i64, out: &mut Vec<(i64, f64)>) {
        let p = self.p;
        if bd < -p.jb || bd >= p.jb {
            return;
        }
        let vs = self.vertex_seed(b, m, bd);
        if !self.occupied(b, vs) {
            return;
        }
        let vs2 = self.vertex_seed(b, m + 1, bd);
        if !self.occupied(b, vs2) {
            return;
        }
        let q0 = -(p.nq / 2);
        for qi in 0..p.nq {
            let q = q0 + qi;
            let ls = sub_seed(vs, q + LINK_SEED);
            if uniform(ls, 0) < p.p_link {
                out.push((qi, (q as f64 + uniform(ls, 1)) * p.lam));
            }
        }
    }

    /// Occupied vertex lines of block `b` that cross the box [qlo, qhi).
    fn lines_of_block(&self, b: &Block, qlo: V3, qhi: V3, keep: f64) -> Vec<Line> {
        let mut out = vec![];
        if !b.ok {
            return out;
        }
        let Some(((_, a2, a3), (_, b2, b3))) = self.proj_ranges(b, qlo, qhi).map(|(l, h)| ((l[0], l[1], l[2]), (h[0], h[1], h[2]))) else {
            return out;
        };
        let p = self.p;
        let py = p.py[b.bin];
        let m0 = (2.0 * a2 / py).floor() as i64 - 2;
        let m1 = (2.0 * b2 / py).ceil() as i64 + 2;
        let nr = b.rows.zv.len();
        for m in m0..=m1 {
            let y = (0.5 * m as f64) * py;
            if !(y >= a2 - 1e-6 && y <= b2 + 1e-6) {
                continue;
            }
            // zv is increasing: only the rows inside [a3, b3] (same test as before, by bisection)
            let r_lo = b.rows.zv.partition_point(|z| !(*z >= a3 - 1e-6));
            let r_hi = b.rows.zv.partition_point(|z| *z <= b3 + 1e-6);
            let hm = sub_seed(b.seed1, m);
            for r in r_lo..r_hi.min(nr) {
                let zv = b.rows.zv[r];
                let j = r as i64 - p.jb;
                let vseed = sub_seed(hm, j);
                // `keep` < 1: only the lines whose second random number is below it (the L3 chain sample), decided
                // before the more costly clip
                if self.occupied(b, vseed) && (keep >= 1.0 || uniform(vseed, 1) < keep) {
                    out.push(Line { m, j, y, z: zv, vseed });
                }
            }
        }
        out
    }

    /// Parameter range of the line P0 + t e1 inside the half-open block box (slab method).
    fn line_clip(&self, p0: V3, e1: V3, key: [i64; 3]) -> (f64, f64) {
        let mut tin = f64::NEG_INFINITY;
        let mut tout = f64::INFINITY;
        for a in 0..3 {
            let lo = key[a] as f64 * self.p.b;
            let hi = (key[a] + 1) as f64 * self.p.b;
            let d = e1[a];
            if d.abs() < 1e-12 {
                if p0[a] < lo || p0[a] >= hi {
                    tin = f64::INFINITY;
                    tout = f64::NEG_INFINITY;
                }
            } else {
                let t1 = (lo - p0[a]) / d;
                let t2 = (hi - p0[a]) / d;
                tin = tin.max(t1.min(t2));
                tout = tout.min(t1.max(t2));
            }
        }
        (tin, tout)
    }

    fn block_lines(&self, b: &Block, qlo: V3, qhi: V3, keep: f64) -> Vec<BLine> {
        let mut out = vec![];
        for ln in self.lines_of_block(b, qlo, qhi, keep) {
            let mut p0 = [0.0; 3];
            for a in 0..3 {
                p0[a] = (b.c[a] + ln.y * b.e[1][a]) + ln.z * b.e[2][a];
            }
            let (tin, tout) = self.line_clip(p0, b.e[0], b.key);
            if tin.is_finite() && tout.is_finite() && (tout - tin) > 5.0e-7 {
                out.push(BLine { m: ln.m, j: ln.j, vseed: ln.vseed, p0, tin, tout });
            }
        }
        out
    }

    /// Node parameters of a line: tin, the multiples of delta strictly between tin and tout, tout. Returns (t, kf).
    fn node_params(&self, tin: f64, tout: f64, t: &mut Vec<f64>) -> i64 {
        let d = self.p.delta;
        let kf = (tin / d).floor() as i64;
        t.clear();
        t.push(tin);
        let mut k = 1i64;
        loop {
            let v = (kf + k) as f64 * d;
            if v < tout && (k as usize) < self.p.node_max {
                t.push(v);
                k += 1;
            } else {
                break;
            }
        }
        t.push(tout);
        kf
    }

    /// Capillary pieces of block `b` whose START point lies in [qlo, qhi).
    fn pieces_block(&self, b: &Block, qlo: V3, qhi: V3, out: &mut Vec<Piece>) {
        let mut t = Vec::with_capacity(self.p.node_max + 2);
        for ln in self.block_lines(b, qlo, qhi, 1.0) {
            let kf = self.node_params(ln.tin, ln.tout, &mut t);
            for ni in 0..t.len() - 1 {
                let (t0, t1) = (t[ni], t[ni + 1]);
                if !((t1 - t0) > 5.0e-7) {
                    continue;
                }
                let mut p = [0.0; 3];
                let mut q = [0.0; 3];
                for a in 0..3 {
                    p[a] = ln.p0[a] + t0 * b.e[0][a];
                    q[a] = ln.p0[a] + t1 * b.e[0][a];
                }
                if !in_box(p, qlo, qhi) {
                    continue;
                }
                let ordn = kf + ni as i64;
                out.push(Piece { p, q, ordn, m: ln.m, j: ln.j, block: b.key, u: b.u, seed: sub_seed(ln.vseed, ordn), kind: 0, ok: true });
            }
        }
    }

    /// Link tubes of block `b` whose start lies in [qlo, qhi) and in the block.
    fn links_block(&self, b: &Block, qlo: V3, qhi: V3, out: &mut Vec<Piece>) {
        if !b.ok {
            return;
        }
        let Some((lo_r, hi_r)) = self.proj_ranges(b, qlo, qhi) else { return };
        let (a2, a3, b2, b3) = (lo_r[1], lo_r[2], hi_r[1], hi_r[2]);
        let p = self.p;
        let py = p.py[b.bin];
        let m0 = (2.0 * a2 / py).floor() as i64 - 2;
        let m1 = (2.0 * b2 / py).ceil() as i64 + 2;
        let nr = b.rows.zv.len();
        let mut act = vec![];
        for m in m0..=m1 {
            let r_lo = b.rows.zv.partition_point(|z| !(*z >= a3 - p.pz));
            let r_hi = b.rows.zv.partition_point(|z| *z <= b3 + p.pz);
            for r in r_lo..r_hi.min(nr) {
                let zv = b.rows.zv[r];
                let j = r as i64 - p.jb;
                act.clear();
                self.link_candidates(b, m, j, &mut act);
                for &(qi, xs) in &act {
                    let ya = 0.5 * m as f64 * py;
                    let yb = 0.5 * (m + 1) as f64 * py;
                    let mut pp = [0.0; 3];
                    let mut qq = [0.0; 3];
                    for a in 0..3 {
                        let base = (b.c[a] + zv * b.e[2][a]) + xs * b.e[0][a];
                        pp[a] = base + ya * b.e[1][a];
                        qq[a] = base + yb * b.e[1][a];
                    }
                    if !in_box(pp, qlo, qhi) {
                        continue;
                    }
                    if (0..3).any(|a| floor_i(pp[a] / p.b) != b.key[a]) {
                        continue;
                    }
                    let vs = self.vertex_seed(b, m, j);
                    out.push(Piece {
                        p: pp,
                        q: qq,
                        ordn: qi,
                        m,
                        j,
                        block: b.key,
                        u: b.u,
                        seed: sub_seed(vs, qi + LINK_SEED),
                        kind: 1,
                        ok: true,
                    });
                }
            }
        }
    }

    // ------------------------------------------------------------------------------------------------------
    // cells
    // ------------------------------------------------------------------------------------------------------
    /// The cells (I, J) of block `b` inside the query box; pushes the raw cells (before the priority rule).
    fn raw_cells(&self, b: &Block, bi: usize, qlo: V3, qhi: V3, out: &mut Vec<RawCell>) {
        if !b.ok {
            return;
        }
        let Some((rlo, rhi)) = self.proj_ranges(b, qlo, qhi) else { return };
        let (a2, a3, b1, b2, b3) = (rlo[1], rlo[2], rhi[0], rhi[1], rhi[2]);
        let p = self.p;
        let py = p.py[b.bin];
        let m0 = p.m0[b.bin];
        let i0 = (a2 / py).floor() as i64 - 1;
        let i1 = (b2 / py).ceil() as i64 + 1;
        let kk = p.k;
        let mut fa: Vec<f64> = vec![];
        let mut fb: Vec<f64> = vec![];
        let mut act: Vec<(i64, f64)> = vec![];
        let sd = (p.lmax - p.lmin) / (2.0 * p.zmax);
        for ii in i0..=i1 {
            for (r, &zr) in b.rows.z.iter().enumerate() {
                if !(zr >= a3 - p.pz && zr <= b3 + p.pz) {
                    continue;
                }
                let j = r as i64 - p.jb;
                let yc = (ii as f64 + 0.5 * (j & 1) as f64) * py;
                if !(yc >= a2 - py && yc <= b2 + py) {
                    continue;
                }
                let colseed = sub_seed(sub_seed(b.seed2, ii), j);
                let phase = uniform(colseed, 0);
                // forbidden intervals: the active links of the 2 boundaries x 2 segments that touch the column
                fa.clear();
                fb.clear();
                let c2 = 2 * ii + (j & 1);
                for bb in [j - 1, j] {
                    for mm in [c2 - 1, c2] {
                        act.clear();
                        self.link_candidates(b, mm, bb, &mut act);
                        for &(_, x) in &act {
                            fa.push(x - p.h_link);
                            fb.push(x + p.h_link);
                        }
                    }
                }
                // march
                let mut s = -p.xext - phase * (p.lmax + p.g_end);
                let xcut = b1 + 1e-5;
                for k in 0..kk {
                    if s > xcut {
                        break;
                    }
                    let cs = sub_seed(colseed, k as i64);
                    let u0 = uniform(cs, 0);
                    let u1 = uniform(cs, 1);
                    let zl = kcmath::gauss_first(u0, u1);
                    let zc = zl.max(-p.zmax).min(p.zmax);
                    let mut l = (p.l0 + sd * zc).max(p.lmin).min(p.lmax);
                    for _ in 0..3 {
                        let any_ov = (0..fa.len()).any(|f| fa[f] < s + l && fb[f] > s);
                        if !any_ov {
                            break;
                        }
                        // intervals that already contain s
                        let mut cont = f64::NEG_INFINITY;
                        let mut has_cont = false;
                        for f in 0..fa.len() {
                            if fa[f] < s + l && fb[f] > s && fa[f] <= s {
                                has_cont = true;
                                cont = cont.max(fb[f]);
                            }
                        }
                        if has_cont {
                            s = cont;
                        }
                        let mut has = false;
                        let mut amin = f64::INFINITY;
                        for f in 0..fa.len() {
                            if fa[f] < s + l && fb[f] > s {
                                has = true;
                                amin = amin.min(fa[f]);
                            }
                        }
                        let can = has && (amin - s) >= p.lstub;
                        if can {
                            l = amin - s;
                        }
                        let jump = has && !can;
                        if jump {
                            let mut bsel = f64::NEG_INFINITY;
                            for f in 0..fa.len() {
                                if fa[f] < s + l && fb[f] > s && fa[f] == amin {
                                    bsel = bsel.max(fb[f]);
                                }
                            }
                            s = bsel;
                        }
                    }
                    let valid = !(0..fa.len()).any(|f| fa[f] < s + l && fb[f] > s);
                    let xc = s + 0.5 * l;
                    s = s + l + p.g_end;
                    if !valid {
                        continue;
                    }
                    let mut pos = [0.0; 3];
                    for a in 0..3 {
                        pos[a] = ((b.c[a] + yc * b.e[1][a]) + zr * b.e[2][a]) + xc * b.e[0][a];
                    }
                    if !in_box(pos, qlo, qhi) {
                        continue;
                    }
                    if (0..3).any(|a| floor_i(pos[a] / p.b) != b.key[a]) {
                        continue;
                    }
                    if !self.inside(pos) {
                        continue;
                    }
                    out.push(RawCell { pos, l, m: m0, w: p.w0, bin: b.bin, seed: cs, rank: uniform(cs, 2), blk: bi, col_j: j });
                }
            }
        }
    }

    pub fn cell_margin(&self) -> f64 {
        2.0 * self.p.reach + self.p.delta
    }

    /// Cells with centre in [lo, hi) that survive the priority rule, and the raw cells of the neighbourhood.
    pub fn cells_region(&self, lo: V3, hi: V3) -> CellsOut {
        let p = self.p;
        let m = self.cell_margin();
        let keys = self.blocks_in(lo, hi, m);
        let blocks: Vec<Block> = keys.iter().map(|k| self.block_info(*k)).collect();
        // blocks the tile and its capillary margin touch: if there is only one, its raw cells are needed in the tile only
        let tlo = [lo[0] - p.delta, lo[1] - p.delta, lo[2] - p.delta];
        let thi = [hi[0] + p.delta, hi[1] + p.delta, hi[2] + p.delta];
        let touched = self.blocks_in(tlo, thi, EDGE_MARGIN);
        let qlo = [lo[0] - m, lo[1] - m, lo[2] - m];
        let qhi = [hi[0] + m, hi[1] + m, hi[2] + m];
        let mut raw: Vec<RawCell> = vec![];
        // per block: range of `raw` and bounding box of its raw cells
        let mut ranges: Vec<(usize, usize, V3, V3)> = vec![];
        for (i, blk) in blocks.iter().enumerate() {
            let s0 = raw.len();
            if touched.len() == 1 && touched[0] == blk.key {
                self.raw_cells(blk, i, lo, hi, &mut raw);
            } else {
                self.raw_cells(blk, i, qlo, qhi, &mut raw);
            }
            let mut bmin = [f64::INFINITY; 3];
            let mut bmax = [f64::NEG_INFINITY; 3];
            for c in &raw[s0..] {
                for a in 0..3 {
                    bmin[a] = bmin[a].min(c.pos[a]);
                    bmax[a] = bmax[a].max(c.pos[a]);
                }
            }
            ranges.push((s0, raw.len(), bmin, bmax));
        }
        let mut out = CellsOut { blocks, raw, kept: vec![], raw_own: 0, dropped: 0, ranges: vec![] };
        let r2 = (2.0 * p.reach) * (2.0 * p.reach);
        let rr = 2.0 * p.reach;
        let ranges = std::mem::take(&mut ranges);
        for ci in 0..out.raw.len() {
            let c = &out.raw[ci];
            if !in_box(c.pos, lo, hi) {
                continue;
            }
            out.raw_own += 1;
            let ckey = out.blocks[c.blk].key;
            let mut dropped = false;
            'blk: for (bi, (s0, s1, bmin, bmax)) in ranges.iter().enumerate() {
                if s0 == s1 || !lex_less(&out.blocks[bi].key, &ckey) {
                    continue;
                }
                if (0..3).any(|a| bmin[a] - c.pos[a] >= rr || c.pos[a] - bmax[a] >= rr) {
                    continue;
                }
                for ni in *s0..*s1 {
                    let n = &out.raw[ni];
                    let d = [n.pos[0] - c.pos[0], n.pos[1] - c.pos[1], n.pos[2] - c.pos[2]];
                    if !(dot3(d, d) < r2) {
                        continue;
                    }
                    let ha = [0.5 * c.l, 0.5 * c.m, 0.5 * c.w];
                    let hb = [0.5 * n.l, 0.5 * n.m, 0.5 * n.w];
                    if obb_overlap(c.pos, &out.blocks[c.blk].e, ha, n.pos, &out.blocks[n.blk].e, hb) {
                        dropped = true;
                        break 'blk;
                    }
                }
            }
            if dropped {
                out.dropped += 1;
            } else {
                out.kept.push(ci);
            }
        }
        out.ranges = ranges;
        out
    }

    // ------------------------------------------------------------------------------------------------------
    // capillary pieces, links and red cells in a region
    // ------------------------------------------------------------------------------------------------------
    /// Flags `ok = false` on pieces whose segment comes within r_wall + pad of the box of a raw cell of ANOTHER block.
    fn conflicts(&self, pcs: &mut [Piece], cells: &CellsOut) {
        let p = self.p;
        let rad = p.reach + p.delta + p.r_wall;
        let pad = p.r_wall + p.pad;
        for pc in pcs.iter_mut() {
            if !pc.ok {
                continue;
            }
            let mid = [0.5 * (pc.p[0] + pc.q[0]), 0.5 * (pc.p[1] + pc.q[1]), 0.5 * (pc.p[2] + pc.q[2])];
            'blk: for (bi, (s0, s1, bmin, bmax)) in cells.ranges.iter().enumerate() {
                let blk = &cells.blocks[bi];
                if s0 == s1 || blk.key == pc.block {
                    continue;
                }
                if (0..3).any(|a| bmin[a] - mid[a] >= rad || mid[a] - bmax[a] >= rad) {
                    continue;
                }
                for c in &cells.raw[*s0..*s1] {
                    let d = [mid[0] - c.pos[0], mid[1] - c.pos[1], mid[2] - c.pos[2]];
                    if !(dot3(d, d).sqrt() < rad) {
                        continue;
                    }
                    let h = [0.5 * c.l + pad, 0.5 * c.m + pad, 0.5 * c.w + pad];
                    for i in 0..9 {
                        let tt = i as f64 / 8.0;
                        let mut rel = [0.0; 3];
                        for a in 0..3 {
                            rel[a] = (pc.p[a] + tt * (pc.q[a] - pc.p[a])) - c.pos[a];
                        }
                        if (0..3).all(|a| dot3(blk.e[a], rel).abs() < h[a]) {
                            pc.ok = false;
                            break 'blk;
                        }
                    }
                }
            }
        }
    }

    /// All pieces and links whose start lies in [lo, hi), with `ok`: both ends inside the wall and no conflict with a
    /// raw cell of another block.
    pub fn pieces_region(&self, lo: V3, hi: V3, cells: &CellsOut) -> Vec<Piece> {
        let keys = self.blocks_in(lo, hi, EDGE_MARGIN);
        let infos: Vec<Block> = keys.iter().map(|k| self.block_info(*k)).collect();
        let mut pcs = vec![];
        for b in &infos {
            self.pieces_block(b, lo, hi, &mut pcs);
        }
        for b in &infos {
            self.links_block(b, lo, hi, &mut pcs);
        }
        for pc in pcs.iter_mut() {
            pc.ok = self.inside(pc.p) && self.inside(pc.q);
        }
        self.conflicts(&mut pcs, cells);
        pcs
    }

    /// Red cells whose centre lies in [lo, hi): a string along every line, kept where the piece that contains the
    /// centre is valid. `pcs`: the pieces of the region [lo - delta, hi + delta).
    pub fn rbc_region(&self, lo: V3, hi: V3, pcs: &[Piece], rbc_len: f64) -> Vec<Red> {
        let p = self.p;
        let keys = self.blocks_in(lo, hi, EDGE_MARGIN);
        let s = p.rbc_spacing;
        let amp = p.rbc_jitter * 0.5 * (s - rbc_len);
        let valid: HashSet<[i64; 6]> =
            pcs.iter().filter(|c| c.kind == 0 && c.ok).map(|c| [c.block[0], c.block[1], c.block[2], c.m, c.j, c.ordn]).collect();
        let mut out = vec![];
        if valid.is_empty() {
            return out;
        }
        for k in keys {
            let b = self.block_info(k);
            for ln in self.block_lines(&b, lo, hi, 1.0) {
                let (tin, tout) = (ln.tin, ln.tout);
                if !((tout - tin) > rbc_len) {
                    continue;
                }
                let t0 = uniform(ln.vseed, 7) * s;
                let k0 = ((tin + 0.5 * rbc_len - t0) / s).ceil() as i64;
                for n in 0..p.rbc_nk as i64 {
                    let kk = k0 + n;
                    let rs = sub_seed(ln.vseed, kk);
                    let jit = (2.0 * uniform(rs, 0) - 1.0) * amp;
                    let t = (t0 + kk as f64 * s) + jit;
                    if !(t >= tin + 0.5 * rbc_len && t <= tout - 0.5 * rbc_len) {
                        continue;
                    }
                    let mut pos = [0.0; 3];
                    for a in 0..3 {
                        pos[a] = ln.p0[a] + t * b.e[0][a];
                    }
                    if !in_box(pos, lo, hi) {
                        continue;
                    }
                    let ordn = ((t / p.delta).floor() as i64).max((tin / p.delta).floor() as i64);
                    if !valid.contains(&[k[0], k[1], k[2], ln.m, ln.j, ordn]) {
                        continue;
                    }
                    if !self.inside(pos) {
                        continue;
                    }
                    out.push(Red { pos, axis: b.e[0], rs, vseed: ln.vseed });
                }
            }
        }
        out
    }

    // ------------------------------------------------------------------------------------------------------
    // level 3: laminae and capillary chains
    // ------------------------------------------------------------------------------------------------------
    pub fn laminae(&self, lo: V3, hi: V3, r_min_fraction: f64) -> Vec<Lamina> {
        let p = self.p;
        let keys = self.blocks_in(lo, hi, EDGE_MARGIN);
        let h = 0.5 * p.b;
        let mut out = vec![];
        for k in keys {
            let b = self.block_info(k);
            if !b.ok {
                continue;
            }
            let nz = b.rows.z.len();
            let zlo: Vec<f64> = b.rows.z.iter().map(|z| z - 0.5 * p.w0).collect();
            let zhi: Vec<f64> = b.rows.z.iter().map(|z| z + 0.5 * p.w0).collect();
            let n = b.e[2];
            // distinct labels N in ascending order: N is non-decreasing along the rows
            let mut r = 0;
            while r < nz {
                let lb = b.rows.n[r];
                let mut e = r;
                while e + 1 < nz && b.rows.n[e + 1] == lb {
                    e += 1;
                }
                let (first, last) = (r, e);
                r = e + 1;
                if first == 0 || last == nz - 1 {
                    continue;
                }
                let (a, bb) = (zlo[first], zhi[last]);
                let zm = 0.5 * (a + bb);
                let mut rad = h;
                for ax in 0..3 {
                    let na = n[ax].abs();
                    if na < 1.0 - 1e-12 {
                        rad = rad.min((h - (zm * n[ax]).abs()) / (1.0 - na * na).sqrt());
                    }
                }
                if rad < r_min_fraction * h {
                    continue;
                }
                let c = [b.c[0] + zm * n[0], b.c[1] + zm * n[1], b.c[2] + zm * n[2]];
                if !in_box(c, lo, hi) {
                    continue;
                }
                if !self.inside(c) {
                    continue;
                }
                out.push(Lamina { c, e: b.e, r: rad, t: bb - a, rows: last - first + 1, key: b.key, u: b.u, label: lb, seed3: b.seed3 });
            }
        }
        out
    }

    pub fn chains(&self, lo: V3, hi: V3, fraction: f64) -> Vec<Chain> {
        let keys = self.blocks_in(lo, hi, EDGE_MARGIN);
        let qlo = [lo[0] - EDGE_MARGIN, lo[1] - EDGE_MARGIN, lo[2] - EDGE_MARGIN];
        let qhi = [hi[0] + EDGE_MARGIN, hi[1] + EDGE_MARGIN, hi[2] + EDGE_MARGIN];
        let mut allpts: Vec<Vec<V3>> = vec![];
        let mut meta: Vec<(f64, u64)> = vec![];
        let mut t = Vec::with_capacity(self.p.node_max + 2);
        for k in keys {
            let b = self.block_info(k);
            for ln in self.block_lines(&b, qlo, qhi, fraction) {
                if !(uniform(ln.vseed, 1) < fraction) {
                    continue;
                }
                self.node_params(ln.tin, ln.tout, &mut t);
                let pts: Vec<V3> = t.iter().map(|tt| [ln.p0[0] + tt * b.e[0][0], ln.p0[1] + tt * b.e[0][1], ln.p0[2] + tt * b.e[0][2]]).collect();
                allpts.push(pts);
                meta.push((b.u, ln.vseed));
            }
        }
        let mut res = vec![];
        for (pts, (u, vseed)) in allpts.iter().zip(meta.iter()) {
            let ok = self.inside_points(pts);
            let mut start = 0;
            while start < pts.len() {
                if !ok[start] {
                    start += 1;
                    continue;
                }
                let mut end = start;
                while end + 1 < pts.len() && ok[end + 1] {
                    end += 1;
                }
                if end > start && in_box(pts[start], lo, hi) {
                    res.push(Chain { points: pts[start..=end].to_vec(), u: *u, vseed: *vseed });
                }
                start = end + 1;
            }
        }
        res
    }
}

/// Separating-axis test of two oriented boxes (`obb_overlap`): true where the open boxes intersect.
pub fn obb_overlap(ca: V3, aa: &[V3; 3], ha: V3, cb: V3, ab: &[V3; 3], hb: V3) -> bool {
    let d = [cb[0] - ca[0], cb[1] - ca[1], cb[2] - ca[2]];
    let mut axes: [V3; 15] = [[0.0; 3]; 15];
    for i in 0..3 {
        axes[i] = aa[i];
        axes[3 + i] = ab[i];
    }
    let mut n = 6;
    for i in 0..3 {
        for j in 0..3 {
            axes[n] = cross3(aa[i], ab[j]);
            n += 1;
        }
    }
    for ax in axes.iter() {
        let nn = dot3(*ax, *ax);
        if !(nn > 1e-18) {
            continue;
        }
        let ra = (ha[0] * dot3(aa[0], *ax).abs() + ha[1] * dot3(aa[1], *ax).abs()) + ha[2] * dot3(aa[2], *ax).abs();
        let rb = (hb[0] * dot3(ab[0], *ax).abs() + hb[1] * dot3(ab[1], *ax).abs()) + hb[2] * dot3(ab[2], *ax).abs();
        let dist = dot3(d, *ax).abs();
        if dist >= ra + rb {
            return false;
        }
    }
    true
}

// ------------------------------------------------------------------------------------------------------------------
// version 3: nuclei (heart_tissue.nuclei): heart.l4 draws them, heart.l5 keeps its organelles out of them
// ------------------------------------------------------------------------------------------------------------------
/// `uniform(cell seed, NUC_STREAM)` decides 1 or 2 nuclei (streams 0..2 are the cell length and rank).
pub const NUC_STREAM: u64 = 8;

/// The nucleus numbers of the L4 generator.json (version 3) and the mesh volume of the spheroid template.
#[derive(Clone, Debug)]
pub struct NucPar {
    pub mono: f64,
    pub frac: f64,
    pub aspect: f64,
    pub gap: f64,
    pub unit_vol: Vec<f64>,
    pub sph_vol: f64,
}

impl NucPar {
    pub fn from_spec(s: &GenSpec, sph_vol: f64) -> Result<NucPar, String> {
        for k in ["mononucleated_pct", "nucleus_volume_fraction_pct", "nucleus_aspect", "nucleus_gap_um"] {
            if !s.par.contains_key(k) {
                return Err(format!("generator {}: parameter {k} missing in generator.json", s.id));
            }
        }
        if !s.arr.contains_key("bin_unit_volume") {
            return Err(format!("generator {}: array parameter bin_unit_volume missing in generator.json", s.id));
        }
        Ok(NucPar {
            mono: s.p("mononucleated_pct") * 0.01,
            frac: s.p("nucleus_volume_fraction_pct") * 0.01,
            aspect: s.p("nucleus_aspect"),
            gap: s.p("nucleus_gap_um") * 1e-6,
            unit_vol: s.a("bin_unit_volume").to_vec(),
            sph_vol,
        })
    }
}

/// Nuclei of one cell, in cell-local coordinates (x along e0, centred): (n, full cross diameter d, full length, centres x).
/// As `heart_tissue.nuclei`.
#[derive(Clone, Copy, Debug)]
pub struct Nuclei {
    pub n: usize,
    pub d: f64,
    pub len: f64,
    pub x0: [f64; 2],
}

pub fn nuclei(np_: &NucPar, seed: u64, l: f64, m: f64, w: f64, bin: usize) -> Nuclei {
    let n = if crate::genseed::uniform(seed, NUC_STREAM) < np_.mono { 1usize } else { 2 };
    let vcell = ((np_.unit_vol[bin] * l) * m) * w;
    let vn = (np_.frac * vcell) / n as f64;
    let d = (vn / (np_.sph_vol * np_.aspect)).cbrt();
    let len = np_.aspect * d;
    let off = if n == 2 { 0.5 * len + 0.5 * np_.gap } else { 0.0 };
    Nuclei { n, d, len, x0: [-off, off] }
}
