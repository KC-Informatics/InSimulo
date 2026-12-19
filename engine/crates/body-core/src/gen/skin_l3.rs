//! Port of `generators/skin.l3.layers_and_appendages/generate.py`: millimetre skin architecture for a 2 mm tile (DEJ sheet,
//! follicles with sebaceous glands and arrector pili, eccrine glands, vascular plexus, subcutis lobules, mechanoreceptors).
use super::batch::{Batch, Prim, Tier};
use super::heart_tissue::{cross3, tile_box, V3};
use super::skin_tissue::*;
use super::{BodyQuery, GenInit, TileGenerator};
use crate::genseed::{uniform, LatticeSeed};
use crate::kcmath::sincos;
use serde_json::Value;

const SPECIES: &str = "human";
pub const GID: &str = FOLLICLE_GEN_ID;
pub const T_SEB: &str = "templates/sebaceous_lobe.glb";
pub const T_ADI: &str = "templates/adipocyte_lobule.glb";
pub const T_MEC: &str = "templates/mechanoreceptor.glb";

pub struct SkinL3 {
    pub edge: f64,
    pub patch_n: usize,
    pub ecc_cand: usize,
    pub global_seed: i64,
    pub state: Option<Value>,
}

pub fn make(i: &GenInit) -> Result<Box<dyn TileGenerator>, String> {
    Ok(Box::new(SkinL3::from_spec(i.spec)))
}

#[inline]
fn clipf(x: f64, lo: f64, hi: f64) -> f64 {
    f64::min(f64::max(x, lo), hi)
}
#[inline]
fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
#[inline]
fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
#[inline]
fn mul(s: f64, a: V3) -> V3 {
    [s * a[0], s * a[1], s * a[2]]
}
#[inline]
fn dot(a: V3, b: V3) -> f64 {
    ((0.0 + a[0] * b[0]) + a[1] * b[1]) + a[2] * b[2]
}

fn empty(prim: Prim, template: Option<&str>, tier: Tier, name: &str) -> Batch {
    let mut b = Batch::new(prim, template, tier, SPECIES, None);
    b.kind = Some(name.into());
    b
}

/// Subsurface point pushed back inside (signed distance <= -min_depth) along the normal.
fn clamp_inside(sk: &dyn SkinQuery, p: V3, n: V3, min_depth: f64) -> V3 {
    let sd = sk.sd(p);
    if sd > -min_depth {
        let k = sd + min_depth;
        [p[0] - k * n[0], p[1] - k * n[1], p[2] - k * n[2]]
    } else {
        p
    }
}

fn push_pt(b: &mut Batch, p: V3, corner: V3, r: f64) {
    b.points.extend_from_slice(&[(p[0] - corner[0]) as f32, (p[1] - corner[1]) as f32, (p[2] - corner[2]) as f32, r as f32]);
}

fn push_tube_start(b: &mut Batch) {
    b.index.push((b.points.len() / 4) as u32);
}

fn push_params(b: &mut Batch, a: f64, bb: f64, c: f64, d: f64) {
    b.params.extend_from_slice(&[a as f32, bb as f32, c as f32, d as f32]);
}

fn push_rows(b: &mut Batch, t: [f64; 12]) {
    for v in t {
        b.transforms.push(v as f32);
    }
}

impl SkinL3 {
    pub fn from_spec(s: &super::spec::GenSpec) -> SkinL3 {
        SkinL3 { edge: s.tile_edge_m, patch_n: s.p("dej_patch_grid_n") as usize, ecc_cand: s.p("eccrine_candidates_per_cell") as usize, global_seed: 0, state: None }
    }

    fn dej_sheets(&self, sk: &dyn SkinQuery, lo: V3, hi: V3, corner: V3, params: &SkinParams) -> Batch {
        let mut b = empty(Prim::Sheet, None, Tier::Measured, "dej_sheet");
        let spacing = 0.001;
        let n_ = self.patch_n;
        let cand = surface_lattice_candidates(sk, lo, hi, spacing, GID, 3, self.global_seed, 1, 2);
        let step = 1.0 / (n_ - 1) as f64;
        let uv: Vec<f64> = (0..n_).map(|i| if i == n_ - 1 { 0.5 } else { i as f64 * step + -0.5 }).collect();
        // local triangle topology of one patch
        let mut tris: Vec<u32> = vec![];
        for r in 0..n_ - 1 {
            for c in 0..n_ - 1 {
                let v0 = (r * n_ + c) as u32;
                let v1 = v0 + 1;
                let v2 = v0 + n_ as u32;
                let v3 = v2 + 1;
                tris.extend_from_slice(&[v0, v1, v3, v0, v3, v2]);
            }
        }
        let nv = n_ * n_;
        for c in &cand {
            let sp = site_props(c.site, params);
            let first = (b.points.len() / 4) as u32;
            for r in 0..n_ {
                for cc in 0..n_ {
                    let (pu, pv) = (uv[r], uv[cc]);
                    let a = pu * spacing;
                    let bb = pv * spacing;
                    let flat = [
                        c.pos[0] + a * c.u[0] + bb * c.v[0],
                        c.pos[1] + a * c.u[1] + bb * c.v[1],
                        c.pos[2] + a * c.u[2] + bb * c.v[2],
                    ];
                    let sd_f = sk.sd(flat);
                    let n_f = sk.normal(flat);
                    let surf = [flat[0] - sd_f * n_f[0], flat[1] - sd_f * n_f[1], flat[2] - sd_f * n_f[2]];
                    let off = dej_offset(surf, sp.rete_amp_m, sp.rete_sp_m);
                    let dej_d = f64::max(sp.sc_m + 12e-6, sp.epi_m - off);
                    let q = [surf[0] - dej_d * n_f[0], surf[1] - dej_d * n_f[1], surf[2] - dej_d * n_f[2]];
                    b.points.extend_from_slice(&[(q[0] - corner[0]) as f32, (q[1] - corner[1]) as f32, (q[2] - corner[2]) as f32, 0.0]);
                }
            }
            for t in &tris {
                b.index.push(t + first);
            }
            push_params(&mut b, c.site as f64, sp.epi_m * 1e3, first as f64, nv as f64);
            b.rank.push(uniform(c.seed, 20));
            b.count += 1;
        }
        b
    }

    fn follicle_complex(&self, sk: &dyn SkinQuery, fol: &[Follicle], corner: V3) -> (Batch, Batch, Batch) {
        let mut b_fol = empty(Prim::Tube, None, Tier::Measured, "hair_follicle");
        let mut b_seb = empty(Prim::Mesh, Some(T_SEB), Tier::Illustrative, "sebaceous_gland");
        let mut b_apm = empty(Prim::Tube, None, Tier::Illustrative, "arrector_pili");
        let ts = [0.0, 0.12, 0.35, 0.62, 0.86, 1.0];
        let rad_mult = [0.85, 1.05, 1.15, 1.25, 1.60, 1.45];
        for f in fol {
            let sin_t = f64::max(dot(f.exit_dir, f.nrm), 0.25);
            let axis_len = f64::min(f.bulb_m / sin_t, f.bulb_m * 2.2);
            let in_dir = [-f.exit_dir[0], -f.exit_dir[1], -f.exit_dir[2]];
            let sheath_r = f64::max(0.85 * f.diam_m, 22e-6);
            push_tube_start(&mut b_fol);
            for k in 0..6 {
                let w = axis_len * ts[k];
                let p = [f.pos[0] + w * in_dir[0], f.pos[1] + w * in_dir[1], f.pos[2] + w * in_dir[2]];
                push_pt(&mut b_fol, p, corner, sheath_r * rad_mult[k]);
            }
            push_params(&mut b_fol, f.site as f64, f.hair_melanin, if f.is_term { 1.0 } else { 0.0 }, f.bulb_m * 1e3);
            b_fol.rank.push(f.rank);
            b_fol.count += 1;
        }
        for f in fol {
            if !(f.seb_scale > 0.0) {
                continue;
            }
            let in_dir = [-f.exit_dir[0], -f.exit_dir[1], -f.exit_dir[2]];
            let sin_t = f64::max(dot(f.exit_dir, f.nrm), 0.25);
            let al = f64::min(f.bulb_m / sin_t, f.bulb_m * 2.2);
            let u_sz = 0.82 + 0.36 * uniform(f.seed, 40);
            let g_size = (if f.is_term { 260e-6 } else { 175e-6 }) * f.seb_scale * u_sz;
            let attach = f64::min(0.32 * al, f.epi_m + 0.55 * f.dermis_m);
            let raw = add(add(f.pos, mul(attach, in_dir)), mul(0.65 * g_size, f.lie_dir));
            let g_pos = clamp_inside(sk, raw, f.nrm, 0.00010);
            let mut ey = cross3(f.nrm, f.lie_dir);
            let eyn = norm_sq(ey).sqrt();
            let d = f64::max(eyn, 1e-12);
            ey = [ey[0] / d, ey[1] / d, ey[2] / d];
            let t = make_transform_rows(sub(g_pos, corner), f.lie_dir, ey, f.nrm, [g_size, g_size * 0.85, g_size * 0.75]);
            push_rows(&mut b_seb, t);
            push_params(&mut b_seb, f.site as f64, f.seb_scale, if f.is_term { 1.0 } else { 0.0 }, 0.0);
            b_seb.rank.push(uniform(f.seed, 41));
            b_seb.count += 1;
        }
        for f in fol {
            if !(f.is_term && f.site != 2 && f.site != 3 && f.seb_scale > 0.0) {
                continue;
            }
            let in_dir = [-f.exit_dir[0], -f.exit_dir[1], -f.exit_dir[2]];
            let sin_t = f64::max(dot(f.exit_dir, f.nrm), 0.25);
            let al = f64::min(f.bulb_m / sin_t, f.bulb_m * 2.2);
            let p0 = clamp_inside(sk, add(f.pos, mul(0.48 * al, in_dir)), f.nrm, 0.00008);
            let ins_d = f64::min(f.epi_m + 0.14 * f.dermis_m, 0.25 * al);
            let p2 = clamp_inside(sk, add(sub(f.pos, mul(ins_d, f.nrm)), mul(0.00042, f.lie_dir)), f.nrm, 0.00008);
            let mid = mul(0.5, add(p0, p2));
            let p1 = clamp_inside(sk, add(mid, mul(0.00005, f.lie_dir)), f.nrm, 0.00008);
            let rad = 28e-6 + 14e-6 * uniform(f.seed, 42);
            push_tube_start(&mut b_apm);
            for p in [p0, p1, p2] {
                push_pt(&mut b_apm, p, corner, rad);
            }
            push_params(&mut b_apm, f.site as f64, 1.0, 0.0, 0.0);
            b_apm.rank.push(uniform(f.seed, 43));
            b_apm.count += 1;
        }
        (b_fol, b_seb, b_apm)
    }

    fn eccrine(&self, sk: &dyn SkinQuery, lo: V3, hi: V3, corner: V3, params: &SkinParams) -> Batch {
        let mut b = empty(Prim::Tube, None, Tier::Measured, "eccrine_gland");
        let spacing = 0.001;
        let cand = surface_lattice_candidates(sk, lo, hi, spacing, GID, 4, self.global_seed, self.ecc_cand, 2);
        let cap_cm2 = self.ecc_cand as f64 / ((spacing * 100.0) * (spacing * 100.0));
        let d_fracs = [0.0, 0.45, 0.95, 0.35, 0.65, 0.88, 0.93, 0.97, 1.00, 0.96];
        let ang_off = [0.0, 2.2, 4.4, 4.6, 4.8, 5.2, 6.8, 8.6, 10.4, 12.2];
        for c in &cand {
            let sp = site_props(c.site, params);
            if !(uniform(c.seed, 10) < clipf(sp.ecc_cm2 / cap_cm2, 0.0, 1.0)) {
                continue;
            }
            let is_apo = sp.apocrine > 0.5 && uniform(c.seed, 11) < 0.35;
            let mut coil_d = sp.epi_m + sp.dermis_m * (0.78 + 0.22 * uniform(c.seed, 12)) + if is_apo { 0.18 * sp.subcutis_m } else { 0.05 * sp.subcutis_m };
            coil_d = f64::min(coil_d, sp.epi_m + sp.dermis_m + 0.65 * sp.subcutis_m);
            let ph0 = 6.283185307179586 * uniform(c.seed, 13);
            let mut depths = [0.0f64; 10];
            depths[1] = 0.45 * sp.epi_m;
            depths[2] = 0.95 * sp.epi_m;
            for j in 3..10 {
                depths[j] = sp.epi_m + d_fracs[j] * f64::max(coil_d - sp.epi_m, 150e-6);
            }
            let coil_rad = if is_apo { 175e-6 } else { 105e-6 };
            let lat_r = [0.0, 22e-6, 22e-6, 12e-6, 18e-6, 28e-6, coil_rad * 0.75, coil_rad, coil_rad * 0.85, coil_rad * 0.45];
            push_tube_start(&mut b);
            for j in 0..10 {
                let (sn, cs) = sincos(ph0 + ang_off[j]);
                let a = lat_r[j] * cs;
                let bb = lat_r[j] * sn;
                let p = [
                    c.pos[0] - depths[j] * c.nrm[0] + a * c.u[0] + bb * c.v[0],
                    c.pos[1] - depths[j] * c.nrm[1] + a * c.u[1] + bb * c.v[1],
                    c.pos[2] - depths[j] * c.nrm[2] + a * c.u[2] + bb * c.v[2],
                ];
                let r = if j < 3 { 16e-6 } else if j < 6 { 20e-6 } else if is_apo { 68e-6 } else { 36e-6 };
                push_pt(&mut b, p, corner, r);
            }
            push_params(&mut b, c.site as f64, if is_apo { 1.0 } else { 0.0 }, coil_d * 1e3, 0.0);
            b.rank.push(uniform(c.seed, 14));
            b.count += 1;
        }
        b
    }

    fn vascular(&self, sk: &dyn SkinQuery, lo: V3, hi: V3, corner: V3, params: &SkinParams) -> Batch {
        let mut deep = Batch::new(Prim::Tube, None, Tier::Measured, SPECIES, None);
        let mut sup = Batch::new(Prim::Tube, None, Tier::Measured, SPECIES, None);
        let mut con = Batch::new(Prim::Tube, None, Tier::Measured, SPECIES, None);
        let mut lop = Batch::new(Prim::Tube, None, Tier::Measured, SPECIES, None);
        let spacing = 0.001;
        let cand = surface_lattice_candidates(sk, lo, hi, spacing, GID, 5, self.global_seed, 1, 2);
        for c in &cand {
            let sp = site_props(c.site, params);
            let deep_d = sp.epi_m + 0.95 * sp.dermis_m;
            let ang1 = 6.283185307179586 * uniform(c.seed, 10);
            let (sn1, cs1) = sincos(ang1);
            let d_hor = [cs1 * c.u[0] + sn1 * c.v[0], cs1 * c.u[1] + sn1 * c.v[1], cs1 * c.u[2] + sn1 * c.v[2]];
            let d_perp = [-sn1 * c.u[0] + cs1 * c.v[0], -sn1 * c.u[1] + cs1 * c.v[1], -sn1 * c.u[2] + cs1 * c.v[2]];
            let p_deep = sub(c.pos, mul(deep_d, c.nrm));
            push_tube_start(&mut deep);
            for p in [
                clamp_inside(sk, sub(p_deep, mul(0.00055, d_hor)), c.nrm, 0.00010),
                clamp_inside(sk, add(p_deep, mul(0.00008, d_perp)), c.nrm, 0.00010),
                clamp_inside(sk, add(p_deep, mul(0.00055, d_hor)), c.nrm, 0.00010),
            ] {
                push_pt(&mut deep, p, corner, 38e-6);
            }
            push_params(&mut deep, c.site as f64, 0.0, deep_d * 1e3, 0.0);
            deep.rank.push(uniform(c.seed, 11));
            deep.count += 1;
        }
        for c in &cand {
            let sp = site_props(c.site, params);
            let sup_d = f64::min(0.0011, sp.epi_m + 0.28 * sp.dermis_m);
            let ang1 = 6.283185307179586 * uniform(c.seed, 10);
            let ang2 = ang1 + 1.15;
            let (sn2, cs2) = sincos(ang2);
            let s_hor = [cs2 * c.u[0] + sn2 * c.v[0], cs2 * c.u[1] + sn2 * c.v[1], cs2 * c.u[2] + sn2 * c.v[2]];
            let p_sup = sub(c.pos, mul(sup_d, c.nrm));
            push_tube_start(&mut sup);
            for p in [
                clamp_inside(sk, sub(p_sup, mul(0.00055, s_hor)), c.nrm, 0.00008),
                clamp_inside(sk, p_sup, c.nrm, 0.00008),
                clamp_inside(sk, add(p_sup, mul(0.00055, s_hor)), c.nrm, 0.00008),
            ] {
                push_pt(&mut sup, p, corner, 18e-6);
            }
            push_params(&mut sup, c.site as f64, 2.0, sup_d * 1e3, 0.0);
            sup.rank.push(uniform(c.seed, 12));
            sup.count += 1;
        }
        for c in &cand {
            if !(uniform(c.seed, 13) < 0.50) {
                continue;
            }
            let sp = site_props(c.site, params);
            let sup_d = f64::min(0.0011, sp.epi_m + 0.28 * sp.dermis_m);
            let deep_d = sp.epi_m + 0.95 * sp.dermis_m;
            let ang1 = 6.283185307179586 * uniform(c.seed, 10);
            let (sn1, cs1) = sincos(ang1);
            let d_perp = [-sn1 * c.u[0] + cs1 * c.v[0], -sn1 * c.u[1] + cs1 * c.v[1], -sn1 * c.u[2] + cs1 * c.v[2]];
            let p_deep = sub(c.pos, mul(deep_d, c.nrm));
            let p_sup = sub(c.pos, mul(sup_d, c.nrm));
            let c0 = sub(p_deep, corner);
            let c2 = sub(p_sup, corner);
            let c1 = add(mul(0.5, add(c0, c2)), mul(0.00010, d_perp));
            push_tube_start(&mut con);
            for p in [c0, c1, c2] {
                push_pt(&mut con, p, [0.0; 3], 24e-6);
            }
            push_params(&mut con, c.site as f64, 1.0, 0.5 * (deep_d + sup_d) * 1e3, 0.0);
            con.rank.push(uniform(c.seed, 14));
            con.count += 1;
        }
        let pap = papillae_in_box(sk, lo, hi, params, self.global_seed);
        for p in &pap {
            let ang = 6.283185307179586 * uniform(p.seed, 20);
            let (sn, cs) = sincos(ang);
            let ldir = [cs * p.u[0] + sn * p.v[0], cs * p.u[1] + sn * p.v[1], cs * p.u[2] + sn * p.v[2]];
            let half_w = 14e-6;
            let mid_d = 0.5 * (p.top_depth_m + p.base_depth_m);
            let q0 = sub(sub(sub(p.pos, mul(p.base_depth_m, p.nrm)), mul(half_w, ldir)), corner);
            let q1 = sub(sub(sub(p.pos, mul(mid_d, p.nrm)), mul(0.75 * half_w, ldir)), corner);
            let q2 = sub(sub(p.pos, mul(p.top_depth_m, p.nrm)), corner);
            let q3 = sub(add(sub(p.pos, mul(mid_d, p.nrm)), mul(0.75 * half_w, ldir)), corner);
            let q4 = sub(add(sub(p.pos, mul(p.base_depth_m, p.nrm)), mul(half_w, ldir)), corner);
            push_tube_start(&mut lop);
            for q in [q0, q1, q2, q3, q4] {
                push_pt(&mut lop, q, [0.0; 3], p.loop_rad_m);
            }
            push_params(&mut lop, p.site as f64, 3.0, p.top_depth_m * 1e3, 0.0);
            lop.rank.push(p.rank);
            lop.count += 1;
        }
        let mut out = empty(Prim::Tube, None, Tier::Measured, "vascular_plexus");
        for part in [deep, sup, con, lop] {
            let off = (out.points.len() / 4) as u32;
            out.index.extend(part.index.iter().map(|i| i + off));
            out.points.extend_from_slice(&part.points);
            out.params.extend_from_slice(&part.params);
            out.rank.extend_from_slice(&part.rank);
            out.count += part.count;
        }
        out
    }

    fn subcutis(&self, sk: &dyn SkinQuery, lo: V3, hi: V3, corner: V3, params: &SkinParams) -> Batch {
        let mut b = empty(Prim::Mesh, Some(T_ADI), Tier::Measured, "subcutis_lobule");
        let spacing = 0.0016;
        let mut i0 = [0i64; 3];
        let mut i1 = [0i64; 3];
        for a in 0..3 {
            i0[a] = (lo[a] / spacing).floor() as i64 - 1;
            i1[a] = (hi[a] / spacing).floor() as i64 + 2;
        }
        let ls = LatticeSeed::new(self.global_seed, GID, STRUCTURE_ID, 6);
        for i in i0[0]..i1[0] {
            for j in i0[1]..i1[1] {
                for k in i0[2]..i1[2] {
                    let seed = ls.cell(i, j, k);
                    let p = [
                        (i as f64 + 0.15 + 0.70 * uniform(seed, 0)) * spacing,
                        (j as f64 + 0.15 + 0.70 * uniform(seed, 1)) * spacing,
                        (k as f64 + 0.15 + 0.70 * uniform(seed, 2)) * spacing,
                    ];
                    if !(p[0] >= lo[0] && p[0] < hi[0] && p[1] >= lo[1] && p[1] < hi[1] && p[2] >= lo[2] && p[2] < hi[2]) {
                        continue;
                    }
                    let depth = -sk.sd(p);
                    let site = sk.site(p);
                    let sp = site_props(site, params);
                    let sub_top = sp.epi_m + sp.dermis_m + 0.00035;
                    let sub_bot = sp.epi_m + sp.dermis_m + sp.subcutis_m;
                    if !(site > 0 && depth >= sub_top && depth <= sub_bot && sp.subcutis_m >= 0.0008) {
                        continue;
                    }
                    let nrm = sk.normal(p);
                    let (u, v) = tangent_frame(nrm);
                    let ang = 6.283185307179586 * uniform(seed, 3);
                    let (sn, cs) = sincos(ang);
                    let ex = [cs * u[0] + sn * v[0], cs * u[1] + sn * v[1], cs * u[2] + sn * v[2]];
                    let ey = [-sn * u[0] + cs * v[0], -sn * u[1] + cs * v[1], -sn * u[2] + cs * v[2]];
                    let mut diam = 0.00125 + 0.00055 * uniform(seed, 4);
                    diam = f64::min(diam, 0.85 * sp.subcutis_m);
                    push_rows(&mut b, make_transform_rows(sub(p, corner), ex, ey, nrm, [diam, diam * 0.92, diam * 0.72]));
                    push_params(&mut b, site as f64, depth * 1e3, sp.subcutis_m * 1e3, 0.0);
                    b.rank.push(uniform(seed, 5));
                    b.count += 1;
                }
            }
        }
        b
    }

    fn mechano(&self, sk: &dyn SkinQuery, lo: V3, hi: V3, corner: V3, params: &SkinParams) -> Batch {
        let mut b = empty(Prim::Mesh, Some(T_MEC), Tier::Measured, "mechanoreceptor");
        let spacing = 0.001;
        let cand = surface_lattice_candidates(sk, lo, hi, spacing, GID, 7, self.global_seed, 1, 2);
        let cap_cm2 = 1.0 / ((spacing * 100.0) * (spacing * 100.0));
        for c in &cand {
            let sp = site_props(c.site, params);
            if !(uniform(c.seed, 10) < clipf(sp.mech_cm2 / cap_cm2, 0.0, 1.0)) {
                continue;
            }
            let is_pac = uniform(c.seed, 11) < 0.20;
            let depth = if is_pac { sp.epi_m + 0.85 * sp.dermis_m + 0.15 * f64::min(sp.subcutis_m, 0.002) } else { sp.epi_m + 0.09 * sp.dermis_m };
            let mpos = clamp_inside(sk, sub(c.pos, mul(depth, c.nrm)), c.nrm, 0.00006);
            let length = (if is_pac { 420e-6 } else { 120e-6 }) * (0.85 + 0.30 * uniform(c.seed, 12));
            let width = if is_pac { 240e-6 } else { 55e-6 };
            let (ex, ey, ez) = if is_pac { (c.u, c.v, c.nrm) } else { (c.nrm, c.u, c.v) };
            push_rows(&mut b, make_transform_rows(sub(mpos, corner), ex, ey, ez, [length, width, width]));
            push_params(&mut b, c.site as f64, if is_pac { 1.0 } else { 0.0 }, depth * 1e3, 0.0);
            b.rank.push(uniform(c.seed, 13));
            b.count += 1;
        }
        b
    }

    pub fn region(&self, body: &dyn BodyQuery, lo: V3, hi: V3, corner: V3) -> Vec<Batch> {
        let empties = || {
            vec![
                empty(Prim::Sheet, None, Tier::Measured, "dej_sheet"),
                empty(Prim::Tube, None, Tier::Measured, "hair_follicle"),
                empty(Prim::Mesh, Some(T_SEB), Tier::Illustrative, "sebaceous_gland"),
                empty(Prim::Tube, None, Tier::Illustrative, "arrector_pili"),
                empty(Prim::Tube, None, Tier::Measured, "eccrine_gland"),
                empty(Prim::Tube, None, Tier::Measured, "vascular_plexus"),
                empty(Prim::Mesh, Some(T_ADI), Tier::Measured, "subcutis_lobule"),
                empty(Prim::Mesh, Some(T_MEC), Tier::Measured, "mechanoreceptor"),
            ]
        };
        let sk = match body.skin() {
            Some(s) => s,
            None => return empties(),
        };
        if !sk.may_have_skin(lo, hi, 0.018, 0.002) {
            return empties();
        }
        let params = SkinParams::parse(self.state.as_ref(), sk.male());
        let b_dej = self.dej_sheets(sk, lo, hi, corner, &params);
        let fol = follicles_in_box(sk, lo, hi, &params, self.global_seed);
        let (b_fol, b_seb, b_apm) = self.follicle_complex(sk, &fol, corner);
        let b_ecc = self.eccrine(sk, lo, hi, corner, &params);
        let b_vas = self.vascular(sk, lo, hi, corner, &params);
        let b_sub = self.subcutis(sk, lo, hi, corner, &params);
        let b_mec = self.mechano(sk, lo, hi, corner, &params);
        vec![b_dej, b_fol, b_seb, b_apm, b_ecc, b_vas, b_sub, b_mec]
    }
}

impl TileGenerator for SkinL3 {
    fn set_global_seed(&mut self, seed: i64) {
        self.global_seed = seed;
    }
    fn generate(&self, body: &dyn BodyQuery, tile: [i64; 3]) -> Vec<Batch> {
        let (lo, hi) = tile_box(tile, self.edge);
        self.region(body, lo, hi, lo)
    }
}
