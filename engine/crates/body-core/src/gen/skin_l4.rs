//! Port of `generators/skin.l4.epidermis_cells/generate.py`: cellular epidermis and dermal papillae for a 160 um tile
//! (basement membrane, capillary loops with red cells, melanocytes, Langerhans cells and the four keratinocyte layers).
//! Every surface lattice searches the surface box of the 8 tile corners and keeps each cell by its own anchor in [lo, hi),
//! so neighbouring tiles partition the cells exactly.
use super::batch::{Batch, Prim, Tier};
use super::heart_tissue::{cross3, tile_box, V3};
use super::skin_tissue::*;
use super::{BodyQuery, GenInit, TileGenerator};
use crate::genseed::{splitmix64, uniform};
use crate::kcmath::{sincos, PI};
use serde_json::Value;

const SPECIES: &str = "human";
pub const GID: &str = PAPILLA_GEN_ID;
pub const T_MEL: &str = "templates/melanocyte_dendritic.glb";
pub const T_LAN: &str = "templates/langerhans_dendritic.glb";
pub const T_BAS: &str = "templates/keratinocyte_cuboidal.glb";
pub const T_SPI: &str = "templates/keratinocyte_polyhedral.glb";
pub const T_SQU: &str = "templates/keratinocyte_squame.glb";
pub const T_RBC: &str = "templates/rbc_bullet.glb";

pub struct SkinL4 {
    pub edge: f64,
    pub bm_n: usize,
    pub max_sc_tiers: i64,
    pub rbc_vol_m3: f64,
    pub rbc_scale: f64,
    /// sexed dermal papillary capillary red cell speed [female, male] (m/s)
    pub rbc_v: [f64; 2],
    pub global_seed: i64,
    pub state: Option<Value>,
}

pub fn make(i: &GenInit) -> Result<Box<dyn TileGenerator>, String> {
    Ok(Box::new(SkinL4::from_spec(i.spec)))
}

#[inline]
fn clipf(x: f64, lo: f64, hi: f64) -> f64 {
    f64::min(f64::max(x, lo), hi)
}
#[inline]
fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
#[inline]
fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
#[inline]
fn mul(s: f64, a: V3) -> V3 {
    [s * a[0], s * a[1], s * a[2]]
}
#[inline]
fn in_box(p: V3, lo: V3, hi: V3) -> bool {
    p[0] >= lo[0] && p[0] < hi[0] && p[1] >= lo[1] && p[1] < hi[1] && p[2] >= lo[2] && p[2] < hi[2]
}
fn empty(prim: Prim, template: Option<&str>, name: &str) -> Batch {
    let mut b = Batch::new(prim, template, Tier::Measured, SPECIES, None);
    b.kind = Some(name.into());
    b
}
fn push_params(b: &mut Batch, a: f64, bb: f64, c: f64, d: f64) {
    b.params.extend_from_slice(&[a as f32, bb as f32, c as f32, d as f32]);
}
fn push_rows(b: &mut Batch, t: [f64; 12]) {
    for v in t {
        b.transforms.push(v as f32);
    }
}
fn push_pt(b: &mut Batch, p: V3, corner: V3, r: f64) {
    b.points.extend_from_slice(&[(p[0] - corner[0]) as f32, (p[1] - corner[1]) as f32, (p[2] - corner[2]) as f32, r as f32]);
}

/// Project the 8 corners of [lo, hi) onto signed_distance = 0 ONCE per tile; each lattice inflates by its own margin.
fn surface_projected_bounds(sk: &dyn SkinQuery, lo: V3, hi: V3) -> (V3, V3) {
    let c8 = [
        [lo[0], lo[1], lo[2]], [hi[0], lo[1], lo[2]], [lo[0], hi[1], lo[2]], [hi[0], hi[1], lo[2]],
        [lo[0], lo[1], hi[2]], [hi[0], lo[1], hi[2]], [lo[0], hi[1], hi[2]], [hi[0], hi[1], hi[2]],
    ];
    let mut mn = [f64::INFINITY; 3];
    let mut mx = [f64::NEG_INFINITY; 3];
    for c in c8 {
        let sd = sk.sd(c);
        let n = sk.normal(c);
        let mut p = [c[0] - sd * n[0], c[1] - sd * n[1], c[2] - sd * n[2]];
        let sd2 = sk.sd(p);
        let n2 = sk.normal(p);
        p = [p[0] - sd2 * n2[0], p[1] - sd2 * n2[1], p[2] - sd2 * n2[2]];
        for a in 0..3 {
            mn[a] = f64::min(mn[a], p[a]);
            mx[a] = f64::max(mx[a], p[a]);
        }
    }
    (mn, mx)
}

#[inline]
fn inflate_box(b: (V3, V3), margin: f64) -> (V3, V3) {
    ([b.0[0] - margin, b.0[1] - margin, b.0[2] - margin], [b.1[0] + margin, b.1[1] + margin, b.1[2] + margin])
}

fn surf_points(sk: &dyn SkinQuery, proj: (V3, V3), spacing: f64, lattice: i64, gs: i64) -> Vec<Cand> {
    let m = f64::max(2.5 * spacing, 45e-6);
    let (s_lo, s_hi) = inflate_box(proj, m);
    surface_lattice_candidates(sk, s_lo, s_hi, spacing, GID, lattice, gs, 1, 1)
}

fn dej_depth(pos: V3, sp: &Props) -> f64 {
    let off = dej_offset(pos, sp.rete_amp_m, sp.rete_sp_m);
    f64::max(sp.sc_m + 16e-6, sp.epi_m - off)
}

fn random_tangent_axes(u: V3, v: V3, seed: u64, stream: u64) -> (V3, V3) {
    let ang = 6.283185307179586 * uniform(seed, stream);
    let (sn, cs) = sincos(ang);
    (
        [cs * u[0] + sn * v[0], cs * u[1] + sn * v[1], cs * u[2] + sn * v[2]],
        [-sn * u[0] + cs * v[0], -sn * u[1] + cs * v[1], -sn * u[2] + cs * v[2]],
    )
}

impl SkinL4 {
    pub fn from_spec(s: &super::spec::GenSpec) -> SkinL4 {
        let rbc_vol_m3 = s.p("rbc_volume_um3") * 1e-18;
        let unit = s.p("rbc_template_volume_unit");
        let rbc_v = match s.arr.get("rbc_speed_m_s") {
            Some(a) if a.len() >= 2 => [a[0], a[1]],
            Some(a) if a.len() == 1 => [a[0], a[0]],
            _ => [6.03e-4, 5.31e-4], // skin_papillary from data/routes/tissue/capillary_speeds.json
        };
        SkinL4 {
            edge: s.tile_edge_m,
            bm_n: s.p("bm_patch_grid_n") as usize,
            max_sc_tiers: s.p("max_drawn_corneocyte_tiers") as i64,
            rbc_vol_m3,
            rbc_scale: (rbc_vol_m3 / unit).powf(1.0 / 3.0),
            rbc_v,
            global_seed: 0,
            state: None,
        }
    }

    fn basement(&self, sk: &dyn SkinQuery, proj: (V3, V3), lo: V3, hi: V3, corner: V3, params: &SkinParams) -> Batch {
        let mut b = empty(Prim::Sheet, None, "basement_membrane");
        let spacing = 80e-6;
        let cand = surf_points(sk, proj, spacing, 1, self.global_seed);
        let n_ = self.bm_n;
        let step = 1.0 / (n_ - 1) as f64;
        let uv: Vec<f64> = (0..n_).map(|i| if i == n_ - 1 { 0.5 } else { i as f64 * step + -0.5 }).collect();
        let mut tris: Vec<u32> = vec![];
        for r in 0..n_ - 1 {
            for c in 0..n_ - 1 {
                let v0 = (r * n_ + c) as u32;
                let (v1, v2) = (v0 + 1, v0 + n_ as u32);
                let v3 = v2 + 1;
                tris.extend_from_slice(&[v0, v1, v3, v0, v3, v2]);
            }
        }
        let nv = n_ * n_;
        for c in &cand {
            let sp = site_props(c.site, params);
            let dd = dej_depth(c.pos, &sp);
            let center = sub(c.pos, mul(dd, c.nrm));
            if !in_box(center, lo, hi) {
                continue;
            }
            let first = (b.points.len() / 4) as u32;
            for r in 0..n_ {
                for cc in 0..n_ {
                    let a = uv[r] * spacing;
                    let bb = uv[cc] * spacing;
                    let flat = [
                        c.pos[0] + a * c.u[0] + bb * c.v[0],
                        c.pos[1] + a * c.u[1] + bb * c.v[1],
                        c.pos[2] + a * c.u[2] + bb * c.v[2],
                    ];
                    let sd_f = sk.sd(flat);
                    let n_f = sk.normal(flat);
                    let surf = [flat[0] - sd_f * n_f[0], flat[1] - sd_f * n_f[1], flat[2] - sd_f * n_f[2]];
                    let d2 = f64::max(sp.sc_m + 16e-6, sp.epi_m - dej_offset(surf, sp.rete_amp_m, sp.rete_sp_m));
                    let q = [surf[0] - d2 * n_f[0], surf[1] - d2 * n_f[1], surf[2] - d2 * n_f[2]];
                    b.points.extend_from_slice(&[(q[0] - corner[0]) as f32, (q[1] - corner[1]) as f32, (q[2] - corner[2]) as f32, 0.0]);
                }
            }
            for t in &tris {
                b.index.push(t + first);
            }
            push_params(&mut b, c.site as f64, sp.rete_amp_m * 1e6, first as f64, nv as f64);
            b.rank.push(uniform(c.seed, 20));
            b.count += 1;
        }
        b
    }

    fn capillary_and_rbc(&self, sk: &dyn SkinQuery, proj: (V3, V3), lo: V3, hi: V3, corner: V3, params: &SkinParams) -> (Batch, Batch) {
        let mut cap = empty(Prim::Tube, None, "papillary_capillary");
        let mut rbc = empty(Prim::Mesh, Some(T_RBC), "rbc_bullet");
        let (s_lo, s_hi) = inflate_box(proj, f64::max(2.5 * PAPILLA_SPACING_M, 120e-6));
        let pap = papillae_in_box(sk, s_lo, s_hi, params, self.global_seed);
        let tw = [-1.0, -0.90, -0.55, 0.0, 0.55, 0.90, 1.0];
        let td = [1.0, 0.55, 0.14, 0.0, 0.14, 0.55, 1.0];
        let hct = params.haematocrit;
        let v_base = if sk.male() { self.rbc_v[1] } else { self.rbc_v[0] };
        for p in &pap {
            let apex = sub(p.pos, mul(p.top_depth_m, p.nrm));
            if !in_box(apex, lo, hi) {
                continue;
            }
            let ang = 6.283185307179586 * uniform(p.seed, 20);
            let (sn, cs) = sincos(ang);
            let ldir = [cs * p.u[0] + sn * p.v[0], cs * p.u[1] + sn * p.v[1], cs * p.u[2] + sn * p.v[2]];
            let half_w = 14e-6;
            let h_span = p.base_depth_m - p.top_depth_m;
            let mut poly = [[0.0f64; 3]; 7];
            for k in 0..7 {
                let a = p.top_depth_m + h_span * td[k];
                let w = half_w * tw[k];
                let q = sub(p.pos, mul(a, p.nrm));
                poly[k] = add(q, mul(w, ldir));
            }
            cap.index.push((cap.points.len() / 4) as u32);
            for k in 0..7 {
                push_pt(&mut cap, poly[k], corner, p.loop_rad_m);
                cap.o2_coord.push([(k as f32) / 6.0, 0.0]);
            }
            push_params(&mut cap, p.site as f64, p.loop_rad_m * 2e6, p.top_depth_m * 1e6, 0.0);
            cap.rank.push(p.rank);
            cap.count += 1;

            // single-file red cells along the loop
            let mut segs = [[0.0f64; 3]; 6];
            let mut segl = [0.0f64; 6];
            let mut cum = [0.0f64; 7];
            for k in 0..6 {
                segs[k] = sub(poly[k + 1], poly[k]);
                segl[k] = ((segs[k][0] * segs[k][0] + segs[k][1] * segs[k][1]) + segs[k][2] * segs[k][2]).sqrt();
                cum[k + 1] = cum[k] + segl[k];
            }
            let tot_len = cum[6];
            let area = PI * p.loop_rad_m * p.loop_rad_m;
            let pitch = f64::max(7.5e-6, self.rbc_vol_m3 / f64::max(area * hct, 1e-18));
            let u_ph = uniform(p.seed, 25);
            let mut s_pos = u_ph * pitch;
            let mut idx = 0i64;
            while s_pos < tot_len - 3e-6 {
                // searchsorted(cum, s_pos, side="right") - 1
                let mut cnt = 0i64;
                for c in cum.iter() {
                    if *c <= s_pos {
                        cnt += 1;
                    }
                }
                let seg_i = (cnt - 1).clamp(0, 5) as usize;
                let frac = (s_pos - cum[seg_i]) / f64::max(segl[seg_i], 1e-12);
                let p_r = add(poly[seg_i], mul(frac, segs[seg_i]));
                let d = f64::max(segl[seg_i], 1e-12);
                let ex = [segs[seg_i][0] / d, segs[seg_i][1] / d, segs[seg_i][2] / d];
                let r: V3 = if ex[0].abs() < 0.85 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
                let mut ey = cross3(ex, r);
                let en = ((ey[0] * ey[0] + ey[1] * ey[1]) + ey[2] * ey[2]).sqrt();
                let dd = f64::max(en, 1e-12);
                ey = [ey[0] / dd, ey[1] / dd, ey[2] / dd];
                let ez = cross3(ex, ey);
                let sc = f64::min(self.rbc_scale, 1.85 * p.loop_rad_m);
                let r_seed = splitmix64(p.seed ^ ((idx + 1) as u64));
                let rk = uniform(r_seed, 0);
                push_rows(&mut rbc, make_transform_rows(sub(p_r, corner), ex, ey, ez, [sc, sc, sc]));
                push_params(&mut rbc, p.site as f64, hct, 0.0, 0.0);
                let vel = (v_base * (0.80 + 0.40 * uniform(p.seed, 26))) as f32;
                // Slide one full inter-cell spacing along the papillary limb (matches heart_l4 / recipe.rs)
                // instead of clamping to short apex bends (~4 um), which caused RBCs to buzz in place.
                let slide = pitch as f32;
                rbc.rbc_flow.push([u_ph as f32, vel, -slide - 10.0]);
                rbc.o2_coord.push([(s_pos / f64::max(tot_len, 1e-9)).clamp(0.0, 1.0) as f32, 0.0]);
                rbc.rank.push(rk);
                rbc.count += 1;
                s_pos += pitch;
                idx += 1;
            }
        }
        (cap, rbc)
    }

    fn melanocytes(&self, sk: &dyn SkinQuery, proj: (V3, V3), lo: V3, hi: V3, corner: V3, params: &SkinParams) -> Batch {
        let mut b = empty(Prim::Mesh, Some(T_MEL), "melanocyte");
        let spacing = 25e-6;
        let cand = surf_points(sk, proj, spacing, 4, self.global_seed);
        let cap_mm2 = 1.0 / ((spacing * 1000.0) * (spacing * 1000.0));
        for c in &cand {
            let sp = site_props(c.site, params);
            // the survival depends on the site density and the cell seed only, never on melanin_level
            if !(uniform(c.seed, 10) < clipf(sp.mel_mm2 / cap_mm2, 0.0, 1.0)) {
                continue;
            }
            let dd = dej_depth(c.pos, &sp);
            let cpos = sub(c.pos, mul(dd - 5.0e-6, c.nrm));
            if !in_box(cpos, lo, hi) {
                continue;
            }
            let (ex, ey) = random_tangent_axes(c.u, c.v, c.seed, 11);
            let sz = 18e-6 * (0.85 + 0.30 * uniform(c.seed, 12));
            push_rows(&mut b, make_transform_rows(sub(cpos, corner), ex, ey, c.nrm, [sz, sz, sz * 0.95]));
            push_params(&mut b, c.site as f64, params.melanin_level, params.melanin_level, 0.0);
            b.rank.push(uniform(c.seed, 13));
            b.count += 1;
        }
        b
    }

    fn langerhans(&self, sk: &dyn SkinQuery, proj: (V3, V3), lo: V3, hi: V3, corner: V3, params: &SkinParams) -> Batch {
        let mut b = empty(Prim::Mesh, Some(T_LAN), "langerhans_cell");
        let spacing = 40e-6;
        let cand = surf_points(sk, proj, spacing, 6, self.global_seed);
        let cap_mm2 = 1.0 / ((spacing * 1000.0) * (spacing * 1000.0));
        for c in &cand {
            let sp = site_props(c.site, params);
            if !(uniform(c.seed, 10) < clipf(sp.lang_mm2 / cap_mm2, 0.0, 1.0)) {
                continue;
            }
            let dd = dej_depth(c.pos, &sp);
            let frac = 0.45 + 0.25 * uniform(c.seed, 11);
            let depth = sp.sc_m + frac * f64::max(dd - sp.sc_m, 12e-6);
            let cpos = sub(c.pos, mul(depth, c.nrm));
            if !in_box(cpos, lo, hi) {
                continue;
            }
            let (ex, ey) = random_tangent_axes(c.u, c.v, c.seed, 12);
            let sz = 22e-6 * (0.85 + 0.30 * uniform(c.seed, 13));
            push_rows(&mut b, make_transform_rows(sub(cpos, corner), ex, ey, c.nrm, [sz, sz, sz * 0.85]));
            push_params(&mut b, c.site as f64, depth * 1e6, 0.0, 0.0);
            b.rank.push(uniform(c.seed, 14));
            b.count += 1;
        }
        b
    }

    fn basal(&self, sk: &dyn SkinQuery, proj: (V3, V3), lo: V3, hi: V3, corner: V3, params: &SkinParams) -> Batch {
        let mut b = empty(Prim::Mesh, Some(T_BAS), "keratinocyte_basal");
        let spacing = 10e-6;
        let cand = surf_points(sk, proj, spacing, 3, self.global_seed);
        let mel = params.melanin_level;
        for c in &cand {
            let sp = site_props(c.site, params);
            let dd = dej_depth(c.pos, &sp);
            let cpos = sub(c.pos, mul(dd - 5.5e-6, c.nrm));
            if !in_box(cpos, lo, hi) {
                continue;
            }
            let (ex, ey) = random_tangent_axes(c.u, c.v, c.seed, 10);
            let w = 9.5e-6 * (0.88 + 0.24 * uniform(c.seed, 11));
            let h = 11.5e-6 * (0.88 + 0.24 * uniform(c.seed, 12));
            push_rows(&mut b, make_transform_rows(sub(cpos, corner), ex, ey, c.nrm, [w, w, h]));
            let mel_cap = mel * (0.85 + 0.30 * uniform(c.seed, 13));
            push_params(&mut b, c.site as f64, mel_cap, mel, 0.0);
            b.rank.push(uniform(c.seed, 14));
            b.count += 1;
        }
        b
    }

    #[allow(clippy::too_many_arguments)]
    fn stacked(&self, sk: &dyn SkinQuery, proj: (V3, V3), lo: V3, hi: V3, corner: V3, params: &SkinParams, lattice: i64, spacing: f64, template: &str, name: &str, cell_w: f64, cell_h: f64, mode: u8) -> Batch {
        // mode 0 spinous, 1 granular, 2 corneocyte
        let mut b = empty(Prim::Mesh, Some(template), name);
        let cand = surf_points(sk, proj, spacing, lattice, self.global_seed);
        if cand.is_empty() {
            return b;
        }
        let mel = params.melanin_level;
        struct Info {
            n_tiers: i64,
            z_top: f64,
            z_bot: f64,
            sc_layers: f64,
        }
        let mut infos = Vec::with_capacity(cand.len());
        let mut max_t = 0i64;
        for c in &cand {
            let sp = site_props(c.site, params);
            let dd = dej_depth(c.pos, &sp);
            let sc = sp.sc_m;
            let (z_top, z_bot, n_tiers);
            match mode {
                0 => {
                    z_top = sc + 9.0e-6;
                    z_bot = dd - 11.0e-6;
                    let span = f64::max(0.0, z_bot - z_top);
                    n_tiers = (span / 11.5e-6).round_ties_even().clamp(1.0, 14.0) as i64;
                }
                1 => {
                    z_top = sc + 2.0e-6;
                    z_bot = f64::min(dd - 10.0e-6, sc + 10.5e-6);
                    let span = f64::max(0.0, z_bot - z_top);
                    n_tiers = if span > 2.0e-6 { 2 } else { 1 };
                }
                _ => {
                    z_top = 0.7e-6;
                    z_bot = f64::max(sc - 0.7e-6, 1.5e-6);
                    n_tiers = (sp.sc_layers as i64).clamp(1, self.max_sc_tiers);
                }
            }
            max_t = max_t.max(n_tiers);
            infos.push(Info { n_tiers, z_top, z_bot, sc_layers: sp.sc_layers });
        }
        if mode == 1 {
            max_t = 2;
        }
        for t in 0..max_t {
            for (c, inf) in cand.iter().zip(infos.iter()) {
                if !(t < inf.n_tiers) {
                    continue;
                }
                let sd_t = splitmix64(c.seed ^ ((t + 1) as u64));
                let nt = inf.n_tiers as f64;
                let frac = (t as f64 + 0.5) / nt;
                let depth = inf.z_top + frac * f64::max(inf.z_bot - inf.z_top, 0.5e-6);
                let ju = (uniform(sd_t, 0) - 0.5) * (0.45 * spacing);
                let jv = (uniform(sd_t, 1) - 0.5) * (0.45 * spacing);
                let cpos = add(add(sub(c.pos, mul(depth, c.nrm)), mul(ju, c.u)), mul(jv, c.v));
                if !in_box(cpos, lo, hi) {
                    continue;
                }
                let (ex, ey) = random_tangent_axes(c.u, c.v, sd_t, 2);
                let w = cell_w * (0.88 + 0.24 * uniform(sd_t, 3));
                let h_eff = if mode == 2 { f64::max(cell_h, (inf.z_bot - inf.z_top) / nt * 0.92) } else { cell_h };
                push_rows(&mut b, make_transform_rows(sub(cpos, corner), ex, ey, c.nrm, [w, w * 0.94, h_eff]));
                match mode {
                    0 => {
                        let m_load = mel * (0.55 * (1.0 - 0.4 * (t as f64 / (max_t.max(1)) as f64)));
                        push_params(&mut b, c.site as f64, m_load, mel, t as f64);
                    }
                    1 => push_params(&mut b, c.site as f64, mel * 0.25, t as f64, 0.0),
                    _ => push_params(&mut b, c.site as f64, mel * 0.15, t as f64, inf.sc_layers),
                }
                b.rank.push(uniform(sd_t, 4));
                b.count += 1;
            }
        }
        b
    }

    pub fn region(&self, body: &dyn BodyQuery, lo: V3, hi: V3, corner: V3) -> Vec<Batch> {
        let empties = || {
            vec![
                empty(Prim::Sheet, None, "basement_membrane"),
                empty(Prim::Tube, None, "papillary_capillary"),
                empty(Prim::Mesh, Some(T_MEL), "melanocyte"),
                empty(Prim::Mesh, Some(T_LAN), "langerhans_cell"),
                empty(Prim::Mesh, Some(T_BAS), "keratinocyte_basal"),
                empty(Prim::Mesh, Some(T_SPI), "keratinocyte_spinous"),
                empty(Prim::Mesh, Some(T_SQU), "keratinocyte_granular"),
                empty(Prim::Mesh, Some(T_SQU), "corneocyte"),
                empty(Prim::Mesh, Some(T_RBC), "rbc_bullet"),
            ]
        };
        let sk = match body.skin() {
            Some(s) => s,
            None => return empties(),
        };
        if !sk.may_have_skin(lo, hi, 0.0025, 0.0005) {
            return empties();
        }
        let params = SkinParams::parse(self.state.as_ref(), sk.male());
        let proj = surface_projected_bounds(sk, lo, hi);
        let mut b_bm = self.basement(sk, proj, lo, hi, corner, &params);
        let (b_cap, b_rbc) = self.capillary_and_rbc(sk, proj, lo, hi, corner, &params);
        let mut b_mel = self.melanocytes(sk, proj, lo, hi, corner, &params);
        let mut b_lan = self.langerhans(sk, proj, lo, hi, corner, &params);
        let mut b_bas = self.basal(sk, proj, lo, hi, corner, &params);
        let mut b_spi = self.stacked(sk, proj, lo, hi, corner, &params, 5, 18e-6, T_SPI, "keratinocyte_spinous", 17.5e-6, 11.0e-6, 0);
        let mut b_gra = self.stacked(sk, proj, lo, hi, corner, &params, 7, 26e-6, T_SQU, "keratinocyte_granular", 27.0e-6, 4.0e-6, 1);
        let mut b_cor = self.stacked(sk, proj, lo, hi, corner, &params, 8, 32e-6, T_SQU, "corneocyte", 34.0e-6, 1.2e-6, 2);
        // Tag dermal-epidermal junction and epidermal layers by 3D distance to drawn papillary capillary loops
        // (or physiological vertical epidermal diffusion depth when a tile contains epidermis without a loop).
        {
            use super::oxygen::{collect_cap_segs, tag_batch_from_index, CapSpatialIndex};
            let mut segs = Vec::new();
            collect_cap_segs(&b_cap, &mut segs);
            let r_k = 45.0e-6; // skin dermal-epidermal Krogh radius (oxygen_organs.json)
            if !segs.is_empty() {
                let idx = CapSpatialIndex::build(segs, 90.0e-6);
                tag_batch_from_index(&mut b_bm, &idx, r_k, false);
                tag_batch_from_index(&mut b_mel, &idx, r_k, false);
                tag_batch_from_index(&mut b_lan, &idx, r_k, false);
                tag_batch_from_index(&mut b_bas, &idx, r_k, false);
                tag_batch_from_index(&mut b_spi, &idx, r_k, false);
                tag_batch_from_index(&mut b_gra, &idx, r_k, false);
                tag_batch_from_index(&mut b_cor, &idx, r_k, false);
            } else {
                let fill_mesh = |b: &mut Batch, rho: f32| {
                    if b.count > 0 {
                        b.o2_coord = vec![[0.5, rho]; b.count];
                    }
                };
                if !b_bm.points.is_empty() {
                    b_bm.o2_coord = vec![[0.5, 0.35]; b_bm.points.len() / 4];
                }
                fill_mesh(&mut b_mel, 0.55);
                fill_mesh(&mut b_bas, 0.55);
                fill_mesh(&mut b_lan, 1.05);
                fill_mesh(&mut b_spi, 1.10);
                fill_mesh(&mut b_gra, 1.55);
                fill_mesh(&mut b_cor, 1.95);
            }
        }
        vec![b_bm, b_cap, b_mel, b_lan, b_bas, b_spi, b_gra, b_cor, b_rbc]
    }
}

/// Dermal fibroblasts below the epidermis, for display (the viewer adds them after generation: genhost). Not part of the
/// port of generate.py, so the skin test vectors are unchanged. Without them the dermis under the epidermis was plain
/// pink at 220 um (Neon 10 Dec). Flat cells with processes lying parallel to the surface (the collagen of the dermis runs
/// mostly along it), ~45 x 30 x 3 um, each with its oval nucleus (12 x 5 x 3.6 um, bulging from the thin cell), on a
/// jittered 24 um lattice, half of the points kept: denser in the papillary dermis just under the epidermis, sparser
/// deeper (illustrative density; dermal fibroblasts ~ 5-10 x 10^3 per mm^3 in the papillary dermis).
pub fn dermal_fibroblasts(body: &dyn BodyQuery, tile: [i64; 3], edge: f64) -> Vec<Batch> {
    let mut fb = empty(Prim::Mesh, Some(T_MEL), "dermal_fibroblast");
    let mut nu = empty(Prim::Mesh, Some(T_SPI), "dermal_fibroblast_nucleus");
    let (lo, hi) = tile_box(tile, edge);
    let corner = lo;
    let Some(sk) = body.skin() else { return vec![fb, nu] };
    if !sk.may_have_skin(lo, hi, 0.0025, 0.0005) {
        return vec![fb, nu];
    }
    let params = SkinParams::parse(None, sk.male());
    let pitch = 32e-6;
    let base = crate::genseed::fnv1a64("skin.l4.dermal_fibroblast");
    let r = |a: usize| ((lo[a] / pitch).floor() as i64, (hi[a] / pitch).floor() as i64);
    let (ri, rj, rk) = (r(0), r(1), r(2));
    for i in ri.0..=ri.1 {
        for j in rj.0..=rj.1 {
            for k in rk.0..=rk.1 {
                let sd = crate::genseed::mix(crate::genseed::mix(crate::genseed::mix(base, i), j), k);
                let p = [
                    (i as f64 + 0.5 + 0.8 * (uniform(sd, 1) - 0.5)) * pitch,
                    (j as f64 + 0.5 + 0.8 * (uniform(sd, 2) - 0.5)) * pitch,
                    (k as f64 + 0.5 + 0.8 * (uniform(sd, 3) - 0.5)) * pitch,
                ];
                if !in_box(p, lo, hi) {
                    continue;
                }
                let depth = -sk.sd(p);
                let site = sk.site(p);
                let sp = site_props(site, &params);
                let dd = dej_depth(p, &sp);
                if depth < dd + 12e-6 || depth > sp.epi_m + sp.dermis_m {
                    continue;
                }
                // papillary dermis (the first ~150 um under the junction) twice as dense as the reticular dermis. Sparse: seen
                // from above, cells many layers deep stack up - at a 24 um lattice, 0.6 kept, they covered most of the screen
                let keep = if depth < dd + 150e-6 { 0.45 } else { 0.2 };
                if uniform(sd, 4) >= keep {
                    continue;
                }
                let n = sk.normal(p);
                let a = if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
                let u = cross3(n, a);
                let ul = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt().max(1e-30);
                let u = [u[0] / ul, u[1] / ul, u[2] / ul];
                let v = cross3(n, u);
                let (ex, ey) = random_tangent_axes(u, v, sd, 11);
                // tilted a little out of the surface plane
                let tz = 0.25 * (uniform(sd, 5) - 0.5);
                let ez = [n[0] + ex[0] * tz, n[1] + ex[1] * tz, n[2] + ex[2] * tz];
                let el = (ez[0] * ez[0] + ez[1] * ez[1] + ez[2] * ez[2]).sqrt();
                let ez = [ez[0] / el, ez[1] / el, ez[2] / el];
                let ex = cross3(ey, ez);
                let len = 40e-6 * (0.75 + 0.5 * uniform(sd, 6));
                let rel = sub(p, corner);
                push_rows(&mut fb, make_transform_rows(rel, ex, ey, ez, [len, 0.4 * len, 3.0e-6]));
                push_params(&mut fb, site as f64, 0.0, 0.0, 0.0);
                fb.rank.push(uniform(sd, 7));
                fb.count += 1;
                push_rows(&mut nu, make_transform_rows(rel, ex, ey, ez, [12e-6, 5e-6, 3.6e-6]));
                push_params(&mut nu, site as f64, 0.0, 0.0, 0.0);
                nu.rank.push(uniform(sd, 7));
                nu.count += 1;
            }
        }
    }
    vec![fb, nu]
}

impl TileGenerator for SkinL4 {
    fn set_global_seed(&mut self, seed: i64) {
        self.global_seed = seed;
    }
    fn generate(&self, body: &dyn BodyQuery, tile: [i64; 3]) -> Vec<Batch> {
        let (lo, hi) = tile_box(tile, self.edge);
        self.region(body, lo, hi, lo)
    }
}
