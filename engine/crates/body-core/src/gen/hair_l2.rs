//! Port of `generators/hair.l2.shafts/generate.py`: external hair shafts for a 2 cm tile, grown from the exact follicle
//! roots, seeds, tilts and diameters of `skin.l3.layers_and_appendages` (shared lattice 1, 1 mm).
use super::batch::{Batch, Prim, Tier};
use super::heart_tissue::{cross3, tile_box, V3};
use super::skin_tissue::*;
use super::{BodyQuery, GenInit, TileGenerator};
use crate::genseed::uniform;
use crate::kcmath::sincos;
use serde_json::Value;

const SPECIES: &str = "human";

pub struct HairL2 {
    pub edge: f64,
    pub k_term: usize,
    pub k_vell: usize,
    pub clearance: f64,
    pub tip_ratio: f64,
    pub global_seed: i64,
    pub state: Option<Value>,
}

pub fn make(i: &GenInit) -> Result<Box<dyn TileGenerator>, String> {
    Ok(Box::new(HairL2::from_spec(i.spec)))
}

impl HairL2 {
    pub fn from_spec(s: &super::spec::GenSpec) -> HairL2 {
        HairL2 {
            edge: s.tile_edge_m,
            k_term: s.p("terminal_polyline_points") as usize,
            k_vell: s.p("vellus_polyline_points") as usize,
            clearance: s.p("surface_clearance_m"),
            tip_ratio: s.p("tip_radius_ratio"),
            global_seed: 0,
            state: None,
        }
    }

    fn extrude(&self, sk: &dyn SkinQuery, f: &Follicle, corner: V3, k_pts: usize, out: &mut Vec<f32>) {
        let nrm = f.nrm;
        let lie = f.lie_dir;
        let mut side1 = cross3(nrm, lie);
        let s1n = norm_sq(side1).sqrt();
        side1 = if s1n > 1e-12 {
            let d = f64::max(s1n, 1e-12);
            [side1[0] / d, side1[1] / d, side1[2] / d]
        } else {
            [1.0, 0.0, 0.0]
        };
        let mut side2 = cross3(f.exit_dir, side1);
        let s2n = norm_sq(side2).sqrt();
        side2 = if s2n > 1e-12 {
            let d = f64::max(s2n, 1e-12);
            [side2[0] / d, side2[1] / d, side2[2] / d]
        } else {
            nrm
        };
        let phase0 = 6.283185307179586 * uniform(f.seed, 30);
        let is_lash = f.site == 3;
        let mut droop: V3 = if sk.synthetic() { lie } else { [0.0, -1.0, 0.0] };
        if is_lash {
            droop = [nrm[0] * 0.55 + 0.0, nrm[1] * 0.55 + 0.835, nrm[2] * 0.55 + 0.0];
        }
        let len = f.length_m;
        let mut droop_w = clipf((len - 0.008) / 0.06, 0.0, 0.82);
        if is_lash {
            droop_w = 0.45;
        }
        let turns = f.curl * f64::min(len / 0.015, 6.0) * 1.6;
        let amp = f.curl * 0.0032 * f64::min(len / 0.025, 1.4);
        let km1 = (k_pts - 1) as f64;
        let ds = len / km1;
        let mut cur = f.pos;
        let mut cur_d = f.exit_dir;
        let add = |a: V3, b: V3| -> V3 { [a[0] + b[0], a[1] + b[1], a[2] + b[2]] };
        let sub = |a: V3, b: V3| -> V3 { [a[0] - b[0], a[1] - b[1], a[2] - b[2]] };
        let scale = |s: f64, a: V3| -> V3 { [s * a[0], s * a[1], s * a[2]] };
        // vertex 0 is the exact root
        out.extend_from_slice(&[(f.pos[0] - corner[0]) as f32, (f.pos[1] - corner[1]) as f32, (f.pos[2] - corner[2]) as f32, (0.5 * f.diam_m) as f32]);
        for j in 1..k_pts {
            let t = j as f64 / km1;
            // blend the current tangent toward the droop direction so shafts glide around the curved skull and neck
            let blend = droop_w * (0.25 + 0.75 * t);
            let a = 1.0 - blend;
            let mut d = add(scale(a, cur_d), scale(blend, droop));
            let dd = f64::max(norm_sq(d).sqrt(), 1e-12);
            d = [d[0] / dd, d[1] / dd, d[2] / dd];
            // helical curl, added step by step (zero at the root, growing with t)
            let ang = phase0 + 6.283185307179586 * turns * t;
            let (sn, cs) = sincos(ang);
            let w = amp * t / km1;
            let c_step = [
                w * (cs * side1[0] + sn * side2[0]),
                w * (cs * side1[1] + sn * side2[1]),
                w * (cs * side1[2] + sn * side2[2]),
            ];
            let mut pj = add(add(cur, scale(ds, d)), c_step);
            // skin collision, as in hair.l1.groom: push out to the clearance, then keep the step length
            for _ in 0..4 {
                let sd_j = sk.sd(pj);
                if !(sd_j < self.clearance) {
                    break;
                }
                let nj = if sd_j <= -0.012 { nrm } else { sk.normal(pj) };
                pj = add(pj, scale(self.clearance - sd_j + 0.0003, nj));
                let step_v = sub(pj, cur);
                let step_l = norm_sq(step_v).sqrt();
                let step_d = if step_l > 1e-12 {
                    let m = f64::max(step_l, 1e-12);
                    [step_v[0] / m, step_v[1] / m, step_v[2] / m]
                } else {
                    nj
                };
                pj = add(cur, scale(ds, step_d));
            }
            for _ in 0..4 {
                let sd_fin = sk.sd(pj);
                if !(sd_fin < self.clearance) {
                    break;
                }
                let nj = sk.normal(pj);
                pj = add(pj, scale(self.clearance - sd_fin + 0.00025, nj));
            }
            let dv = sub(pj, cur);
            let dvn = norm_sq(dv).sqrt();
            if dvn > 1e-12 {
                let m = f64::max(dvn, 1e-12);
                cur_d = [dv[0] / m, dv[1] / m, dv[2] / m];
            }
            cur = pj;
            let r = 0.5 * f.diam_m * (1.0 - (1.0 - self.tip_ratio) * t);
            out.extend_from_slice(&[(pj[0] - corner[0]) as f32, (pj[1] - corner[1]) as f32, (pj[2] - corner[2]) as f32, r as f32]);
        }
    }

    pub fn region(&self, body: &dyn BodyQuery, lo: V3, hi: V3, corner: V3) -> Vec<Batch> {
        let mk = |tier: Tier| Batch::new(Prim::Tube, None, tier, SPECIES, None);
        let mut term = mk(Tier::Measured);
        term.kind = Some("terminal_hair_shaft".into());
        let mut vell = mk(Tier::Illustrative);
        vell.kind = Some("vellus_hair_shaft".into());
        let sk = match body.skin() {
            Some(s) => s,
            None => return vec![term, vell],
        };
        if !sk.may_have_skin(lo, hi, 0.004, 0.004) {
            return vec![term, vell];
        }
        let params = SkinParams::parse(self.state.as_ref(), sk.male());
        let fol = follicles_in_box(sk, lo, hi, &params, self.global_seed);
        for f in &fol {
            let (b, k) = if f.is_term { (&mut term, self.k_term) } else { (&mut vell, self.k_vell) };
            b.index.push((b.points.len() / 4) as u32);
            self.extrude(sk, f, corner, k, &mut b.points);
            b.params.extend_from_slice(&[f.site as f32, f.hair_melanin as f32, f.curl as f32, if f.is_grey { 1.0 } else { 0.0 }]);
            b.rank.push(f.rank);
            b.count += 1;
        }
        vec![term, vell]
    }
}

#[inline]
fn clipf(x: f64, lo: f64, hi: f64) -> f64 {
    f64::min(f64::max(x, lo), hi)
}

impl TileGenerator for HairL2 {
    fn set_global_seed(&mut self, seed: i64) {
        self.global_seed = seed;
    }
    fn generate(&self, body: &dyn BodyQuery, tile: [i64; 3]) -> Vec<Batch> {
        let (lo, hi) = tile_box(tile, self.edge);
        self.region(body, lo, hi, lo)
    }
}
