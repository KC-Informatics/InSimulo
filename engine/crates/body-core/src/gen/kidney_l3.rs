//! Port of `generators/kidney.l3.nephrons_and_vessels/generate.py` (version 1): renal corpuscles (mesh), proximal and
//! distal convoluted tubules (tube) and a sample of medullary tubules (tube) for one 2 mm tile of kidney, from the SAME
//! construction as level 4 (`kidney_tissue.rs`, with the parameters of the L4 generator.json).
use super::batch::Batch;
use super::kidney_tissue::*;
use super::spec::GenSpec;
use super::{BodyQuery, GenInit, TileGenerator};

const CLASS_CORPUSCLE: f64 = 44.0;
const CLASS_PT: f64 = 45.0;
const CLASS_DCT: f64 = 46.0;
const CLASS_CAP: f64 = 50.0;

pub struct KidneyL3 {
    edge: f64,
    kp: KPar,
    sid: String,
    draw_dct: bool,
    seed: i64,
}

pub fn make(i: &GenInit) -> Result<Box<dyn TileGenerator>, String> {
    let s: &GenSpec = i.spec;
    let shared = i.shared.ok_or_else(|| format!("generator {}: needs the spec of {} (shared tissue parameters)", s.id, s.shared_id.clone().unwrap_or_default()))?;
    check_structure(s, i.structure_id)?;
    let kp = KPar::from_spec(shared)?;
    if !s.par.contains_key("draw_dct") {
        return Err(format!("generator {}: parameter draw_dct missing in generator.json", s.id));
    }
    Ok(Box::new(KidneyL3 { edge: s.tile_edge_m, kp, sid: i.structure_id.to_string(), draw_dct: s.p("draw_dct") >= 0.5, seed: 0 }))
}

impl KidneyL3 {
    pub fn region(&self, body: &dyn BodyQuery, tile: [i64; 3]) -> Vec<Batch> {
        let (lo, hi) = tile_box(tile, self.edge);
        let corner = lo;
        let tis = Tissue::new(&self.kp, body, self.seed, &self.sid);
        let mut corp = mesh_batch("renal_corpuscle", None, Some(L4_ID));
        let mut pt = tube_batch("proximal_tubule_epithelial_cell", Some(L4_ID));
        let mut dc = tube_batch("distal_convoluted_tubule_cell", Some(L4_ID));
        let mut art = tube_batch("glomerular_arteriole", Some(L4_ID));
        for nph in tis.nephrons_near_l3(lo, hi, tile, self.edge, self.draw_dct) {
            // Draw renal corpuscle at Bowman's capsule outer radius (r_bc), matching L4 capsule & PT urinary pole.
            let (c, r) = (nph.c, nph.r_bc);
            if owned(c, tile, self.edge) {
                push_mesh(&mut corp, mul(nph.e1, r), mul(nph.e2, r), mul(nph.a, r), c, corner, [CLASS_CORPUSCLE, r, 0.0, 0.0], u(nph.seed, 300));
            }
            for (st_seed, pts, rads) in tis.arterioles(&nph) {
                if !owned(pts[0], tile, self.edge) {
                    continue;
                }
                push_tube_var(&mut art, &pts, &rads, corner, [CLASS_CAP, *rads.last().unwrap_or(&0.0), 0.0, 0.0], u(st_seed, 300));
            }
            for (is_dct, pts, rad, cls, n_r) in [(false, &nph.pt, self.kp.pt_r, CLASS_PT, 301), (true, &nph.dct, self.kp.dct_r, CLASS_DCT, 302)] {
                if is_dct && !self.draw_dct {
                    continue;
                }
                if pts.len() < 2 || !owned(pts[0], tile, self.edge) {
                    continue;
                }
                let mut ln = 0.0;
                for m in 0..pts.len() - 1 {
                    let d = sub(pts[m + 1], pts[m]);
                    ln += dot(d, d).sqrt();
                }
                let out = if is_dct { &mut dc } else { &mut pt };
                push_tube(out, pts, rad, corner, [cls, ln, 0.0, 0.0], u(nph.seed, n_r));
            }
        }
        let mut b = vec![corp, pt, dc, art];
        b.extend(medulla_batches(&tis, tile, self.edge, corner, Some(L4_ID), false));
        b
    }
}

impl TileGenerator for KidneyL3 {
    fn generate(&self, body: &dyn BodyQuery, tile: [i64; 3]) -> Vec<Batch> {
        self.region(body, tile)
    }
    fn set_global_seed(&mut self, seed: i64) {
        self.seed = seed;
    }
}
