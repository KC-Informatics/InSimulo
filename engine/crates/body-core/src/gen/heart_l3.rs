//! Port of `generators/heart.l3.myocardial_architecture/generate.py` (version 3): laminae (branching fascicles per lamina and tissue
//! block) and a 1 % sample of the L4 capillary lines as chains, for one 2 mm tile of left-ventricular wall. Built from the SAME
//! construction as level 4 (`heart_tissue.rs`, with the tissue parameters of the L4 generator.json).
use super::batch::{Batch, Prim, Tier};
use super::heart_tissue::*;
use super::spec::GenSpec;
use super::{BodyQuery, GenInit, TileGenerator};
use crate::genseed::uniform;

const GLOBAL_SEED: i64 = 0;
const CHILD: &str = "heart.l4.cardiomyocyte_and_capillary";
const KIND_CAP: &str = "data/routes/cells/cell_types.json#cardiac_endothelial_cell";
const SPECIES: &str = "dog";

pub struct HeartL3 {
    edge: f64,
    tp: TPar,
    sid: String,
    chain_fraction: f64,
    min_radius_fraction: f64,
    lumen_r: f64,
}

pub fn make(i: &GenInit) -> Result<Box<dyn TileGenerator>, String> {
    let s: &GenSpec = i.spec;
    let shared = i.shared.ok_or_else(|| format!("generator {}: needs the spec of {} (shared tissue parameters)", s.id, s.shared_id.clone().unwrap_or_default()))?;
    let tp = TPar::from_spec(shared)?;
    for k in ["chain_fraction"] {
        if !s.par.contains_key(k) {
            return Err(format!("generator {}: parameter {k} missing in generator.json", s.id));
        }
    }
    Ok(Box::new(HeartL3 {
        edge: s.tile_edge_m,
        chain_fraction: s.p("chain_fraction"),
        min_radius_fraction: s.par.get("lamina_min_radius_fraction").copied().unwrap_or(0.25),
        lumen_r: shared.p("capillary_lumen_diameter_um") * 0.5e-6,
        tp,
        sid: i.structure_id.to_string(),
    }))
}

impl HeartL3 {
    pub fn region(&self, body: &dyn BodyQuery, lo: V3, hi: V3, corner: V3) -> Vec<Batch> {
        let tis = Tissue::new(&self.tp, body, GLOBAL_SEED, &self.sid);
        let lam = tis.laminae(lo, hi, self.min_radius_fraction);
        let chains = tis.chains(lo, hi, self.chain_fraction);
        let mut slab = Batch::new(Prim::Mesh, Some("lamina_slab"), Tier::Illustrative, SPECIES, Some(CHILD));
        for l in &lam {
            for r in 0..3 {
                slab.transforms.extend_from_slice(&[
                    (l.e[0][r] * (2.0 * l.r)) as f32,
                    (l.e[1][r] * (2.0 * l.r)) as f32,
                    (l.e[2][r] * l.t) as f32,
                    (l.c[r] - corner[r]) as f32,
                ]);
            }
            slab.params.extend_from_slice(&[(l.label & 1) as f32, l.rows as f32, l.u as f32, l.t as f32]);
            let s3 = super::heart_tissue::sub_seed_pub(l.seed3, l.label + 1000);
            slab.rank.push(uniform(s3, 0));
            slab.count += 1;
        }
        let mut tube = Batch::new(Prim::Tube, None, Tier::Illustrative, SPECIES, Some(CHILD));
        tube.kind = Some(KIND_CAP.into());
        // As in the Python master, omit short terminal slivers at block
        // corners without moving any of the retained L4 capillary nodes.
        for c in &chains {
            let head = c.points[0];
            let tail = c.points[c.points.len()-1];
            let chord = sub3(tail, head);
            if dot3(chord, chord) < (2. * self.tp.lam).powi(2) {
                continue;
            }
            tube.index.push((tube.points.len() / 4) as u32);
            for q in &c.points {
                tube.points.extend_from_slice(&[(q[0] - corner[0]) as f32, (q[1] - corner[1]) as f32, (q[2] - corner[2]) as f32, self.lumen_r as f32]);
            }
            let lens: Vec<f64> = c
                .points
                .windows(2)
                .map(|w| {
                    let d = [w[1][0] - w[0][0], w[1][1] - w[0][1], w[1][2] - w[0][2]];
                    dot3(d, d).sqrt()
                })
                .collect();
            tube.params.extend_from_slice(&[0.0, 0.0, c.u as f32, np_sum(&lens) as f32]);
            tube.rank.push(uniform(c.vseed, 5));
            tube.count += 1;
        }
        // the fibre direction of the laminae in the tile (sign-aligned mean): the viewer contracts the tile along it with
        // the heartbeat, as at L4
        let mut fax = [0.0f64; 3];
        for l in &lam {
            let e0 = l.e[0];
            let sg = if fax[0] * e0[0] + fax[1] * e0[1] + fax[2] * e0[2] < 0.0 { -1.0 } else { 1.0 };
            for k in 0..3 {
                fax[k] += sg * e0[k];
            }
        }
        let fl = (fax[0] * fax[0] + fax[1] * fax[1] + fax[2] * fax[2]).sqrt();
        let axis = (fl > 1e-9).then(|| [fax[0] / fl, fax[1] / fl, fax[2] / fl]);
        slab.axis = axis;
        tube.axis = axis;
        vec![slab, tube]
    }
}

impl TileGenerator for HeartL3 {
    fn generate(&self, body: &dyn BodyQuery, tile: [i64; 3]) -> Vec<Batch> {
        let (lo, hi) = tile_box(tile, self.edge);
        self.region(body, lo, hi, lo)
    }
}
