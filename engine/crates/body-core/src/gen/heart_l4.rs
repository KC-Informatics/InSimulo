//! Port of `generators/heart.l4.cardiomyocyte_and_capillary/generate.py` (version 3): cardiomyocytes (8 notched templates by
//! wall depth), capillaries (tube: line pieces and links) and red blood cells (mesh), for one 160 um tile of left-ventricular
//! wall, from the shared construction in `heart_tissue.rs`.
use super::batch::{Batch, Prim, Tier};
use super::heart_tissue::*;
use super::spec::GenSpec;
use super::{BodyQuery, GenInit, TemplateData, TileGenerator};
use crate::genseed::uniform;
use crate::kcmath;

const GLOBAL_SEED: i64 = 0;
const CHILD: &str = "heart.l5.organelles_and_capillary_lumen";
const KIND_CELL: &str = "data/routes/cells/cell_types.json#ventricular_cardiomyocyte";
const KIND_CAP: &str = "data/routes/cells/cell_types.json#cardiac_endothelial_cell";
const KIND_RBC: &str = "data/routes/cells/cell_types.json#erythrocyte";
const SPECIES: &str = "dog";

pub struct HeartL4 {
    edge: f64,
    tp: TPar,
    sid: String,
    lumen_r: f64,
    /// red cell diameter and length (metres)
    rbc_d: f64,
    rbc_len: f64,
    /// sexed myocardial capillary red cell speed [female, male] (m/s)
    rbc_v: [f64; 2],
    nuc: NucPar,
}

/// Signed volume as `templatelib.volume` (per-triangle triple products, numpy pairwise sum, / 6).
pub fn template_volume(t: &TemplateData) -> f64 {
    let p = |i: u32| {
        let i = i as usize * 3;
        [t.pos[i] as f64, t.pos[i + 1] as f64, t.pos[i + 2] as f64]
    };
    let mut parts = Vec::with_capacity(t.idx.len() / 3);
    for tri in t.idx.chunks_exact(3) {
        let (a, b, c) = (p(tri[0]), p(tri[1]), p(tri[2]));
        let cr = cross3(b, c);
        parts.push(a[0] * cr[0] + a[1] * cr[1] + a[2] * cr[2]);
    }
    np_sum(&parts) / 6.0
}

pub fn make(i: &GenInit) -> Result<Box<dyn TileGenerator>, String> {
    let s: &GenSpec = i.spec;
    let tp = TPar::from_spec(s)?;
    let rbc = i.templates.get("rbc_bullet").ok_or_else(|| format!("generator {}: template rbc_bullet not loaded", s.id))?;
    for b in 0..tp.nb {
        let n = format!("cardiomyocyte_notched_b{b}");
        if !i.templates.contains_key(&n) {
            return Err(format!("generator {}: template {n} not loaded", s.id));
        }
    }
    let sph = i.templates.get("nucleus_spheroid").ok_or_else(|| format!("generator {}: template nucleus_spheroid not loaded", s.id))?;
    let nuc = NucPar::from_spec(s, template_volume(sph).abs())?;
    let vol = s.p("rbc_volume_um3") * 1e-18;
    let d = (vol / template_volume(rbc).abs()).powf(1.0 / 3.0);
    let rbc_v = match s.arr.get("rbc_speed_m_s") {
        Some(a) if a.len() >= 2 => [a[0], a[1]],
        Some(a) if a.len() == 1 => [a[0], a[0]],
        _ => [1.227e-3, 1.062e-3], // heart_muscle from data/routes/tissue/capillary_speeds.json
    };
    Ok(Box::new(HeartL4 {
        edge: s.tile_edge_m,
        lumen_r: s.p("capillary_lumen_diameter_um") * 0.5e-6,
        tp,
        sid: i.structure_id.to_string(),
        rbc_d: d,
        rbc_len: 1.42 * d,
        rbc_v,
        nuc,
    }))
}

impl HeartL4 {
    /// Features anchored in the box [lo, hi), positions relative to `corner`.
    pub fn region(&self, body: &dyn BodyQuery, lo: V3, hi: V3, corner: V3) -> Vec<Batch> {
        let tis = Tissue::new(&self.tp, body, GLOBAL_SEED, &self.sid);
        let cells = tis.cells_region(lo, hi);
        let dl = self.tp.delta;
        let plo = [lo[0] - dl, lo[1] - dl, lo[2] - dl];
        let phi = [hi[0] + dl, hi[1] + dl, hi[2] + dl];
        let pcs = tis.pieces_region(plo, phi, &cells);
        let reds = tis.rbc_region(lo, hi, &pcs, self.rbc_len);

        let mut out: Vec<Batch> = vec![];
        // the fibre direction of the cells in the tile (sign-aligned mean of their long axes): the viewer contracts the
        // tile along it with the heartbeat
        let mut fax = [0.0f64; 3];
        for &ci in &cells.kept {
            let e0 = cells.blocks[cells.raw[ci].blk].e[0];
            let sg = if dot3(fax, e0) < 0.0 { -1.0 } else { 1.0 };
            for k in 0..3 {
                fax[k] += sg * e0[k];
            }
        }
        let fl = dot3(fax, fax).sqrt();
        let axis = (fl > 1e-9).then(|| [fax[0] / fl, fax[1] / fl, fax[2] / fl]);
        // cells: 8 batches by depth bin
        for b in 0..self.tp.nb {
            let mut bt = Batch::new(Prim::Mesh, Some(&format!("cardiomyocyte_notched_b{b}")), Tier::Illustrative, SPECIES, Some(CHILD));
            bt.kind = Some(KIND_CELL.into());
            for &ci in &cells.kept {
                let c = &cells.raw[ci];
                if c.bin != b {
                    continue;
                }
                let blk = &cells.blocks[c.blk];
                let e = &blk.e;
                for r in 0..3 {
                    bt.transforms.extend_from_slice(&[(e[0][r] * c.l) as f32, (e[1][r] * c.m) as f32, (e[2][r] * c.w) as f32, (c.pos[r] - corner[r]) as f32]);
                }
                bt.params.extend_from_slice(&[(c.col_j & 1) as f32, 0.0, blk.u as f32, (c.l / c.w) as f32]);
                bt.rank.push(c.rank);
                bt.cell_lineage.push(c.seed);
                bt.count += 1;
            }
            out.push(bt);
        }
        // nuclei: 1 or 2 per cell (heart_tissue::nuclei), cells in their order
        let mut nb = Batch::new(Prim::Mesh, Some("nucleus_spheroid"), Tier::Illustrative, SPECIES, None);
        nb.kind = Some(KIND_CELL.into());
        for &ci in &cells.kept {
            let c = &cells.raw[ci];
            let blk = &cells.blocks[c.blk];
            let e = &blk.e;
            let nu = nuclei(&self.nuc, c.seed, c.l, c.m, c.w, c.bin);
            for q in 0..nu.n {
                for r in 0..3 {
                    let t = c.pos[r] + e[0][r] * nu.x0[q] - corner[r];
                    nb.transforms.extend_from_slice(&[(e[0][r] * nu.len) as f32, (e[1][r] * nu.d) as f32, (e[2][r] * nu.d) as f32, t as f32]);
                }
                nb.params.extend_from_slice(&[34.0, 0.0, blk.u as f32, nu.n as f32]);
                nb.rank.push(c.rank);
                nb.count += 1;
            }
        }
        out.push(nb);
        // capillaries
        let mut tube = Batch::new(Prim::Tube, None, Tier::Illustrative, SPECIES, Some(CHILD));
        tube.kind = Some(KIND_CAP.into());
        for pc in pcs.iter().filter(|c| c.ok && in_box(c.p, lo, hi)) {
            tube.index.push((tube.points.len() / 4) as u32);
            for pt in [pc.p, pc.q] {
                tube.points.extend_from_slice(&[(pt[0] - corner[0]) as f32, (pt[1] - corner[1]) as f32, (pt[2] - corner[2]) as f32, self.lumen_r as f32]);
            }
            let dv = [pc.q[0] - pc.p[0], pc.q[1] - pc.p[1], pc.q[2] - pc.p[2]];
            let ln = dot3(dv, dv).sqrt();
            tube.params.extend_from_slice(&[pc.kind as f32, 0.0, pc.u as f32, ln as f32]);
            tube.rank.push(uniform(pc.seed, 4));
            tube.count += 1;
        }
        out.push(tube);
        // red cells
        let mut rbc = Batch::new(Prim::Mesh, Some("rbc_bullet"), Tier::Illustrative, SPECIES, Some(CHILD));
        rbc.kind = Some(KIND_RBC.into());
        let d = self.rbc_d;
        let v_base = match body.male() {
            Some(true) => self.rbc_v[1],
            Some(false) => self.rbc_v[0],
            None => 0.5 * (self.rbc_v[0] + self.rbc_v[1]),
        };
        let flow_w = -(self.tp.rbc_spacing as f32) - 10.0; // <-5: slide along +X (c0) in detail.wgsl
        for r in &reds {
            let ax = r.axis;
            let helper = if ax[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
            let mut a1 = cross3(ax, helper);
            let l1 = dot3(a1, a1).sqrt();
            a1 = [a1[0] / l1, a1[1] / l1, a1[2] / l1];
            let a2 = cross3(ax, a1);
            let roll = 6.283185307179586 * uniform(r.rs, 1);
            let (sr, cr) = kcmath::sincos(roll);
            for k in 0..3 {
                let b1 = cr * a1[k] + sr * a2[k];
                let b2 = (-sr) * a1[k] + cr * a2[k];
                rbc.transforms.extend_from_slice(&[(ax[k] * d) as f32, (b1 * d) as f32, (b2 * d) as f32, (r.pos[k] - corner[k]) as f32]);
            }
            rbc.params.extend_from_slice(&[0.0, uniform(r.rs, 2) as f32, 0.0, 0.0]);
            let ph = uniform(r.vseed, 9) as f32;
            let vel = (v_base * (0.85 + 0.30 * uniform(r.vseed, 10))) as f32;
            rbc.rbc_flow.push([ph, vel, flow_w]);
            rbc.rank.push(uniform(r.rs, 3));
            rbc.count += 1;
        }
        out.push(rbc);
        // Oxygen coordinates [axial_s, radial_rho] solved from the tile's actually drawn myocardial capillaries
        // (non-canonical Batch.o2_coord so heart_vectors checksums stay bit-identical).
        {
            use super::oxygen::{
                collect_cap_segs, periodic_axial_s, tag_batch_from_index, tag_capillary_tube_periodic,
                tag_myocyte_batch_with_grad, CapSpatialIndex,
            };
            let n_out = out.len();
            if n_out >= 2 {
                let tube_idx = n_out - 2;
                let rbc_idx = n_out - 1;
                let flow_dir = axis.unwrap_or([0.0, 0.0, 1.0]);
                tag_capillary_tube_periodic(&mut out[tube_idx], corner, flow_dir, 600.0e-6);
                let mut segs = Vec::new();
                collect_cap_segs(&out[tube_idx], &mut segs);
                let r_k = 12.5e-6; // myocardial Krogh radius (~2,040 cap/mm^2; oxygen_organs.json)
                if !segs.is_empty() {
                    let idx = CapSpatialIndex::build(segs, 28e-6);
                    for (bi, b) in out[..tube_idx].iter_mut().enumerate() {
                        if bi < self.tp.nb {
                            tag_myocyte_batch_with_grad(b, &idx, r_k);
                        } else {
                            tag_batch_from_index(b, &idx, r_k, false);
                        }
                    }
                    tag_batch_from_index(&mut out[rbc_idx], &idx, r_k, true);
                } else {
                    for (bi, b) in out[..tube_idx].iter_mut().enumerate() {
                        b.o2_coord.clear();
                        b.o2_coord.reserve(b.count);
                        if bi < self.tp.nb {
                            b.o2_grad.clear();
                            b.o2_grad.reserve(b.count);
                        }
                        for i in 0..b.count {
                            let wp = [
                                corner[0] + b.transforms[i * 12 + 3] as f64,
                                corner[1] + b.transforms[i * 12 + 7] as f64,
                                corner[2] + b.transforms[i * 12 + 11] as f64,
                            ];
                            b.o2_coord.push([periodic_axial_s(wp, flow_dir, 600.0e-6), 0.75]);
                            if bi < self.tp.nb {
                                b.o2_grad.push([0.0, 0.45]);
                            }
                        }
                    }
                }
            }
        }
        for b in out.iter_mut() {
            b.axis = axis;
        }
        out
    }
}

impl TileGenerator for HeartL4 {
    fn generate(&self, body: &dyn BodyQuery, tile: [i64; 3]) -> Vec<Batch> {
        let (lo, hi) = tile_box(tile, self.edge);
        self.region(body, lo, hi, lo)
    }
}
