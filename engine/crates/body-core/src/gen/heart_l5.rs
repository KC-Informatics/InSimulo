//! Port of `generators/heart.l5.organelles_and_capillary_lumen/generate.py` (version 3): the inside of the L4 cardiomyocytes
//! in one 12 um tile (sarcomeres, interfibrillar mitochondria, T-tubule pieces). The cells are THE cells of heart.l4 (the
//! shared construction in `heart_tissue.rs` with the L4 parameters); each is filled with a lattice in cell coordinates.
use super::batch::{Batch, Prim, Tier};
use super::heart_l4::template_volume;
use super::heart_tissue::*;
use super::spec::GenSpec;
use super::{BodyQuery, GenInit, TileGenerator};
use crate::genseed::uniform;

const GLOBAL_SEED: i64 = 0;
const SPECIES: &str = "human";
const STREAM_X: u64 = 9;
const STREAM_Y: u64 = 10;
const STREAM_Z: u64 = 11;
const KIND_SAR: i64 = 1;
const KIND_MITO: i64 = 2;
const KIND_TT: i64 = 3;
const CLS_SAR: f32 = 32.0;
const CLS_MITO: f32 = 33.0;
const CLS_TT: f32 = 35.0;
/// `templatelib.RING_XI`: the rings of the cell template (the taper is linear between them, as the mesh)
const RING_XI: [f64; 8] = [0.0, 0.4, 0.7, 0.85, 0.93, 0.97, 0.99, 1.0];

/// The lattice in metres, as `Geo` of the reference.
#[derive(Clone, Debug)]
struct Geo {
    sl: f64,
    az: f64,
    ay: f64,
    by: f64,
    g: f64,
    m: i64,
    py: f64,
    pz: f64,
    rl: f64,
    rt: f64,
    ptt: f64,
    mg: f64,
    nc: f64,
    a_rel: f64,
    z_rel: f64,
    cristae: f64,
    gap4: f64,
    rho: f64,
    rs: [f64; 8],
}

pub struct HeartL5 {
    edge: f64,
    tp: TPar,
    nuc: NucPar,
    geo: Geo,
    sid: String,
}

/// `templatelib.end_scale(xi, 16)`
fn end_scale16(xi: f64) -> f64 {
    let v = 1.0 - xi.abs().powf(16.0);
    v.clamp(0.0, 1.0).powf(1.0 / 16.0)
}

/// `np.interp(x, RING_XI, rs)` (x >= 0)
fn interp(x: f64, rs: &[f64; 8]) -> f64 {
    if x <= RING_XI[0] {
        return rs[0];
    }
    if x >= RING_XI[7] {
        return rs[7];
    }
    let mut i = 0;
    while i + 1 < 7 && x >= RING_XI[i + 1] {
        i += 1;
    }
    let slope = (rs[i + 1] - rs[i]) / (RING_XI[i + 1] - RING_XI[i]);
    slope * (x - RING_XI[i]) + rs[i]
}

pub fn make(i: &GenInit) -> Result<Box<dyn TileGenerator>, String> {
    let s: &GenSpec = i.spec;
    let shared = i.shared.ok_or_else(|| format!("generator {}: needs the spec of {} (shared tissue parameters)", s.id, s.shared_id.clone().unwrap_or_default()))?;
    let tp = TPar::from_spec(shared)?;
    let sph = i.templates.get("nucleus_spheroid").ok_or_else(|| format!("generator {}: template nucleus_spheroid not loaded", s.id))?;
    let nuc = NucPar::from_spec(shared, template_volume(sph).abs())?;
    for t in ["sarcomere_prism", "mitochondrion"] {
        if !i.templates.contains_key(t) {
            return Err(format!("generator {}: template {t} not loaded", s.id));
        }
    }
    for k in [
        "sarcomere_length_um", "myofibril_diameter_um", "myofibril_width_um", "mito_width_um", "element_gap_um", "myofibrils_per_mito_lane",
        "lane_period_um", "mito_length_fraction", "ttubule_diameter_um", "ttubule_keep_probability", "subsarcolemmal_margin_um",
        "nucleus_clearance_um", "a_band_um", "z_disc_um", "cristae_spacing_um",
    ] {
        if !s.par.contains_key(k) {
            return Err(format!("generator {}: parameter {k} missing in generator.json", s.id));
        }
    }
    for k in ["cell_gap_um", "hole_radius_um"] {
        if !shared.par.contains_key(k) {
            return Err(format!("generator {}: parameter {k} missing in generator.json", shared.id));
        }
    }
    let sl = s.p("sarcomere_length_um") * 1e-6;
    let az = s.p("myofibril_diameter_um") * 1e-6;
    let g = s.p("element_gap_um") * 1e-6;
    let rl = s.p("mito_length_fraction");
    let mut rs = [0.0; 8];
    for (k, x) in RING_XI.iter().enumerate() {
        rs[k] = end_scale16(*x);
    }
    let geo = Geo {
        sl,
        az,
        ay: s.p("myofibril_width_um") * 1e-6,
        by: s.p("mito_width_um") * 1e-6,
        g,
        m: s.p("myofibrils_per_mito_lane") as i64,
        py: s.p("lane_period_um") * 1e-6,
        pz: az + g,
        rl,
        rt: s.p("ttubule_diameter_um") * 0.5e-6,
        ptt: s.p("ttubule_keep_probability"),
        mg: s.p("subsarcolemmal_margin_um") * 1e-6,
        nc: s.p("nucleus_clearance_um") * 1e-6,
        a_rel: s.p("a_band_um") * 1e-6 / sl,
        z_rel: s.p("z_disc_um") * 1e-6 / sl,
        cristae: (rl * sl) / (s.p("cristae_spacing_um") * 1e-6),
        gap4: shared.p("cell_gap_um") * 1e-6,
        rho: shared.p("hole_radius_um") * 1e-6,
        rs,
    };
    Ok(Box::new(HeartL5 { edge: s.tile_edge_m, tp, nuc, geo, sid: i.structure_id.to_string() }))
}

impl Geo {
    fn slot_offset(&self, q: i64) -> f64 {
        if q < self.m {
            self.g + q as f64 * (self.ay + self.g) + 0.5 * self.ay
        } else {
            self.g + self.m as f64 * (self.ay + self.g) + 0.5 * self.by
        }
    }

    /// `inside_cell` of the reference for one element.
    #[allow(clippy::too_many_arguments)]
    fn inside_cell(&self, xc: f64, yc: f64, zc: f64, hx: f64, hy: f64, hz: f64, l: f64, m: f64, w: f64) -> bool {
        let (a, b) = (0.5 * m, 0.5 * w);
        let (cy, cz) = (0.5 * (m + self.gap4), 0.5 * (w + self.gap4));
        let cen = [(-cy, -cz), (-cy, cz), (cy, -cz), (cy, cz), (0.0, -cz), (0.0, cz)];
        for sx in [-1.0, 1.0] {
            let xe = xc + sx * hx;
            let s = interp((2.0 * xe / l).abs(), &self.rs);
            for sy in [-1.0, 1.0] {
                let y = yc + sy * hy;
                for sz in [-1.0, 1.0] {
                    let z = zc + sz * hz;
                    if !(y.abs() <= s * a - self.mg && z.abs() <= s * b - self.mg) {
                        return false;
                    }
                    for (ny, nz) in cen {
                        let dy = y - s * ny;
                        let dz = z - s * nz;
                        let rr = s * self.rho + self.mg;
                        if !(dy * dy + dz * dz >= rr * rr) {
                            return false;
                        }
                    }
                }
            }
        }
        true
    }
}

struct Out {
    sar: Batch,
    mito: Batch,
    tt: Batch,
}

impl HeartL5 {
    /// Elements anchored in the box [lo, hi), positions relative to `corner`.
    pub fn region(&self, body: &dyn BodyQuery, lo: V3, hi: V3, corner: V3) -> Vec<Batch> {
        let tis = Tissue::new(&self.tp, body, GLOBAL_SEED, &self.sid);
        let r = self.tp.reach;
        let cells = tis.cells_region([lo[0] - r, lo[1] - r, lo[2] - r], [hi[0] + r, hi[1] + r, hi[2] + r]);
        let mut o = Out {
            sar: Batch::new(Prim::Mesh, Some("sarcomere_prism"), Tier::Illustrative, SPECIES, None),
            mito: Batch::new(Prim::Mesh, Some("mitochondrion"), Tier::Illustrative, SPECIES, None),
            tt: Batch::new(Prim::Tube, None, Tier::Illustrative, SPECIES, None),
        };
        for &ci in &cells.kept {
            let c = &cells.raw[ci];
            let rc = 0.5 * (c.l.powi(2) + c.m.powi(2) + c.w.powi(2)).sqrt();
            let mut d2 = 0.0;
            for a in 0..3 {
                let d = f64::max(f64::max(lo[a] - c.pos[a], c.pos[a] - hi[a]), 0.0);
                d2 += d * d;
            }
            if d2 > rc * rc {
                continue;
            }
            let blk = &cells.blocks[c.blk];
            let nu = nuclei(&self.nuc, c.seed, c.l, c.m, c.w, c.bin);
            self.cell(c, &blk.e, blk.u, &nu, lo, hi, corner, &mut o);
        }
        // Re-use the measured field at this tile, not the camera direction.
        // Axis metadata does not change the resting-coordinate parity vectors.
        let axis=fibre(body, std::array::from_fn(|j|0.5*(lo[j]+hi[j])));
        if dot3(axis,axis)>0.5 {
            for batch in [&mut o.sar,&mut o.mito,&mut o.tt] {
                batch.axis=Some(axis);
                batch.fibre=Some(axis);
            }
        }
        vec![o.sar, o.mito, o.tt]
    }

    #[allow(clippy::too_many_arguments)]
    fn cell(&self, c: &RawCell, e: &[V3; 3], u: f64, nu: &Nuclei, lo: V3, hi: V3, corner: V3, o: &mut Out) {
        let gm = &self.geo;
        let (l, m, w, p) = (c.l, c.m, c.w, c.pos);
        let mut mn = [f64::INFINITY; 3];
        let mut mx = [f64::NEG_INFINITY; 3];
        for x in [lo[0], hi[0]] {
            for y in [lo[1], hi[1]] {
                for z in [lo[2], hi[2]] {
                    let d = [x - p[0], y - p[1], z - p[2]];
                    for a in 0..3 {
                        let v = d[0] * e[a][0] + d[1] * e[a][1] + d[2] * e[a][2];
                        mn[a] = mn[a].min(v);
                        mx[a] = mx[a].max(v);
                    }
                }
            }
        }
        let (xlo, xhi) = (mn[0].max(-0.5 * l), mx[0].min(0.5 * l));
        let (ylo, yhi) = (mn[1].max(-0.5 * m), mx[1].min(0.5 * m));
        let (zlo, zhi) = (mn[2].max(-0.5 * w), mx[2].min(0.5 * w));
        if xlo > xhi || ylo > yhi || zlo > zhi {
            return;
        }
        let (fx, fy, fz) = (uniform(c.seed, STREAM_X), uniform(c.seed, STREAM_Y), uniform(c.seed, STREAM_Z));
        let (k0, k1) = ((xlo / gm.sl - fx).floor() as i64 - 1, (xhi / gm.sl - fx).floor() as i64 + 1);
        let (p0, p1) = ((ylo / gm.py - fy).floor() as i64 - 1, (yhi / gm.py - fy).floor() as i64 + 1);
        let (j0, j1) = ((zlo / gm.pz - fz).floor() as i64 - 1, (zhi / gm.pz - fz).floor() as i64 + 1);
        for kind in [KIND_SAR, KIND_MITO, KIND_TT] {
            let (q_lo, q_hi, hx, hy, hz) = match kind {
                KIND_SAR => (0, gm.m - 1, 0.5 * gm.sl, 0.5 * gm.ay, 0.5 * gm.az),
                KIND_MITO => (gm.m, gm.m, 0.5 * (gm.rl * gm.sl), 0.5 * gm.by, 0.5 * gm.az),
                _ => (gm.m, gm.m, gm.rt, gm.rt, 0.5 * gm.pz),
            };
            for pp in p0..=p1 {
                for q in q_lo..=q_hi {
                    let n = pp * (gm.m + 1) + q;
                    let yc = (pp as f64 + fy) * gm.py + gm.slot_offset(q);
                    let sn = sub_seed_pub(sub_seed_pub(c.seed, kind), n);
                    for j in j0..=j1 {
                        let zc = (j as f64 + fz) * gm.pz;
                        let sj = sub_seed_pub(sn, j);
                        for k in k0..=k1 {
                            let mut xc = (k as f64 + fx) * gm.sl;
                            if kind != KIND_TT {
                                xc += 0.5 * gm.sl;
                            }
                            let mut a = [0.0; 3];
                            for r in 0..3 {
                                a[r] = p[r] + xc * e[0][r] + yc * e[1][r] + zc * e[2][r];
                            }
                            if !in_box(a, lo, hi) {
                                continue;
                            }
                            if !gm.inside_cell(xc, yc, zc, hx, hy, hz, l, m, w) {
                                continue;
                            }
                            let mut clear = true;
                            for qn in 0..nu.n {
                                let ex = (xc - nu.x0[qn]) / (0.5 * nu.len + gm.nc + hx);
                                let ey = yc / (0.5 * nu.d + gm.nc + hy);
                                let ez = zc / (0.5 * nu.d + gm.nc + hz);
                                if !(ex * ex + ey * ey + ez * ez >= 1.0) {
                                    clear = false;
                                }
                            }
                            if !clear {
                                continue;
                            }
                            let es = sub_seed_pub(sj, k);
                            match kind {
                                KIND_TT => {
                                    if !(uniform(es, 1) < gm.ptt) {
                                        continue;
                                    }
                                    let h = 0.5 * gm.pz;
                                    o.tt.index.push((o.tt.points.len() / 4) as u32);
                                    for sg in [-1.0, 1.0] {
                                        for r in 0..3 {
                                            let v = if sg < 0.0 { a[r] - e[2][r] * h } else { a[r] + e[2][r] * h };
                                            o.tt.points.push((v - corner[r]) as f32);
                                        }
                                        o.tt.points.push(gm.rt as f32);
                                    }
                                    o.tt.params.extend_from_slice(&[CLS_TT, 0.0, u as f32, gm.pz as f32]);
                                    o.tt.rank.push(uniform(es, 0));
                                    o.tt.count += 1;
                                }
                                _ => {
                                    let (bt, sx, sy, prm) = if kind == KIND_SAR {
                                        (&mut o.sar, gm.sl, gm.ay, [CLS_SAR, gm.a_rel as f32, gm.z_rel as f32, u as f32])
                                    } else {
                                        (&mut o.mito, gm.rl * gm.sl, gm.by, [CLS_MITO, gm.cristae as f32, 0.0, u as f32])
                                    };
                                    for r in 0..3 {
                                        bt.transforms.extend_from_slice(&[(e[0][r] * sx) as f32, (e[1][r] * sy) as f32, (e[2][r] * gm.az) as f32, (a[r] - corner[r]) as f32]);
                                    }
                                    bt.params.extend_from_slice(&prm);
                                    bt.rank.push(uniform(es, 0));
                                    if kind == KIND_SAR {
                                        // The L4 owner is regenerated from the same material lattice.
                                        bt.cell_lineage.push(c.seed);
                                    }
                                    bt.count += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

impl TileGenerator for HeartL5 {
    fn generate(&self, body: &dyn BodyQuery, tile: [i64; 3]) -> Vec<Batch> {
        let (lo, hi) = tile_box(tile, self.edge);
        self.region(body, lo, hi, lo)
    }
}
