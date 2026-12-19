//! `lobule` motif: the classic hepatic lobule, built so that the L4 tissue reads like liver histology and so that the
//! sinusoids are a flow graph with a real direction (lobule edge -> central vein) for the microcirculation solver.
//!
//! Layout (all from seeded lattices, so tiles agree at their borders):
//!   * lobule centres: the motif's 2D jittered lattice across the organ's global axis (`tissue_axis0`), the same
//!     lattice the L3 `lobule` columns use; a lobule is the Voronoi cell of its centre (polygonal prisms, ~1 mm);
//!   * central vein: an axial tube at each centre;
//!   * portal tracts: at the Voronoi corners (where three lobules meet), with probability `triad_prob`: an axial
//!     portal venule, hepatic arteriole and bile ductule, and a round tract of radius `tract_r_m` kept free of plates;
//!   * sinusoids: `lines` radial lines per lobule, from the lobule edge to the central vein, one tube per z layer
//!     (`cell_m` apart). Lines merge towards the centre like a binary tree (line j survives inside radius
//!     lines * plate_min / (2 pi 2^tz(j)), tz = trailing zeros), so the spacing between neighbouring sinusoids stays
//!     between `plate_min` and twice that from the edge to the vein. Short axial links join neighbouring layers of a
//!     line (anastomoses), so the bed is one connected network;
//!   * hepatocyte plates: one cell thick, between neighbouring lines; each cell is the Voronoi cell of its anchor in
//!     the plate's (radius, z) plane, extruded across the plate as a wedge that stops short of the sinusoids on both
//!     sides. Cells meet edge to edge, a round nucleus in each (a share binucleate), Kupffer cells on the sinusoids.
use super::*;
use crate::genseed::mix;

/// Parameters of a `lobule` motif (the `lobule` object of the motif JSON).
#[derive(Clone, Debug)]
pub(super) struct LobuleP {
    cell: f64,
    plate_min: f64,
    lines: u32,
    sin_r: f64,
    cv_r: f64,
    cv_jit: f64,
    triad_prob: f64,
    tract_r: f64,
    pv_r: f64,
    ha_r: f64,
    bd_r: f64,
    kupffer: f64,
    binuc: f64,
    nuc_d: f64,
    gap: f64,
    /// red cells in the sinusoids: diameter, thickness, volume (m^3), tube haematocrit, mean speed (m/s)
    rbc_d: f64,
    rbc_t: f64,
    rbc_vol: f64,
    tube_hct: f64,
    /// mean red cell speed [female, male] (used when there is no flow profile)
    rbc_v: [f64; 2],
    /// solved sinusoid flow across the lobule (microflow.rs), by sex
    flow: Option<FlowProf>,
    /// L3: gap between neighbouring lobules (the thin connective tissue septum), length of a lobule prism piece
    septum: f64,
    piece3: f64,
    /// classes (1000 + RGB565): nucleus, sinusoid, central vein, portal venule, arteriole, bile duct, Kupffer, red cell,
    /// lobule (L3)
    cls: [f64; 9],
}

/// Red cell speed and blood PO2 along a sinusoid, at knots of u = 0 (central vein) .. 1 (lobule edge, portal side), for
/// [female, male]; and the oxygen dissociation curve and the blood colours that turn it into a red cell's colour.
#[derive(Clone, Debug)]
pub(super) struct FlowProf {
    u: Vec<f64>,
    v: [Vec<f64>; 2],
    po2: [Vec<f64>; 2],
    p50: f64,
    hill_n: f64,
    oxy: [f64; 3],
    deoxy: [f64; 3],
}

fn interp(xs: &[f64], ys: &[f64], x: f64) -> f64 {
    if xs.is_empty() || xs.len() != ys.len() {
        return f64::NAN;
    }
    if x <= xs[0] {
        return ys[0];
    }
    for k in 1..xs.len() {
        if x <= xs[k] {
            let t = (x - xs[k - 1]) / (xs[k] - xs[k - 1]).max(1e-12);
            return ys[k - 1] + t * (ys[k] - ys[k - 1]);
        }
    }
    *ys.last().unwrap()
}

impl FlowProf {
    fn parse(l: &Value) -> Option<FlowProf> {
        let fl = l.get("flow")?;
        let arr = |v: Option<&Value>| -> Vec<f64> { v.and_then(|x| x.as_array()).map(|a| a.iter().filter_map(|y| y.as_f64()).collect()).unwrap_or_default() };
        let u = arr(fl.get("u"));
        let side = |s: &str, k: &str| arr(fl.get(s).and_then(|x| x.get(k)));
        let rgb = |k: &str, d: [f64; 3]| {
            let a = arr(fl.get(k));
            if a.len() >= 3 { [a[0], a[1], a[2]] } else { d }
        };
        let p = FlowProf {
            v: [side("female", "v_m_s"), side("male", "v_m_s")],
            po2: [side("female", "po2_mmHg"), side("male", "po2_mmHg")],
            p50: f(fl, "p50_mmHg", 26.8),
            hill_n: f(fl, "hill_n", 2.7),
            oxy: rgb("rgb_oxy", [0.80, 0.08, 0.10]),
            deoxy: rgb("rgb_deoxy", [0.36, 0.05, 0.16]),
            u,
        };
        let ok = |y: &Vec<f64>| y.len() == p.u.len() && !y.is_empty();
        (p.u.len() >= 2 && p.v.iter().all(ok) && p.po2.iter().all(ok)).then_some(p)
    }
    fn side(male: Option<bool>) -> usize {
        usize::from(male == Some(true))
    }
    /// Q-weighted red cell speed at u for this body (the mean of the two when the sex is unknown).
    fn speed(&self, male: Option<bool>, u: f64) -> f64 {
        match male {
            None => 0.5 * (interp(&self.u, &self.v[0], u) + interp(&self.u, &self.v[1], u)),
            Some(_) => interp(&self.u, &self.v[Self::side(male)], u),
        }
    }
    /// Colour of a red cell at u: oxyhaemoglobin red to deoxy purple-red by its saturation (Hill curve of the blood PO2).
    fn colour(&self, male: Option<bool>, u: f64) -> [f64; 3] {
        let po2 = match male {
            None => 0.5 * (interp(&self.u, &self.po2[0], u) + interp(&self.u, &self.po2[1], u)),
            Some(_) => interp(&self.u, &self.po2[Self::side(male)], u),
        };
        let x = (po2.max(0.0) / self.p50).powf(self.hill_n);
        let so2 = x / (1.0 + x);
        [0, 1, 2].map(|k| self.deoxy[k] + so2 * (self.oxy[k] - self.deoxy[k]))
    }
}

/// Batches a lobule motif fills, in this order (the red cells last: a tile over budget thins them first).
pub(super) const LOB_BATCHES: [(&str, Option<&str>, Prim); 10] = [
    ("hepatocyte", None, Prim::Sheet),
    ("nucleus", Some("ball"), Prim::Mesh),
    ("hepatic_sinusoid", None, Prim::Tube),
    ("central_vein", None, Prim::Tube),
    ("portal_venule", None, Prim::Tube),
    ("hepatic_arteriole", None, Prim::Tube),
    ("interlobular_bile_duct", None, Prim::Tube),
    ("kupffer_cell", Some("astrocyte"), Prim::Mesh),
    ("hepatic_lobule", None, Prim::Sheet),
    ("erythrocyte", Some("rbc"), Prim::Mesh),
];

pub(super) fn parse(m: &Value) -> Option<LobuleP> {
    let l = m.get("lobule")?;
    let c = l.get("rgb");
    let cls = |k: &str, d: [f64; 3]| rgb_class(Some(c.and_then(|x| x.get(k)).cloned().unwrap_or_else(|| serde_json::json!(d))).as_ref());
    Some(LobuleP {
        cell: f(l, "cell_m", 2.5e-5),
        plate_min: f(l, "plate_min_m", 2.4e-5),
        lines: (f(l, "lines", 256.0) as u32).next_power_of_two().clamp(8, 4096),
        sin_r: f(l, "sinusoid_r_m", 4.5e-6),
        cv_r: f(l, "cv_r_m", 3.5e-5),
        cv_jit: f(l, "cv_jitter", 0.15),
        triad_prob: f(l, "triad_prob", 0.75),
        tract_r: f(l, "tract_r_m", 7e-5),
        pv_r: f(l, "pv_r_m", 2.5e-5),
        ha_r: f(l, "ha_r_m", 8e-6),
        bd_r: f(l, "bd_r_m", 9e-6),
        kupffer: f(l, "kupffer_prob", 0.12),
        binuc: f(l, "binucleate", 0.25),
        nuc_d: f(l, "nucleus_d_m", 8.5e-6),
        gap: f(l, "gap_m", 1.0e-6),
        rbc_d: f(l, "rbc_d_m", 7.5e-6),
        rbc_t: f(l, "rbc_t_m", 2.4e-6),
        rbc_vol: f(l, "rbc_volume_um3", 90.0) * 1e-18,
        tube_hct: f(l, "tube_hct", 0.25),
        rbc_v: sexed(l, "rbc_speed_m_s", 3e-4),
        flow: FlowProf::parse(l),
        cls: [
            cls("nucleus", [0.36, 0.26, 0.58]),
            cls("sinusoid", [0.70, 0.12, 0.14]),
            cls("central_vein", [0.42, 0.22, 0.52]),
            cls("portal_venule", [0.42, 0.22, 0.52]),
            cls("arteriole", [0.80, 0.12, 0.14]),
            cls("bile_duct", [0.45, 0.70, 0.30]),
            cls("kupffer", [0.95, 0.80, 0.40]),
            cls("rbc", [0.75, 0.10, 0.12]),
            cls("lobule", [0.62, 0.30, 0.24]),
        ],
        septum: f(l, "septum_m", 1.5e-5),
        piece3: f(l, "piece3_m", 4e-4),
    })
}

/// One lobule near the tile: its centre (2D, across the axis), seed, central vein radius and its neighbours' centres.
struct Lob {
    c: [f64; 2],
    sd: u64,
    rcv: f64,
    nb: Vec<[f64; 2]>,
}

impl Lob {
    /// Distance from the centre along direction e (unit, 2D) to the lobule's Voronoi edge.
    fn edge(&self, e: [f64; 2]) -> f64 {
        let mut t = f64::MAX;
        for n in &self.nb {
            let d = [n[0] - self.c[0], n[1] - self.c[1]];
            let de = d[0] * e[0] + d[1] * e[1];
            if de > 1e-12 {
                t = t.min(0.5 * (d[0] * d[0] + d[1] * d[1]) / de);
            }
        }
        t
    }
}

#[inline]
fn d2(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)
}

impl Recipe {
    /// Lobule centre of lattice cell (i, j) (same formula as `fibres`, so the L3 columns and these lobules coincide).
    fn lob_centre(&self, m: &Motif, ls: &LatticeSeed, i: i64, j: i64) -> Option<([f64; 2], u64)> {
        let sd = ls.cell(i, j, 0);
        if u(sd, 0) >= m.prob {
            return None;
        }
        let p = m.pitch;
        Some(([(i as f64 + 0.5 + m.jitter * (2.0 * u(sd, 1) - 1.0)) * p, (j as f64 + 0.5 + m.jitter * (2.0 * u(sd, 2) - 1.0)) * p], sd))
    }

    pub(super) fn lobules(&self, m: &Motif, lp: &LobuleP, pr: &Probe, tile: [i64; 3], out: &mut [Batch], base: usize, corner: V3) {
        let (lo, hi) = tile_box(tile, self.edge);
        let a = pr.axis0();
        let bb = perp(a);
        let cc = cross(a, bb);
        let w3 = |x: f64, y: f64, z: f64| add(add(mul(bb, x), mul(cc, y)), mul(a, z));
        let inr = |q: V3| {
            let d = pr.depth(q);
            d.is_finite() && d >= m.d0 && d <= m.d1
        };
        // the tile box in (x, y, z) = (bb, cc, a) coordinates
        let mut rx = (f64::MAX, f64::MIN);
        let mut ry = rx;
        let mut rz = rx;
        for k in 0..8 {
            let q = [if k & 1 == 0 { lo[0] } else { hi[0] }, if k & 2 == 0 { lo[1] } else { hi[1] }, if k & 4 == 0 { lo[2] } else { hi[2] }];
            let (x, y, z) = (dot(q, bb), dot(q, cc), dot(q, a));
            rx = (rx.0.min(x), rx.1.max(x));
            ry = (ry.0.min(y), ry.1.max(y));
            rz = (rz.0.min(z), rz.1.max(z));
        }
        let ls = self.lseed(&m.lattice);
        let p = m.pitch;
        // lattice centres in a window around the tile (5 x 5 cells beyond the tile's own range covers every Voronoi
        // neighbour of every lobule that touches the tile)
        let (i0, i1) = ((rx.0 / p).floor() as i64 - 3, (rx.1 / p).floor() as i64 + 3);
        let (j0, j1) = ((ry.0 / p).floor() as i64 - 3, (ry.1 / p).floor() as i64 + 3);
        let mut cents: Vec<([f64; 2], u64, i64, i64)> = vec![];
        for i in i0..=i1 {
            for j in j0..=j1 {
                if let Some((c, sd)) = self.lob_centre(m, &ls, i, j) {
                    cents.push((c, sd, i, j));
                }
            }
        }
        let rect_d2 = |c: [f64; 2]| {
            let dx = (rx.0 - c[0]).max(0.0).max(c[0] - rx.1);
            let dy = (ry.0 - c[1]).max(0.0).max(c[1] - ry.1);
            dx * dx + dy * dy
        };
        // ---- portal tracts at the Voronoi corners (all tracts within reach of the tile: they also clear the plates)
        let mut tracts: Vec<([f64; 2], u64)> = vec![];
        let seg = self.edge.min(4.0 * lp.cell);
        let tract_reach = seg + 2.0 * lp.cell;
        let reach = 1.6 * p;
        for x in 0..cents.len() {
            for y in (x + 1)..cents.len() {
                if d2(cents[x].0, cents[y].0) > reach * reach {
                    continue;
                }
                for z in (y + 1)..cents.len() {
                    let (pa, pb, pc) = (cents[x].0, cents[y].0, cents[z].0);
                    if d2(pa, pc) > reach * reach || d2(pb, pc) > reach * reach {
                        continue;
                    }
                    let dd = 2.0 * (pa[0] * (pb[1] - pc[1]) + pb[0] * (pc[1] - pa[1]) + pc[0] * (pa[1] - pb[1]));
                    if dd.abs() < 1e-18 {
                        continue;
                    }
                    let (sa, sb, sc) = (pa[0] * pa[0] + pa[1] * pa[1], pb[0] * pb[0] + pb[1] * pb[1], pc[0] * pc[0] + pc[1] * pc[1]);
                    let v = [(sa * (pb[1] - pc[1]) + sb * (pc[1] - pa[1]) + sc * (pa[1] - pb[1])) / dd, (sa * (pc[0] - pb[0]) + sb * (pa[0] - pc[0]) + sc * (pb[0] - pa[0])) / dd];
                    // only corners whose tract can reach a cell or sinusoid piece of this tile, and only true Voronoi
                    // corners (no centre closer than the three)
                    // (L3 keeps every corner: a lobule prism owned here cuts its corners at its tracts, wherever they are)
                    if self.level >= 4 && rect_d2(v) > (lp.tract_r + tract_reach).powi(2) {
                        continue;
                    }
                    let r2 = d2(v, pa);
                    if cents.iter().enumerate().any(|(w, c)| w != x && w != y && w != z && d2(v, c.0) < r2 * (1.0 - 1e-9)) {
                        continue;
                    }
                    // seed from the three cells (order free)
                    let mut ids = [(cents[x].2, cents[x].3), (cents[y].2, cents[y].3), (cents[z].2, cents[z].3)];
                    ids.sort();
                    let ts = mix(mix(mix(ls.cell(ids[0].0, ids[0].1, 7), ids[1].0 * 7919 + ids[1].1), ids[2].0 * 104729 + ids[2].1), 3);
                    if u(ts, 0) < lp.triad_prob {
                        tracts.push((v, ts));
                    }
                }
            }
        }
        let in_tract = |q: [f64; 2], pad: f64| tracts.iter().any(|t| d2(q, t.0) < (lp.tract_r + pad).powi(2));
        // axial tube pieces through (x, y), radius r, emitted by the tile owning each piece's start
        let axial = |b: &mut Batch, x: f64, y: f64, r: f64, sd: u64, cls: f64| {
            let off = u(sd, 9) * seg;
            for k in (((rz.0 - off) / seg).floor() as i64 - 1)..=(((rz.1 - off) / seg).floor() as i64) {
                let z0 = k as f64 * seg + off;
                let s = w3(x, y, z0);
                if !owned(s, tile, self.edge) {
                    continue;
                }
                let pts: Vec<V3> = (0..=4).map(|t| w3(x, y, z0 + seg * t as f64 / 4.0)).collect();
                if pts.iter().all(|q| inr(*q)) {
                    push_tube(b, &pts, r, corner, [cls, 0.0, 0.0, 0.0], u(mix(sd, k), 5));
                }
            }
        };
        for (v, ts) in &tracts {
            if rect_d2(*v) > lp.tract_r.powi(2) {
                continue;
            }
            let ph = TAU * u(*ts, 1);
            let o = |r: f64, ang: f64| (v[0] + r * ang.cos(), v[1] + r * ang.sin());
            let (px, py) = o(0.25 * lp.tract_r, ph);
            let (hx, hy) = o(0.55 * lp.tract_r, ph + 2.2);
            let (dx, dy) = o(0.55 * lp.tract_r, ph - 2.0);
            axial(&mut out[base + 4], px, py, lp.pv_r * (0.8 + 0.4 * u(*ts, 2)), mix(*ts, 1), lp.cls[3]);
            axial(&mut out[base + 5], hx, hy, lp.ha_r * (0.8 + 0.4 * u(*ts, 3)), mix(*ts, 2), lp.cls[4]);
            axial(&mut out[base + 6], dx, dy, lp.bd_r * (0.8 + 0.4 * u(*ts, 4)), mix(*ts, 3), lp.cls[5]);
        }
        if self.level < 4 {
            // Only the L3 overview uses grouped cords. Keep the exact L4 bed below.
            out[base + 2].tier = Tier::Illustrative;
            out[base + 8].tier = Tier::Illustrative;
            out[base + 8].prim = Prim::Tube;
            out[base + 8].sheet_prisms = false;
            for (ci, (c, sd, _, _)) in cents.iter().enumerate() {
                if rect_d2(*c) > (1.4 * p).powi(2) {
                    continue;
                }
                let h0 = 2.0 * p;
                let mut poly: Vec<[f64; 2]> = vec![[-h0, -h0], [h0, -h0], [h0, h0], [-h0, h0]];
                for (o, oc) in cents.iter().enumerate() {
                    if o == ci || d2(oc.0, *c) > (2.6 * p).powi(2) {
                        continue;
                    }
                    let d = [oc.0[0] - c[0], oc.0[1] - c[1]];
                    let dl = (d[0] * d[0] + d[1] * d[1]).sqrt();
                    poly = clip_half(&poly, d, 0.5 * dl * dl - 0.5 * lp.septum * dl);
                    if poly.len() < 3 {
                        break;
                    }
                }
                // cut the corner where a portal tract sits (the tract's connective tissue, not hepatocytes)
                for (v, _) in tracts.iter() {
                    let d = [v[0] - c[0], v[1] - c[1]];
                    let dl = (d[0] * d[0] + d[1] * d[1]).sqrt();
                    if dl < 1.3 * p && dl > lp.tract_r {
                        poly = clip_half(&poly, d, dl * (dl - lp.tract_r));
                    }
                }
                if poly.len() < 3 {
                    continue;
                }
                fix_count(&mut poly, PACK_K);
                let rcv = lp.cv_r * (1.0 + lp.cv_jit * (2.0 * u(*sd, 4) - 1.0));
                // the vein: emitted by whichever tile owns each piece's start (axial() tests ownership)
                axial(&mut out[base + 3], c[0], c[1], rcv, mix(*sd, 21), lp.cls[2]);
                let sl = lp.piece3;
                let off = u(*sd, 6) * sl;
                for kz in (((rz.0 - off) / sl).floor() as i64 - 1)..=(((rz.1 - off) / sl).floor() as i64) {
                    let z0 = kz as f64 * sl + off;
                    let z1 = z0 + sl;
                    let mid = w3(c[0], c[1], 0.5 * (z0 + z1));
                    if !owned(mid, tile, self.edge) {
                        continue;
                    }
                    // keep a piece whose middle and most corners lie in the tissue
                    let corners_in = poly.iter().filter(|v| inr(w3(c[0] + v[0], c[1] + v[1], 0.5 * (z0 + z1)))).count();
                    if !inr(mid) || corners_in * 4 < poly.len() * 3 {
                        continue;
                    }
                    super::plates::fan(
                        &mut out[base..], &poly, mid, [bb, cc, a],
                        rcv, sl, mix(*sd, 500 + kz), corner,
                    );
                }
            }
            if out[base + 3].count > 0 {
                out[base + 3].drug_xi = vec![1.0; out[base + 3].count];
            }
            if out[base + 4].count > 0 {
                out[base + 4].drug_xi = vec![0.0; out[base + 4].count];
            }
            if out[base + 5].count > 0 {
                out[base + 5].drug_xi = vec![0.0; out[base + 5].count];
            }
            return;
        }
        // ---- lobules that touch the tile
        let n = lp.lines as i64;
        let dth = TAU / n as f64;
        let s0 = lp.plate_min;
        // radius inside which lines of trailing-zero count < m are gone
        let r_of = |mm: u32| n as f64 * s0 / (TAU * (1u64 << mm) as f64);
        let tz = |j: i64| -> u32 { if j.rem_euclid(n) == 0 { 63 } else { (j.rem_euclid(n) as u64).trailing_zeros() } };
        let half_diag = 0.5 * ((rx.1 - rx.0).powi(2) + (ry.1 - ry.0).powi(2)).sqrt();
        // red cell spacing in a sinusoid: one cell's volume per tube haematocrit x lumen cross-section
        let rbc_s = lp.rbc_vol / (lp.tube_hct * std::f64::consts::PI * lp.sin_r * lp.sin_r);
        let male = pr.body.male();
        let mut drug_polys: Vec<(Vec<([f64; 3], f64, f64)>, f64)> = vec![];
        let mut drug_emit_poly: Vec<bool> = vec![];
        let mut hep_centres: Vec<[f64; 3]> = vec![];
        let sin_pad = 1.0 * seg;
        let in_sin_halo = |q: V3| (0..3).all(|d| q[d] >= lo[d] - sin_pad && q[d] <= hi[d] + sin_pad);
        for (ci, (c, sd, _, _)) in cents.iter().enumerate() {
            // a lobule reaches at most ~1.3 pitches from its centre
            if rect_d2(*c) > (1.4 * p).powi(2) {
                continue;
            }
            let lob = Lob {
                c: *c,
                sd: *sd,
                rcv: lp.cv_r * (1.0 + lp.cv_jit * (2.0 * u(*sd, 4) - 1.0)),
                nb: cents.iter().enumerate().filter(|(k, o)| *k != ci && d2(o.0, *c) < (2.6 * p).powi(2)).map(|(_, o)| o.0).collect(),
            };
            let tc = [0.5 * (rx.0 + rx.1), 0.5 * (ry.0 + ry.1)];
            // radius and angle ranges of the tile seen from the centre
            let rmin = rect_d2(*c).sqrt();
            let mut rmax: f64 = 0.0;
            for k in 0..4 {
                let q = [if k & 1 == 0 { rx.0 } else { rx.1 }, if k & 2 == 0 { ry.0 } else { ry.1 }];
                rmax = rmax.max(d2(q, *c).sqrt());
            }
            let (th0, th1) = if rmin <= 1e-12 || rmin < 0.6 * half_diag {
                (0.0, TAU)
            } else {
                let ref_a = (tc[1] - c[1]).atan2(tc[0] - c[0]);
                let mut lo_a = f64::MAX;
                let mut hi_a = f64::MIN;
                for k in 0..4 {
                    let q = [if k & 1 == 0 { rx.0 } else { rx.1 }, if k & 2 == 0 { ry.0 } else { ry.1 }];
                    let mut da = (q[1] - c[1]).atan2(q[0] - c[0]) - ref_a;
                    while da > std::f64::consts::PI {
                        da -= TAU;
                    }
                    while da < -std::f64::consts::PI {
                        da += TAU;
                    }
                    lo_a = lo_a.min(da);
                    hi_a = hi_a.max(da);
                }
                (ref_a + lo_a, ref_a + hi_a)
            };
            let full = th1 - th0 >= TAU - 1e-9;
            // line j: jittered angle (fixed along the line)
            let theta = |j: i64| -> f64 {
                let jm = j.rem_euclid(n);
                let wraps = (j - jm) / n;
                TAU * wraps as f64 + dth * (jm as f64 + 0.3 * (u(mix(lob.sd, 11), jm) - 0.5))
            };
            // radius inside which line j stops (it has joined its neighbour): the binary-tree radius of its level, jittered
            // +-25 % per line; lines of the top level run on to the central vein
            let lv_top = {
                let mut t = 0u32;
                while t < 40 && r_of(t) > lob.rcv {
                    t += 1;
                }
                t
            };
            let rdie = |j: i64| -> f64 {
                let jm = j.rem_euclid(n);
                let t = tz(jm);
                if t >= lv_top { lob.rcv - 0.5 * lp.sin_r } else { r_of(t) * (1.0 + 0.5 * (u(mix(lob.sd, 1000 + jm), 5) - 0.5)) }
            };
            let jlo = if full { 0 } else { (th0 / dth).floor() as i64 - 2 };
            let jhi = if full { n - 1 } else { (th1 / dth).ceil() as i64 + 2 };
            // central vein (L4 draws it; the L3 columns hide it)
            if rect_d2(*c) < (lob.rcv + 1e-6).powi(2) {
                axial(&mut out[base + 3], c[0], c[1], lob.rcv, mix(lob.sd, 21), lp.cls[2]);
            }
            // ---- sinusoids
            let zl0 = ((rz.0 - lp.cell) / lp.cell).floor() as i64 - 1;
            let zl1 = ((rz.1 + lp.cell) / lp.cell).floor() as i64 + 1;
            for j in jlo..=jhi {
                let jm = j.rem_euclid(n);
                let th = theta(j);
                let e = [th.cos(), th.sin()];
                let r_in = rdie(jm).max(lob.rcv - 0.5 * lp.sin_r);
                let r_out = lob.edge(e) - 0.5 * lp.sin_r;
                if !(r_out > r_in) || r_in > rmax + seg || r_out < rmin - seg {
                    continue;
                }
                let ls_j = mix(lob.sd, 1000 + jm);
                let zoff = u(ls_j, 1);
                let nseg = ((r_out - r_in) / seg).ceil().max(1.0) as i64;
                let sl = (r_out - r_in) / nseg as f64;
                for l in zl0..=zl1 {
                    let zs = (l as f64 + 0.5 + 0.5 * zoff) * lp.cell;
                    let lsl = mix(ls_j, l);
                    let ph = TAU * u(lsl, 2);
                    let at = |r: f64| w3(c[0] + e[0] * r, c[1] + e[1] * r, zs + 0.12 * lp.cell * (r / (1.7 * lp.cell) + ph).sin());
                    let k0 = (((rmin - seg - r_in) / sl).floor() as i64).max(0);
                    let k1 = (((rmax + seg - r_in) / sl).ceil() as i64).min(nseg - 1);
                    for k in k0..=k1 {
                        let ra = r_in + k as f64 * sl;
                        let s = at(ra);
                        let is_own = owned(s, tile, self.edge);
                        if !is_own && !in_sin_halo(s) {
                            continue;
                        }
                        let ns = (sl / (0.4 * lp.cell)).ceil().max(2.0) as usize;
                        let mut run: Vec<V3> = vec![];
                        let mut run_u: Vec<([f64; 3], f64, f64)> = vec![];
                        let kseed = mix(lsl, k);
                        let r_cv_safe = lob.rcv.max(5.0e-6);
                        let r_out_safe = r_out.max(r_cv_safe * 1.05);
                        let ln_denom = (r_out_safe / r_cv_safe).ln().max(1e-9);
                        let r2_denom = (r_out_safe * r_out_safe - r_cv_safe * r_cv_safe).max(1e-12);
                        let p_harm = |r: f64| ((r.max(r_cv_safe) / r_cv_safe).ln() / ln_denom).clamp(0.0, 1.0);
                        let f_area = |r: f64| ((r_out_safe * r_out_safe - r * r) / r2_denom).clamp(0.0, 1.0);
                        let mut flush = |run: &mut Vec<V3>, run_u: &mut Vec<([f64; 3], f64, f64)>, b: &mut Batch| {
                            if run.len() >= 2 {
                                if is_own {
                                    push_tube(b, run, lp.sin_r, corner, [lp.cls[1], 0.0, 0.0, 0.0], u(kseed, 5));
                                }
                                drug_polys.push((std::mem::take(run_u), lp.sin_r));
                                drug_emit_poly.push(is_own);
                            } else {
                                run_u.clear();
                            }
                            run.clear();
                        };
                        for t in 0..=ns {
                            let r = ra + sl * t as f64 / ns as f64;
                            let q2 = [c[0] + e[0] * r, c[1] + e[1] * r];
                            let q = at(r);
                            if inr(q) && !in_tract(q2, -lp.sin_r) {
                                run.push(q);
                                run_u.push((q, p_harm(r), f_area(r)));
                            } else {
                                flush(&mut run, &mut run_u, &mut out[base + 2]);
                            }
                        }
                        flush(&mut run, &mut run_u, &mut out[base + 2]);
                        // anastomosis to the next layer up
                        if u(kseed, 6) < 0.35 {
                            let r = ra + sl * u(kseed, 7);
                            let q2 = [c[0] + e[0] * r, c[1] + e[1] * r];
                            let zs1 = (l as f64 + 1.5 + 0.5 * zoff) * lp.cell;
                            let p0 = at(r);
                            let p1 = w3(q2[0], q2[1], zs1 + 0.12 * lp.cell * (r / (1.7 * lp.cell) + TAU * u(mix(ls_j, l + 1), 2)).sin());
                            if inr(p0) && inr(p1) && !in_tract(q2, 0.0) {
                                let mid = add(mul(add(p0, p1), 0.5), w3(e[0] * 0.15 * lp.cell, e[1] * 0.15 * lp.cell, 0.0));
                                if is_own {
                                    push_tube(&mut out[base + 2], &[p0, mid, p1], lp.sin_r * 0.9, corner, [lp.cls[1], 0.0, 0.0, 0.0], u(kseed, 8));
                                }
                                let ph_r = p_harm(r);
                                let fa_r = f_area(r);
                                drug_polys.push((vec![(p0, ph_r, fa_r), (mid, ph_r, fa_r), (p1, ph_r, fa_r)], lp.sin_r * 0.9));
                                drug_emit_poly.push(is_own);
                            }
                        }
                        if !is_own {
                            continue;
                        }
                        // Kupffer cell resting on this piece
                        if u(kseed, 9) < lp.kupffer {
                            let r = ra + sl * u(kseed, 10);
                            let q = at(r);
                            if inr(q) {
                                let x = w3(e[0], e[1], 0.0);
                                let y = cross(a, x);
                                let sz = 1.6 * lp.sin_r;
                                push_mesh(&mut out[base + 7], mul(x, 1.4 * sz), mul(y, sz), mul(a, sz), q, corner, [lp.cls[6], u(kseed, 11), 0.0, 0.0], u(kseed, 12));
                            }
                        }
                        // red cells, single file towards the central vein. One spacing and phase per line and layer, and
                        // every piece of the line a whole number of spacings long, so a cell leaving a piece at its inner
                        // end is the next piece's first cell: the detail shader slides each one inwards by
                        // fract(t v / s + phase) * s (params z = speed, w = -spacing).
                        let s_rbc = rbc_s;
                        let nr = (sl / s_rbc).round().max(1.0) as i64;
                        let sp = sl / nr as f64;
                        let phase = u(lsl, 3);
                        // speed from the solved flow across the lobule at the piece's middle (u = 0 at the central vein,
                        // 1 at the edge), +-15 % per line (the spread of single sinusoids about the flow-weighted mean)
                        let uf = |r: f64| ((r - lob.rcv) / (r_out - lob.rcv).max(1e-9)).clamp(0.0, 1.0);
                        let vel = match &lp.flow {
                            Some(fp) => fp.speed(male, uf(ra + 0.5 * sl)) * (0.85 + 0.3 * u(ls_j, 4)),
                            None => by_sex(lp.rbc_v, male) * (0.7 + 0.6 * u(ls_j, 4)),
                        };
                        for i in 0..nr {
                            let r = ra + sl - i as f64 * sp;
                            let q2 = [c[0] + e[0] * r, c[1] + e[1] * r];
                            let q = at(r);
                            if !inr(q) || in_tract(q2, 0.0) || r - sp < lob.rcv {
                                continue;
                            }
                            let dir = norm(sub(at(r - sp), q));
                            let side = norm(cross(dir, a));
                            let up = cross(side, dir);
                            push_mesh(&mut out[base + 9], mul(side, lp.rbc_d), mul(up, lp.rbc_d), mul(dir, lp.rbc_t), q, corner,
                                      [lp.flow.as_ref().map_or(lp.cls[7], |fp| class_of(fp.colour(male, uf(r)))), phase, vel, -sp], u(mix(kseed, 100 + i), 1));
                        }
                    }
                }
            }
            // ---- hepatocyte plates: plate (j, mm) lies between lines j and j + 2^mm, from where both are alive out to
            // where the line half way between them begins (the plate splits in two there); the death radii are jittered
            // per line, so the splits are staggered and do not line up into an arc
            for mm in 0..=lv_top {
                // coarse test with the jitter's bounds
                let lo_b = (0.75 * r_of(mm)).max(lob.rcv);
                let hi_b = if mm == 0 { f64::MAX } else { 1.25 * r_of(mm - 1) };
                if lo_b > rmax + lp.cell || hi_b < rmin - lp.cell {
                    continue;
                }
                let step = 1i64 << mm.min(40);
                if step > n {
                    break;
                }
                // plate j .. j + step; round the whole lobule each plate once
                let (ja, jb) = if full { (0, n - step) } else { ((jlo.div_euclid(step) - 1) * step, jhi + step) };
                let mut j = ja;
                while j <= jb {
                    let (ta, tb) = (theta(j), theta(j + step));
                    let r_lo = rdie(j).max(rdie(j + step)).max(lob.rcv + lp.gap);
                    let r_hi = if mm == 0 { f64::MAX } else { rdie(j + step / 2) };
                    j += step;
                    if r_lo >= r_hi || r_lo > rmax + lp.cell || r_hi < rmin - lp.cell {
                        continue;
                    }
                    let thc = 0.5 * (ta + tb);
                    let al = 0.5 * (tb - ta);
                    if !(al > 0.0) {
                        continue;
                    }
                    let ec = [thc.cos(), thc.sin()];
                    let tcv = [-ec[1], ec[0]];
                    let r_edge = lob.edge(ec) - lp.gap - 0.5 * lp.sin_r;
                    let r_top = r_hi.min(r_edge);
                    if r_top <= r_lo {
                        continue;
                    }
                    // half thickness of the plate at radius r (stops short of the sinusoid on either side)
                    let half = |r: f64| (r * al.tan() - (lp.sin_r + lp.gap) / al.cos()).max(0.0);
                    let ps = mix(lob.sd, ((mm as i64) << 24) | (j - step).rem_euclid(n));
                    let nrow = if r_hi == f64::MAX { i64::MAX } else { ((r_hi - r_lo) / lp.cell).round().max(1.0) as i64 };
                    let hr = if r_hi == f64::MAX { lp.cell } else { (r_hi - r_lo) / nrow as f64 };
                    let zo = u(ps, 1);
                    let jit = 0.32;
                    let anchor = |k: i64, l: i64| -> ([f64; 2], u64) {
                        let s = mix(mix(ps, k), l);
                        ([r_lo + (k as f64 + 0.5 + jit * (2.0 * u(s, 1) - 1.0)) * hr, (l as f64 + 0.5 + zo + jit * (2.0 * u(s, 2) - 1.0)) * lp.cell], s)
                    };
                    let k0 = (((rmin - r_lo) / hr).floor() as i64 - 1).max(0);
                    let k1 = (((rmax.min(r_top) - r_lo) / hr).ceil() as i64 + 1).min(nrow.saturating_sub(1));
                    let l0 = ((rz.0 / lp.cell).floor() as i64) - 2;
                    let l1 = ((rz.1 / lp.cell).floor() as i64) + 2;
                    let h0 = 1.2 * lp.cell;
                    let q_pad = 1.5 * h0;
                    let mut poly: Vec<[f64; 2]> = Vec::with_capacity(16);
                    let mut buf: Vec<[f64; 2]> = Vec::with_capacity(16);
                    for k in k0..=k1 {
                        for l in l0..=l1 {
                            let (q, s) = anchor(k, l);
                            if q[0] > r_top || half(q[0]) < 0.25 * lp.cell * 0.5 {
                                continue;
                            }
                            let q_world = w3(c[0] + ec[0] * q[0], c[1] + ec[1] * q[0], q[1]);
                            if q_world[0] < lo[0] - q_pad || q_world[0] > hi[0] + q_pad
                                || q_world[1] < lo[1] - q_pad || q_world[1] > hi[1] + q_pad
                                || q_world[2] < lo[2] - q_pad || q_world[2] > hi[2] + q_pad
                            {
                                continue;
                            }
                            poly.clear();
                            poly.extend_from_slice(&[[-h0, -h0], [h0, -h0], [h0, h0], [-h0, h0]]);
                            for dk in -1..=1i64 {
                                for dl in -1..=1i64 {
                                    if (dk == 0 && dl == 0) || k + dk < 0 || k + dk >= nrow {
                                        continue;
                                    }
                                    let (o, _) = anchor(k + dk, l + dl);
                                    let dq = [o[0] - q[0], o[1] - q[1]];
                                    clip_half_into(&mut poly, &mut buf, dq, 0.5 * (dq[0] * dq[0] + dq[1] * dq[1]));
                                }
                            }
                            clip_half_into(&mut poly, &mut buf, [-1.0, 0.0], q[0] - r_lo);
                            clip_half_into(&mut poly, &mut buf, [1.0, 0.0], r_top - q[0]);
                            if poly.len() < 3 {
                                continue;
                            }
                            let cen = poly.iter().fold([0.0, 0.0], |acc, v| [acc[0] + v[0] / poly.len() as f64, acc[1] + v[1] / poly.len() as f64]);
                            let rc = q[0] + cen[0];
                            let zc = q[1] + cen[1];
                            let pc2 = [c[0] + ec[0] * rc, c[1] + ec[1] * rc];
                            let pc = w3(pc2[0], pc2[1], zc);
                            if !owned(pc, tile, self.edge) || !inr(pc) || in_tract(pc2, 0.5 * lp.cell) {
                                continue;
                            }
                            for v in &mut poly {
                                let d = [v[0] - cen[0], v[1] - cen[1]];
                                let l = (d[0] * d[0] + d[1] * d[1]).sqrt().max(1e-12);
                                let sh = (1.0 - lp.gap / l).max(0.2);
                                *v = [cen[0] + d[0] * sh, cen[1] + d[1] * sh];
                            }
                            fix_count(&mut poly, PACK_K);
                            let wp = |v: [f64; 2], side: f64| {
                                let r = q[0] + v[0];
                                let t = side * half(r);
                                w3(c[0] + ec[0] * r + tcv[0] * t, c[1] + ec[1] * r + tcv[1] * t, q[1] + v[1])
                            };
                            let b = &mut out[base];
                            let first = (b.points.len() / 4) as u32;
                            let mut put = |p3: V3| b.points.extend_from_slice(&[(p3[0] - corner[0]) as f32, (p3[1] - corner[1]) as f32, (p3[2] - corner[2]) as f32, 0.0]);
                            // the (r, z) polygon is counter-clockwise seen from -t, so the "top" face is on the -t side
                            for v in &poly {
                                put(wp(*v, -1.0));
                            }
                            for v in &poly {
                                put(wp(*v, 1.0));
                            }
                            put(wp(cen, -1.0));
                            put(wp(cen, 1.0));
                            let kk = PACK_K as u32;
                            let (ac, bc) = (first + 2 * kk, first + 2 * kk + 1);
                            for e2 in 0..kk {
                                let (a0, a1) = (first + e2, first + (e2 + 1) % kk);
                                let (b0, b1) = (first + kk + e2, first + kk + (e2 + 1) % kk);
                                b.index.extend_from_slice(&[ac, a0, a1, bc, b1, b0, a0, b0, a1, a1, b0, b1]);
                            }
                            b.params.extend_from_slice(&[m.variants[0].class as f32, u(s, 12) as f32, first as f32, (2 * kk + 2) as f32]);
                            b.rank.push(u(s, 13));
                            b.count += 1;
                            hep_centres.push(pc);
                            // nucleus (or two), round, centred, never wider than the plate
                            let thick = 2.0 * half(rc);
                            let nd = lp.nuc_d.min(0.8 * thick).max(0.3 * lp.nuc_d);
                            let two = u(s, 14) < lp.binuc;
                            let x3 = w3(ec[0], ec[1], 0.0);
                            let t3 = w3(tcv[0], tcv[1], 0.0);
                            let nb = &mut out[base + 1];
                            if two {
                                let nd2 = nd * 0.85;
                                for sgn in [-1.0, 1.0] {
                                    let pz = add(pc, mul(a, sgn * 0.27 * lp.cell));
                                    push_mesh(nb, mul(x3, nd2), mul(t3, nd2), mul(a, nd2), pz, corner, [lp.cls[0], u(s, 15), 0.0, 0.0], u(s, 13));
                                }
                            } else {
                                push_mesh(nb, mul(x3, nd), mul(t3, nd), mul(a, nd), pc, corner, [lp.cls[0], u(s, 15), 0.0, 0.0], u(s, 13));
                            }
                        }
                    }
                }
            }
        }
        // Solve dimensionless drug clearance coordinate xi on the tile's actual drawn sinusoids + 1-piece halo,
        // and project onto every drawn hepatocyte via drugflow's CSR spatial grid.
        if !drug_polys.is_empty() || !hep_centres.is_empty() {
            let mp = if male == Some(true) {
                crate::gen::microflow::MicroParams::liver_male()
            } else {
                crate::gen::microflow::MicroParams::liver_female()
            };
            let (poly_xi, cell_xi) = crate::gen::drugflow::solve_drawn_bed_xi(&drug_polys, &hep_centres, &mp, 1.5e-6);
            for (pi, &emitted) in drug_emit_poly.iter().enumerate() {
                if emitted {
                    out[base + 2].drug_xi.extend_from_slice(&poly_xi[pi]);
                }
            }
            out[base].drug_xi = cell_xi;
        }
        if out[base + 3].count > 0 {
            out[base + 3].drug_xi = vec![1.0; out[base + 3].count];
        }
        if out[base + 4].count > 0 {
            out[base + 4].drug_xi = vec![0.0; out[base + 4].count];
        }
        if out[base + 5].count > 0 {
            out[base + 5].drug_xi = vec![0.0; out[base + 5].count];
        }
        // Oxygen transport coordinates [axial_s, radial_rho] from the tile's actually drawn sinusoids:
        // sinusoid drug_xi runs 0.0 (portal tract) -> 1.0 (central vein) along solved lobular flow.
        {
            use crate::gen::oxygen::{collect_cap_segs, tag_batch_from_index, CapSpatialIndex};
            let n_sin_pts = out[base + 2].points.len() / 4;
            if n_sin_pts > 0 {
                if out[base + 2].drug_xi.len() == n_sin_pts {
                    out[base + 2].o2_coord = out[base + 2]
                        .drug_xi
                        .iter()
                        .map(|&x| [x.clamp(0.0, 1.0), 0.0])
                        .collect();
                } else {
                    out[base + 2].o2_coord = vec![[0.5, 0.0]; n_sin_pts];
                }
            }
            if out[base + 3].count > 0 {
                out[base + 3].o2_coord = vec![[1.0, 0.0]; out[base + 3].points.len() / 4];
            }
            if out[base + 4].count > 0 {
                out[base + 4].o2_coord = vec![[0.0, 0.0]; out[base + 4].points.len() / 4];
            }
            if out[base + 5].count > 0 {
                out[base + 5].o2_coord = vec![[0.0, 0.0]; out[base + 5].points.len() / 4];
            }
            let mut segs = Vec::new();
            collect_cap_segs(&out[base + 2], &mut segs);
            collect_cap_segs(&out[base + 3], &mut segs);
            collect_cap_segs(&out[base + 4], &mut segs);
            collect_cap_segs(&out[base + 5], &mut segs);
            if !segs.is_empty() {
                let idx = CapSpatialIndex::build(segs, 32e-6);
                let r_k = 14.0e-6; // hepatocyte plate half-width (matching oxygen_organs.json)
                tag_batch_from_index(&mut out[base], &idx, r_k, false); // hepatocyte sheet vertices
                tag_batch_from_index(&mut out[base + 1], &idx, r_k, false); // nuclei
                tag_batch_from_index(&mut out[base + 7], &idx, r_k, true); // Kupffer cells on sinusoid wall
                tag_batch_from_index(&mut out[base + 9], &idx, r_k, true); // erythrocytes in sinusoid lumen
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Ball(f64);
    impl BodyQuery for Ball {
        fn field(&self, name: &str, p: [f64; 3]) -> Option<[f64; 3]> {
            match name {
                "signed_distance" => Some([dot(p, p).sqrt() - self.0, 0.0, 0.0]),
                "tissue_axis" | "tissue_axis0" => Some([0.0, 0.0, 1.0]),
                _ => None,
            }
        }
        fn inside(&self, p: [f64; 3]) -> bool {
            dot(p, p).sqrt() < self.0
        }
    }

    fn recipe(level: u32) -> Recipe {
        let j = serde_json::json!({"motifs":[{"name":"liver","kind":"lobule","levels":[3,4],"d_m":[0.0,1.0],"pitch_m":1.1e-3,
            "jitter":0.25,"lattice":"lobule","rgb":[0.72,0.38,0.30],"cell_type":"hepatocyte",
            "lobule":{"cell_m":2.5e-5,"plate_min_m":2.4e-5,"lines":256}}]});
        let motifs = parse_motifs(&j).unwrap();
        Recipe { id: "tissue.liver.l4".into(), level, edge: 1.6e-4, sid: "liver".into(), motifs, seed: 0, child: None, family: "tissue.liver".into() }
    }

    /// The tile's batches by name.
    fn gen(r: &Recipe, body: &Ball, t: [i64; 3]) -> std::collections::HashMap<String, Batch> {
        r.region(body, t).into_iter().map(|b| (b.kind.clone().unwrap_or_default(), b)).collect()
    }

    #[test]
    fn lobule_tiles_fill_with_plates_sinusoids_and_agree_at_borders() {
        let r = recipe(4);
        let body = Ball(0.02);
        let mut cells = 0usize;
        let mut sins = 0usize;
        let mut rbcs = 0usize;
        let mut ends: Vec<[f32; 3]> = vec![];
        let mut starts: Vec<[f32; 3]> = vec![];
        let mut cents: Vec<[i64; 3]> = vec![];
        for tx in 0..3 {
            for ty in 0..3 {
                for tz in 0..2 {
                    let t = [tx, ty, tz];
                    let corner = tile_box(t, r.edge).0;
                    for (k, b) in gen(&r, &body, t) {
                        if k.ends_with("hepatocyte") {
                            cells += b.count;
                            assert!(b.sheet_prisms, "hepatocytes are shaded as prisms (geom::expand_sheets)");
                            // every cell is between 4 and 60 um across and lies inside its tile
                            for i in 0..b.count {
                                let f0 = b.params[i * 4 + 2] as usize;
                                let mut lo = [f64::MAX; 3];
                                let mut hi = [f64::MIN; 3];
                                for v in 0..(2 * PACK_K) {
                                    for d in 0..3 {
                                        let x = b.points[(f0 + v) * 4 + d] as f64;
                                        lo[d] = lo[d].min(x);
                                        hi[d] = hi[d].max(x);
                                    }
                                }
                                let span = (0..3).map(|d| hi[d] - lo[d]).fold(0.0, f64::max);
                                assert!(span > 4e-6 && span < 6e-5, "cell span {span}");
                                let cen: Vec<i64> = (0..3).map(|d| ((0.5 * (lo[d] + hi[d]) + corner[d]) * 1e7).round() as i64).collect();
                                cents.push([cen[0], cen[1], cen[2]]);
                            }
                        }
                        if k.ends_with("erythrocyte") {
                            rbcs += b.count;
                            // every red cell flows: negative spacing of 3-12 um, speed > 0
                            for i in 0..b.count {
                                let (v, w) = (b.params[i * 4 + 2], b.params[i * 4 + 3]);
                                assert!(v > 0.0 && w < -3e-6 && w > -1.2e-5, "rbc params {v} {w}");
                            }
                        }
                        if k.ends_with("hepatic_sinusoid") {
                            sins += b.count;
                            let starts_i: Vec<usize> = b.index.iter().map(|x| *x as usize).collect();
                            let npt = b.points.len() / 4;
                            for (i, &s) in starts_i.iter().enumerate() {
                                let e = if i + 1 < starts_i.len() { starts_i[i + 1] } else { npt } - 1;
                                let g = |q: usize| [(b.points[q * 4] as f64 + corner[0]) as f32, (b.points[q * 4 + 1] as f64 + corner[1]) as f32, (b.points[q * 4 + 2] as f64 + corner[2]) as f32];
                                if e - s + 1 > 3 {
                                    starts.push(g(s));
                                    ends.push(g(e));
                                }
                            }
                        }
                    }
                }
            }
        }
        assert!(cells > 500, "hepatocytes {cells}");
        assert!(sins > 500, "sinusoid pieces {sins}");
        assert!(rbcs > sins, "red cells {rbcs} for {sins} pieces");
        // no cell twice (each owned by one tile)
        let mut u2 = cents.clone();
        u2.sort();
        u2.dedup();
        assert_eq!(u2.len(), cents.len(), "duplicate cells across tiles");
        // radial pieces join: most piece ends are another piece's start (the rest end at the lobule edge, the vein,
        // a portal tract or the edge of the tested block)
        let near = |p: [f32; 3]| starts.iter().any(|s| (0..3).all(|d| (s[d] - p[d]).abs() < 2e-7));
        let joined = ends.iter().filter(|p| near(**p)).count();
        assert!(joined as f64 > 0.5 * ends.len() as f64, "joined {joined} of {}", ends.len());
    }

    /// A ball body of a given sex.
    struct SexBall(f64, bool);
    impl BodyQuery for SexBall {
        fn field(&self, name: &str, p: [f64; 3]) -> Option<[f64; 3]> {
            Ball(self.0).field(name, p)
        }
        fn inside(&self, p: [f64; 3]) -> bool {
            Ball(self.0).inside(p)
        }
        fn male(&self) -> Option<bool> {
            Some(self.1)
        }
    }

    #[test]
    fn red_cells_speed_up_and_darken_towards_the_central_vein_and_differ_by_sex() {
        let flow = serde_json::json!({"u":[0.0625,0.5625,0.9375],
            "female":{"v_m_s":[4.5e-4,2.1e-4,2.5e-4],"po2_mmHg":[39.4,46.6,60.0]},
            "male":{"v_m_s":[3.6e-4,1.7e-4,2.0e-4],"po2_mmHg":[40.1,47.7,62.6]},
            "p50_mmHg":26.8,"hill_n":2.7,"rgb_oxy":[0.82,0.08,0.10],"rgb_deoxy":[0.36,0.05,0.16]});
        let j = serde_json::json!({"motifs":[{"name":"liver","kind":"lobule","levels":[3,4],"d_m":[0.0,1.0],"pitch_m":1.1e-3,
            "jitter":0.25,"lattice":"lobule","rgb":[0.72,0.38,0.30],"cell_type":"hepatocyte",
            "lobule":{"cell_m":2.5e-5,"plate_min_m":2.4e-5,"lines":256,"flow":flow}}]});
        let r = Recipe { id: "tissue.liver.l4".into(), level: 4, edge: 1.6e-4, sid: "liver".into(), motifs: parse_motifs(&j).unwrap(), seed: 0, child: None, family: "tissue.liver".into() };
        // speed and red channel of every red cell against its distance from the nearest central vein
        let run = |male: bool| -> (f64, f64, f64, f64, f64) {
            let body = SexBall(0.02, male);
            let (mut vin, mut nin, mut vout, mut nout, mut rin, mut rout) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
            let mut cvs: Vec<[f64; 2]> = vec![];
            let mut cells: Vec<([f64; 3], f64, f64)> = vec![];
            // veins from a 10 x 10 tile block, red cells from its middle 6 x 6 (their nearest vein is in the block)
            for tx in 0..10 {
                for ty in 0..10 {
                    let t = [tx, ty, 0];
                    let mid = (2..8).contains(&tx) && (2..8).contains(&ty);
                    let corner = tile_box(t, r.edge).0;
                    for b in r.region(&body, t) {
                        let k = b.kind.clone().unwrap_or_default();
                        if k.ends_with("central_vein") {
                            for &s in &b.index {
                                let q = s as usize * 4;
                                cvs.push([b.points[q] as f64 + corner[0], b.points[q + 1] as f64 + corner[1]]);
                            }
                        }
                        if k.ends_with("erythrocyte") && mid {
                            for i in 0..b.count {
                                let p = [b.transforms[i * 12 + 3] as f64 + corner[0], b.transforms[i * 12 + 7] as f64 + corner[1], 0.0];
                                let c = (b.params[i * 4] - 1000.0) as u32;
                                cells.push((p, b.params[i * 4 + 2] as f64, ((c >> 11) & 31) as f64 / 31.0));
                            }
                        }
                    }
                }
            }
            assert!(!cvs.is_empty() && cells.len() > 200, "veins {} red cells {}", cvs.len(), cells.len());
            for (p, v, red) in &cells {
                let d = cvs.iter().map(|c| ((p[0] - c[0]).powi(2) + (p[1] - c[1]).powi(2)).sqrt()).fold(f64::MAX, f64::min);
                if d < 1.2e-4 {
                    vin += v;
                    rin += red;
                    nin += 1.0;
                } else if d > 3.5e-4 {
                    vout += v;
                    rout += red;
                    nout += 1.0;
                }
            }
            assert!(nin > 20.0 && nout > 20.0, "near {nin} far {nout}");
            (vin / nin, vout / nout, rin / nin, rout / nout, (vin + vout) / (nin + nout))
        };
        let (fvi, fvo, fri, fro, fm) = run(false);
        let (mvi, mvo, _, _, mm) = run(true);
        assert!(fvi > 1.4 * fvo, "female speed near the vein {fvi} vs far {fvo}");
        assert!(mvi > 1.4 * mvo, "male speed near the vein {mvi} vs far {mvo}");
        assert!(fri < fro, "venous end should be darker: red {fri} vs {fro}");
        assert!(fm > 1.1 * mm, "female sinusoid flow is faster (higher perfusion per volume): {fm} vs {mm}");
    }

    #[test]
    fn l3_draws_lobules_veins_and_portal_tracts() {
        let r = recipe(3);
        let body = Ball(0.02);
        let mut kinds = std::collections::HashSet::new();
        let mut r3 = r;
        r3.edge = 2e-3;
        for tx in -2..2 {
            for ty in -2..2 {
                for (k, _) in gen(&r3, &body, [tx, ty, 0]) {
                    kinds.insert(k.rsplit('#').next().unwrap().to_string());
                }
            }
        }
        assert!(kinds.contains("portal_venule") && kinds.contains("hepatic_arteriole") && kinds.contains("interlobular_bile_duct"), "{kinds:?}");
        assert!(!kinds.contains("hepatocyte"), "{kinds:?}");
        assert!(kinds.contains("hepatic_sinusoid"));
        assert!(kinds.contains("hepatic_lobule") && kinds.contains("central_vein"), "{kinds:?}");
    }
}
