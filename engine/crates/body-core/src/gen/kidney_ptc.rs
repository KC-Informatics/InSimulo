//! Peritubular capillaries of the kidney cortex at level 4, with red cells flowing in them.
//!
//! The cortical plexus wraps the proximal and distal convoluted tubules: here each tubule of the nephrons near the tile
//! carries `per_tubule` capillaries running alongside it just outside its basement membrane, wound slowly round it, with
//! short arcs between neighbours (the plexus' cross-links). A capillary breaks where it would pass through another
//! tubule or a renal corpuscle. Everything is a pure function of the nephron (the same in every tile): pieces of fixed
//! arc length along the tubule are owned by the tile holding their start.
//!
//! Red cells ride single file like the liver sinusoids' (detail.wgsl: params z = speed, w = -spacing, y = phase): one
//! spacing (red cell volume / (tube haematocrit x lumen area)) and phase per capillary, every piece a whole number of
//! spacings, so a cell leaving a piece is the next piece's first. The mean speed is per subject from the solved
//! peritubular flow (docs/MICROFLOW_L4.md: female 0.58, male 0.68 mm/s, Yamamoto 2002 range 0.4-1.0 mm/s).
use super::batch::Batch;
use super::kidney_tissue::*;
use super::spec::GenSpec;
use super::BodyQuery;

const TAU: f64 = std::f64::consts::TAU;

#[derive(Clone, Debug)]
pub struct PtcP {
    pub r_cap: f64,
    pub gap: f64,
    pub per_tubule: usize,
    pub twist_m: f64,
    pub piece: f64,
    pub link_prob: f64,
    pub rbc_d: f64,
    pub rbc_t: f64,
    pub rbc_vol: f64,
    pub tube_hct: f64,
    /// mean red cell speed [female, male] (m/s)
    pub v: [f64; 2],
    /// colour classes (1000 + RGB565): capillary wall, red cell
    pub cls_cap: f64,
    pub cls_rbc: f64,
}

fn class_of(a: [f64; 3]) -> f64 {
    let q = |x: f64, m: f64| ((x.clamp(0.0, 1.0) * m).round()) as u32;
    1000.0 + ((q(a[0], 31.0) << 11) | (q(a[1], 63.0) << 5) | q(a[2], 31.0)) as f64
}

impl PtcP {
    /// From the generator's parameters; None when the generator has no `ptc_radius_um` (no peritubular capillaries).
    pub fn from_spec(s: &GenSpec) -> Option<PtcP> {
        let g = |k: &str, d: f64| s.par.get(k).copied().unwrap_or(d);
        let r = *s.par.get("ptc_radius_um")?;
        Some(PtcP {
            r_cap: r * 1e-6,
            gap: g("ptc_gap_um", 1.5) * 1e-6,
            per_tubule: g("ptc_per_tubule", 3.0).max(1.0) as usize,
            twist_m: g("ptc_twist_um", 400.0) * 1e-6,
            piece: g("ptc_piece_um", 48.0) * 1e-6,
            link_prob: g("ptc_link_prob", 0.35),
            rbc_d: g("rbc_d_um", 7.5) * 1e-6,
            rbc_t: g("rbc_t_um", 2.4) * 1e-6,
            rbc_vol: g("rbc_volume_um3", 90.0) * 1e-18,
            tube_hct: g("ptc_tube_hct", 0.25),
            v: [g("ptc_rbc_speed_female_mm_s", 0.58) * 1e-3, g("ptc_rbc_speed_male_mm_s", 0.68) * 1e-3],
            cls_cap: class_of([0.78, 0.36, 0.38]),
            cls_rbc: class_of([0.78, 0.10, 0.12]),
        })
    }
}

/// The obstacles a capillary must not pass through: tubule segments (a, b, radius) and corpuscles (centre, radius),
/// bucketed on a coarse grid.
struct Obstacles {
    segs: Vec<(V3, V3, f64)>,
    balls: Vec<(V3, f64)>,
    h: f64,
    origin: [i64; 3],
    shape: [usize; 3],
    grid: Vec<Vec<u32>>,
}

impl Obstacles {
    fn new(h: f64, lo: V3, hi: V3) -> Obstacles {
        let origin = lo.map(|q| (q / h).floor() as i64);
        let shape: [usize; 3] = std::array::from_fn(|i| ((hi[i] / h).floor() as i64 - origin[i] + 1).max(1) as usize);
        let len = shape.into_iter().try_fold(1usize, |n, s| n.checked_mul(s)).unwrap_or(usize::MAX);
        let grid = if len <= 65536 { vec![Vec::new(); len] } else { Vec::new() };
        Obstacles { segs: vec![], balls: vec![], h, grid, origin, shape }
    }
    fn key(&self, p: V3) -> [i64; 3] {
        [(p[0] / self.h).floor() as i64, (p[1] / self.h).floor() as i64, (p[2] / self.h).floor() as i64]
    }
    fn add_seg(&mut self, a: V3, b: V3, r: f64) {
        let i = self.segs.len() as u32;
        self.segs.push((a, b, r));
        if self.grid.is_empty() { return; }
        let (ka, kb) = (self.key(a), self.key(b));
        let mut low = [0;3];
        let mut high = [0;3];
        for k in 0..3 {
            low[k] = (ka[k].min(kb[k]) - 1 - self.origin[k]).max(0);
            high[k] = (ka[k].max(kb[k]) + 1 - self.origin[k]).min(self.shape[k] as i64 - 1);
            if low[k] > high[k] { return; }
        }
        for x in low[0]..=high[0] {
            for y in low[1]..=high[1] {
                let row = (x as usize * self.shape[1] + y as usize) * self.shape[2];
                for z in low[2]..=high[2] {
                    self.grid[row+z as usize].push(i);
                }
            }
        }
    }
    /// Is p inside a tubule (wall included, plus `clear`) or a corpuscle?
    fn blocked(&self, p: V3, clear: f64) -> bool {
        for (c, r) in &self.balls {
            let d = sub(p, *c);
            if dot(d, d) < (r + clear).powi(2) {
                return true;
            }
        }
        let hit = |&(a,b,r): &(V3,V3,f64)| {
            let ab = sub(b, a);
            let l2 = dot(ab, ab).max(1e-30);
            let t = (dot(sub(p, a), ab) / l2).clamp(0.0, 1.0);
            let d = sub(p, add(a, mul(ab, t)));
            dot(d, d) < (r + clear).powi(2)
        };
        let key = self.key(p);
        let [x,y,z] = std::array::from_fn(|i| (key[i]-self.origin[i]) as usize);
        if !self.grid.is_empty() && x<self.shape[0] && y<self.shape[1] && z<self.shape[2] {
            let bin = &self.grid[(x*self.shape[1]+y)*self.shape[2]+z];
            return bin.iter().any(|&i|hit(&self.segs[i as usize]));
        }
        // Never turn the bounded acceleration region into a geometric clip.
        // Outside it, reproduce the original padded bucket predicate exactly.
        self.segs.iter().any(|s| {
            let ka=self.key(s.0);
            let kb=self.key(s.1);
            (0..3).all(|k|key[k]>=ka[k].min(kb[k])-1 && key[k]<=ka[k].max(kb[k])+1) && hit(s)
        })
    }
}

/// Draw the peritubular capillaries (and their red cells) owned by the tile into `cap` (tubes) and `rbc` (meshes of the
/// `rbc` template; None draws no red cells).
#[allow(clippy::too_many_arguments)]
pub fn peritubular(pp: &PtcP, kp: &KPar, tis: &Tissue, body: &dyn BodyQuery, tile: [i64; 3], edge: f64, corner: V3, cap: &mut Batch, rbc: Option<&mut Batch>) {
    let mut ptc_xi = vec![];
    let mut dct_xi = vec![];
    peritubular_with_cells(pp, kp, tis, body, tile, edge, corner, cap, rbc, &[], &[], &mut ptc_xi, &mut dct_xi);
}

/// Same as [`peritubular`], plus solves `drugflow::solve_drawn_bed_xi` directly on the drawn peritubular plexus
/// (with a 1-piece halo for seamless tile boundaries) and writes `drug_xi` onto `cap`, `ptc_xi`, and `dct_xi`.
#[allow(clippy::too_many_arguments)]
pub fn peritubular_with_cells(
    pp: &PtcP,
    kp: &KPar,
    tis: &Tissue,
    body: &dyn BodyQuery,
    tile: [i64; 3],
    edge: f64,
    corner: V3,
    cap: &mut Batch,
    rbc: Option<&mut Batch>,
    ptc_centres: &[[f64; 3]],
    dct_centres: &[[f64; 3]],
    ptc_xi: &mut Vec<f32>,
    dct_xi: &mut Vec<f32>,
) {
    let (lo, hi) = tile_box(tile, edge);
    let reach = kp.pt_r.max(kp.dct_r) + pp.gap + 2.0 * pp.r_cap + pp.piece;
    let lo2 = [lo[0] - reach, lo[1] - reach, lo[2] - reach];
    let hi2 = [hi[0] + reach, hi[1] + reach, hi[2] + reach];
    let nphs = tis.nephrons_near(lo2, hi2);
    peritubular_with_cells_and_nphs(pp, kp, &nphs, body, tile, edge, corner, cap, rbc, ptc_centres, dct_centres, ptc_xi, dct_xi);
}

#[allow(clippy::too_many_arguments)]
pub fn peritubular_with_cells_and_nphs(
    pp: &PtcP,
    kp: &KPar,
    nphs: &[Nephron],
    body: &dyn BodyQuery,
    tile: [i64; 3],
    edge: f64,
    corner: V3,
    cap: &mut Batch,
    mut rbc: Option<&mut Batch>,
    ptc_centres: &[[f64; 3]],
    dct_centres: &[[f64; 3]],
    ptc_xi: &mut Vec<f32>,
    dct_xi: &mut Vec<f32>,
) {
    let (lo, hi) = tile_box(tile, edge);
    let reach = kp.pt_r.max(kp.dct_r) + pp.gap + 2.0 * pp.r_cap + pp.piece;
    let ds = 0.25 * pp.piece.min(4.0 * pp.r_cap * 2.0);
    // tubules of every nephron near, resampled, and the obstacles they make
    // A candidate starts at most one piece from the tile. Its path extends
    // by a piece plus the helix radii. Index only the local voxel buckets.
    let margin = reach * 2.0 + ds;
    let mut obs = Obstacles::new(4.0e-5, lo.map(|v|v-margin), hi.map(|v|v+margin));
    let mut tubes: Vec<(u64, Vec<V3>, f64)> = vec![];
    let obs_pad = margin + kp.pt_r.max(kp.dct_r) + 2.0 * pp.r_cap + 4.0e-5;
    for nph in nphs {
        if (0..3).all(|d| nph.c[d] + nph.r_bc + obs_pad >= lo[d] && nph.c[d] - nph.r_bc - obs_pad <= hi[d]) {
            obs.balls.push((nph.c, nph.r_bc));
        }
        for (k, (pts, r)) in [(&nph.pt, kp.pt_r), (&nph.dct, kp.dct_r)].into_iter().enumerate() {
            if pts.len() < 2 {
                continue;
            }
            if !pts.iter().any(|p| (0..3).all(|d| p[d] >= lo[d] - obs_pad && p[d] <= hi[d] + obs_pad)) {
                continue;
            }
            let rs = resample(pts, ds);
            for w in rs.windows(2) {
                // Only index segments overlapping the local obstacle volume (cuts ~16,000 -> ~1,200 segs)
                if (0..3).all(|d| w[0][d].max(w[1][d]) >= lo[d] - obs_pad && w[0][d].min(w[1][d]) <= hi[d] + obs_pad) {
                    obs.add_seg(w[0], w[1], r);
                }
            }
            tubes.push((sub_seed(nph.seed, 70000 + k as i64), rs, r));
        }
    }
    let inb = |p: V3, m: f64| (0..3).all(|d| p[d] > lo[d] - m && p[d] < hi[d] + m);
    let male = body.male();
    let v_mean = match male {
        Some(true) => pp.v[1],
        Some(false) => pp.v[0],
        None => 0.5 * (pp.v[0] + pp.v[1]),
    };
    let s_rbc = pp.rbc_vol / (pp.tube_hct * std::f64::consts::PI * pp.r_cap * pp.r_cap);
    let per_piece = (pp.piece / ds).round().max(1.0) as usize;
    let piece_len = per_piece as f64 * ds;
    let nr = (piece_len / s_rbc).round().max(1.0) as usize;
    let sp = piece_len / nr as f64;
    let mut drug_polys: Vec<(Vec<([f64; 3], f64, f64)>, f64)> = vec![];
    let mut drug_emit_poly: Vec<bool> = vec![];
    let halo_pad = 1.0 * pp.piece;
    for (ts, rs, r_out) in &tubes {
        // skip tubules nowhere near the tile
        if !rs.iter().any(|p| inb(*p, reach)) {
            continue;
        }
        let rr = r_out + pp.gap + pp.r_cap;
        // the capillary winds round the tubule (a helix), so it is longer than the tubule by this factor: each cell
        // slides one spacing of capillary length
        let stretch = (1.0 + (TAU * rr / pp.twist_m).powi(2)).sqrt();
        // parallel-transported frame along the tubule (the same in every tile: it starts at the tubule's start)
        let n = rs.len();
        let mut tan: Vec<V3> = Vec::with_capacity(n);
        for i in 0..n {
            let (a, b) = (rs[i.saturating_sub(1)], rs[(i + 1).min(n - 1)]);
            tan.push(norm(sub(b, a)));
        }
        let mut nrm: Vec<V3> = Vec::with_capacity(n);
        nrm.push(perp_frame(tan[0]).0);
        for i in 1..n {
            let p = nrm[i - 1];
            let q = sub(p, mul(tan[i], dot(tan[i], p)));
            nrm.push(if dot(q, q) > 1e-20 { norm(q) } else { perp_frame(tan[i]).0 });
        }
        let ph0 = TAU * u(*ts, 1);
        let at = |i: usize, k: usize| -> V3 {
            let s = i as f64 * ds;
            let ang = ph0 + TAU * k as f64 / pp.per_tubule as f64 + TAU * s / pp.twist_m;
            let b = cross(tan[i], nrm[i]);
            add(rs[i], add(mul(nrm[i], rr * ang.cos()), mul(b, rr * ang.sin())))
        };
        let clear = 0.6 * pp.r_cap;
        let npieces = (n - 1).div_ceil(per_piece);
        for m in 0..npieces {
            let i0 = m * per_piece;
            let i1 = ((m + 1) * per_piece).min(n - 1);
            if !inb(rs[i0], reach) {
                continue;
            }
            for k in 0..pp.per_tubule {
                let start = at(i0, k);
                let is_own = owned(start, tile, edge);
                if !is_own && !inb(start, halo_pad) {
                    continue;
                }
                let ks = sub_seed(*ts, (m * 16 + k) as i64);
                let n_denom = (n - 1).max(1) as f64;
                let f_tub = |idx: usize| ((idx as f64) / n_denom).clamp(0.0, 1.0);
                // the capillary, broken where it meets another tubule or a corpuscle
                let mut run: Vec<V3> = vec![];
                let mut run_u: Vec<([f64; 3], f64, f64)> = vec![];
                for i in i0..=i1 {
                    let q = at(i, k);
                    if obs.blocked(q, clear) {
                        if run.len() >= 2 {
                            if is_own {
                                push_tube(cap, &run, pp.r_cap, corner, [pp.cls_cap, 0.0, 0.0, 0.0], u(ks, 2));
                            }
                            drug_polys.push((std::mem::take(&mut run_u), pp.r_cap));
                            drug_emit_poly.push(is_own);
                        } else {
                            run_u.clear();
                        }
                        run.clear();
                    } else {
                        let ft = f_tub(i);
                        run.push(q);
                        run_u.push((q, 1.0 - ft, ft));
                    }
                }
                if run.len() >= 2 {
                    if is_own {
                        push_tube(cap, &run, pp.r_cap, corner, [pp.cls_cap, 0.0, 0.0, 0.0], u(ks, 2));
                    }
                    drug_polys.push((run_u, pp.r_cap));
                    drug_emit_poly.push(is_own);
                }
                // a cross-link arc to the next capillary round the tubule
                if pp.per_tubule > 1 && u(ks, 3) < pp.link_prob {
                    let i = i0 + ((i1 - i0) as f64 * u(ks, 4)) as usize;
                    let s = i as f64 * ds;
                    let a0 = ph0 + TAU * k as f64 / pp.per_tubule as f64 + TAU * s / pp.twist_m;
                    let da = TAU / pp.per_tubule as f64;
                    let b = cross(tan[i], nrm[i]);
                    let arc: Vec<V3> = (0..=6)
                        .map(|j| {
                            let ang = a0 + da * j as f64 / 6.0;
                            add(rs[i], add(mul(nrm[i], rr * ang.cos()), mul(b, rr * ang.sin())))
                        })
                        .collect();
                    if arc.iter().all(|q| !obs.blocked(*q, clear)) {
                        if is_own {
                            push_tube(cap, &arc, 0.9 * pp.r_cap, corner, [pp.cls_cap, 0.0, 0.0, 0.0], u(ks, 5));
                        }
                        let ft = f_tub(i);
                        drug_polys.push((arc.iter().map(|&q| (q, 1.0 - ft, ft)).collect(), 0.9 * pp.r_cap));
                        drug_emit_poly.push(is_own);
                    }
                }
                if !is_own {
                    continue;
                }
                // red cells: spacing and phase per capillary (k), whole number per piece
                if let Some(rb) = rbc.as_deref_mut() {
                    let line = sub_seed(*ts, 500 + k as i64);
                    let phase = u(line, 1);
                    let vel = v_mean * (0.8 + 0.4 * u(line, 2));
                    for c in 0..nr {
                        let s = c as f64 * sp;
                        let fi = s / ds;
                        let i = i0 + fi.floor() as usize;
                        if i >= i1 {
                            break;
                        }
                        let f = fi - fi.floor();
                        let (p0, p1) = (at(i, k), at(i + 1, k));
                        let q = add(p0, mul(sub(p1, p0), f));
                        if obs.blocked(q, clear) {
                            continue;
                        }
                        let dir = norm(sub(p1, p0));
                        let side = norm(cross(dir, tan[i]));
                        let side = if dot(side, side) > 0.5 { side } else { perp_frame(dir).0 };
                        let up = cross(side, dir);
                        let d = pp.rbc_d.min(1.7 * pp.r_cap);
                        push_mesh(rb, mul(side, d), mul(up, d), mul(dir, pp.rbc_t), q, corner, [pp.cls_rbc, phase, vel * stretch, -sp * stretch], u(sub_seed(ks, 900 + c as i64), 1));
                    }
                }
            }
        }
    }
    if !drug_polys.is_empty() || !ptc_centres.is_empty() || !dct_centres.is_empty() {
        let mp = if male == Some(true) {
            super::microflow::MicroParams::kidney_male()
        } else {
            super::microflow::MicroParams::kidney_female()
        };
        let mut all_cells = Vec::with_capacity(ptc_centres.len() + dct_centres.len());
        all_cells.extend_from_slice(ptc_centres);
        all_cells.extend_from_slice(dct_centres);
        let (poly_xi, cell_xi) = super::drugflow::solve_drawn_bed_xi(&drug_polys, &all_cells, &mp, 1.5e-6);
        for (pi, &emitted) in drug_emit_poly.iter().enumerate() {
            if emitted {
                cap.drug_xi.extend_from_slice(&poly_xi[pi]);
            }
        }
        let n_ptc = ptc_centres.len();
        *ptc_xi = cell_xi[..n_ptc].to_vec();
        *dct_xi = cell_xi[n_ptc..].to_vec();
    }
}

#[cfg(test)]
mod obstacle_tests {
    use super::*;

    #[test]
    fn bounded_obstacles_match_the_reference_inside_and_outside_the_index() {
        let h=4.0e-5;
        let mut local=Obstacles::new(h,[-3.*h;3],[3.*h;3]);
        let mut full=Obstacles::new(h,[-500.*h;3],[500.*h;3]);
        assert!(!local.grid.is_empty() && full.grid.is_empty());
        let mut state=0x231beef3u32;
        let mut random=|| {
            state=state.wrapping_mul(1664525).wrapping_add(1013904223);
            (f64::from(state)/4294967296.0 - 0.5)*10.*h
        };
        for _ in 0..240 {
            let a=[random(),random(),random()];
            let b=add(a,mul([random(),random(),random()],0.08));
            let radius=15e-6+random().abs()*0.05;
            local.add_seg(a,b,radius);
            full.add_seg(a,b,radius);
        }
        for k in -6..=6 {
            for e in [-1e-13,0.,1e-13] {
                for _ in 0..60 {
                    let point=[random(),k as f64*h+e,random()];
                    assert_eq!(local.blocked(point,3.0e-6),full.blocked(point,3.0e-6),"{point:?}");
                }
            }
        }
    }
}
