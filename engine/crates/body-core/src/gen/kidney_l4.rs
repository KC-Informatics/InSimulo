//! Port of `generators/kidney.l4.glomerulus_and_tubule_wall/generate.py` (version 2): podocytes, glomerular capillary
//! loops, parietal epithelial cells, proximal tubule cells with their brush border, distal convoluted tubule cells and the
//! medullary tubules, for one 160 um tile of kidney, from the SAME nephrons as level 3 (`kidney_tissue.rs`).
use super::batch::Batch;
use super::kidney_ptc::{peritubular_with_cells_and_nphs, PtcP};
use super::kidney_tissue::*;
use super::spec::GenSpec;
use super::{BodyQuery, GenInit, TileGenerator};

use std::collections::VecDeque;
use std::sync::{Arc, Mutex};

mod podocyte;
pub mod trajectory;
pub mod filtrate;

const C_PT: f64 = 45.0;
const C_DCT: f64 = 46.0;
const C_BRUSH: f64 = 47.0;
const C_POD: f64 = 48.0;
const C_PAR: f64 = 49.0;
const C_CAP: f64 = 50.0;

pub struct KidneyL4 {
    edge: f64,
    kp: KPar,
    packing: podocyte::Packing,
    route_cache: Mutex<VecDeque<(u64, Arc<trajectory::Plan>)>>,
    pod_cache: Mutex<VecDeque<(u64, Arc<Vec<podocyte::Cell>>)>>,
    sid: String,
    seed: i64,
    /// peritubular capillaries (None when generator.json has no `ptc_radius_um`); red cells when the `rbc` template is there
    ptc: Option<PtcP>,
    rbc: bool,
}

pub fn make(i: &GenInit) -> Result<Box<dyn TileGenerator>, String> {
    let s: &GenSpec = i.spec;
    check_structure(s, i.structure_id)?;
    for t in ["podocyte", "parietal_cell", "tubule_cell", "brush_border"] {
        if !i.templates.contains_key(t) {
            return Err(format!("generator {}: template {t} not loaded", s.id));
        }
    }
    let ptc = PtcP::from_spec(s);
    let rbc = ptc.is_some() && i.templates.contains_key("rbc");
    let kp = KPar::from_spec(s)?;
    Ok(Box::new(KidneyL4 {
        edge: s.tile_edge_m, packing: podocyte::Packing::new(s, &kp)?, kp,
        route_cache: Mutex::new(VecDeque::new()), pod_cache: Mutex::new(VecDeque::new()), sid: i.structure_id.to_string(), seed: 0, ptc, rbc,
    }))
}

impl KidneyL4 {
    fn reaches(n:&Nephron, lo:V3, hi:V3)->bool {
        (0..3).map(|d| (lo[d]-n.c[d]).max(0.).max(n.c[d]-hi[d]).powi(2)).sum::<f64>()<=n.r_t*n.r_t
    }

    // A fixed-size, per-slot cache avoids recomputing a whole tuft for each
    // adjacent tile. Include the field-dependent tube paths in the cache key.
    fn pods(&self,n:&Nephron,make:impl FnOnce()->Vec<podocyte::Cell>)->Arc<Vec<podocyte::Cell>>{
        let key=n.pt.iter().chain(&n.dct).flatten().fold(n.seed,|s,p| (s ^ p.to_bits()).wrapping_mul(1099511628211));
        if let Some((_,cells))=self.pod_cache.lock().unwrap().iter().find(|(seed,_)|*seed==key){
            return Arc::clone(cells)
        }
        let cells=Arc::new(make());
        let mut cache=self.pod_cache.lock().unwrap();
        if cache.len()>=16{cache.pop_front();}
        cache.push_back((key,Arc::clone(&cells)));
        cells
    }

    fn route_plan(&self,n:&Nephron,tis:&Tissue,diameter:f64)->Option<Arc<trajectory::Plan>>{
        let key = n.c.iter().chain(&n.a).chain(&n.e1).chain([&n.r_t, &n.r_bc]).fold(n.seed, |s,p| (s ^ p.to_bits()).wrapping_mul(1099511628211));
        if let Some((_,plan))=self.route_cache.lock().unwrap().iter().find(|(id,_)|*id==key) {
            return Some(Arc::clone(plan));
        }
        let plan=Arc::new(trajectory::plan(n.seed,&tis.loops(n),&tis.arterioles(n),diameter)?);
        let mut cache=self.route_cache.lock().unwrap();
        if cache.len()>=8{cache.pop_front();}
        cache.push_back((key,Arc::clone(&plan)));
        Some(plan)
    }

    pub fn region(&self, body: &dyn BodyQuery, tile: [i64; 3]) -> Vec<Batch> {
        let (batches, warning) = self.region_with_status(body, tile);
        assert!(warning.is_none(), "Incomplete kidney tile {tile:?}: {warning:?}");
        batches
    }

    fn region_with_status(&self, body: &dyn BodyQuery, tile: [i64; 3]) -> (Vec<Batch>,Option<String>) {
        let mut warning = None;
        let (lo, hi) = tile_box(tile, self.edge);
        let corner = lo;
        let e = self.edge;
        let kp = &self.kp;
        let tis = Tissue::new(kp, body, self.seed, &self.sid);
        let mut pod = mesh_batch("podocyte", Some("podocyte"), None);
        let mut cap = tube_batch("glomerular_endothelial_cell", None);
        let mut art = tube_batch("glomerular_arteriole", None);
        let mut par = mesh_batch("parietal_cell", Some("parietal_epithelial_cell"), None);
        let mut ptc = mesh_batch("tubule_cell", Some("proximal_tubule_epithelial_cell"), None);
        let mut brush = mesh_batch("brush_border", Some("proximal_tubule_epithelial_cell"), None);
        let mut dct = mesh_batch("tubule_cell", Some("distal_convoluted_tubule_cell"), None);
        let mut ptc_centres: Vec<[f64; 3]> = vec![];
        let mut dct_centres: Vec<[f64; 3]> = vec![];
        // Compute the widest nephron neighbourhood ONCE (shared with peritubular_with_cells
        // so we never run duplicate Warnsdorff tubule walks for the same tile).
        let ptc_nphs = self.ptc.as_ref().map(|pp| {
            let reach = kp.pt_r.max(kp.dct_r) + pp.gap + 2.0 * pp.r_cap + pp.piece;
            let lo2 = [lo[0] - reach, lo[1] - reach, lo[2] - reach];
            let hi2 = [hi[0] + reach, hi[1] + reach, hi[2] + reach];
            tis.nephrons_near(lo2, hi2)
        });
        let local_nphs = if ptc_nphs.is_none() { Some(tis.nephrons_near(lo, hi)) } else { None };
        let nearby: &[Nephron] = ptc_nphs.as_deref().or(local_nphs.as_deref()).unwrap_or(&[]);
        for nph in nearby {
            let (seed, r_bc) = (nph.seed, nph.r_bc);
            let glom_reach = r_bc + kp.sub + 0.5 * nph.r_t;
            let near_glom = (0..3).all(|j| nph.c[j] + glom_reach >= lo[j] && nph.c[j] - glom_reach <= hi[j]);
            if near_glom {
                let loops = tis.loops(nph);
                let stems = tis.arterioles(nph);
                if Self::reaches(nph, lo, hi) {
                    let cells = self.pods(nph, || self.packing.cells(nph, &loops, &stems));
                    if cells.len() != nph.n_pod as usize {
                        warning = Some(format!("Incomplete tuft · {} of {} model podocytes placed", cells.len(), nph.n_pod));
                    }
                    for (m, cell) in cells.iter().enumerate() {
                        if !owned(cell.base, tile, e) { continue }
                        let y = cross(cell.normal, cell.axis);
                        let size = cell.diameter;
                        push_mesh(&mut pod, mul(cell.axis, size), mul(y, size), mul(cell.normal, size), cell.base, corner,
                                  [C_POD, m as f64, 0., 0.], u(seed, 5000 + m as i64));
                    }
                }
                for (ls, pts, rads) in loops {
                    if !owned(pts[0], tile, e) {
                        continue;
                    }
                    push_tube_var(&mut cap, &pts, &rads, corner, [C_CAP, 0.0, 0.0, 0.0], u(ls, 300));
                }
                for (st_seed, pts, rads) in stems {
                    if !owned(pts[0], tile, e) {
                        continue;
                    }
                    push_tube_var(&mut art, &pts, &rads, corner, [C_CAP, *rads.last().unwrap_or(&0.0), 0.0, 0.0], u(st_seed, 300));
                }
            }
            if (0..3).all(|j| nph.c[j] + r_bc >= lo[j] && nph.c[j] - r_bc <= hi[j]) {
                let footp = (4.0 * KPI * r_bc * r_bc / nph.n_par as f64).sqrt() * 1.05;
                for (m, d, p) in tis.sphere_cells(nph, nph.n_par, r_bc, 0.85, -0.95, 0.5) {
                    if !owned(p, tile, e) {
                        continue;
                    }
                    let (x, y) = perp_frame(d);
                    push_mesh(&mut par, mul(x, footp), mul(y, footp), mul(d, footp), p, corner, [C_PAR, m as f64, 0.0, 0.0], u(seed, 6000 + m));
                }
            }
            for (is_dct, pts, n_ring, r_out, wall, base, cls) in
                [(false, &nph.pt, kp.pt_ring, kp.pt_r, kp.pt_wall, 20000i64, C_PT), (true, &nph.dct, kp.dct_ring, kp.dct_r, kp.dct_wall, 30000i64, C_DCT)]
            {
                for rc in tis.rings_in_block(pts, n_ring, r_out, wall, lo, hi) {
                    if !owned(rc.p, tile, e) {
                        continue;
                    }
                    let rk = u(sub_seed(seed, base + rc.q), rc.j as i64);
                    let (tx, ty, tz) = (mul(rc.t, kp.pitch), mul(rc.tan, rc.w_out), mul(rc.rad, wall));
                    if is_dct {
                        push_mesh(&mut dct, tx, ty, tz, rc.p, corner, [cls, rc.q as f64, rc.j as f64, 0.0], rk);
                        dct_centres.push(rc.p);
                    } else {
                        push_mesh(&mut ptc, tx, ty, tz, rc.p, corner, [cls, rc.q as f64, rc.j as f64, 0.0], rk);
                        push_mesh(&mut brush, tx, ty, tz, rc.p, corner, [C_BRUSH, rc.q as f64, rc.j as f64, 0.0], rk);
                        ptc_centres.push(rc.p);
                    }
                }
            }
        }
        // Glomerular capillaries and arterioles carry pre-shunt arterial plasma (inlet xi = 0.0, o2_s in [0, 0.04]
        // -> knots[0] = 95 mmHg arterial crimson-gold, unaffected by post-glomerular cortical AV O2 shunting).
        if cap.count > 0 {
            cap.drug_xi = vec![0.0; cap.count];
            cap.o2_coord = vec![[0.04, 0.0]; cap.points.len() / 4];
        }
        if art.count > 0 {
            art.drug_xi = vec![0.0; art.count];
            art.o2_coord = vec![[0.0, 0.0]; art.points.len() / 4];
        }
        let mut extra_ptc: Option<(Batch, Option<Batch>, Option<Batch>)> = None;
        if let Some(pp) = &self.ptc {
            let mut pcap = tube_batch("peritubular_capillary", None);
            let mut rbc = mesh_batch("rbc", Some("erythrocyte"), None);
            peritubular_with_cells_and_nphs(
                pp,
                kp,
                nearby,
                body,
                tile,
                e,
                corner,
                &mut pcap,
                if self.rbc { Some(&mut rbc) } else { None },
                &ptc_centres,
                &dct_centres,
                &mut ptc.drug_xi,
                &mut dct.drug_xi,
            );
            // Apical brush border belongs to the exact same proximal tubule cells (same ring index)
            if ptc.drug_xi.len() == brush.count && brush.count > 0 {
                brush.drug_xi = ptc.drug_xi.clone();
            }
            // Without a solved per-cell coordinate, leave the part unassigned.
            if ptc.drug_xi.len() != ptc.count { ptc.drug_xi.clear(); }
            if dct.drug_xi.len() != dct.count { dct.drug_xi.clear(); }
            // Extra illustrative batch outside the seven original tissue vectors.
            // Nominal rates are model choices, not subject measurements.
            let mut glom_rbc = mesh_batch("rbc", Some("glomerular_erythrocyte"), None);
            if self.rbc {
                for nph in nearby {
                    let reach=nph.r_bc+kp.sub+0.5*nph.r_t;
                    if (0..3).any(|j| nph.c[j]+reach < lo[j] || nph.c[j]-reach >= hi[j]){continue;}
                    let Some(plan)=self.route_plan(nph,&tis,pp.rbc_d) else {
                        warning=Some("No safe glomerular tracer route".into());
                        continue;
                    };
                    for (launch,&id) in plan.order.iter().enumerate() {
                        let route=&plan.paths[id];
                        for (i,w) in route.knots.windows(2).enumerate() {
                            let (a,b)=(w[0],w[1]);
                            // Each step is emitted by its start tile, independent of load order.
                            if !owned(a.p,tile,e){continue;}
                            let [phase,vel,period]=plan.params(launch,i);
                            let dir=norm(a.tangent);
                            let (side,up)=perp_frame(dir);
                            let d=a.diameter;
                            push_mesh(&mut glom_rbc,mul(side,d),mul(up,d),mul(dir,pp.rbc_t.min(0.45*d)),
                                a.p,corner,[pp.cls_rbc,phase,vel,period],
                                0.15*u(sub_seed(route.seed,800+i as i64),1));
                            let end=sub(b.p,corner);
                            let mut path=[0.0f32;11];
                            for j in 0..3 {
                                path[j]=end[j] as f32;
                                path[3+j]=a.tangent[j] as f32;
                                path[6+j]=b.tangent[j] as f32;
                            }
                            path[9]=a.diameter as f32;
                            path[10]=b.diameter as f32;
                            glom_rbc.rbc_path.push(path);
                        }
                    }
                }
                if glom_rbc.count > 0 {
                    glom_rbc.o2_coord = vec![[0.04, 0.0]; glom_rbc.count];
                    glom_rbc.drug_xi = vec![0.0; glom_rbc.count];
                }
            }
            // Oxygen coordinates on peritubular capillaries: map post-shunt solved axial xi in [0, 1]
            // onto s in [1/3, 1.0] (knots[1..=3] of KidneyCortex), leaving s in [0, 1/3) strictly for
            // pre-shunt arterial arterioles & glomerular capillaries.
            let n_pcap = pcap.points.len() / 4;
            if n_pcap > 0 {
                if pcap.drug_xi.len() == n_pcap {
                    pcap.o2_coord = pcap.drug_xi.iter().map(|&x| [0.333333 + 0.666667 * x.clamp(0.0, 1.0), 0.0]).collect();
                } else {
                    pcap.o2_coord = vec![[0.666667, 0.0]; n_pcap];
                }
            }
            extra_ptc = Some((
                pcap,
                if self.rbc { Some(rbc) } else { None },
                if self.rbc && glom_rbc.count > 0 { Some(glom_rbc) } else { None },
            ));
        }
        let med = medulla_batches(&tis, tile, e, corner, None, true);
        // Cortex only. Medullary tubes have no corresponding transport solve,
        // including in boundary tiles that also contain cortical capillaries.
        {
            use super::oxygen::{collect_cap_segs, periodic_axial_s, tag_batch_from_index, CapSpatialIndex};
            let mut segs = Vec::new();
            if let Some((ref pcap, _, _)) = extra_ptc {
                collect_cap_segs(pcap, &mut segs);
            }
            collect_cap_segs(&cap, &mut segs);
            collect_cap_segs(&art, &mut segs);
            let r_k = 24.0e-6; // cortical peritubular Krogh radius (oxygen_organs.json)
            if !segs.is_empty() {
                let idx = CapSpatialIndex::build(segs, 48e-6);
                tag_batch_from_index(&mut ptc, &idx, r_k, false);
                tag_batch_from_index(&mut dct, &idx, r_k, false);
                // Brush and proximal tissue share every centre and transform.
                // Both use the same non-lumen oxygen lookup.
                debug_assert_eq!(brush.count,ptc.count);
                brush.o2_coord.clone_from(&ptc.o2_coord);
                tag_batch_from_index(&mut pod, &idx, r_k, false);
                tag_batch_from_index(&mut par, &idx, r_k, false);
                if let Some((_, Some(ref mut rbc), _)) = extra_ptc {
                    tag_batch_from_index(rbc, &idx, r_k, true);
                }
            } else {
                // Sparse tile fallback (tubules present without a capillary segment inside this exact 160 um cube)
                let fdir = [0.0, 1.0, 0.0];
                let tag_fallback = |bt: &mut Batch, is_lumen: bool| {
                    if bt.count == 0 {
                        return;
                    }
                    let rho = if is_lumen { 0.0f32 } else { 0.85f32 };
                    match bt.prim {
                        super::batch::Prim::Mesh | super::batch::Prim::Spheres => {
                            bt.o2_coord = (0..bt.count)
                                .map(|i| {
                                    let wp = [
                                        corner[0] + bt.transforms[i * 12 + 3] as f64,
                                        corner[1] + bt.transforms[i * 12 + 7] as f64,
                                        corner[2] + bt.transforms[i * 12 + 11] as f64,
                                    ];
                                    [0.333333 + 0.666667 * periodic_axial_s(wp, fdir, 350.0e-6), rho]
                                })
                                .collect();
                        }
                        super::batch::Prim::Tube | super::batch::Prim::Sheet => {
                            let npt = bt.points.len() / 4;
                            bt.o2_coord = (0..npt)
                                .map(|i| {
                                    let wp = [
                                        corner[0] + bt.points[i * 4] as f64,
                                        corner[1] + bt.points[i * 4 + 1] as f64,
                                        corner[2] + bt.points[i * 4 + 2] as f64,
                                    ];
                                    [0.333333 + 0.666667 * periodic_axial_s(wp, fdir, 350.0e-6), rho]
                                })
                                .collect();
                        }
                    }
                };
                tag_fallback(&mut ptc, false);
                tag_fallback(&mut dct, false);
                tag_fallback(&mut brush, false);
                tag_fallback(&mut pod, false);
                tag_fallback(&mut par, false);
            }
        }
        let mut b = vec![pod, cap, art, par, ptc, brush, dct];
        b.extend(med);
        // added after the Python port: last, so a tile over budget thins them first and the ported batches stay exact
        if let Some((pcap, rbc, glom_rbc)) = extra_ptc {
            b.push(pcap);
            if let Some(glom_rbc) = glom_rbc {
                b.push(glom_rbc);
            }
            if let Some(rbc) = rbc {
                b.push(rbc);
            }
        }
        // Optional annotation thins before any anatomical batch.
        let water = filtrate::batch(nearby, kp, tile, e, corner);
        if water.count > 0 { b.push(water); }
        (b,warning)
    }
}

impl TileGenerator for KidneyL4 {
    fn preview(&self, body: &dyn BodyQuery, tile: [i64;3]) -> (Vec<Batch>, Option<String>) {
        self.region_with_status(body,tile)
    }
    fn may_have_podocytes(&self, body: &dyn BodyQuery, tile: [i64; 3]) -> bool {
        let (lo,hi) = tile_box(tile,self.edge);
        let tis = Tissue::new(&self.kp,body,self.seed,&self.sid);
        // The landing probe must use the same basal anchors as generation.
        tis.corpuscles_near(lo,hi).iter().any(|n| {
            if !Self::reaches(n,lo,hi) {return false}
            let [i,j,k]=n.key;
            let Some(full)=tis.nephron(i,j,k) else {return false};
            self.pods(&full,|| self.packing.cells(&full,&tis.loops(&full),&tis.arterioles(&full)))
                .iter().any(|cell|owned(cell.base,tile,self.edge))
        })
    }
    fn generate(&self, body: &dyn BodyQuery, tile: [i64; 3]) -> Vec<Batch> {
        self.region(body, tile)
    }
    fn set_global_seed(&mut self, seed: i64) {
        self.route_cache.lock().unwrap().clear();
        self.pod_cache.lock().unwrap().clear();
        self.seed = seed;
    }
}
