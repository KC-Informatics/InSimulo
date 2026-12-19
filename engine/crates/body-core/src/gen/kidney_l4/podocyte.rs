//! Surface packing for one complete tuft. No tile input. Geometry in micrometres
//! until the final transform. Matches Tissue.podocytes in generators/kidney_tissue.py.
use crate::gen::kidney_tissue::*;
use crate::gen::spec::GenSpec;
use crate::kcmath;

type Path = (u64, Vec<V3>, Vec<f64>);

pub(super) struct Packing {
    pt_r: f64,
    dct_r: f64,
    gap: f64,
    clearance: f64,
    tiers: Vec<f64>,
}
pub(super) struct Cell {
    pub base: V3,
    pub axis: V3,
    pub normal: V3,
    pub diameter: f64,
}
struct Chord {
    p: V3,
    v: V3,
    mid: V3,
    half: f64,
    inv: f64,
    r: f64,
}
struct Site {
    p: V3,
    axis: V3,
    normal: V3,
    limit: f64,
}

impl Packing {
    pub fn new(s: &GenSpec, kp: &KPar) -> Result<Self, String> {
        let gap = s.par.get("podocyte_gap_um").copied().unwrap_or_default();
        let clearance = s.par.get("podocyte_clearance_um").copied().unwrap_or_default();
        let tiers = s.arr.get("podocyte_support_radii_um").cloned().unwrap_or_default();
        if !(gap > clearance
            && clearance > 0.
            && tiers.last().is_some_and(|r| *r > 0.)
            && tiers.windows(2).all(|v| v[0] >= v[1]))
        {
            return Err("invalid podocyte packing parameters".into());
        }
        Ok(Self { pt_r: kp.pt_r, dct_r: kp.dct_r, gap, clearance, tiers })
    }

    pub fn cells(&self, n: &Nephron, loops: &[Path], stems: &[Path]) -> Vec<Cell> {
        let mut segs = Vec::new();
        let count: usize = loops.iter().map(|(_, p, _)| p.len() - 1).sum();
        // Also protect the proximal mouth and any smoothed tubule that approaches
        // the tuft. The broad phase below cannot discard a conflicting segment.
        let pt = (0, n.pt.clone(), vec![self.pt_r; n.pt.len()]);
        let dct = (0, n.dct.clone(), vec![self.dct_r; n.dct.len()]);
        let rt = n.r_t * 1e6;
        for (_, p, r) in loops.iter().chain(stems).chain([&pt, &dct]) {
            for i in 0..p.len().saturating_sub(1) {
                let a = mul(sub(p[i], n.c), 1e6);
                let b = mul(sub(p[i + 1], n.c), 1e6);
                let v = sub(b, a);
                let vv = dot(v, v);
                let mid = mul(add(a, b), 0.5);
                let radius = r[i].max(r[i + 1]) * 1e6;
                if segs.len() >= count && dot(mid, mid).sqrt() > rt + radius + 0.5 * vv.sqrt() + self.clearance {
                    continue;
                }
                segs.push(Chord { p: a, v, mid, half: 0.5 * vv.sqrt(), inv: 1. / vv.max(1e-30), r: radius });
            }
        }
        let smallest = *self.tiers.last().unwrap();
        let mut angles: [Vec<Site>; 10] = std::array::from_fn(|_| Vec::new());
        let mut near = Vec::new();
        for (i, src) in segs[..count].iter().enumerate() {
            let t = norm(src.v);
            let (x, y) = perp_frame(t);
            let phase = TWO_PI * u(n.seed, 40000 + i as i64);
            near.clear();
            let max_dist = src.r + self.gap + 2. * self.tiers[0] + self.clearance;
            for ch in &segs {
                let d = sub(ch.mid, src.mid);
                let r = max_dist + ch.r + ch.half;
                if dot(d, d) <= r * r {
                    near.push(ch);
                }
            }
            'angle: for (j, sites) in angles.iter_mut().enumerate() {
                let (sn, cs) = kcmath::sincos(phase + TWO_PI * j as f64 / 10.);
                let normal = add(mul(x, cs), mul(y, sn));
                let p = add(src.mid, mul(normal, src.r + self.gap));
                // Entire tangent ball, not just the contact site, must lie within the tuft.
                let mut limit = (rt * rt - dot(p, p)) / (2. * (rt + dot(p, normal)).max(1e-12));
                if limit < smallest {
                    continue;
                }
                limit = limit.min(self.tiers[0]);
                for ch in &near {
                    let rr = ch.r + self.clearance;
                    // Fast sphere pre-cull against chord midpoint before full segment projection
                    let dm = sub(p, ch.mid);
                    let bound = ch.half + rr + 2. * limit;
                    if dot(dm, dm) >= bound * bound {
                        continue;
                    }
                    let d = sub(p, ch.p);
                    let w = sub(d, mul(ch.v, (dot(d, ch.v) * ch.inv).clamp(0., 1.)));
                    let d2 = dot(w, w);
                    if d2 <= rr * rr {
                        continue 'angle;
                    }
                    if d2 >= (rr + 2. * limit).powi(2) {
                        continue;
                    }
                    // Support plane of the opposing capsule at its closest point.
                    let dist = d2.sqrt();
                    limit = limit.min((dist - rr) / (1.0f64 - dot(w, normal) / dist).max(1e-12));
                    if limit < smallest {
                        continue 'angle;
                    }
                }
                sites.push(Site { p, axis: t, normal, limit });
            }
        }

        // Occupancy grid is only a broad phase. Exact spacing uses both radii.
        let pitch = 2. * self.tiers[0] + self.clearance;
        let side = (2. * rt / pitch).ceil() as usize + 3;
        let mut active = vec![Vec::<(V3, f64)>::new(); side * side * side];
        let mut placed = Vec::with_capacity(n.n_pod as usize);
        for &r in &self.tiers {
            'site: for v in angles.iter_mut().flatten() {
                if v.limit < r {
                    continue;
                }
                let pos = add(v.p, mul(v.normal, r));
                let [i, j, k] = pos.map(|q| ((q + rt) / pitch).floor() as usize + 1);
                for a in i - 1..=i + 1 {
                    for b in j - 1..=j + 1 {
                        for c in k - 1..=k + 1 {
                            for &(q, rq) in &active[(a * side + b) * side + c] {
                                let d = sub(pos, q);
                                if dot(d, d) < (r + rq + self.clearance).powi(2) {
                                    continue 'site;
                                }
                            }
                        }
                    }
                }
                active[(i * side + j) * side + k].push((pos, r));
                v.limit = 0.;
                placed.push(Cell {
                    base: add(n.c, mul(v.p, 1e-6)),
                    normal: v.normal,
                    axis: v.axis,
                    diameter: 2e-6 * r,
                });
                if placed.len() == n.n_pod as usize {
                    return placed;
                }
            }
        }
        // Keep every admissible site. The caller must flag any shortfall.
        placed
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gen::BodyQuery;

    struct Cortex;
    impl BodyQuery for Cortex {
        fn field(&self, name: &str, _p: V3) -> Option<V3> {
            Some([if name == "cortico_medullary_depth" { 0.2 } else { -0.01 }, 0., 0.])
        }
        fn inside(&self, _p: V3) -> bool {
            true
        }
    }

    #[test]
    fn impossible_packing_is_not_a_worker_panic() {
        let file = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../../generators/kidney.l4.glomerulus_and_tubule_wall/generator.json");
        let spec=GenSpec::parse(&std::fs::read_to_string(file).unwrap()).unwrap();
        let kp=KPar::from_spec(&spec).unwrap();
        let mut packing=Packing::new(&spec,&kp).unwrap();
        packing.tiers=vec![1000.];
        let t=Tissue::new(&kp,&Cortex,0,KIDNEY_IDS[0]);
        let n=t.nephron(-2,7,0).unwrap();
        assert!(n.n_pod>0);
        assert!(packing.cells(&n,&t.loops(&n),&t.arterioles(&n)).is_empty());
    }

    #[test]
    fn crowded_tufts_preserve_count_and_spacing() {
        let file = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../../generators/kidney.l4.glomerulus_and_tubule_wall/generator.json");
        let s = GenSpec::parse(&std::fs::read_to_string(file).unwrap()).unwrap();
        let mut kp = KPar::from_spec(&s).unwrap();
        // Stress the tightest permitted combination, not just the median.
        kp.r_hi = kp.r_lo;
        kp.pod_lo = kp.pod_hi;
        let packing = Packing::new(&s, &kp).unwrap();
        let mut min_radius = f64::INFINITY;
        for case in 0..128 {
            let t = Tissue::new(&kp, &Cortex, case % 5, KIDNEY_IDS[case as usize % 2]);
            let n = t.nephron(-case - 2, 7, case % 11).unwrap();
            let paths = t.loops(&n);
            let stems = t.arterioles(&n);
            let pods = packing.cells(&n, &paths, &stems);
            assert_eq!(pods.len(), kp.pod_hi as usize);
            assert_eq!(n.r_t, kp.r_lo);
            let mut occupied: Vec<(V3, f64)> = vec![];
            for p in &pods {
                let r = 0.5 * p.diameter;
                min_radius = min_radius.min(r);
                let c = add(p.base, mul(p.normal, r));
                let v = sub(c, n.c);
                assert!(dot(v, v).sqrt() + r <= n.r_t + 1e-12);
                assert!(dot(p.normal, p.axis).abs() < 1e-8);
                for &(centre, other) in &occupied {
                    let d = sub(centre, c);
                    assert!(dot(d, d).sqrt() - other - r >= packing.clearance * 1e-6 - 1e-12);
                }
                occupied.push((c, r));
            }
        }
        eprintln!(
            "128 synthetic minimum-radius tufts at {} cells. Minimum fitted radius {:.2} um",
            kp.pod_hi,
            min_radius * 1e6
        );
    }
}
