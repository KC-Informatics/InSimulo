//! Rest-state cortical water traces. Python master: kidney.l4.*/filtrate.py.
//! Drawn strokes sample a travel-time field. They are neither cells nor
//! discrete packets of a fixed volume. No path through medulla is inferred.
use super::*;
use crate::kcmath;
use std::f64::consts::PI;
use std::sync::OnceLock;

pub fn baseline() -> &'static serde_json::Value {
    static WATER: OnceLock<serde_json::Value> = OnceLock::new();
    WATER.get_or_init(|| serde_json::from_str(include_str!(
        "../../../../../../generators/kidney.l4.glomerulus_and_tubule_wall/water.json"
    )).expect("generated kidney_l1 rest rates"))
}

pub fn traces(n: &Nephron, p: &KPar, mut emit: impl FnMut(V3, V3, f64, f64, f64)) {
    let water = baseline();
    let q = water["SNGFR_nL_min"].as_f64().unwrap();
    let pt = water["pt_out_nL_min"].as_f64().unwrap();
    let dct = water["dct_nL_min"].as_f64().unwrap();
    if let Some(&mouth) = n.pt.first() {
        // Uniform shell inflow. Draw only its urinary hemisphere, leaving
        // the vascular pole clear. Time zero is the proximal inlet.
        let turnover = (4. * PI / 3.) * (n.r_bc.powi(3) - n.r_t.powi(3)) * 60e12 / q;
        let mid = 0.5 * (n.r_bc + n.r_t);
        for j in 0..8 {
            let (sn, cs) = kcmath::sincos(2. * PI * j as f64 / 8.);
            let u = add(mul(n.e1, cs), mul(n.e2, sn));
            let mut start = add(n.c, mul(u, mid));
            let mut t = -turnover * 2f64.ln();
            for i in 1..=12 {
                let (si, co) = kcmath::sincos(PI * i as f64 / 24.);
                let (end, next) = if i == 12 {
                    (mouth, 0.)
                } else {
                    (add(n.c, mul(sub(mul(u, co), mul(n.a, si)), mid)),
                     turnover * ((1. + si) * 0.5).ln())
                };
                emit(start, end, t, next, 2.5);
                start = end;
                t = next;
            }
        }
    }
    // Integrate A/Q along this drawn segment. Exponential proximal uptake,
    // constant distal water flow. Independent phase across the absent loop.
    for (line, r, qi, qo, shift) in [
        (&n.pt, p.pt_r - p.pt_wall, q, pt, 0.),
        (&n.dct, p.dct_r - p.dct_wall, dct, dct, 0.04),
    ] {
        let len = |w: &[V3]| { let v = sub(w[1], w[0]); dot(v,v).sqrt() };
        let length: f64 = line.windows(2).map(len).sum();
        let scale = PI * r * r * length * 60e12 / qi;
        let k = (qi / qo).ln();
        let (mut x, mut t) = (0., shift);
        for w in line.windows(2) {
            let ds = len(w);
            if ds <= 1e-12 { continue; }
            x += ds;
            let f = x / length;
            let next = shift + scale * if k == 0. { f } else { (k*f).exp_m1()/k };
            emit(w[0], w[1], t, next, 12.5);
            t = next;
        }
    }
}

pub fn batch(nearby: &[Nephron], p: &KPar, tile: [i64;3], edge: f64, corner: V3) -> Batch {
    // A visual annotation with no Cell Ontology, oxygen or drug assignment.
    let mut b = Batch::new(super::super::batch::Prim::Tube, None,
                           super::super::batch::Tier::Illustrative, "human", None);
    b.kind = Some("filtrate_trace".into());
    for n in nearby {
        traces(n, p, |a, end, t0, t1, hz| {
            if owned(a, tile, edge) {
                // Thin, camera-independent stroke. Full centreline phase
                // remains the same when the next link is in another tile.
                push_tube(&mut b, &[a, end], 1.4e-6, corner, [-42., t0, t1, hz], 0.);
            }
        });
    }
    b
}
