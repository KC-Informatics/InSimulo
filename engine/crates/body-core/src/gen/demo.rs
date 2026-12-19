//! `demo.primitives`: a synthetic generator that exercises all four primitives (mesh, tube, spheres, sheet). It is
//! not a body model; it exists to test the runtime and the renderer (loaded only with `?gen=demo`).
use super::batch::{Batch, Prim, Tier};
use super::{BodyQuery, GenInit, TileGenerator};
use crate::genseed::{cell_seed, Stream};

pub struct Demo {
    edge: f64,
    id: String,
}

pub fn make(i: &GenInit) -> Result<Box<dyn TileGenerator>, String> {
    Ok(Box::new(Demo { edge: i.spec.tile_edge_m, id: i.spec.id.clone() }))
}

impl TileGenerator for Demo {
    fn generate(&self, body: &dyn BodyQuery, tile: [i64; 3]) -> Vec<Batch> {
        let e = self.edge;
        let o = [tile[0] as f64 * e, tile[1] as f64 * e, tile[2] as f64 * e];
        let mut st = Stream::new(cell_seed(1, &self.id, "demo", 0, tile[0], tile[1], tile[2]));
        let mut meshes = Batch::new(Prim::Mesh, Some("cube"), Tier::Illustrative, "human", None);
        let mut spheres = Batch::new(Prim::Spheres, None, Tier::Illustrative, "human", None);
        let mut tubes = Batch::new(Prim::Tube, None, Tier::Statistical, "human", None);
        let mut sheets = Batch::new(Prim::Sheet, None, Tier::Predicted, "human", None);
        meshes.kind = Some("demo#cube".into());
        spheres.kind = Some("demo#sphere".into());
        tubes.kind = Some("demo#tube".into());
        sheets.kind = Some("demo#sheet".into());
        for _ in 0..60 {
            let p = [st.next_f64() * e, st.next_f64() * e, st.next_f64() * e];
            let w = [o[0] + p[0], o[1] + p[1], o[2] + p[2]];
            if !body.inside(w) {
                continue;
            }
            let s = (0.02 + 0.03 * st.next_f64()) * e;
            let rank = st.next_f64();
            let f = |v: f64| v as f32;
            meshes.transforms.extend_from_slice(&[f(s), 0.0, 0.0, f(p[0]), 0.0, f(s), 0.0, f(p[1]), 0.0, 0.0, f(s), f(p[2])]);
            meshes.params.extend_from_slice(&[1.0, 0.0, 0.0, 0.0]);
            meshes.rank.push(rank);
            meshes.count += 1;
        }
        for _ in 0..80 {
            let p = [st.next_f64() * e, st.next_f64() * e, st.next_f64() * e];
            let s = (0.01 + 0.015 * st.next_f64()) * e;
            let f = |v: f64| v as f32;
            spheres.transforms.extend_from_slice(&[f(s), 0.0, 0.0, f(p[0]), 0.0, f(s), 0.0, f(p[1]), 0.0, 0.0, f(s), f(p[2])]);
            spheres.params.extend_from_slice(&[(2 + (st.next_u64() % 3)) as f32, 0.0, 0.0, 0.0]);
            spheres.rank.push(st.next_f64());
            spheres.count += 1;
        }
        for _ in 0..12 {
            let a = [st.next_f64() * e, st.next_f64() * e, st.next_f64() * e];
            tubes.index.push((tubes.points.len() / 4) as u32);
            for k in 0..8 {
                let t = k as f64 / 7.0;
                tubes.points.extend_from_slice(&[
                    (a[0] + 0.3 * e * t) as f32,
                    (a[1] + 0.1 * e * (t * 6.0).sin()) as f32,
                    (a[2] + 0.1 * e * (t * 6.0).cos()) as f32,
                    (0.006 * e) as f32,
                ]);
            }
            tubes.params.extend_from_slice(&[3.0, 0.0, 0.0, 0.0]);
            tubes.rank.push(st.next_f64());
            tubes.count += 1;
        }
        for _ in 0..4 {
            let c = [st.next_f64() * e, st.next_f64() * e, st.next_f64() * e];
            let first = (sheets.points.len() / 4) as u32;
            for (dx, dy) in [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0)] {
                sheets.points.extend_from_slice(&[(c[0] + 0.1 * e * dx) as f32, (c[1] + 0.1 * e * dy) as f32, c[2] as f32, 0.0]);
            }
            sheets.index.extend_from_slice(&[first, first + 1, first + 2, first + 1, first + 3, first + 2]);
            sheets.params.extend_from_slice(&[4.0, 0.0, first as f32, 4.0]);
            sheets.rank.push(st.next_f64());
            sheets.count += 1;
        }
        vec![meshes, spheres, tubes, sheets]
    }
}
