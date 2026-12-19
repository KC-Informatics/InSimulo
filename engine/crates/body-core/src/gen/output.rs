//! One generated tile in the form the viewer uses: per batch the instance data or expanded geometry, plus bounding
//! spheres for hover picking. Encoded as (JSON meta, byte blob) so a worker can hand both over as transferable buffers.
use super::batch::{Batch, Prim};
use super::geom;
use super::TemplateData;
use std::collections::HashMap;

pub const INST_STRIDE: usize = 20; // 12 transform + 4 params + 4 oxygen [s, rho, 0, 0] (80 B, 16-byte aligned)

pub struct Part {
    pub batch: Batch,
    pub inst: Vec<f32>,
    pub verts: Vec<f32>,
    pub idx: Vec<u32>,
    pub pick: Vec<f32>,
}

pub struct TileOut {
    pub gen_index: u32,
    pub tile: [i64; 3],
    pub parts: Vec<Part>,
    pub gen_ms: f64,
}

impl TileOut {
    pub fn from_batches(gen_index: u32, tile: [i64; 3], batches: Vec<Batch>, templates: &HashMap<String, TemplateData>, gen_ms: f64) -> TileOut {
        Self::from_batches_sides(gen_index, tile, batches, templates, gen_ms, geom::TUBE_SIDES)
    }

    pub fn from_batches_sides(gen_index: u32, tile: [i64; 3], batches: Vec<Batch>, templates: &HashMap<String, TemplateData>, gen_ms: f64, tube_sides: usize) -> TileOut {
        Self::build(gen_index, tile, batches, templates, gen_ms, tube_sides, None)
    }

    /// As `from_batches_sides`, but every tube gets the sides its thickness needs when one pixel is `px_ref_m` metres
    /// (at least `min_sides`; geom::expand_tubes_lod) and rounded ends when `caps` is set.
    pub fn from_batches_lod(gen_index: u32, tile: [i64; 3], batches: Vec<Batch>, templates: &HashMap<String, TemplateData>, gen_ms: f64, min_sides: usize, px_ref_m: f64, caps: bool) -> TileOut {
        Self::build(gen_index, tile, batches, templates, gen_ms, min_sides, Some((px_ref_m, caps)))
    }

    fn build(gen_index: u32, tile: [i64; 3], batches: Vec<Batch>, templates: &HashMap<String, TemplateData>, gen_ms: f64, tube_sides: usize, lod: Option<(f64, bool)>) -> TileOut {
        let mut parts = vec![];
        for b in batches {
            if b.count == 0 {
                continue;
            }
            let tr = b.template.as_ref().and_then(|t| templates.get(t)).map(|t| t.radius()).unwrap_or(1.0);
            let pick = geom::pick_spheres(&b, tr);
            let (mut inst, mut verts, mut idx) = (vec![], vec![], vec![]);
            match b.prim {
                Prim::Mesh | Prim::Spheres => {
                    inst.reserve(b.count * INST_STRIDE);
                    let has_xi = b.prim == Prim::Mesh && b.drug_xi.len() == b.count;
                    let has_flow = b.prim == Prim::Mesh && b.rbc_flow.len() == b.count;
                    let has_o2 = b.o2_coord.len() == b.count;
                    let has_o2_grad = has_o2 && b.o2_grad.len() == b.count;
                    for i in 0..b.count {
                        inst.extend_from_slice(&b.transforms[i * 12..i * 12 + 12]);
                        let mut prm = [b.params[i * 4], b.params[i * 4 + 1], b.params[i * 4 + 2], b.params[i * 4 + 3]];
                        if has_flow {
                            let fl = b.rbc_flow[i];
                            prm[1] = fl[0];
                            prm[2] = fl[1];
                            prm[3] = fl[2];
                        } else if has_xi && prm[3] == 0.0 && b.drug_xi[i] >= 0.0 {
                            // Pack per-cell drug xi >= 0 into prm.w as [20, 30) when prm.w is unused (0.0),
                            // keeping Batch.params untouched (test-vector checksums unchanged).
                            prm[3] = 20.0 + b.drug_xi[i].clamp(0.0, 9.9);
                        }
                        inst.extend_from_slice(&prm);
                        let o2 = if has_o2 { b.o2_coord[i] } else { [-1.0f32, 0.0] };
                        let og = if has_o2_grad { b.o2_grad[i] } else { [0.0f32, 0.0] };
                        if b.rbc_path.len()==b.count {
                            // The path replaces the matrix columns only for this draw.
                            // Negative diameters tag two otherwise unused gradient lanes.
                            let path=&b.rbc_path[i];
                            let start=inst.len()-16;
                            for j in 0..3 {
                                for k in 0..3 {inst[start+j*4+k]=path[k*3+j];}
                            }
                            inst.extend_from_slice(&[o2[0],o2[1],-path[9],-path[10]]);
                        } else {
                            inst.extend_from_slice(&[o2[0], o2[1], og[0], og[1]]);
                        }
                    }
                }
                Prim::Tube => {
                    // at cell scale (the default side count) thick tubes get more sides (geom::cell_tube_sides)
                    let (v, i) = match lod {
                        Some((px_ref, caps)) => geom::expand_tubes_lod(&b, tube_sides, px_ref, caps),
                        None => {
                            let sides = if tube_sides == geom::TUBE_SIDES { geom::cell_tube_sides(&b) } else { tube_sides };
                            geom::expand_tubes_sides(&b, sides)
                        }
                    };
                    verts = v;
                    idx = i;
                }
                Prim::Sheet => {
                    let (v, i) = geom::expand_sheets(&b);
                    verts = v;
                    idx = i;
                }
            }
            parts.push(Part { batch: b, inst, verts, idx, pick });
        }
        TileOut { gen_index, tile, parts, gen_ms }
    }

    pub fn instances(&self) -> usize {
        self.parts.iter().map(|p| p.batch.count).sum()
    }

    /// (meta JSON, blob). The blob holds, per part, inst | verts | idx | pick as little-endian 4-byte values.
    pub fn encode(&self) -> (String, Vec<u8>) {
        let est: usize = self.parts.iter().map(|p| (p.inst.len() + p.verts.len() + p.pick.len() + p.idx.len()) * 4 + 256).sum();
        let mut blob: Vec<u8> = Vec::with_capacity(est);
        let mut parts = vec![];
        let js = |o: &Option<String>| match o {
            Some(s) => serde_json::Value::String(s.clone()),
            None => serde_json::Value::Null,
        };
        for p in &self.parts {
            // storage-buffer bindings (sphere impostors) must start on a 256-byte boundary
            while blob.len() % 256 != 0 {
                blob.push(0);
            }
            let mut put_f = |v: &[f32]| {
                let off = blob.len();
                for x in v {
                    blob.extend_from_slice(&x.to_le_bytes());
                }
                (off, v.len())
            };
            let inst = put_f(&p.inst);
            let verts = put_f(&p.verts);
            let pick = put_f(&p.pick);
            // Optional sidecar; the packed matrix and material lanes never change.
            let frames = put_f(&super::spatial::child_frames(&p.batch, &p.pick));
            let anchored_child = if frames.1 == 0 {
                None
            } else if p.batch.template.as_deref() == Some("sarcomere_prism") {
                Some(super::skeletal_l5_sarcomere::CARDIAC)
            } else {
                Some(super::cell_l5_organelles::ID)
            };
            let lineage = (blob.len(), p.batch.cell_lineage.len());
            for id in &p.batch.cell_lineage { blob.extend_from_slice(&id.to_le_bytes()); }
            let off = blob.len();
            for x in &p.idx {
                blob.extend_from_slice(&x.to_le_bytes());
            }
            let idx = (off, p.idx.len());
            let b = &p.batch;
            let thin = match &b.thinning {
                Some(t) => serde_json::json!({"drawn_fraction": t.drawn_fraction, "true_count": t.true_count, "rule": t.rule}),
                None => serde_json::Value::Null,
            };
            let mut rbc_v_sum = 0.0f64;
            let mut rbc_n = 0u32;
            if b.prim == Prim::Mesh {
                for c in p.inst.chunks_exact(INST_STRIDE) {
                    if c[15] < 0.0 && c[14] > 0.0 {
                        rbc_v_sum += c[14] as f64;
                        rbc_n += 1;
                    }
                }
            }
            let rbc_v_mean = if rbc_n > 0 { rbc_v_sum / rbc_n as f64 } else { 0.0 };
            parts.push(serde_json::json!({
                "prim": b.prim.name(), "template": js(&b.template), "tier": b.tier.name(), "species": b.species,
                "kind": js(&b.kind), "child": js(&b.child), "thinning": thin, "count": b.count,
                "anchored_child": anchored_child, "cell_lineage": [lineage.0, lineage.1],
                "parent_frames": [frames.0, frames.1], "inst": [inst.0, inst.1], "verts": [verts.0, verts.1], "idx": [idx.0, idx.1], "pick": [pick.0, pick.1],
                "axis": b.axis, "rhythm_hz": b.rhythm_hz, "peak": b.peak, "fibre": b.fibre,
                "drug_xi": !b.drug_xi.is_empty(),
                "has_o2": !b.o2_coord.is_empty(),
                "rbc_speed_mean": rbc_v_mean, "rbc_flow_count": rbc_n,
            }));
        }
        let meta = serde_json::json!({
            "gen": self.gen_index, "tile": self.tile, "ms": self.gen_ms, "instances": self.instances(), "parts": parts,
        });
        (meta.to_string(), blob)
    }
}
