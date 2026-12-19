//! Worker-side mesh processing exported to JS (called from web-src/worker.js, which loads this same wasm).
//! Decode glb / raw base-bundle meshes, re-base on the bbox centre, smooth normals, BVH.

use body_core::meshproc::{decode_glb, process, Processed};
use wasm_bindgen::prelude::*;

#[wasm_bindgen]
pub struct ProcessedMesh {
    p: Processed,
}

#[wasm_bindgen]
impl ProcessedMesh {
    pub fn take_pos(&mut self) -> Vec<f32> {
        std::mem::take(&mut self.p.pos)
    }
    pub fn take_nrm(&mut self) -> Vec<f32> {
        std::mem::take(&mut self.p.nrm)
    }
    pub fn take_idx(&mut self) -> Vec<u32> {
        std::mem::take(&mut self.p.idx)
    }
    pub fn take_bvh(&mut self) -> Vec<u32> {
        std::mem::take(&mut self.p.bvh)
    }
    /// origin xyz, bbox min xyz, bbox max xyz
    pub fn meta(&self) -> Vec<f64> {
        let p = &self.p;
        vec![p.origin[0], p.origin[1], p.origin[2], p.bmin[0], p.bmin[1], p.bmin[2], p.bmax[0], p.bmax[1], p.bmax[2]]
    }
}

#[wasm_bindgen]
pub fn process_glb(bytes: &[u8]) -> Result<ProcessedMesh, JsValue> {
    let raw = decode_glb(bytes).map_err(|e| JsValue::from_str(&e))?;
    if raw.idx.is_empty() {
        return Err(JsValue::from_str("empty mesh"));
    }
    Ok(ProcessedMesh { p: process(&raw.pos, &raw.idx) })
}

/// One mesh from base.bin: `verts` x 3 f32 positions followed by `tris` x 3 u32 indices, starting at `offset`.
#[wasm_bindgen]
pub fn process_raw(base: &[u8], offset: f64, verts: u32, tris: u32) -> Result<ProcessedMesh, JsValue> {
    let o = offset as usize;
    let nv = verts as usize * 3;
    let ni = tris as usize * 3;
    if o + nv * 4 + ni * 4 > base.len() || ni == 0 {
        return Err(JsValue::from_str("base.bin range out of bounds"));
    }
    let pos: Vec<f32> = base[o..o + nv * 4].chunks_exact(4).map(|c| f32::from_le_bytes([c[0], c[1], c[2], c[3]])).collect();
    let io = o + nv * 4;
    let idx: Vec<u32> = base[io..io + ni * 4].chunks_exact(4).map(|c| u32::from_le_bytes([c[0], c[1], c[2], c[3]])).collect();
    if idx.iter().any(|&v| v as usize >= verts as usize) {
        return Err(JsValue::from_str("index out of range"));
    }
    Ok(ProcessedMesh { p: process(&pos, &idx) })
}
