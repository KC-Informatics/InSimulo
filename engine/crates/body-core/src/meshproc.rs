//! Mesh processing shared by the worker and the main thread (native-testable): binary-glTF decode, origin-relative f32
//! positions, smooth normals, a triangle BVH and exact ray queries.
//!
//! Positions in the bundles are absolute body-frame float32. For drawing and picking each mesh is re-based on its own
//! bounding-box centre (`origin`, f64) so the f32 values the GPU sees are small, and the viewer adds
//! `(origin - focus) / d` per mesh in f64 (camera-relative rendering, as for everything else).

use crate::math::{v3, V3};

/// Decoded, unprocessed mesh in body-frame absolute coordinates.
pub struct RawMesh {
    pub pos: Vec<f32>,
    pub idx: Vec<u32>,
}

/// What the worker hands back for one mesh (one LOD).
pub struct Processed {
    pub origin: [f64; 3],
    pub bmin: [f64; 3],
    pub bmax: [f64; 3],
    /// origin-relative positions, 3 per vertex
    pub pos: Vec<f32>,
    /// smooth unit normals, 3 per vertex
    pub nrm: Vec<f32>,
    /// triangle list, reordered into BVH leaf order
    pub idx: Vec<u32>,
    /// BVH nodes, 8 words each: min xyz (f32 bits), max xyz (f32 bits), a, b
    pub bvh: Vec<u32>,
}

fn rd_u32(b: &[u8], o: usize) -> u32 {
    u32::from_le_bytes([b[o], b[o + 1], b[o + 2], b[o + 3]])
}

/// Decode the contract's simple-case glb: one mesh, POSITION float32 VEC3 + indices (u8/u16/u32), no node transform.
pub fn decode_glb(b: &[u8]) -> Result<RawMesh, String> {
    if b.len() < 20 || &b[0..4] != b"glTF" {
        return Err("not a glb".into());
    }
    let jl = rd_u32(b, 12) as usize;
    if b.len() < 20 + jl || rd_u32(b, 16) != 0x4E4F_534A {
        return Err("bad json chunk".into());
    }
    let json: serde_json::Value = serde_json::from_slice(&b[20..20 + jl]).map_err(|e| format!("json: {e}"))?;
    let bo = 20 + jl;
    if b.len() < bo + 8 {
        return Err("no bin chunk".into());
    }
    let bl = rd_u32(b, bo) as usize;
    let bin_start = bo + 8;
    if b.len() < bin_start + bl {
        return Err("truncated bin chunk".into());
    }
    let bin = &b[bin_start..bin_start + bl];
    let prim = &json["meshes"][0]["primitives"][0];
    let acc_pos = prim["attributes"]["POSITION"].as_u64().ok_or("no POSITION")? as usize;
    let acc_idx = prim["indices"].as_u64().ok_or("no indices")? as usize;
    let view = |ai: usize| -> Result<(usize, usize, usize, u64, usize), String> {
        let a = &json["accessors"][ai];
        let bv = &json["bufferViews"][a["bufferView"].as_u64().ok_or("accessor without bufferView")? as usize];
        let off = bv["byteOffset"].as_u64().unwrap_or(0) as usize + a["byteOffset"].as_u64().unwrap_or(0) as usize;
        let stride = bv["byteStride"].as_u64().unwrap_or(0) as usize;
        Ok((off, a["count"].as_u64().ok_or("no count")? as usize, stride, a["componentType"].as_u64().unwrap_or(0), bv["byteLength"].as_u64().unwrap_or(0) as usize))
    };
    let (po, pc, ps, pt, _) = view(acc_pos)?;
    if pt != 5126 {
        return Err("POSITION is not float32".into());
    }
    let ps = if ps == 0 { 12 } else { ps };
    if po + (pc.saturating_sub(1)) * ps + 12 > bin.len() {
        return Err("positions out of range".into());
    }
    let mut pos = Vec::with_capacity(pc * 3);
    for i in 0..pc {
        let o = po + i * ps;
        for k in 0..3 {
            pos.push(f32::from_le_bytes([bin[o + 4 * k], bin[o + 4 * k + 1], bin[o + 4 * k + 2], bin[o + 4 * k + 3]]));
        }
    }
    let (io, ic, is, it, _) = view(acc_idx)?;
    let csz = match it {
        5121 => 1,
        5123 => 2,
        5125 => 4,
        _ => return Err("unsupported index type".into()),
    };
    let is = if is == 0 { csz } else { is };
    if io + (ic.saturating_sub(1)) * is + csz > bin.len() {
        return Err("indices out of range".into());
    }
    let mut idx = Vec::with_capacity(ic);
    for i in 0..ic {
        let o = io + i * is;
        idx.push(match csz {
            1 => bin[o] as u32,
            2 => u16::from_le_bytes([bin[o], bin[o + 1]]) as u32,
            _ => rd_u32(bin, o),
        });
    }
    if ic % 3 != 0 || idx.iter().any(|&i| i as usize >= pc) {
        return Err("bad indices".into());
    }
    Ok(RawMesh { pos, idx })
}

/// Origin-relative positions + smooth normals + BVH (triangles reordered).
pub fn process(pos_abs: &[f32], idx: &[u32]) -> Processed {
    let nv = pos_abs.len() / 3;
    let (mut lo, mut hi) = ([f64::MAX; 3], [f64::MIN; 3]);
    for i in 0..nv {
        for k in 0..3 {
            let v = pos_abs[3 * i + k] as f64;
            lo[k] = lo[k].min(v);
            hi[k] = hi[k].max(v);
        }
    }
    if nv == 0 {
        lo = [0.0; 3];
        hi = [0.0; 3];
    }
    let origin = [(lo[0] + hi[0]) * 0.5, (lo[1] + hi[1]) * 0.5, (lo[2] + hi[2]) * 0.5];
    let mut pos = Vec::with_capacity(nv * 3);
    for i in 0..nv {
        for k in 0..3 {
            pos.push((pos_abs[3 * i + k] as f64 - origin[k]) as f32);
        }
    }
    let mut nrm = smooth_normals(&pos, idx);
    relax_normals(&mut nrm, idx, RELAX_ITERS, RELAX_COS);
    let mut idx = idx.to_vec();
    let bvh = build_bvh(&pos, &mut idx);
    Processed { origin, bmin: lo, bmax: hi, pos, nrm, idx, bvh }
}

/// Rounds of `relax_normals` on every anatomy mesh: the organ and muscle surfaces segmented from CT carry the scan's
/// slice steps and voxel noise (~1-2 mm terraces, 1.5 mm edges), which shaded as wood-grain bands and crumpled facets.
pub const RELAX_ITERS: usize = 3;
/// Neighbouring normals more than ~70 degrees apart are not mixed, so real edges (a bone crest, a tooth cusp) stay sharp.
pub const RELAX_COS: f32 = 0.34;

/// Display-only smoothing of the shading normals (positions are not touched, so every measured shape, its outline and
/// picking stay exactly as delivered): each round replaces a vertex normal by the normalised sum of its own and its edge
/// neighbours' normals, counting only neighbours within `cos_min` of it.
pub fn relax_normals(nrm: &mut [f32], idx: &[u32], iters: usize, cos_min: f32) {
    let nv = nrm.len() / 3;
    if nv == 0 || iters == 0 {
        return;
    }
    // vertex adjacency (CSR) from the triangle edges
    let mut deg = vec![0u32; nv + 1];
    for t in idx.chunks_exact(3) {
        for &v in t {
            if (v as usize) < nv {
                deg[v as usize + 1] += 2;
            }
        }
    }
    for v in 0..nv {
        deg[v + 1] += deg[v];
    }
    let mut adj = vec![0u32; deg[nv] as usize];
    let mut fill = deg.clone();
    for t in idx.chunks_exact(3) {
        if t.iter().any(|&v| v as usize >= nv) {
            continue;
        }
        for k in 0..3 {
            let (a, b, c) = (t[k] as usize, t[(k + 1) % 3], t[(k + 2) % 3]);
            adj[fill[a] as usize] = b;
            adj[fill[a] as usize + 1] = c;
            fill[a] += 2;
        }
    }
    let mut next = vec![0f32; nrm.len()];
    for _ in 0..iters {
        for v in 0..nv {
            let n = [nrm[3 * v], nrm[3 * v + 1], nrm[3 * v + 2]];
            let mut s = n;
            for &u in &adj[deg[v] as usize..fill[v] as usize] {
                let u = u as usize;
                let m = [nrm[3 * u], nrm[3 * u + 1], nrm[3 * u + 2]];
                if n[0] * m[0] + n[1] * m[1] + n[2] * m[2] >= cos_min {
                    s = [s[0] + m[0], s[1] + m[1], s[2] + m[2]];
                }
            }
            let l = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
            if l > 1e-20 {
                next[3 * v] = s[0] / l;
                next[3 * v + 1] = s[1] / l;
                next[3 * v + 2] = s[2] / l;
            } else {
                next[3 * v..3 * v + 3].copy_from_slice(&n);
            }
        }
        nrm.copy_from_slice(&next);
    }
}

/// Area-weighted smooth vertex normals.
pub fn smooth_normals(pos: &[f32], idx: &[u32]) -> Vec<f32> {
    let mut n = vec![0f32; pos.len()];
    for t in idx.chunks_exact(3) {
        let (a, b, c) = (t[0] as usize * 3, t[1] as usize * 3, t[2] as usize * 3);
        let e1 = [pos[b] - pos[a], pos[b + 1] - pos[a + 1], pos[b + 2] - pos[a + 2]];
        let e2 = [pos[c] - pos[a], pos[c + 1] - pos[a + 1], pos[c + 2] - pos[a + 2]];
        let f = [e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2], e1[0] * e2[1] - e1[1] * e2[0]];
        for &v in &[a, b, c] {
            n[v] += f[0];
            n[v + 1] += f[1];
            n[v + 2] += f[2];
        }
    }
    for v in n.chunks_exact_mut(3) {
        let l = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        if l > 1e-30 {
            v[0] /= l;
            v[1] /= l;
            v[2] /= l;
        } else {
            v[0] = 0.0;
            v[1] = 1.0;
            v[2] = 0.0;
        }
    }
    n
}

/// Faces meeting at more than this angle (80 degrees) form a crease that `refine_smooth` keeps: the box edges of a
/// slab, a notch, the join of a cell process with its body.
pub const REFINE_CREASE_COS: f64 = 0.173_648_177_666_930_3;
/// How far inside the template's box (a fraction of its size on that axis) `refine_smooth` stops a new point's lift.
pub const REFINE_BOX_INSET: f32 = 0.005;

/// One level of smooth refinement of a small closed template mesh (cell shapes of the tissue generators): vertices at
/// the same position are welded, every triangle is cut into four, and each new edge point is lifted off the flat edge
/// onto the curve that meets both end normals (the midpoint of the PN-triangle cubic edge: m - (w_a n_a + w_b n_b) / 8,
/// w_a = (b - a).n_a, w_b = (a - b).n_b, which puts it on the circle through a and b when both normals are radial).
/// A 16-sided ball becomes a 32-sided one that is still round, not a 32-sided polygon of the old flats. Old vertices stay
/// where they are. The lift is limited to a quarter of the edge and of the height of the thinnest face on it.
///
/// The normals used are each face's own view of its corners: the faces at a vertex within 80 degrees of it
/// (`REFINE_CREASE_COS`). A thin box (the heart's lamina slab, scaled flat) averaged its top and side walls at every rim
/// vertex, so its faces bowed out across the rim and the slab drew as a lens. Now a face stays flat up to a crease, and a
/// crease edge (its two faces see different normals at an end) follows the crease line instead: a cubic whose end
/// tangents run along the crease (the cross product of the two normals), straight along a straight box edge, round along
/// a round rim. New points stay inside the template's box: the generators place neighbours against it (a kidney cell's
/// brush border on its flat apical face), and a face bowed out past the box put the neighbour inside the cell, showing
/// as a grey square where the view cut the cell open. A lift stops half a per cent inside the box (`REFINE_BOX_INSET`),
/// not on it (flush with the neighbour's face the two flickered: a grey star in the cut cell), and never takes a point
/// below its flat edge midpoint: a flat face on the box stays flat, and the nearly flat top of a rounded-box cell, which
/// touches the box only at its pole, keeps its coarse shape there. (Pulling those points down to the inset left the pole
/// as a spike in a ring of dents, and every face of the kidney's tubule cells shaded as a pinched star.)
/// Returns positions (x y z) and triangles; normals are left to `smooth_normals`. Expects outward winding
/// (`orient_shells`).
pub fn refine_smooth(pos: &[f32], idx: &[u32]) -> (Vec<f32>, Vec<u32>) {
    use std::collections::HashMap;
    let nv = pos.len() / 3;
    let mut bb = [f32::MAX, f32::MAX, f32::MAX, f32::MIN, f32::MIN, f32::MIN];
    for v in pos.chunks_exact(3) {
        for k in 0..3 {
            bb[k] = bb[k].min(v[k]);
            bb[3 + k] = bb[3 + k].max(v[k]);
        }
    }
    // weld on a grid of a millionth of the mesh size: copies of a seam or pole vertex (-0.0 / +0.0, or sin(pi) ~ 1e-8)
    // become one vertex, so they share one normal and the refined surface stays closed
    let mut ext = 0.0f32;
    for c in pos.iter() {
        ext = ext.max(c.abs());
    }
    let q = (ext as f64 * 1e-6).max(1e-30);
    let mut weld: HashMap<[i64; 3], u32> = HashMap::with_capacity(nv);
    let mut wpos: Vec<f32> = Vec::with_capacity(pos.len());
    let mut remap = vec![0u32; nv];
    for v in 0..nv {
        let key = [(pos[3 * v] as f64 / q).round() as i64, (pos[3 * v + 1] as f64 / q).round() as i64, (pos[3 * v + 2] as f64 / q).round() as i64];
        let id = *weld.entry(key).or_insert_with(|| {
            wpos.extend_from_slice(&pos[3 * v..3 * v + 3]);
            (wpos.len() / 3 - 1) as u32
        });
        remap[v] = id;
    }
    let mut widx: Vec<u32> = Vec::with_capacity(idx.len());
    for t in idx.chunks_exact(3) {
        let (a, b, c) = (remap[t[0] as usize], remap[t[1] as usize], remap[t[2] as usize]);
        if a != b && b != c && a != c {
            widx.extend_from_slice(&[a, b, c]);
        }
    }
    let g = |v: &[f32], i: u32| [v[3 * i as usize] as f64, v[3 * i as usize + 1] as f64, v[3 * i as usize + 2] as f64];
    let nw = wpos.len() / 3;
    let nt = widx.len() / 3;
    // area-weighted face normals, and the faces at each vertex (CSR)
    let mut fnrm: Vec<[f64; 3]> = Vec::with_capacity(nt);
    for t in widx.chunks_exact(3) {
        let (a, b, c) = (g(&wpos, t[0]), g(&wpos, t[1]), g(&wpos, t[2]));
        let (e1, e2) = ([b[0] - a[0], b[1] - a[1], b[2] - a[2]], [c[0] - a[0], c[1] - a[1], c[2] - a[2]]);
        fnrm.push([e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2], e1[0] * e2[1] - e1[1] * e2[0]]);
    }
    // a template wound the other way round (the heart generator's: negative volume) lifts along its outside all the
    // same; its triangles keep their winding
    let signed_vol: f64 = widx.chunks_exact(3).zip(&fnrm).map(|(t, n)| {
        let a = g(&wpos, t[0]);
        a[0] * n[0] + a[1] * n[1] + a[2] * n[2]
    }).sum();
    if signed_vol < 0.0 {
        for n in fnrm.iter_mut() {
            *n = [-n[0], -n[1], -n[2]];
        }
    }
    let unit = |v: [f64; 3]| {
        let l = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        if l > 1e-300 { [v[0] / l, v[1] / l, v[2] / l] } else { [0.0; 3] }
    };
    let dot3 = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let fu: Vec<[f64; 3]> = fnrm.iter().map(|n| unit(*n)).collect();
    let mut first = vec![0usize; nw + 1];
    for &v in &widx {
        first[v as usize + 1] += 1;
    }
    for i in 0..nw {
        first[i + 1] += first[i];
    }
    let mut fill = first.clone();
    let mut at = vec![0u32; widx.len()];
    for (k, &v) in widx.iter().enumerate() {
        at[fill[v as usize]] = (k / 3) as u32;
        fill[v as usize] += 1;
    }
    // each corner's normal as its own face sees it: the faces at the vertex within the crease angle of that face
    let mut cn: Vec<[f64; 3]> = Vec::with_capacity(widx.len());
    for (k, &v) in widx.iter().enumerate() {
        let me = fu[k / 3];
        let degenerate = dot3(me, me) < 0.5;
        let mut s = [0.0f64; 3];
        for &f in &at[first[v as usize]..first[v as usize + 1]] {
            if degenerate || dot3(fu[f as usize], me) >= REFINE_CREASE_COS {
                let n = fnrm[f as usize];
                s = [s[0] + n[0], s[1] + n[1], s[2] + n[2]];
            }
        }
        cn.push(unit(s));
    }
    // every edge: the normals its faces see at its two ends (ordered low vertex, high vertex), and the height of its
    // thinnest face over it
    let mut edges: HashMap<(u32, u32), Vec<([f64; 3], [f64; 3])>> = HashMap::with_capacity(widx.len());
    let mut thin: HashMap<(u32, u32), f64> = HashMap::with_capacity(widx.len());
    for t in 0..nt {
        let area2 = dot3(fnrm[t], fnrm[t]).sqrt();
        for j in 0..3 {
            let (ka, kb) = (3 * t + j, 3 * t + (j + 1) % 3);
            let (a, b) = (widx[ka], widx[kb]);
            let e = if a < b { ((a, b), (cn[ka], cn[kb])) } else { ((b, a), (cn[kb], cn[ka])) };
            edges.entry(e.0).or_default().push(e.1);
            let (pa, pb) = (g(&wpos, a), g(&wpos, b));
            let l = ((pb[0] - pa[0]).powi(2) + (pb[1] - pa[1]).powi(2) + (pb[2] - pa[2]).powi(2)).sqrt();
            let h = if l > 0.0 { area2 / l } else { 0.0 };
            let m = thin.entry(e.0).or_insert(f64::MAX);
            *m = m.min(h);
        }
    }
    let same = |a: [f64; 3], b: [f64; 3]| dot3(a, b) > 0.9999;
    let mut out = wpos.clone();
    let mut mids: HashMap<(u32, u32), u32> = HashMap::with_capacity(edges.len());
    // new points in triangle order (the output does not depend on the hash order)
    let mut mid = |a: u32, b: u32, out: &mut Vec<f32>| -> u32 {
        let (a, b) = if a < b { (a, b) } else { (b, a) };
        if let Some(&m) = mids.get(&(a, b)) {
            return m;
        }
        let views = &edges[&(a, b)];
        let (pa, pb) = (g(&wpos, a), g(&wpos, b));
        let e = [pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]];
        let len = dot3(e, e).sqrt();
        let (na, nb) = views[0];
        let crease_a = views.iter().find(|w| !same(w.0, na)).map(|w| w.0);
        let crease_b = views.iter().find(|w| !same(w.1, nb)).map(|w| w.1);
        let mut off = if crease_a.is_none() && crease_b.is_none() {
            // each end's share of the PN lift; the edge bends only as far as both ends agree it does: a round edge (a
            // ball's, a ring's) asks the same of both and keeps its full lift, a straight wall edge whose one end leans
            // (a rod's slant-cut tip, the rim of a flat cell top) stays straight
            let wa = dot3(e, na);
            let wb = -dot3(e, nb);
            let (ca, cb) = ([-wa * na[0] / 8.0, -wa * na[1] / 8.0, -wa * na[2] / 8.0], [-wb * nb[0] / 8.0, -wb * nb[1] / 8.0, -wb * nb[2] / 8.0]);
            let (la, lb) = (dot3(ca, ca).sqrt(), dot3(cb, cb).sqrt());
            // (full lift while the smaller share is at least half the larger: a coarse ball's averaged normals differ
            // that much; fading as the square below that)
            let k = if la.max(lb) > 1e-300 { (2.0 * la.min(lb) / la.max(lb)).min(1.0).powi(2) } else { 1.0 };
            [k * (ca[0] + cb[0]), k * (ca[1] + cb[1]), k * (ca[2] + cb[2])]
        } else {
            // a crease edge: cubic with end tangents along the crease line (or, at a smooth end, along the edge
            // projected into that end's tangent plane), both pointing from a to b
            let tangent = |n: [f64; 3], other: Option<[f64; 3]>| -> [f64; 3] {
                let t = match other {
                    Some(m) => {
                        let c = unit([n[1] * m[2] - n[2] * m[1], n[2] * m[0] - n[0] * m[2], n[0] * m[1] - n[1] * m[0]]);
                        if dot3(c, c) > 0.5 { c } else { unit(e) }
                    }
                    None => {
                        let d = dot3(e, n);
                        unit([e[0] - d * n[0], e[1] - d * n[1], e[2] - d * n[2]])
                    }
                };
                let t = if dot3(t, t) > 0.5 { t } else { unit(e) };
                if dot3(t, e) < 0.0 { [-t[0], -t[1], -t[2]] } else { t }
            };
            let (ta, tb) = (tangent(na, crease_a), tangent(nb, crease_b));
            // the same agreement as a smooth edge: how far each end's tangent turns off the straight edge
            let eu = unit(e);
            let side = |t: [f64; 3]| {
                let d = dot3(t, eu);
                let q = [t[0] - d * eu[0], t[1] - d * eu[1], t[2] - d * eu[2]];
                dot3(q, q).sqrt()
            };
            let (la, lb) = (side(ta), side(tb));
            let k = if la.max(lb) > 1e-300 { (2.0 * la.min(lb) / la.max(lb)).min(1.0).powi(2) } else { 1.0 };
            [k * len / 8.0 * (ta[0] - tb[0]), k * len / 8.0 * (ta[1] - tb[1]), k * len / 8.0 * (ta[2] - tb[2])]
        };
        let lo = dot3(off, off).sqrt();
        // at most a quarter of the edge, and of the height of its thinnest face: the long wall edges of a thin process rod
        // whose tip is cut on the slant (one side of the tip within the crease angle, its corner normals tipped along the
        // rod) were lifted by a whole rod radius and stood out as fins
        let lim = 0.25 * len.min(thin[&(a, b)]);
        if lo > lim && lo > 0.0 {
            for o in off.iter_mut() {
                *o *= lim / lo;
            }
        }
        for c in 0..3 {
            let flat = (0.5 * (pa[c] + pb[c])) as f32;
            let x = (0.5 * (pa[c] + pb[c]) + off[c]) as f32;
            let inset = REFINE_BOX_INSET * (bb[3 + c] - bb[c]);
            let (lo, hi) = (bb[c] + inset, bb[3 + c] - inset);
            out.push(if x > hi { flat.max(hi) } else if x < lo { flat.min(lo) } else { x });
        }
        let m = (out.len() / 3 - 1) as u32;
        mids.insert((a, b), m);
        m
    };
    let mut ridx: Vec<u32> = Vec::with_capacity(widx.len() * 4);
    for t in widx.chunks_exact(3) {
        let (a, b, c) = (t[0], t[1], t[2]);
        let ab = mid(a, b, &mut out);
        let bc = mid(b, c, &mut out);
        let ca = mid(c, a, &mut out);
        ridx.extend_from_slice(&[a, ab, ca, ab, b, bc, ca, bc, c, ab, bc, ca]);
    }
    (out, ridx)
}

/// Turn every closed shell of a template that is wound against the template's main shell (the one of largest volume),
/// in place. The recipe cells' process rods were wound against their bodies (tools/make_recipes.py `rod`, fixed there;
/// the liver's copies predate the fix), so their normals pointed in and `refine_smooth` pulled them inward. A template
/// wound one way throughout is left as it is (the heart generator's are all wound the other way round and draw right
/// so). Shells that are not closed are left alone. Returns how many shells were turned.
pub fn orient_shells(pos: &[f32], idx: &mut [u32]) -> usize {
    use std::collections::HashMap;
    let nv = pos.len() / 3;
    let nt = idx.len() / 3;
    if nt == 0 {
        return 0;
    }
    let mut ext = 0.0f32;
    for c in pos.iter() {
        ext = ext.max(c.abs());
    }
    let q = (ext as f64 * 1e-6).max(1e-30);
    let mut weld: HashMap<[i64; 3], u32> = HashMap::with_capacity(nv);
    let w: Vec<u32> = (0..nv)
        .map(|v| {
            let key = [(pos[3 * v] as f64 / q).round() as i64, (pos[3 * v + 1] as f64 / q).round() as i64, (pos[3 * v + 2] as f64 / q).round() as i64];
            let l = weld.len() as u32;
            *weld.entry(key).or_insert(l)
        })
        .collect();
    // shells: triangles joined through shared (welded) vertices
    let mut par: Vec<u32> = (0..weld.len() as u32).collect();
    fn find(par: &mut [u32], mut x: u32) -> u32 {
        while par[x as usize] != x {
            par[x as usize] = par[par[x as usize] as usize];
            x = par[x as usize];
        }
        x
    }
    for t in idx.chunks_exact(3) {
        let (a, b, c) = (find(&mut par, w[t[0] as usize]), find(&mut par, w[t[1] as usize]), find(&mut par, w[t[2] as usize]));
        par[a as usize] = b;
        let b = find(&mut par, b);
        par[b as usize] = c;
    }
    let shell: Vec<u32> = (0..nt).map(|t| find(&mut par, w[idx[3 * t] as usize])).collect();
    // per shell: signed volume (about its first vertex) and whether every edge is used once each way
    let mut vol: HashMap<u32, (f64, [f64; 3])> = HashMap::new();
    let mut edges: HashMap<(u32, u32), i32> = HashMap::with_capacity(idx.len());
    let g = |i: u32| [pos[3 * i as usize] as f64, pos[3 * i as usize + 1] as f64, pos[3 * i as usize + 2] as f64];
    for t in 0..nt {
        let (a, b, c) = (idx[3 * t], idx[3 * t + 1], idx[3 * t + 2]);
        let (wa, wb, wc) = (w[a as usize], w[b as usize], w[c as usize]);
        if wa == wb || wb == wc || wa == wc {
            continue;
        }
        let e = vol.entry(shell[t]).or_insert((0.0, g(a)));
        let o = e.1;
        let (pa, pb, pc) = (g(a), g(b), g(c));
        let (x, y, z) = ([pa[0] - o[0], pa[1] - o[1], pa[2] - o[2]], [pb[0] - o[0], pb[1] - o[1], pb[2] - o[2]], [pc[0] - o[0], pc[1] - o[1], pc[2] - o[2]]);
        e.0 += x[0] * (y[1] * z[2] - y[2] * z[1]) + x[1] * (y[2] * z[0] - y[0] * z[2]) + x[2] * (y[0] * z[1] - y[1] * z[0]);
        for (u, v) in [(wa, wb), (wb, wc), (wc, wa)] {
            *edges.entry((u, v)).or_insert(0) += 1;
        }
    }
    let mut open: std::collections::HashSet<u32> = std::collections::HashSet::new();
    for (&(u, v), &k) in &edges {
        if k != 1 || edges.get(&(v, u)) != Some(&1) {
            open.insert(find(&mut par, u));
        }
    }
    let main = vol.iter().filter(|(s, _)| !open.contains(*s)).map(|(_, (v, _))| *v).fold(0.0f64, |a, v| if v.abs() > a.abs() { v } else { a });
    let flip: std::collections::HashSet<u32> = vol.iter().filter(|(s, (v, _))| *v * main < 0.0 && !open.contains(*s)).map(|(s, _)| *s).collect();
    for t in 0..nt {
        if flip.contains(&shell[t]) {
            idx.swap(3 * t + 1, 3 * t + 2);
        }
    }
    flip.len()
}

const LEAF_TRIS: usize = 6;

/// Top-down median-split BVH. Reorders `idx` so every leaf is a contiguous triangle range. Node layout: 8 u32 words
/// `[minx,miny,minz,maxx,maxy,maxz (f32 bits), a, b]`; leaf when `b > 0` (a = first triangle, b = count), else
/// internal with children `a` and `a + 1`.
pub fn build_bvh(pos: &[f32], idx: &mut Vec<u32>) -> Vec<u32> {
    let nt = idx.len() / 3;
    if nt == 0 {
        return vec![0; 8];
    }
    // one record per triangle, kept contiguous so the median partition moves plain memory (no indirect lookups)
    #[derive(Clone, Copy)]
    struct Item {
        b: [f32; 6],
        t: u32,
    }
    let mut items: Vec<Item> = Vec::with_capacity(nt);
    for t in 0..nt {
        let mut b = [f32::MAX, f32::MAX, f32::MAX, f32::MIN, f32::MIN, f32::MIN];
        for j in 0..3 {
            let v = idx[3 * t + j] as usize * 3;
            for k in 0..3 {
                b[k] = b[k].min(pos[v + k]);
                b[3 + k] = b[3 + k].max(pos[v + k]);
            }
        }
        items.push(Item { b, t: t as u32 });
    }
    let mut nodes: Vec<[u32; 8]> = Vec::with_capacity(nt / 2 + 2);
    nodes.push([0; 8]);
    let mut stack: Vec<(usize, usize, usize)> = vec![(0, 0, nt)];
    while let Some((ni, s, e)) = stack.pop() {
        let mut b = [f32::MAX, f32::MAX, f32::MAX, f32::MIN, f32::MIN, f32::MIN];
        let mut cb = [f32::MAX, f32::MAX, f32::MAX, f32::MIN, f32::MIN, f32::MIN];
        for it in &items[s..e] {
            for k in 0..3 {
                b[k] = b[k].min(it.b[k]);
                b[3 + k] = b[3 + k].max(it.b[3 + k]);
                let c = it.b[k] + it.b[3 + k]; // twice the centroid: only the order matters
                cb[k] = cb[k].min(c);
                cb[3 + k] = cb[3 + k].max(c);
            }
        }
        let mut node = [0u32; 8];
        for k in 0..6 {
            node[k] = b[k].to_bits();
        }
        let n = e - s;
        let ext = [cb[3] - cb[0], cb[4] - cb[1], cb[5] - cb[2]];
        if n <= LEAF_TRIS || (ext[0] <= 0.0 && ext[1] <= 0.0 && ext[2] <= 0.0) {
            node[6] = s as u32;
            node[7] = n as u32;
            nodes[ni] = node;
            continue;
        }
        let ax = if ext[0] >= ext[1] && ext[0] >= ext[2] {
            0
        } else if ext[1] >= ext[2] {
            1
        } else {
            2
        };
        let mid = s + n / 2;
        items[s..e].select_nth_unstable_by(n / 2, |a, b2| (a.b[ax] + a.b[3 + ax]).partial_cmp(&(b2.b[ax] + b2.b[3 + ax])).unwrap_or(std::cmp::Ordering::Equal));
        let l = nodes.len();
        nodes.push([0; 8]);
        nodes.push([0; 8]);
        node[6] = l as u32;
        node[7] = 0;
        nodes[ni] = node;
        stack.push((l, s, mid));
        stack.push((l + 1, mid, e));
    }
    let mut out = Vec::with_capacity(idx.len());
    for it in &items {
        let t = it.t as usize;
        out.extend_from_slice(&idx[3 * t..3 * t + 3]);
    }
    *idx = out;
    nodes.into_iter().flatten().collect()
}

/// Recompute the boxes of a `build_bvh` tree after the vertices moved (same triangles, same `idx` order): the tree
/// shape stays, only its bounds follow the mesh (a posed copy of a blended mesh, body seated on the bike). Children
/// always sit at higher indices than their parent, so one backward pass sees every child before its parent.
pub fn refit_bvh(pos: &[f32], idx: &[u32], bvh: &mut [u32]) {
    let nn = bvh.len() / 8;
    if nn == 0 || idx.is_empty() {
        return;
    }
    for ni in (0..nn).rev() {
        let (a, b) = (bvh[ni * 8 + 6] as usize, bvh[ni * 8 + 7] as usize);
        let mut bb = [f32::MAX, f32::MAX, f32::MAX, f32::MIN, f32::MIN, f32::MIN];
        if b > 0 {
            for t in a..a + b {
                for j in 0..3 {
                    let v = idx[3 * t + j] as usize * 3;
                    for k in 0..3 {
                        bb[k] = bb[k].min(pos[v + k]);
                        bb[3 + k] = bb[3 + k].max(pos[v + k]);
                    }
                }
            }
        } else {
            for c in [a, a + 1] {
                for k in 0..3 {
                    bb[k] = bb[k].min(f32::from_bits(bvh[c * 8 + k]));
                    bb[3 + k] = bb[3 + k].max(f32::from_bits(bvh[c * 8 + 3 + k]));
                }
            }
        }
        for k in 0..6 {
            bvh[ni * 8 + k] = bb[k].to_bits();
        }
    }
}

/// CPU copy of one resident mesh LOD, for picking and containment tests.
pub struct MeshCpu {
    pub origin: V3,
    pub bmin: V3,
    pub bmax: V3,
    pub pos: Vec<f32>,
    pub idx: Vec<u32>,
    pub bvh: Vec<u32>,
}

#[inline]
fn fb(w: u32) -> f32 {
    f32::from_bits(w)
}

impl MeshCpu {
    pub fn tris(&self) -> usize {
        self.idx.len() / 3
    }

    /// Entry/exit parameters of the ray with this mesh's (f64) bounding box.
    pub fn box_span(&self, o: V3, d: V3) -> Option<(f64, f64)> {
        let (mut t0, mut t1) = (0.0f64, f64::INFINITY);
        for (oo, dd, lo, hi) in [(o.x, d.x, self.bmin.x, self.bmax.x), (o.y, d.y, self.bmin.y, self.bmax.y), (o.z, d.z, self.bmin.z, self.bmax.z)] {
            if dd.abs() < 1e-300 {
                if oo < lo || oo > hi {
                    return None;
                }
            } else {
                let (a, b) = ((lo - oo) / dd, (hi - oo) / dd);
                let (a, b) = if a < b { (a, b) } else { (b, a) };
                t0 = t0.max(a);
                t1 = t1.min(b);
                if t0 > t1 {
                    return None;
                }
            }
        }
        Some((t0, t1))
    }

    /// Nearest hit distance along the world ray (o + t d, d unit), double sided.
    pub fn ray(&self, o: V3, d: V3, tmax: f64) -> Option<f64> {
        let (t0, t1) = self.box_span(o, d)?;
        if t0 > tmax {
            return None;
        }
        // restart the ray at the box entry so local coordinates are small
        let p = o + d * t0;
        let ol = [(p.x - self.origin.x) as f32, (p.y - self.origin.y) as f32, (p.z - self.origin.z) as f32];
        let dl = [d.x as f32, d.y as f32, d.z as f32];
        let lim = (tmax.min(t1) - t0 + 1e-6) as f32;
        self.ray_local(ol, dl, lim, false).map(|(t, _)| t0 + t as f64)
    }

    /// Number of surface crossings along the ray in front of the origin (parity test for closed meshes).
    pub fn crossings(&self, o: V3, d: V3) -> u32 {
        let (_, t1) = match self.box_span(o, d) {
            Some(s) => s,
            None => return 0,
        };
        let ol = [(o.x - self.origin.x) as f32, (o.y - self.origin.y) as f32, (o.z - self.origin.z) as f32];
        let dl = [d.x as f32, d.y as f32, d.z as f32];
        self.ray_local(ol, dl, (t1 + 1e-6) as f32, true).map(|(_, n)| n).unwrap_or(0)
    }

    /// Is the point inside this (closed) mesh? Parity along an off-axis direction.
    pub fn contains(&self, p: V3) -> bool {
        if p.x < self.bmin.x || p.y < self.bmin.y || p.z < self.bmin.z || p.x > self.bmax.x || p.y > self.bmax.y || p.z > self.bmax.z {
            return false;
        }
        let d = v3(0.5773, 0.5701, 0.5880).norm();
        self.crossings(p, d) % 2 == 1
    }

    /// Returns (nearest t, hits counted). With `count_all`, traverses everything and counts every hit with t > 0.
    fn ray_local(&self, o: [f32; 3], d: [f32; 3], tmax: f32, count_all: bool) -> Option<(f32, u32)> {
        if self.bvh.len() < 8 || self.idx.is_empty() {
            return None;
        }
        let inv = [
            if d[0] != 0.0 { 1.0 / d[0] } else { f32::INFINITY },
            if d[1] != 0.0 { 1.0 / d[1] } else { f32::INFINITY },
            if d[2] != 0.0 { 1.0 / d[2] } else { f32::INFINITY },
        ];
        let mut best = tmax;
        let mut found = false;
        let mut count = 0u32;
        let mut stack = [0u32; 96];
        let mut sp = 1usize;
        stack[0] = 0;
        while sp > 0 {
            sp -= 1;
            let ni = stack[sp] as usize * 8;
            let n = &self.bvh[ni..ni + 8];
            // slab test
            let (mut t0, mut t1) = (0f32, best);
            let mut miss = false;
            for k in 0..3 {
                let (lo, hi) = (fb(n[k]), fb(n[3 + k]));
                if d[k] == 0.0 {
                    if o[k] < lo || o[k] > hi {
                        miss = true;
                        break;
                    }
                } else {
                    let (a, b) = ((lo - o[k]) * inv[k], (hi - o[k]) * inv[k]);
                    let (a, b) = if a < b { (a, b) } else { (b, a) };
                    t0 = t0.max(a);
                    t1 = t1.min(b);
                    if t0 > t1 {
                        miss = true;
                        break;
                    }
                }
            }
            if miss {
                continue;
            }
            if n[7] > 0 {
                let (s, c) = (n[6] as usize, n[7] as usize);
                for t in s..s + c {
                    let (i0, i1, i2) = (self.idx[3 * t] as usize * 3, self.idx[3 * t + 1] as usize * 3, self.idx[3 * t + 2] as usize * 3);
                    if let Some(th) = tri_hit(o, d, &self.pos[i0..i0 + 3], &self.pos[i1..i1 + 3], &self.pos[i2..i2 + 3]) {
                        if th <= tmax {
                            count += 1;
                            if !count_all && (th < best || !found) && th <= best {
                                best = th;
                                found = true;
                            } else if count_all && (!found || th < best) {
                                found = true;
                            }
                        }
                    }
                }
            } else if sp + 2 <= stack.len() {
                stack[sp] = n[6];
                stack[sp + 1] = n[6] + 1;
                sp += 2;
            }
        }
        if found || count > 0 {
            Some((best, count))
        } else {
            None
        }
    }
}

/// Möller-Trumbore, double sided; returns t > 0.
#[inline]
fn tri_hit(o: [f32; 3], d: [f32; 3], a: &[f32], b: &[f32], c: &[f32]) -> Option<f32> {
    let e1 = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let e2 = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
    let p = [d[1] * e2[2] - d[2] * e2[1], d[2] * e2[0] - d[0] * e2[2], d[0] * e2[1] - d[1] * e2[0]];
    let det = e1[0] * p[0] + e1[1] * p[1] + e1[2] * p[2];
    if det.abs() < 1e-30 {
        return None;
    }
    let inv = 1.0 / det;
    let s = [o[0] - a[0], o[1] - a[1], o[2] - a[2]];
    let u = (s[0] * p[0] + s[1] * p[1] + s[2] * p[2]) * inv;
    if !(0.0..=1.0).contains(&u) {
        return None;
    }
    let q = [s[1] * e1[2] - s[2] * e1[1], s[2] * e1[0] - s[0] * e1[2], s[0] * e1[1] - s[1] * e1[0]];
    let v = (d[0] * q[0] + d[1] * q[1] + d[2] * q[2]) * inv;
    if v < 0.0 || u + v > 1.0 {
        return None;
    }
    let t = (e2[0] * q[0] + e2[1] * q[1] + e2[2] * q[2]) * inv;
    if t > 1e-9 {
        Some(t)
    } else {
        None
    }
}

impl Processed {
    pub fn into_cpu(self) -> (MeshCpu, Vec<f32>) {
        let o = self.origin;
        (
            MeshCpu {
                origin: v3(o[0], o[1], o[2]),
                bmin: v3(self.bmin[0], self.bmin[1], self.bmin[2]),
                bmax: v3(self.bmax[0], self.bmax[1], self.bmax[2]),
                pos: self.pos,
                idx: self.idx,
                bvh: self.bvh,
            },
            self.nrm,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::meshes;

    fn sphere_mesh(r: f32, c: [f32; 3]) -> (Vec<f32>, Vec<u32>) {
        let m = meshes::sphere(24, 48);
        let mut pos = vec![];
        for v in m.verts.iter() {
            pos.extend_from_slice(&[c[0] + v[0] * r, c[1] + v[1] * r, c[2] + v[2] * r]);
        }
        (pos, m.idx.iter().map(|&i| i as u32).collect())
    }

    fn cpu(r: f32, c: [f32; 3]) -> MeshCpu {
        let (p, i) = sphere_mesh(r, c);
        process(&p, &i).into_cpu().0
    }

    #[test]
    fn refit_bvh_follows_moved_vertices() {
        // a unit sphere whose upper half is sheared 0.6 forward (a bent limb): rays through the moved part must hit it,
        // and the refitted tree must answer exactly as a tree built from scratch on the moved mesh
        let mut m = cpu(1.0, [0.0, 0.0, 0.0]);
        let still = m.bvh.clone();
        for v in m.pos.chunks_exact_mut(3) {
            if v[1] > 0.0 {
                v[2] += 0.6 * v[1];
            }
        }
        refit_bvh(&m.pos, &m.idx, &mut m.bvh);
        assert_ne!(m.bvh, still, "refit left the boxes where they were");
        let mut idx2 = m.idx.clone();
        let fresh = MeshCpu { bvh: build_bvh(&m.pos, &mut idx2), idx: idx2, pos: m.pos.clone(), origin: m.origin, bmin: v3(-2.0, -2.0, -2.0), bmax: v3(2.0, 2.0, 2.0) };
        m.bmin = v3(-2.0, -2.0, -2.0);
        m.bmax = v3(2.0, 2.0, 2.0);
        let mut hits = 0;
        for k in 0..400 {
            let a = k as f64 * 0.7;
            let o = v3(3.0 * a.cos(), -1.0 + 2.6 * ((k * 37) % 100) as f64 / 100.0, 3.0 * a.sin());
            let d = (v3(0.0, o.y * 0.5, 0.3) - o).norm();
            let (t1, t2) = (m.ray(o, d, f64::INFINITY), fresh.ray(o, d, f64::INFINITY));
            assert_eq!(t1.is_some(), t2.is_some(), "ray {k}");
            if let (Some(a), Some(b)) = (t1, t2) {
                assert!((a - b).abs() < 1e-6, "ray {k}: {a} vs {b}");
                hits += 1;
            }
        }
        assert!(hits > 200, "{hits}");
    }

    fn glb(pos: &[f32], idx: &[u32], u16_idx: bool) -> Vec<u8> {
        let mut bin = vec![];
        let ioff = 0;
        if u16_idx {
            for &i in idx {
                bin.extend_from_slice(&(i as u16).to_le_bytes());
            }
        } else {
            for &i in idx {
                bin.extend_from_slice(&i.to_le_bytes());
            }
        }
        while bin.len() % 4 != 0 {
            bin.push(0);
        }
        let poff = bin.len();
        for &p in pos {
            bin.extend_from_slice(&p.to_le_bytes());
        }
        let ct = if u16_idx { 5123 } else { 5125 };
        let js = format!(
            r#"{{"asset":{{"version":"2.0"}},"scene":0,"scenes":[{{"nodes":[0]}}],"nodes":[{{"mesh":0}}],"meshes":[{{"primitives":[{{"attributes":{{"POSITION":1}},"indices":0,"mode":4}}]}}],"accessors":[{{"bufferView":0,"componentType":{ct},"count":{},"type":"SCALAR"}},{{"bufferView":1,"componentType":5126,"count":{},"type":"VEC3"}}],"bufferViews":[{{"buffer":0,"byteOffset":{ioff},"byteLength":{}}},{{"buffer":0,"byteOffset":{poff},"byteLength":{}}}],"buffers":[{{"byteLength":{}}}]}}"#,
            idx.len(),
            pos.len() / 3,
            poff,
            pos.len() * 4,
            bin.len()
        );
        let mut jb = js.into_bytes();
        while jb.len() % 4 != 0 {
            jb.push(b' ');
        }
        let total = 12 + 8 + jb.len() + 8 + bin.len();
        let mut o = vec![];
        o.extend_from_slice(b"glTF");
        o.extend_from_slice(&2u32.to_le_bytes());
        o.extend_from_slice(&(total as u32).to_le_bytes());
        o.extend_from_slice(&(jb.len() as u32).to_le_bytes());
        o.extend_from_slice(&0x4E4F534Au32.to_le_bytes());
        o.extend_from_slice(&jb);
        o.extend_from_slice(&(bin.len() as u32).to_le_bytes());
        o.extend_from_slice(&0x004E4942u32.to_le_bytes());
        o.extend_from_slice(&bin);
        o
    }

    #[test]
    fn glb_roundtrip_u16_and_u32() {
        let (p, i) = sphere_mesh(0.1, [0.2, 1.3, -0.05]);
        for u16_idx in [true, false] {
            let b = glb(&p, &i, u16_idx);
            let m = decode_glb(&b).unwrap();
            assert_eq!(m.pos, p);
            assert_eq!(m.idx, i);
        }
        assert!(decode_glb(b"nope").is_err());
        let mut bad = glb(&p, &i, true);
        bad.truncate(bad.len() - 100);
        assert!(decode_glb(&bad).is_err());
    }

    #[test]
    fn relax_normals_calms_scan_noise_and_keeps_edges() {
        // a ball with 2 % radial noise (scan voxel noise): relaxed normals sit much nearer the true radial normals
        let m = meshes::sphere(24, 48);
        let mut pos = vec![];
        let mut seed = 12345u64;
        for v in m.verts.iter() {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let r = 1.0 + 0.02 * (((seed >> 33) as f32 / (1u64 << 31) as f32) * 2.0 - 1.0);
            pos.extend_from_slice(&[v[0] * r, v[1] * r, v[2] * r]);
        }
        let idx: Vec<u32> = m.idx.iter().map(|&i| i as u32).collect();
        let raw = smooth_normals(&pos, &idx);
        let mut rel = raw.clone();
        relax_normals(&mut rel, &idx, RELAX_ITERS, RELAX_COS);
        let err = |n: &[f32]| -> f32 {
            let mut e = 0.0f32;
            for v in 0..n.len() / 3 {
                let d = m.verts[v];
                e += 1.0 - (n[3 * v] * d[0] + n[3 * v + 1] * d[1] + n[3 * v + 2] * d[2]);
            }
            e / (n.len() / 3) as f32
        };
        assert!(err(&rel) < 0.35 * err(&raw), "relaxed {} vs raw {}", err(&rel), err(&raw));
        for v in rel.chunks_exact(3) {
            assert!(((v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt() - 1.0).abs() < 1e-4);
        }
        // a cube with one vertex per corner and face-split corners: faces meet at 90 degrees, so a face's own vertices
        // keep the face normal exactly
        let mut cp = vec![];
        let mut ci = vec![];
        let faces: [([f32; 3], [f32; 3], [f32; 3]); 6] = [
            ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
            ([-1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]),
            ([0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            ([0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
            ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            ([0.0, 0.0, -1.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        ];
        for (n, a, b) in faces.iter() {
            let base = (cp.len() / 3) as u32;
            for (s, t) in [(-1.0f32, -1.0f32), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)] {
                cp.extend_from_slice(&[n[0] + s * a[0] + t * b[0], n[1] + s * a[1] + t * b[1], n[2] + s * a[2] + t * b[2]]);
            }
            ci.extend_from_slice(&[base, base + 1, base + 2, base, base + 2, base + 3]);
        }
        let mut cn = smooth_normals(&cp, &ci);
        let before = cn.clone();
        relax_normals(&mut cn, &ci, RELAX_ITERS, RELAX_COS);
        for (a, b) in cn.iter().zip(before.iter()) {
            assert!((a - b).abs() < 1e-6);
        }
    }

    #[test]
    fn refine_smooth_rounds_a_coarse_ball() {
        // a 6 x 12 ball (like a coarse cell template): each refinement keeps it a ball and brings every vertex nearer
        // the sphere, while plain midpoint cutting would leave the new vertices on the old flats
        let m = meshes::sphere(6, 12);
        let mut pos: Vec<f32> = m.verts.iter().flat_map(|v| [v[0], v[1], v[2]]).collect();
        let mut idx: Vec<u32> = m.idx.iter().map(|&i| i as u32).collect();
        let dev = |p: &[f32]| p.chunks_exact(3).map(|v| ((v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt() - 1.0).abs()).fold(0.0f32, f32::max);
        let vol = |p: &[f32], i: &[u32]| -> f64 {
            let g = |k: u32| [p[3 * k as usize] as f64, p[3 * k as usize + 1] as f64, p[3 * k as usize + 2] as f64];
            i.chunks_exact(3).map(|t| {
                let (a, b, c) = (g(t[0]), g(t[1]), g(t[2]));
                a[0] * (b[1] * c[2] - b[2] * c[1]) + a[1] * (b[2] * c[0] - b[0] * c[2]) + a[2] * (b[0] * c[1] - b[1] * c[0])
            }).sum::<f64>() / 6.0
        };
        let v_true = 4.0 / 3.0 * std::f64::consts::PI;
        let mut err_v = (vol(&pos, &idx).abs() - v_true).abs();
        let mut n_tri = idx.len() / 3;
        for _ in 0..2 {
            let (p2, i2) = refine_smooth(&pos, &idx);
            assert!(i2.len() / 3 <= 4 * n_tri && i2.len() / 3 >= 3 * n_tri, "four triangles per triangle (degenerates dropped)");
            // every vertex sits near the sphere: within 1 % (a flat midpoint of a 30-degree edge is 3.4 % inside)
            let worst = dev(&p2);
            assert!(worst < 0.01, "vertex off the sphere by {worst}");
            let ev = (vol(&p2, &i2).abs() - v_true).abs();
            assert!(ev < 0.5 * err_v, "volume error {ev} not halved from {err_v}");
            err_v = ev;
            n_tri = i2.len() / 3;
            pos = p2;
            idx = i2;
        }
        assert!(dev(&pos) < 0.01);
        // wound the other way round (as the heart generator's templates are), it rounds out just the same
        let inv: Vec<u32> = m.idx.iter().map(|&i| i as u32).collect::<Vec<_>>().chunks_exact(3).flat_map(|t| [t[0], t[2], t[1]]).collect();
        let p0: Vec<f32> = m.verts.iter().flat_map(|v| [v[0], v[1], v[2]]).collect();
        let (pi, _) = refine_smooth(&p0, &inv);
        assert!(dev(&pi) < 0.01, "inward-wound ball pulled in: {}", dev(&pi));
        // closed and consistently wound: every edge used twice, once each way
        let mut edges = std::collections::HashMap::new();
        for t in idx.chunks_exact(3) {
            for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
                *edges.entry((a, b)).or_insert(0) += 1;
            }
        }
        for (&(a, b), &n) in &edges {
            assert_eq!(n, 1, "edge {a}-{b} used {n} times the same way");
            assert!(edges.contains_key(&(b, a)), "open edge {a}-{b}");
        }
    }

    #[test]
    fn refine_smooth_keeps_a_box_a_box_and_rounds_a_rim() {
        // a box of 4 x 4 quads a face, vertices shared along its edges (the heart's lamina slab): faces must stay flat
        // up to the edges (they bowed out into a lens), the edges straight
        let mut pos: Vec<f32> = vec![];
        let mut idx: Vec<u32> = vec![];
        for ax in 0..3 {
            for sg in [-1.0f32, 1.0] {
                let (u, v) = ((ax + 1) % 3, (ax + 2) % 3);
                let base = (pos.len() / 3) as u32;
                for i in 0..5 {
                    for j in 0..5 {
                        let mut p = [0.0f32; 3];
                        p[ax] = 0.5 * sg;
                        p[u] = -0.5 + 0.25 * i as f32;
                        p[v] = -0.5 + 0.25 * j as f32;
                        pos.extend_from_slice(&p);
                    }
                }
                for i in 0..4u32 {
                    for j in 0..4u32 {
                        let (a, b, c, d) = (base + i * 5 + j, base + (i + 1) * 5 + j, base + i * 5 + j + 1, base + (i + 1) * 5 + j + 1);
                        if sg > 0.0 { idx.extend_from_slice(&[a, b, d, a, d, c]) } else { idx.extend_from_slice(&[a, d, b, a, c, d]) }
                    }
                }
            }
        }
        let (mut p, mut i) = (pos, idx);
        for _ in 0..2 {
            let r = refine_smooth(&p, &i);
            p = r.0;
            i = r.1;
        }
        for v in p.chunks_exact(3) {
            let m = v.iter().fold(0.0f32, |a, c| a.max(c.abs()));
            assert!((m - 0.5).abs() < 1e-6, "vertex {v:?} off the box");
        }
        // a 12-sided cylinder with flat ends: the ends stay flat, the rim and the wall go round
        let n = 12;
        let mut pos: Vec<f32> = vec![0.0, 0.0, 0.5, 0.0, 0.0, -0.5];
        for k in 0..n {
            let a = std::f32::consts::TAU * k as f32 / n as f32;
            pos.extend_from_slice(&[a.cos(), a.sin(), 0.5, a.cos(), a.sin(), -0.5]);
        }
        let mut idx: Vec<u32> = vec![];
        for k in 0..n as u32 {
            let (t0, b0, t1, b1) = (2 + 2 * k, 3 + 2 * k, 2 + 2 * ((k + 1) % n as u32), 3 + 2 * ((k + 1) % n as u32));
            idx.extend_from_slice(&[0, t0, t1, 1, b1, b0, t0, b0, b1, t0, b1, t1]);
        }
        let (p, _) = refine_smooth(&pos, &idx);
        for v in p.chunks_exact(3) {
            let r = (v[0] * v[0] + v[1] * v[1]).sqrt();
            assert!(r < 1.0 + 1e-3, "bulges out to {r}");
            if (v[2].abs() - 0.5).abs() > 1e-6 {
                // (within 2 %: the wall's triangle fans tilt its normals a few degrees; a flat midpoint is 3.4 % in)
                assert!(v[2].abs() < 0.5 && (r - 1.0).abs() < 0.02, "wall vertex {v:?} off the cylinder ({r})");
            } else if r > 0.9 {
                // on the rim: on the circle (a flat midpoint would be at cos 15 deg = 0.966)
                assert!((r - 1.0).abs() < 0.01, "rim vertex at radius {r}");
            }
        }
    }

    #[test]
    fn refine_smooth_never_lands_on_the_box_face() {
        // a ball with flat caps (a cell with a flat face a neighbour sits on): the rim's new points would bow out past the
        // box; they stop just inside it, never on the face the neighbour shares (no flicker between the two), and the
        // flat cap itself stays flat (no point of it pulled in: a dent)
        let m = meshes::sphere(6, 12);
        let pos: Vec<f32> = m.verts.iter().flat_map(|v| [v[0], v[1], v[2].clamp(-0.8, 0.8)]).collect();
        let idx: Vec<u32> = m.idx.iter().map(|&i| i as u32).collect();
        // (the ball's poles are on y: the clamped cap is the square |x| + |y| <= 0.5 round its z axis, its quads split
        // through a corner off the cap, so part of the square slopes down)
        let in_cap = |v: &[f32]| v[0].abs() + v[1].abs() < 0.45;
        assert_eq!(pos.chunks_exact(3).filter(|v| v[2].abs() > 0.8 - 1e-6).count(), 10, "two caps of five vertices");
        let hi = 0.8 - REFINE_BOX_INSET * 1.6;
        // the coarse surface over (x, y) on the cap side (z > 0)
        let g = |k: u32| [pos[3 * k as usize], pos[3 * k as usize + 1], pos[3 * k as usize + 2]];
        let caps: Vec<[[f32; 3]; 3]> = idx.chunks_exact(3).map(|t| [g(t[0]), g(t[1]), g(t[2])]).filter(|t| t.iter().all(|v| v[2] > 0.5)).collect();
        let coarse_z = |x: f32, y: f32| -> Option<f32> {
            caps.iter().find_map(|t| {
                let d = (t[1][1] - t[2][1]) * (t[0][0] - t[2][0]) + (t[2][0] - t[1][0]) * (t[0][1] - t[2][1]);
                if d.abs() < 1e-12 {
                    return None;
                }
                let a = ((t[1][1] - t[2][1]) * (x - t[2][0]) + (t[2][0] - t[1][0]) * (y - t[2][1])) / d;
                let b = ((t[2][1] - t[0][1]) * (x - t[2][0]) + (t[0][0] - t[2][0]) * (y - t[2][1])) / d;
                let c = 1.0 - a - b;
                (a >= -1e-6 && b >= -1e-6 && c >= -1e-6).then(|| a * t[0][2] + b * t[1][2] + c * t[2][2])
            })
        };
        let mut p = pos.clone();
        let mut ix = idx.clone();
        for _ in 0..2 {
            let (p2, i2) = refine_smooth(&p, &ix);
            assert!(p2.chunks_exact(3).all(|v| v[2].abs() <= 0.8 + 1e-6), "a point past the box");
            for v in p2.chunks_exact(3) {
                let z = v[2].abs();
                // on the face only within the cap (its edges round out a little): no bowed point flush with the face
                // beyond it, where the neighbour would flicker against it
                if z > hi + 1e-6 {
                    assert!(v[0].abs() + v[1].abs() < 0.56 || z < 0.8 - 1e-6, "a new point on the face at {v:?}");
                }
                if in_cap(v) && v[2] > 0.0 {
                    let zc = coarse_z(v[0], v[1]).expect("over the cap");
                    assert!(z >= zc - 1e-4, "a dent in the cap at {v:?}: the coarse surface is at {zc}");
                }
            }
            (p, ix) = (p2, i2);
        }
    }

    #[test]
    fn refine_smooth_keeps_a_rounded_box_top_without_a_pinch() {
        // the kidney's tubule cell as its make_templates.py builds it: a 12 x 20 latitude-longitude ball pushed out onto a
        // superquadric of exponent 5. Its top is flat to 1e-4 and touches the box only at the pole, so the smallest lift
        // there passed the box, and was pulled down half a per cent: a ring of dents round the pole, every face of the
        // cell shading as a pinched star. The refined top now stays as flat as the coarse one.
        let (nl, nn, p) = (12usize, 20usize, 5.0f64);
        let mut d: Vec<[f64; 3]> = vec![[0.0, 0.0, -1.0]];
        for i in 1..nl {
            let th = std::f64::consts::PI * i as f64 / nl as f64;
            for j in 0..nn {
                let ph = std::f64::consts::TAU * j as f64 / nn as f64;
                d.push([th.sin() * ph.cos(), th.sin() * ph.sin(), -th.cos()]);
            }
        }
        d.push([0.0, 0.0, 1.0]);
        let ring = |i: usize, j: usize| (1 + (i - 1) * nn + j % nn) as u32;
        let top = (d.len() - 1) as u32;
        let mut idx: Vec<u32> = vec![];
        for j in 0..nn {
            idx.extend_from_slice(&[0, ring(1, j + 1), ring(1, j)]);
        }
        for i in 1..nl - 1 {
            for j in 0..nn {
                let (a, b, c, e) = (ring(i, j), ring(i, j + 1), ring(i + 1, j), ring(i + 1, j + 1));
                idx.extend_from_slice(&[a, b, e, a, e, c]);
            }
        }
        for j in 0..nn {
            idx.extend_from_slice(&[top, ring(nl - 1, j), ring(nl - 1, j + 1)]);
        }
        let pos: Vec<f32> = d.iter().flat_map(|v| {
            let r = (v[0].abs().powf(p) + v[1].abs().powf(p) + v[2].abs().powf(p)).powf(1.0 / p);
            [(0.47 * v[0] / r) as f32, (0.475 * v[1] / r) as f32, (0.5 * v[2] / r) as f32]
        }).collect();
        let mut ix = idx.clone();
        orient_shells(&pos, &mut ix);
        let near_top = |v: &[f32]| v[2] > 0.3 && v[0].abs() < 0.2 && v[1].abs() < 0.2;
        let z0 = pos.chunks_exact(3).filter(|v| near_top(v)).map(|v| v[2]).fold(f32::MAX, f32::min);
        assert!(z0 > 0.495, "the coarse top is flat: lowest {z0}");
        // the coarse top under a point: the plane of the coarse triangle it lies over (each refined triangle stays within
        // one coarse one, so a point that keeps its lift or its flat midpoint is never below it)
        let g = |k: u32| [pos[3 * k as usize], pos[3 * k as usize + 1], pos[3 * k as usize + 2]];
        let top_tris: Vec<[[f32; 3]; 3]> = ix.chunks_exact(3).map(|t| [g(t[0]), g(t[1]), g(t[2])]).filter(|t| t.iter().all(|v| v[2] > 0.3)).collect();
        let coarse_z = |x: f32, y: f32| -> Option<f32> {
            top_tris.iter().find_map(|t| {
                let d = (t[1][1] - t[2][1]) * (t[0][0] - t[2][0]) + (t[2][0] - t[1][0]) * (t[0][1] - t[2][1]);
                if d.abs() < 1e-12 {
                    return None;
                }
                let a = ((t[1][1] - t[2][1]) * (x - t[2][0]) + (t[2][0] - t[1][0]) * (y - t[2][1])) / d;
                let b = ((t[2][1] - t[0][1]) * (x - t[2][0]) + (t[0][0] - t[2][0]) * (y - t[2][1])) / d;
                let c = 1.0 - a - b;
                (a >= -1e-6 && b >= -1e-6 && c >= -1e-6).then(|| a * t[0][2] + b * t[1][2] + c * t[2][2])
            })
        };
        let (mut q, mut i) = (pos.clone(), ix.clone());
        let mut checked = 0;
        for _ in 0..2 {
            let (q2, i2) = refine_smooth(&q, &i);
            for v in q2.chunks_exact(3).filter(|v| near_top(v)) {
                assert!(v[2] <= 0.5 + 1e-6, "past the pole at {v:?}");
                if let Some(zc) = coarse_z(v[0], v[1]) {
                    assert!(v[2] >= zc - 1e-4, "a dent in the flat top at {v:?}: the coarse top is at {zc}");
                    checked += 1;
                }
            }
            (q, i) = (q2, i2);
        }
        assert!(checked > 100, "{checked} points checked");
    }

    #[test]
    fn refine_smooth_grows_no_fin_on_a_slant_cut_rod() {
        // a six-sided process rod (the recipe cells' rod()) 10 radii long, its tip cut at 45 degrees: on one side the tip
        // meets the wall within the crease angle, so the corner normals there lean along the rod. The long wall edges were
        // lifted by a whole radius (a fin along the rod); the wall now stays round
        let (n, r) = (6usize, 0.1f32);
        let mut pos: Vec<f32> = vec![];
        for end in 0..2 {
            for k in 0..n {
                let a = std::f32::consts::TAU * k as f32 / n as f32;
                let (x, y) = (r * a.cos(), r * a.sin());
                pos.extend_from_slice(&[x, y, if end == 0 { 0.0 } else { 1.0 + x }]);
            }
        }
        pos.extend_from_slice(&[0.0, 0.0, 0.0, 0.0, 0.0, 1.0]);
        let mut idx: Vec<u32> = vec![];
        let n32 = n as u32;
        for k in 0..n32 {
            let k2 = (k + 1) % n32;
            idx.extend_from_slice(&[k, k2, n32 + k2, k, n32 + k2, n32 + k]);
            idx.extend_from_slice(&[2 * n32, k2, k, 2 * n32 + 1, n32 + k, n32 + k2]);
        }
        let mut ix = idx.clone();
        orient_shells(&pos, &mut ix);
        let (mut p, mut i) = (pos.clone(), ix.clone());
        for lvl in 0..2 {
            let (p2, i2) = refine_smooth(&p, &i);
            for v in p2.chunks_exact(3).filter(|v| v[2] > 0.1 && v[2] < 0.8) {
                let rr = (v[0] * v[0] + v[1] * v[1]).sqrt();
                assert!(rr < 1.05 * r, "level {lvl}: a point {rr} from the axis (radius {r}) at {v:?}");
            }
            (p, i) = (p2, i2);
        }
    }

    #[test]
    fn orient_shells_turns_an_inside_out_rod() {
        // a ball wound outward and a six-sided rod wound inward (as make_recipes' rod() built them): only the rod turns
        let m = meshes::sphere(6, 12);
        let mut pos: Vec<f32> = m.verts.iter().flat_map(|v| [v[0], v[1], v[2]]).collect();
        let mut idx: Vec<u32> = m.idx.iter().map(|&i| i as u32).collect();
        let n_ball = idx.len();
        let base = (pos.len() / 3) as u32;
        let n = 6u32;
        for z in [2.0f32, 3.0] {
            for k in 0..n {
                let a = std::f32::consts::TAU * k as f32 / n as f32;
                pos.extend_from_slice(&[0.2 * a.cos(), 0.2 * a.sin(), z]);
            }
        }
        pos.extend_from_slice(&[0.0, 0.0, 2.0, 0.0, 0.0, 3.0]);
        for k in 0..n {
            let k2 = (k + 1) % n;
            idx.extend_from_slice(&[base + k, base + n + k, base + n + k2, base + k, base + n + k2, base + k2]);
            idx.extend_from_slice(&[base + 2 * n, base + k, base + k2, base + 2 * n + 1, base + n + k2, base + n + k]);
        }
        let before = idx.clone();
        assert_eq!(orient_shells(&pos, &mut idx), 1);
        assert_eq!(&idx[..n_ball], &before[..n_ball], "the ball is left as it was");
        // the rod's normals now point away from its axis
        let nrm = smooth_normals(&pos, &idx);
        for v in base as usize..base as usize + 2 * n as usize {
            let d = pos[3 * v] * nrm[3 * v] + pos[3 * v + 1] * nrm[3 * v + 1];
            assert!(d > 0.0, "rod vertex {v} normal points in");
        }
        assert_eq!(orient_shells(&pos, &mut idx), 0, "already outward");
        // a template wound the other way throughout (the heart generator's) is left as it is
        let mut all_in: Vec<u32> = idx.chunks_exact(3).flat_map(|t| [t[0], t[2], t[1]]).collect();
        let kept = all_in.clone();
        assert_eq!(orient_shells(&pos, &mut all_in), 0);
        assert_eq!(all_in, kept);
    }

    #[test]
    fn every_cell_template_refines_closed_and_true_to_its_volume() {
        // the finer copies the viewer draws of every template in the repository (shells oriented first, as the viewer
        // does): a closed template stays closed and consistently wound (no holes or flipped patches to see through where
        // the view cuts a cell open), stays inside its box, and keeps its volume: coarse cells round out toward their
        // smooth shape (a 36-triangle squame plate by up to a third), never shrink or turn inside out
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../generators");
        let mut n = 0;
        let mut bad: Vec<String> = vec![];
        let vol = |p: &[f32], i: &[u32]| -> f64 {
            let g = |k: u32| [p[3 * k as usize] as f64, p[3 * k as usize + 1] as f64, p[3 * k as usize + 2] as f64];
            i.chunks_exact(3).map(|t| {
                let (a, b, c) = (g(t[0]), g(t[1]), g(t[2]));
                a[0] * (b[1] * c[2] - b[2] * c[1]) + a[1] * (b[2] * c[0] - b[0] * c[2]) + a[2] * (b[0] * c[1] - b[1] * c[0])
            }).sum::<f64>() / 6.0
        };
        // closed and consistently wound once copies of a vertex are welded
        let closed = |p: &[f32], i: &[u32]| -> bool {
            let ext = p.iter().fold(0.0f32, |a, c| a.max(c.abs())) as f64;
            let q = (ext * 1e-6).max(1e-30);
            let mut id: std::collections::HashMap<[i64; 3], u32> = std::collections::HashMap::new();
            let w: Vec<u32> = p.chunks_exact(3).map(|v| {
                let k = [(v[0] as f64 / q).round() as i64, (v[1] as f64 / q).round() as i64, (v[2] as f64 / q).round() as i64];
                let l = id.len() as u32;
                *id.entry(k).or_insert(l)
            }).collect();
            let mut e: std::collections::HashMap<(u32, u32), i32> = std::collections::HashMap::new();
            for t in i.chunks_exact(3) {
                let (a, b, c) = (w[t[0] as usize], w[t[1] as usize], w[t[2] as usize]);
                if a == b || b == c || a == c {
                    continue;
                }
                for (x, y) in [(a, b), (b, c), (c, a)] {
                    *e.entry((x, y)).or_insert(0) += 1;
                }
            }
            e.iter().all(|(&(x, y), &k)| k == 1 && e.get(&(y, x)) == Some(&1))
        };
        for d in std::fs::read_dir(&root).unwrap().flatten() {
            let Ok(files) = std::fs::read_dir(d.path().join("templates")) else { continue };
            for f in files.flatten() {
                let path = f.path();
                if path.extension().and_then(|x| x.to_str()) != Some("glb") {
                    continue;
                }
                let mut raw = decode_glb(&std::fs::read(&path).unwrap()).unwrap();
                if raw.idx.len() / 3 > 20_000 {
                    continue;
                }
                orient_shells(&raw.pos, &mut raw.idx);
                let was_closed = closed(&raw.pos, &raw.idx);
                let v0 = vol(&raw.pos, &raw.idx);
                let bb = |p: &[f32]| {
                    let mut b = [f32::MAX, f32::MAX, f32::MAX, f32::MIN, f32::MIN, f32::MIN];
                    for v in p.chunks_exact(3) {
                        for k in 0..3 {
                            b[k] = b[k].min(v[k]);
                            b[3 + k] = b[3 + k].max(v[k]);
                        }
                    }
                    b
                };
                let box0 = bb(&raw.pos);
                let (mut p, mut i) = (raw.pos.clone(), raw.idx.clone());
                for lvl in 1..=2 {
                    let r = refine_smooth(&p, &i);
                    p = r.0;
                    i = r.1;
                    let name = format!("{}/{} level {lvl}", d.file_name().to_string_lossy(), f.file_name().to_string_lossy());
                    if was_closed && !closed(&p, &i) {
                        bad.push(format!("{name}: no longer closed"));
                    }
                    let v = vol(&p, &i);
                    if was_closed && !(v0 != 0.0 && (v / v0) > 0.97 && (v / v0) < 1.35) {
                        bad.push(format!("{name}: volume {v0:.5} -> x{:.3}", v / v0));
                    }
                    if bb(&p) != box0 {
                        bad.push(format!("{name}: box {:?} -> {:?}", box0, bb(&p)));
                    }
                }
                n += 1;
            }
        }
        assert!(n > 50, "templates found: {n}");
        assert!(bad.is_empty(), "{} of {n}:
{}", bad.len(), bad.join("
"));
    }

    #[test]
    fn normals_point_outward_on_a_sphere() {
        let (p, i) = sphere_mesh(0.5, [1.0, 2.0, 3.0]);
        let pr = process(&p, &i);
        for v in 0..pr.pos.len() / 3 {
            let (px, py, pz) = (pr.pos[3 * v], pr.pos[3 * v + 1], pr.pos[3 * v + 2]);
            let (nx, ny, nz) = (pr.nrm[3 * v], pr.nrm[3 * v + 1], pr.nrm[3 * v + 2]);
            let l = (nx * nx + ny * ny + nz * nz).sqrt();
            assert!((l - 1.0).abs() < 1e-4);
            let dot = (px * nx + py * ny + pz * nz) / (px * px + py * py + pz * pz).sqrt().max(1e-9);
            // vertices only touched by degenerate (pole) triangles get the documented fallback normal (0,1,0)
            assert!(dot > 0.95 || (nx == 0.0 && ny == 1.0 && nz == 0.0), "normal not outward: {dot}");
        }
        assert!((pr.origin[0] - 1.0).abs() < 1e-6 && (pr.origin[2] - 3.0).abs() < 1e-6);
    }

    #[test]
    fn origin_relative_positions_are_small_and_exact() {
        // a sphere 1 m from the world origin: relative f32 positions keep ~1e-8 m resolution
        let (p, i) = sphere_mesh(0.01, [0.3, 1.5, 0.1]);
        let pr = process(&p, &i);
        assert!(pr.pos.iter().all(|v| v.abs() < 0.0101));
    }

    #[test]
    fn bvh_ray_matches_brute_force() {
        let (p, i) = sphere_mesh(0.3, [0.1, 1.2, 0.0]);
        let m = process(&p, &i).into_cpu().0;
        let mut seed = 12345u64;
        let mut rnd = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((seed >> 33) as f64) / (1u64 << 31) as f64
        };
        let mut hits = 0;
        for _ in 0..400 {
            let o = v3(rnd() * 2.0 - 1.0, rnd() * 2.0 + 0.2, rnd() * 2.0 - 1.0);
            let target = v3(0.1 + (rnd() - 0.5) * 0.7, 1.2 + (rnd() - 0.5) * 0.7, (rnd() - 0.5) * 0.7);
            let d = (target - o).norm();
            // brute force over the reordered triangles
            let mut best: Option<f32> = None;
            let ol = [(o.x - m.origin.x) as f32, (o.y - m.origin.y) as f32, (o.z - m.origin.z) as f32];
            let dl = [d.x as f32, d.y as f32, d.z as f32];
            for t in m.idx.chunks_exact(3) {
                let g = |k: u32| &m.pos[k as usize * 3..k as usize * 3 + 3];
                if let Some(th) = tri_hit(ol, dl, g(t[0]), g(t[1]), g(t[2])) {
                    best = Some(best.map_or(th, |b| b.min(th)));
                }
            }
            let got = m.ray(o, d, 1e9);
            match (best, got) {
                (None, None) => {}
                (Some(b), Some(g)) => {
                    hits += 1;
                    assert!((b as f64 - g).abs() < 1e-4, "{b} vs {g}");
                }
                (b, g) => panic!("mismatch brute {b:?} bvh {g:?}"),
            }
        }
        assert!(hits > 100, "too few hits {hits}");
    }

    #[test]
    fn hit_distance_on_unit_cases() {
        let m = cpu(0.5, [0.0, 1.0, 0.0]);
        let t = m.ray(v3(0.0, 1.0, 5.0), v3(0.0, 0.0, -1.0), 100.0).unwrap();
        assert!((t - 4.5).abs() < 2e-3, "{t}");
        assert!(m.ray(v3(0.0, 3.0, 5.0), v3(0.0, 0.0, -1.0), 100.0).is_none());
        // limited range
        assert!(m.ray(v3(0.0, 1.0, 5.0), v3(0.0, 0.0, -1.0), 4.0).is_none());
    }

    #[test]
    fn containment_by_parity() {
        let m = cpu(0.5, [0.0, 1.0, 0.0]);
        assert!(m.contains(v3(0.0, 1.0, 0.0)));
        assert!(m.contains(v3(0.2, 1.1, -0.1)));
        assert!(!m.contains(v3(0.0, 1.6, 0.0)));
        assert!(!m.contains(v3(3.0, 1.0, 0.0)));
        // Outside the sphere but inside its bounding box on the (-,-,-) corner so the (+,+,+) parity ray crosses
        // both entry and exit surfaces (2 crossings -> even -> outside). Shrinking `best` during crossings()
        // previously pruned the exit face and miscounted 1 crossing (false inside).
        assert!(!m.contains(v3(-0.38, 0.62, -0.38)));
        assert_eq!(m.crossings(v3(-0.38, 0.62, -0.38), v3(0.5773, 0.5701, 0.5880).norm()), 2);
    }

    #[test]
    fn bvh_leaves_cover_every_triangle_once() {
        let (p, i) = sphere_mesh(1.0, [0.0; 3]);
        let mut idx = i.clone();
        let (pos, _) = (p.clone(), 0);
        let b = build_bvh(&pos, &mut idx);
        let mut seen = vec![0u8; i.len() / 3];
        for n in b.chunks_exact(8) {
            if n[7] > 0 {
                for t in n[6]..n[6] + n[7] {
                    seen[t as usize] += 1;
                }
            }
        }
        assert!(seen.iter().all(|&c| c == 1));
        // reordering only permutes triangles
        let mut a: Vec<_> = i.chunks_exact(3).map(|t| [t[0], t[1], t[2]]).collect();
        let mut c: Vec<_> = idx.chunks_exact(3).map(|t| [t[0], t[1], t[2]]).collect();
        a.sort();
        c.sort();
        assert_eq!(a, c);
    }

    #[test]
    fn ray_from_deep_in_front_of_a_millimetre_feature_keeps_precision() {
        // 1 mm sphere, ray origin 2 m away: the f64 box-entry restart keeps the hit exact to well under a micron
        let (p, i) = sphere_mesh(0.001, [0.2, 1.3, 0.05]);
        let m = process(&p, &i).into_cpu().0;
        let o = v3(0.2, 1.3, 2.05);
        let t = m.ray(o, v3(0.0, 0.0, -1.0), 10.0).unwrap();
        assert!((t - (2.0 - 0.001)).abs() < 5e-6, "{t}");
    }
}
