//! Geometry the viewer draws from tube and sheet batches: tubes become round prisms (parallel-transport frame), sheet
//! pieces keep their triangles and get vertex normals. Vertex layout everywhere: x y z nx ny nz class drug_xi o2_s o2_rho
//! (10 x f32), in tile-local metres (drug_xi < 0 and o2_s < 0 when unused).
use super::batch::{Batch, Prim};

pub(crate) mod epithelium;
mod retina;
pub const VSTRIDE: usize = 10;

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn norm(a: [f64; 3]) -> [f64; 3] {
    let l = dot(a, a).sqrt();
    if l < 1e-30 {
        [1.0, 0.0, 0.0]
    } else {
        [a[0] / l, a[1] / l, a[2] / l]
    }
}

/// Number of prism sides of expanded tubes at cell scale (L4+: 12 gives smooth round capillaries and arterioles at w = 100 um).
pub const TUBE_SIDES: usize = 12;

/// Expand all polylines of a tube batch with the default ring side count (`TUBE_SIDES`).
pub fn expand_tubes(b: &Batch) -> (Vec<f32>, Vec<u32>) {
    expand_tubes_sides(b, TUBE_SIDES)
}

/// Sides for a tube batch at cell scale (radii in metres): thick tubes (skeletal muscle fibres, ~75 um across, fill the
/// screen at cell scale) get twice `TUBE_SIDES` - with 12 their facets showed as flat walls.
pub fn cell_tube_sides(b: &Batch) -> usize {
    let r_max = b.points.chunks_exact(4).map(|p| p[3]).fold(0.0f32, f32::max);
    if r_max > 1.5e-5 { 2 * TUBE_SIDES } else { TUBE_SIDES }
}

/// Expand all polylines of a tube batch with `sides` prism faces (e.g. 6 at L2/L3 tissue scale, 12 at L4+ cell scale).
pub fn expand_tubes_sides(b: &Batch, sides: usize) -> (Vec<f32>, Vec<u32>) {
    expand_tubes_with(b, &|_| sides, false)
}

/// Most prism sides a tube gets (a 1 mm fascicle filling the screen at tissue scale).
pub const TUBE_SIDES_MAX: usize = 48;
/// Largest gap, in pixels, between a tube's polygonal outline and the true circle at the reference pixel size.
pub const TUBE_ERR_PX: f64 = 0.5;
/// Height of the rounded end of a tube, in radii (1 = a full hemisphere). Short of a hemisphere so a tube cut into
/// pieces end to end (fibres, osteons) does not reach far into its neighbour or out of the tissue layer.
pub const TUBE_CAP_H: f64 = 0.8;

/// Prism sides for a tube of radius `r` (m) when one pixel is `px_m` metres: the polygon's flats stay within
/// `TUBE_ERR_PX` pixels of the circle (sagitta r (1 - cos(pi / n)) ~ r pi^2 / 2n^2), at least `min_sides`, at most
/// `TUBE_SIDES_MAX`, even. Six-sided tubes at tissue scale drew osteons, trabeculae, vessels and muscle fascicles as
/// hexagonal pencils whose flat faces read as planes.
pub fn tube_sides_for(r: f64, px_m: f64, min_sides: usize) -> usize {
    let min_sides = min_sides.max(3);
    if !(px_m > 0.0) || !(r > 0.0) {
        return min_sides;
    }
    let n = (std::f64::consts::PI * (r / px_m / (2.0 * TUBE_ERR_PX)).sqrt()).ceil() as usize;
    let n = n + (n & 1);
    n.clamp(min_sides, TUBE_SIDES_MAX.max(min_sides))
}

/// Expand all polylines of a tube batch with as many sides as their thickness needs on screen (`tube_sides_for` with
/// the reference pixel size `px_ref_m`, at least `min_sides`), each end closed by a rounded cap (`TUBE_CAP_H`) when
/// `caps` is set and the generator marked the end free (`Batch::tube_caps`): an open free end showed the tube's
/// hollow inside as a dark polygon. Ends not marked (joints between pieces laid end to end) stay open, as do hair shafts
/// (classes 16, 17; the skin lane draws their tips).
pub fn expand_tubes_lod(b: &Batch, min_sides: usize, px_ref_m: f64, caps: bool) -> (Vec<f32>, Vec<u32>) {
    expand_tubes_with(b, &|r| tube_sides_for(r, px_ref_m, min_sides), caps)
}

fn expand_tubes_with(b: &Batch, sides_of: &dyn Fn(f64) -> usize, caps: bool) -> (Vec<f32>, Vec<u32>) {
    if !b.tube_joints.is_empty() && b.tube_joints.len() == b.count {
        return retina::expand(b, sides_of(b.points[3] as f64).max(12));
    }
    let npt = b.points.len() / 4;
    let starts: Vec<usize> = b.index.iter().map(|v| *v as usize).collect();
    let mut verts: Vec<f32> = Vec::with_capacity(npt * 12 * VSTRIDE);
    let mut idx: Vec<u32> = Vec::with_capacity(npt * 12 * 6);
    let xi_per_pt = b.drug_xi.len() == npt && npt > 0;
    let xi_per_poly = !xi_per_pt && b.drug_xi.len() == starts.len() && !starts.is_empty();
    let o2_per_pt = b.o2_coord.len() == npt && npt > 0;
    let o2_per_poly = !o2_per_pt && b.o2_coord.len() == starts.len() && !starts.is_empty();
    // one ring of the expanded tube: centre, frame (u, v), the direction its normals lean along (t) and how far
    // (radial weight nr, axial weight nt), radius, and the per-vertex values
    struct Ring {
        c: [f64; 3],
        u: [f64; 3],
        v: [f64; 3],
        t: [f64; 3],
        r: f64,
        nr: f64,
        nt: f64,
        xi: f32,
        o2: [f32; 2],
    }
    for (pi, &s) in starts.iter().enumerate() {
        let e = if pi + 1 < starts.len() { starts[pi + 1] } else { npt };
        if e < s + 2 {
            continue;
        }
        let class = b.params.get(pi * 4).copied().unwrap_or(0.0);
        let water = class == -42. && b.kind.as_deref() == Some("filtrate_trace");
        let poly_xi = if xi_per_poly { b.drug_xi[pi] } else { -1.0f32 };
        let poly_o2 = if o2_per_poly { b.o2_coord[pi] } else { [-1.0f32, 0.0] };
        let p = |i: usize| [b.points[i * 4] as f64, b.points[i * 4 + 1] as f64, b.points[i * 4 + 2] as f64];
        let r = |i: usize| b.points[i * 4 + 3] as f64;
        let r_max = (s..e).map(r).fold(0.0f64, f64::max);
        let sides = sides_of(r_max).max(3);
        let sc: Vec<(f64, f64)> = (0..sides)
            .map(|k| {
                let a = std::f64::consts::TAU * k as f64 / sides as f64;
                (a.sin(), a.cos())
            })
            .collect();
        // tangent at each point (central difference), parallel transport of one normal
        let mut u = {
            let t = norm(sub(p(s + 1), p(s)));
            let a = if t[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
            norm(cross(t, a))
        };
        let mut prev_t = norm(sub(p(s + 1), p(s)));
        let mut body: Vec<Ring> = Vec::with_capacity(e - s);
        // The recipe packs fibre position modulo 1024 sarcomeres. Rasterising
        // across the wrap interpolates almost a thousand *backwards* stripes
        // and the antialiasing filter suppresses the entire interval. Unwrap
        // only the render copy, restarting at each independent polyline.
        let mut phase_offset = 0.0f32;
        for i in s..e {
            let t = if i == s {
                norm(sub(p(s + 1), p(s)))
            } else if i == e - 1 {
                norm(sub(p(e - 1), p(e - 2)))
            } else {
                let t0 = norm(sub(p(i), p(i - 1)));
                let t1 = norm(sub(p(i + 1), p(i)));
                let sum = [t0[0] + t1[0], t0[1] + t1[1], t0[2] + t1[2]];
                if dot(sum, sum) > 1e-12 {
                    norm(sum)
                } else {
                    norm(sub(p(i + 1), p(i - 1)))
                }
            };
            // minimal-rotation (Rodrigues) parallel transport of u from prev_t to t, so sharp bends and 180-deg
            // U-turns never twist or collapse the ring cross-section
            let axis = cross(prev_t, t);
            let al = dot(axis, axis).sqrt();
            if al > 1e-12 {
                let k = [axis[0] / al, axis[1] / al, axis[2] / al];
                let cs = dot(prev_t, t).clamp(-1.0, 1.0);
                let sn = al.min(1.0);
                let ku = cross(k, u);
                let kdu = dot(k, u);
                u = [
                    u[0] * cs + ku[0] * sn + k[0] * kdu * (1.0 - cs),
                    u[1] * cs + ku[1] * sn + k[1] * kdu * (1.0 - cs),
                    u[2] * cs + ku[2] * sn + k[2] * kdu * (1.0 - cs),
                ];
            }
            let d = dot(u, t);
            u = norm([u[0] - d * t[0], u[1] - d * t[1], u[2] - d * t[2]]);
            prev_t = t;
            let v = cross(t, u);
            let mut xi = if xi_per_pt { b.drug_xi[i] } else { poly_xi };
            if xi_per_pt && xi <= -2.0 {
                // Points are ordered along the positive fibre axis. xi is
                // -(2 + phase), so a wrap increases the stored value.
                if i > s && xi - b.drug_xi[i - 1] > 512.0 {
                    phase_offset += 1024.0;
                }
                xi -= phase_offset;
            }
            // A two-point water annotation uses the final vertex pair for
            // travel time and marker frequency. No chemical fields are set.
            let o2 = if water {
                [b.params[4*pi+1+(i-s)], b.params[4*pi+3]]
            } else if o2_per_pt { b.o2_coord[i] } else { poly_o2 };
            body.push(Ring { c: p(i), u, v, t, r: r(i), nr: 1.0, nt: 0.0, xi, o2 });
        }
        // rounded ends: a half ellipsoid (radius r across, TUBE_CAP_H r along the tube) beyond each end, rings from the
        // end ring to a pole; normals of the ellipsoid
        let hair = class == 16.0 || class == 17.0;
        let ends = if b.tube_caps.len() == starts.len() { b.tube_caps[pi] } else { 0 };
        let nc = if caps && !hair && ends != 0 { (sides / 6).max(2) } else { 0 };
        let cap = |end: &Ring, out: f64, k: usize| -> Ring {
            let ph = std::f64::consts::FRAC_PI_2 * k as f64 / nc as f64;
            let h = TUBE_CAP_H * end.r;
            let dir = [end.t[0] * out, end.t[1] * out, end.t[2] * out];
            let (nr, nt) = {
                let (a, bb) = (ph.cos() / end.r.max(1e-30), ph.sin() / h.max(1e-30));
                let l = (a * a + bb * bb).sqrt().max(1e-30);
                (a / l, bb / l)
            };
            Ring {
                c: [end.c[0] + dir[0] * h * ph.sin(), end.c[1] + dir[1] * h * ph.sin(), end.c[2] + dir[2] * h * ph.sin()],
                u: end.u,
                v: end.v,
                t: dir,
                r: end.r * if k == nc { 0.0 } else { ph.cos() },
                nr,
                nt,
                xi: end.xi,
                o2: end.o2,
            }
        };
        let mut rings: Vec<Ring> = Vec::with_capacity(body.len() + 2 * nc);
        if nc > 0 && ends & 1 != 0 {
            for k in (1..=nc).rev() {
                rings.push(cap(&body[0], -1.0, k));
            }
        }
        let last = body.len() - 1;
        let end_caps: Vec<Ring> = if nc > 0 && ends & 2 != 0 { (1..=nc).map(|k| cap(&body[last], 1.0, k)).collect() } else { vec![] };
        rings.extend(body);
        rings.extend(end_caps);
        let base = (verts.len() / VSTRIDE) as u32;
        for g in &rings {
            for &(sn, cs) in &sc {
                let nrad = [g.u[0] * cs + g.v[0] * sn, g.u[1] * cs + g.v[1] * sn, g.u[2] * cs + g.v[2] * sn];
                let n = [nrad[0] * g.nr + g.t[0] * g.nt, nrad[1] * g.nr + g.t[1] * g.nt, nrad[2] * g.nr + g.t[2] * g.nt];
                verts.extend_from_slice(&[
                    (g.c[0] + nrad[0] * g.r) as f32,
                    (g.c[1] + nrad[1] * g.r) as f32,
                    (g.c[2] + nrad[2] * g.r) as f32,
                    n[0] as f32,
                    n[1] as f32,
                    n[2] as f32,
                    class,
                    g.xi,
                    g.o2[0],
                    g.o2[1],
                ]);
            }
        }
        let nrings = rings.len();
        for i in 0..nrings - 1 {
            for k in 0..sides {
                let k2 = (k + 1) % sides;
                let a = base + (i * sides + k) as u32;
                let bb = base + (i * sides + k2) as u32;
                let c = base + ((i + 1) * sides + k) as u32;
                let d = base + ((i + 1) * sides + k2) as u32;
                idx.extend_from_slice(&[a, c, bb, bb, c, d]);
            }
        }
    }
    (verts, idx)
}

/// Faces meeting at a vertex at more than this angle keep their own normals there (a crisp edge): 50 degrees.
pub const SHEET_CREASE_COS: f64 = 0.642_787_609_686_539_3;

/// Sheet pieces as delivered: vertices of piece i are points[params[i*4+2] .. + params[i*4+3]], triangles use global
/// vertex numbers. Vertex normals: area-weighted face normals, averaged only over the faces at a vertex that lie within
/// 50 degrees of each other (`SHEET_CREASE_COS`); a vertex on a sharper edge is split, one copy per side. Smoothly
/// curved sheets (the dermo-epidermal junction) have no such edges and keep one normal per vertex.
///
/// Packed-cell prisms (`Batch::sheet_prisms`: epithelium, hepatocytes, lobules) are shaded by part instead: the domed
/// top, the walls and the base each average only their own faces, weighted by the corner angle. A cell used to average
/// its top with its walls at every rim corner, so the flat top shaded as a creased eight-sided pyramid; an angle rule
/// alone fixed the top but split the walls at every Voronoi corner sharper than 50 degrees, and cells seen side-on
/// (where the lining curves away) read as faceted crystals. Now the top is the low dome it is, the rim a clean edge,
/// and the walls round smoothly from one to the next.
pub fn expand_sheets(b: &Batch) -> (Vec<f32>, Vec<u32>) {
    if let Some(profile) = &b.epithelium {
        return epithelium::expand(b,profile);
    }
    let nv_total = b.points.len() / 4;
    let p = |i: usize| [b.points[i * 4] as f64, b.points[i * 4 + 1] as f64, b.points[i * 4 + 2] as f64];
    // per-vertex values from the piece that owns the vertex
    let o2_per_pt = b.o2_coord.len() == nv_total && nv_total > 0;
    let o2_per_inst = !o2_per_pt && b.o2_coord.len() == b.count && b.count > 0;
    let mut attr: Vec<(f32, f32, [f32; 2])> = vec![(0.0, -1.0, [-1.0, 0.0]); nv_total];
    // prisms: the (first vertex, vertex count) of the piece that owns each vertex
    let mut piece_of: Vec<(u32, u32)> = if b.sheet_prisms { vec![(0, 0); nv_total] } else { vec![] };
    for i in 0..b.count {
        let first = b.params[i * 4 + 2] as usize;
        let nv = b.params[i * 4 + 3] as usize;
        let class = b.params[i * 4];
        let xi = b.drug_xi.get(i).copied().unwrap_or(-1.0f32);
        let inst_o2 = if o2_per_inst { b.o2_coord[i] } else { [-1.0f32, 0.0] };
        for v in first..(first + nv).min(nv_total) {
            attr[v] = (class, xi, if o2_per_pt { b.o2_coord[v] } else { inst_o2 });
            if b.sheet_prisms {
                piece_of[v] = (first as u32, nv as u32);
            }
        }
    }
    // prisms: a cell with fewer than k Voronoi corners repeats its last corner; the copies of one point of a piece share
    // their faces (`rep`), or the walls would meet in a hard edge at every repeated corner
    let rep: Vec<usize> = if b.sheet_prisms {
        let mut r: Vec<usize> = (0..nv_total).collect();
        for i in 0..b.count {
            let first = b.params[i * 4 + 2] as usize;
            let end = (first + b.params[i * 4 + 3] as usize).min(nv_total);
            for v in first..end {
                if let Some(w) = (first..v).find(|&w| b.points[w * 4..w * 4 + 3] == b.points[v * 4..v * 4 + 3]) {
                    r[v] = r[w];
                }
            }
        }
        r
    } else {
        vec![]
    };
    let at = |v: usize| if rep.is_empty() { v } else { rep[v] };
    // area-weighted face normals, and the faces at each vertex
    let nf = b.index.len() / 3;
    let mut fa: Vec<[f64; 3]> = Vec::with_capacity(nf);
    let mut deg = vec![0u32; nv_total + 1];
    for t in b.index.chunks_exact(3) {
        let (a, bb, c) = (t[0] as usize, t[1] as usize, t[2] as usize);
        fa.push(cross(sub(p(bb), p(a)), sub(p(c), p(a))));
        for &v in &[a, bb, c] {
            deg[at(v) + 1] += 1;
        }
    }
    for v in 0..nv_total {
        deg[v + 1] += deg[v];
    }
    let mut inc = vec![0u32; deg[nv_total] as usize];
    let mut fill = deg.clone();
    for (f, t) in b.index.chunks_exact(3).enumerate() {
        for &v in t {
            let v = at(v as usize);
            inc[fill[v] as usize] = f as u32;
            fill[v] += 1;
        }
    }
    let unit = |n: [f64; 3]| -> Option<[f64; 3]> {
        let l = dot(n, n).sqrt();
        if l > 1e-300 { Some([n[0] / l, n[1] / l, n[2] / l]) } else { None }
    };
    let fu: Vec<Option<[f64; 3]>> = fa.iter().map(|n| unit(*n)).collect();
    // prisms: the part of the cell each face belongs to (1 top fan, 2 base fan, 3 wall; 0 = not a prism face)
    let part: Vec<u8> = if b.sheet_prisms {
        b.index
            .chunks_exact(3)
            .map(|t| {
                let (first, nv) = piece_of[t[0] as usize];
                if nv < 8 || nv % 2 != 0 {
                    return 0;
                }
                let k = (nv - 2) / 2;
                if t.contains(&(first + 2 * k)) {
                    1
                } else if t.contains(&(first + 2 * k + 1)) {
                    2
                } else {
                    3
                }
            })
            .collect()
    } else {
        vec![]
    };
    // the corner angle of face g at vertex v (prism parts are averaged by angle: a wall split into two triangles counts
    // once at each of its corners, so the shared normal at a corner is the bisector of the two walls)
    let corner_angle = |g: usize, v: usize| -> f64 {
        let t = &b.index[g * 3..g * 3 + 3];
        let j = t.iter().position(|&x| at(x as usize) == v).unwrap_or(0);
        let (o, a, c) = (p(t[j] as usize), p(t[(j + 1) % 3] as usize), p(t[(j + 2) % 3] as usize));
        let (e1, e2) = (sub(a, o), sub(c, o));
        let l = (dot(e1, e1) * dot(e2, e2)).sqrt();
        if l > 1e-300 { (dot(e1, e2) / l).clamp(-1.0, 1.0).acos() } else { 0.0 }
    };
    let mut verts: Vec<f32> = Vec::with_capacity(nv_total * VSTRIDE);
    let mut idx: Vec<u32> = Vec::with_capacity(b.index.len());
    // one output vertex per (input vertex, set of faces averaged), found by the normal it gets
    let mut seen: std::collections::HashMap<(u32, [i32; 3]), u32> = std::collections::HashMap::with_capacity(nv_total);
    for (f, t) in b.index.chunks_exact(3).enumerate() {
        for &v in t {
            let vi = v as usize;
            let fs = &inc[deg[at(vi)] as usize..deg[at(vi) + 1] as usize];
            let mut n = [0.0f64; 3];
            let pf = part.get(f).copied().unwrap_or(0);
            for &g in fs {
                let g = g as usize;
                if pf != 0 {
                    if part[g] == pf {
                        if let Some(u) = fu[g] {
                            let w = corner_angle(g, at(vi));
                            n = [n[0] + u[0] * w, n[1] + u[1] * w, n[2] + u[2] * w];
                        }
                    }
                    continue;
                }
                let take = match (fu[f], fu[g]) {
                    (Some(a), Some(c)) => dot(a, c) >= SHEET_CREASE_COS,
                    // a corner of a degenerate face takes every face at the vertex
                    (None, _) => true,
                    (Some(_), None) => false,
                };
                if take {
                    n = [n[0] + fa[g][0], n[1] + fa[g][1], n[2] + fa[g][2]];
                }
            }
            let n = norm(n);
            let key = (v, [(n[0] * 4096.0).round() as i32, (n[1] * 4096.0).round() as i32, (n[2] * 4096.0).round() as i32]);
            let out = *seen.entry(key).or_insert_with(|| {
                let q = p(vi);
                let (class, xi, o2) = attr[vi];
                verts.extend_from_slice(&[q[0] as f32, q[1] as f32, q[2] as f32, n[0] as f32, n[1] as f32, n[2] as f32, class, xi, o2[0], o2[1]]);
                (verts.len() / VSTRIDE - 1) as u32
            });
            idx.push(out);
        }
    }
    (verts, idx)
}

/// Bounding spheres (x y z r) of the elements of a batch, for hover picking. `tmpl_radius` is the template radius
/// for mesh / spheres batches.
pub fn pick_spheres(b: &Batch, tmpl_radius: f64) -> Vec<f32> {
    if b.kind.as_deref() == Some("filtrate_trace") { return vec![]; }
    let mut o = vec![];
    match b.prim {
        Prim::Mesh | Prim::Spheres => {
            for i in 0..b.transforms.len() / 12 {
                let t = &b.transforms[i * 12..i * 12 + 12];
                let col = |c: usize| (t[c] as f64 * t[c] as f64 + t[4 + c] as f64 * t[4 + c] as f64 + t[8 + c] as f64 * t[8 + c] as f64).sqrt();
                let s = col(0).max(col(1)).max(col(2));
                o.extend_from_slice(&[t[3], t[7], t[11], (tmpl_radius * s) as f32]);
            }
        }
        Prim::Tube => {
            let npt = b.points.len() / 4;
            let starts: Vec<usize> = b.index.iter().map(|v| *v as usize).collect();
            for (pi, &s) in starts.iter().enumerate() {
                let e = if pi + 1 < starts.len() { starts[pi + 1] } else { npt };
                o.extend(bound(&b.points, s, e, true));
            }
        }
        Prim::Sheet => {
            for i in 0..b.count {
                let f = b.params[i * 4 + 2] as usize;
                let n = b.params[i * 4 + 3] as usize;
                o.extend(bound(&b.points, f, f + n, false));
            }
        }
    }
    o
}

fn bound(pts: &[f32], s: usize, e: usize, with_r: bool) -> [f32; 4] {
    let mut lo = [f32::MAX; 3];
    let mut hi = [f32::MIN; 3];
    let mut rmax = 0.0f32;
    for i in s..e {
        for c in 0..3 {
            lo[c] = lo[c].min(pts[i * 4 + c]);
            hi[c] = hi[c].max(pts[i * 4 + c]);
        }
        if with_r {
            rmax = rmax.max(pts[i * 4 + 3]);
        }
    }
    let c = [(lo[0] + hi[0]) * 0.5, (lo[1] + hi[1]) * 0.5, (lo[2] + hi[2]) * 0.5];
    let h = ((hi[0] - lo[0]).powi(2) + (hi[1] - lo[1]).powi(2) + (hi[2] - lo[2]).powi(2)).sqrt() * 0.5 + rmax;
    [c[0], c[1], c[2], h]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gen::batch::Tier;
    #[test]
    fn tube_prism_counts_and_radius() {
        let mut b = Batch::new(Prim::Tube, None, Tier::Illustrative, "human", None);
        b.count = 1;
        b.params = vec![2.0, 0.0, 0.0, 0.0];
        b.points = vec![0.0, 0.0, 0.0, 0.5, 1.0, 0.0, 0.0, 0.5, 2.0, 0.0, 0.0, 0.5];
        b.index = vec![0];
        let (v, i) = expand_tubes(&b);
        assert_eq!(v.len(), 3 * TUBE_SIDES * VSTRIDE);
        assert_eq!(i.len(), 2 * TUBE_SIDES * 6);
        for k in 0..3 * TUBE_SIDES {
            let (y, z) = (v[k * VSTRIDE + 1] as f64, v[k * VSTRIDE + 2] as f64);
            assert!(((y * y + z * z).sqrt() - 0.5).abs() < 1e-6);
            assert_eq!(v[k * VSTRIDE + 6], 2.0);
        }
    }
    #[test]
    fn tube_uturn_keeps_full_radius_without_twist() {
        // 180-deg semicircular U-turn in the XY plane (which passes directly through the initial normal axis)
        let mut b = Batch::new(Prim::Tube, None, Tier::Illustrative, "human", None);
        b.count = 1;
        b.params = vec![50.0, 0.0, 0.0, 0.0];
        let mut pts = vec![];
        let r_turn = 10.0f32;
        let r_tube = 2.0f32;
        pts.extend_from_slice(&[0.0, r_turn, 0.0, r_tube, 10.0, r_turn, 0.0, r_tube]);
        for m in 1..8 {
            let th = std::f64::consts::PI * m as f64 / 8.0;
            pts.extend_from_slice(&[10.0 + r_turn * th.sin() as f32, r_turn * th.cos() as f32, 0.0, r_tube]);
        }
        pts.extend_from_slice(&[10.0, -r_turn, 0.0, r_tube, 0.0, -r_turn, 0.0, r_tube]);
        b.points = pts;
        b.index = vec![0];
        let (v, idx) = expand_tubes(&b);
        let nrings = b.points.len() / 4;
        assert_eq!(v.len(), nrings * TUBE_SIDES * VSTRIDE);
        assert_eq!(idx.len(), (nrings - 1) * TUBE_SIDES * 6);
        // Every vertex must sit at distance r_tube from its ring centre, and no ring may twist > 30 deg relative to previous
        for ri in 0..nrings {
            let cx = b.points[ri * 4] as f64;
            let cy = b.points[ri * 4 + 1] as f64;
            let cz = b.points[ri * 4 + 2] as f64;
            for k in 0..TUBE_SIDES {
                let off = (ri * TUBE_SIDES + k) * VSTRIDE;
                let dx = v[off] as f64 - cx;
                let dy = v[off + 1] as f64 - cy;
                let dz = v[off + 2] as f64 - cz;
                let d = (dx * dx + dy * dy + dz * dz).sqrt();
                assert!((d - r_tube as f64).abs() < 1e-4, "ring {ri} vertex {k} radius {d}");
            }
            if ri > 0 {
                let o0 = (ri - 1) * TUBE_SIDES * VSTRIDE;
                let o1 = ri * TUBE_SIDES * VSTRIDE;
                let dot_n = v[o0 + 3] as f64 * v[o1 + 3] as f64
                    + v[o0 + 4] as f64 * v[o1 + 4] as f64
                    + v[o0 + 5] as f64 * v[o1 + 5] as f64;
                assert!(dot_n > 0.85, "ring {ri} twisted sharply (dot={dot_n})");
            }
        }
    }
    #[test]
    fn tube_sides_follow_screen_thickness() {
        // 1 um pixels: a 1 um capillary keeps the minimum, a 100 um osteon and a 500 um fascicle get many more
        assert_eq!(tube_sides_for(1e-6, 1e-6, 6), 6);
        let osteon = tube_sides_for(1e-4, 1e-6, 6);
        assert!(osteon >= 30 && osteon % 2 == 0, "{osteon}");
        assert_eq!(tube_sides_for(5e-4, 1e-6, 6), TUBE_SIDES_MAX);
        assert!(tube_sides_for(3e-5, 1e-6, 6) < osteon);
        // the outline stays within TUBE_ERR_PX of the circle below the cap
        for r_px in [10.0f64, 40.0, 150.0, 400.0] {
            let n = tube_sides_for(r_px * 1e-6, 1e-6, 3) as f64;
            if n < TUBE_SIDES_MAX as f64 {
                assert!(r_px * (1.0 - (std::f64::consts::PI / n).cos()) <= TUBE_ERR_PX + 1e-9, "r_px {r_px} n {n}");
            }
        }
        // no pixel size: the minimum
        assert_eq!(tube_sides_for(1e-3, 0.0, 12), 12);
    }
    #[test]
    fn fibre_stripes_interpolate_forward_across_wraps_only_within_one_tube() {
        let mut b = Batch::new(Prim::Tube, None, Tier::Illustrative, "human", None);
        b.count = 4;
        b.index = vec![0, 3, 6, 9];
        b.params = vec![0.0; 16];
        for i in 0..12 {
            b.points.extend_from_slice(&[(i % 3) as f32, (i / 3) as f32, 0.0, 0.1]);
        }
        b.drug_xi = vec![-1020.5, -6.5, -16.5, -2.25, -12.25, -22.25,
                         0.0, 0.5, 0.9, -1.0, -1.0, -1.0];
        let mut expected = b.drug_xi.clone();
        expected[1] -= 1024.0;
        expected[2] -= 1024.0;
        for sides in [3, 8, 16] {
            let (verts, _) = expand_tubes_sides(&b, sides);
            assert_eq!(verts.len(), 12 * sides * VSTRIDE);
            for (i, vertex) in verts.chunks_exact(VSTRIDE).enumerate() {
                assert_eq!(vertex[7], expected[i / sides]);
            }
        }
    }

    #[test]
    fn tube_caps_close_both_ends_round() {
        let mut b = Batch::new(Prim::Tube, None, Tier::Illustrative, "human", None);
        b.count = 1;
        b.params = vec![2.0, 0.0, 0.0, 0.0];
        b.points = vec![0.0, 0.0, 0.0, 0.5, 1.0, 0.0, 0.0, 0.5, 2.0, 0.0, 0.0, 0.5];
        b.index = vec![0];
        b.tube_caps = vec![3];
        let px = 0.5 / 60.0; // radius 60 px
        let sides = tube_sides_for(0.5, px, 6);
        let nc = (sides / 6).max(2);
        let (v, i) = expand_tubes_lod(&b, 6, px, true);
        let nrings = 3 + 2 * nc;
        assert_eq!(v.len(), nrings * sides * VSTRIDE);
        assert_eq!(i.len(), (nrings - 1) * sides * 6);
        let x_min = (0..v.len() / VSTRIDE).map(|k| v[k * VSTRIDE] as f64).fold(f64::MAX, f64::min);
        let x_max = (0..v.len() / VSTRIDE).map(|k| v[k * VSTRIDE] as f64).fold(f64::MIN, f64::max);
        assert!((x_min + TUBE_CAP_H * 0.5).abs() < 1e-6 && (x_max - 2.0 - TUBE_CAP_H * 0.5).abs() < 1e-6, "{x_min} {x_max}");
        for k in 0..v.len() / VSTRIDE {
            let n = [v[k * VSTRIDE + 3] as f64, v[k * VSTRIDE + 4] as f64, v[k * VSTRIDE + 5] as f64];
            assert!(((n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt() - 1.0).abs() < 1e-5);
            // normals point away from the axis segment (outward everywhere, including the caps)
            let x = v[k * VSTRIDE] as f64;
            let q = [x - x.clamp(0.0, 2.0), v[k * VSTRIDE + 1] as f64, v[k * VSTRIDE + 2] as f64];
            assert!(n[0] * q[0] + n[1] * q[1] + n[2] * q[2] > 0.0, "vertex {k} normal points inward");
            assert_eq!(v[k * VSTRIDE + 6], 2.0);
        }
        // the poles: normals along -x and +x
        assert!((v[3] as f64 + 1.0).abs() < 1e-6);
        let last = v.len() / VSTRIDE - 1;
        assert!((v[last * VSTRIDE + 3] as f64 - 1.0).abs() < 1e-6);
        // per-polyline ends (Batch::tube_caps): only the end, then neither (fibre pieces at their joints)
        b.tube_caps = vec![2];
        let (ve, _) = expand_tubes_lod(&b, 6, px, true);
        assert_eq!(ve.len(), (3 + nc) * sides * VSTRIDE);
        let xs: Vec<f64> = (0..ve.len() / VSTRIDE).map(|k| ve[k * VSTRIDE] as f64).collect();
        assert!(xs.iter().cloned().fold(f64::MAX, f64::min).abs() < 1e-6, "the start stays open, flush with the first point");
        assert!((xs.iter().cloned().fold(f64::MIN, f64::max) - 2.0 - TUBE_CAP_H * 0.5).abs() < 1e-6);
        b.tube_caps = vec![0];
        let (vo, _) = expand_tubes_lod(&b, 6, px, true);
        assert_eq!(vo.len(), 3 * sides * VSTRIDE);
        // no list, or one that does not match the polylines: all ends open (pieces of a chain, other generators)
        for caps in [vec![], vec![3, 3]] {
            b.tube_caps = caps;
            let (vm, _) = expand_tubes_lod(&b, 6, px, true);
            assert_eq!(vm.len(), 3 * sides * VSTRIDE);
        }
        b.tube_caps = vec![3];
        // hair shafts keep open ends
        b.params[0] = 16.0;
        let (vh, _) = expand_tubes_lod(&b, 6, px, true);
        assert_eq!(vh.len(), 3 * sides * VSTRIDE);
    }
    #[test]
    fn sheet_prism_keeps_its_rim_crisp() {
        // a square prism cell: top fan from a slightly raised centre, side walls, bottom fan (the packed-cell layout)
        let mut b = Batch::new(Prim::Sheet, None, Tier::Illustrative, "human", None);
        let k = 4usize;
        let ring = [[1.0f32, 1.0], [-1.0, 1.0], [-1.0, -1.0], [1.0, -1.0]];
        let mut pts = vec![];
        for r in &ring {
            pts.extend_from_slice(&[r[0], r[1], 0.0, 0.0]);
        }
        for r in &ring {
            pts.extend_from_slice(&[r[0], r[1], -2.0, 0.0]);
        }
        pts.extend_from_slice(&[0.0, 0.0, 0.1, 0.0, 0.0, 0.0, -2.0, 0.0]);
        b.points = pts;
        let (ac, bc) = (2 * k as u32, 2 * k as u32 + 1);
        for e in 0..k as u32 {
            let (a0, a1) = (e, (e + 1) % k as u32);
            let (b0, b1) = (k as u32 + e, k as u32 + (e + 1) % k as u32);
            b.index.extend_from_slice(&[ac, a0, a1, bc, b1, b0, a0, b0, a1, a1, b0, b1]);
        }
        b.count = 1;
        b.params = vec![5.0, 0.0, 0.0, (2 * k + 2) as f32];
        let (v, i) = expand_sheets(&b);
        assert_eq!(i.len(), b.index.len());
        // every top-fan corner points up within the dome slope; no rim normal leans 45 degrees any more
        for t in i.chunks_exact(3).step_by(4) {
            for &c in t {
                let nz = v[c as usize * VSTRIDE + 5];
                assert!(nz > 0.99, "top corner normal z {nz}");
            }
        }
        for c in 0..v.len() / VSTRIDE {
            let n = &v[c * VSTRIDE + 3..c * VSTRIDE + 6];
            assert!(((n[0] * n[0] + n[1] * n[1] + n[2] * n[2]) - 1.0).abs() < 1e-5);
            assert_eq!(v[c * VSTRIDE + 6], 5.0);
        }
        // rim corners are split: top copy, side copy (sides meet at 90 degrees: split again), bottom copies
        assert!(v.len() / VSTRIDE > 2 * k + 2);
    }
    #[test]
    fn packed_prism_walls_round_and_keep_their_rim() {
        // a packed cell as recipe::packed builds it: a pentagon (corners 72 degrees apart: past the 50 degree crease
        // rule) padded to k = 8 corners by repeating its last corner, a low dome on top
        let mut b = Batch::new(Prim::Sheet, None, Tier::Illustrative, "human", None);
        b.sheet_prisms = true;
        let k = 8usize;
        let mut ring: Vec<[f32; 2]> = (0..5).map(|i| {
            let a = i as f32 * std::f32::consts::TAU / 5.0;
            [a.cos(), a.sin()]
        }).collect();
        while ring.len() < k {
            let l = *ring.last().unwrap();
            ring.push(l);
        }
        let mut pts = vec![];
        for r in &ring {
            pts.extend_from_slice(&[r[0], r[1], 0.0, 0.0]);
        }
        for r in &ring {
            pts.extend_from_slice(&[r[0], r[1], -2.0, 0.0]);
        }
        pts.extend_from_slice(&[0.0, 0.0, 0.1, 0.0, 0.0, 0.0, -2.0, 0.0]);
        b.points = pts;
        let (ac, bc) = (2 * k as u32, 2 * k as u32 + 1);
        for e in 0..k as u32 {
            let (a0, a1) = (e, (e + 1) % k as u32);
            let (b0, b1) = (k as u32 + e, k as u32 + (e + 1) % k as u32);
            b.index.extend_from_slice(&[ac, a0, a1, bc, b1, b0, a0, b0, a1, a1, b0, b1]);
        }
        b.count = 1;
        b.params = vec![5.0, 0.0, 0.0, (2 * k + 2) as f32];
        let (v, i) = expand_sheets(&b);
        assert_eq!(i.len(), b.index.len());
        let nrm = |c: u32| [v[c as usize * VSTRIDE + 3], v[c as usize * VSTRIDE + 4], v[c as usize * VSTRIDE + 5]];
        let pos = |c: u32| [v[c as usize * VSTRIDE], v[c as usize * VSTRIDE + 1], v[c as usize * VSTRIDE + 2]];
        let key = |q: [f32; 3]| [(q[0] * 1e4).round() as i32, (q[1] * 1e4).round() as i32, (q[2] * 1e4).round() as i32];
        let mut wall: std::collections::HashMap<[i32; 3], Vec<[f32; 3]>> = std::collections::HashMap::new();
        let mut top: std::collections::HashMap<[i32; 3], [f32; 3]> = std::collections::HashMap::new();
        for (fi, t) in i.chunks_exact(3).enumerate() {
            for &c in t {
                let n = nrm(c);
                assert!(((n[0] * n[0] + n[1] * n[1] + n[2] * n[2]) - 1.0).abs() < 1e-5);
                match fi % 4 {
                    // the top: a smooth low dome
                    0 => {
                        assert!(n[2] > 0.99, "top normal {n:?}");
                        top.insert(key(pos(c)), n);
                    }
                    // the base: flat
                    1 => assert!(n[2] < -0.9999, "base normal {n:?}"),
                    // the walls: level, one normal per corner (the walls round past the corner, repeated or not)
                    _ => {
                        assert!(n[2].abs() < 1e-5, "wall normal {n:?}");
                        wall.entry(key(pos(c))).or_default().push(n);
                    }
                }
            }
        }
        assert_eq!(wall.len(), 10, "5 corners, top and base");
        for (q, ns) in &wall {
            for n in ns {
                let d = n[0] * ns[0][0] + n[1] * ns[0][1] + n[2] * ns[0][2];
                assert!(d > 0.9999, "walls disagree at {q:?}: {n:?} vs {:?}", ns[0]);
            }
            // the corner's bisector: points straight out from the cell's axis
            let r = [q[0] as f32, q[1] as f32];
            let l = (r[0] * r[0] + r[1] * r[1]).sqrt();
            assert!((ns[0][0] * r[0] + ns[0][1] * r[1]) / l > 0.999, "corner normal {:?} at {q:?}", ns[0]);
            // the rim stays an edge: the top's normal there is far from the wall's
            if let Some(tn) = top.get(q) {
                assert!(tn[0] * ns[0][0] + tn[1] * ns[0][1] + tn[2] * ns[0][2] < 0.2);
            }
        }
        // without the flag the same cell keeps the angle rule: walls 72 degrees apart split at their corner
        b.sheet_prisms = false;
        let (v2, _) = expand_sheets(&b);
        assert!(v2.len() / VSTRIDE > v.len() / VSTRIDE);
    }
    #[test]
    fn sheet_normals_unit() {
        let mut b = Batch::new(Prim::Sheet, None, Tier::Illustrative, "human", None);
        b.count = 1;
        b.params = vec![1.0, 0.0, 0.0, 4.0];
        b.points = vec![0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0];
        b.index = vec![0, 1, 2, 1, 3, 2];
        let (v, _) = expand_sheets(&b);
        // the two triangles face opposite ways (a fold): the shared corners get one copy per side
        assert_eq!(v.len(), 6 * VSTRIDE);
        for c in 0..v.len() / VSTRIDE {
            let n = &v[c * VSTRIDE + 3..c * VSTRIDE + 6];
            assert!(((n[0] * n[0] + n[1] * n[1] + n[2] * n[2]) - 1.0).abs() < 1e-6);
            assert!(n[2].abs() > 0.999, "a fold corner keeps its own face's normal");
        }
    }
}
