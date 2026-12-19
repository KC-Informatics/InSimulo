//! Unit shape meshes for the instanced renderer. All shapes are centred at the origin and fit the unit box, so an
//! instance scales them by its half-axes: sphere radius 1, cube +-1, cylinder radius 1 / half-height 1 along Y,
//! octahedron |x|+|y|+|z| = 1. Counter-clockwise front faces, outward normals.

#[derive(Clone, Default)]
pub struct Mesh {
    /// interleaved position (3) + normal (3)
    pub verts: Vec<[f32; 6]>,
    pub idx: Vec<u16>,
}

impl Mesh {
    fn v(&mut self, p: [f32; 3], n: [f32; 3]) -> u16 {
        self.verts.push([p[0], p[1], p[2], n[0], n[1], n[2]]);
        (self.verts.len() - 1) as u16
    }
    fn tri(&mut self, a: u16, b: u16, c: u16) {
        self.idx.extend_from_slice(&[a, b, c]);
    }
    pub fn tri_count(&self) -> usize {
        self.idx.len() / 3
    }
}

pub fn sphere(rings: usize, segs: usize) -> Mesh {
    let mut m = Mesh::default();
    for i in 0..=rings {
        let th = std::f32::consts::PI * i as f32 / rings as f32;
        for j in 0..=segs {
            let ph = std::f32::consts::TAU * j as f32 / segs as f32;
            let p = [th.sin() * ph.cos(), th.cos(), th.sin() * ph.sin()];
            m.v(p, p);
        }
    }
    let w = (segs + 1) as u16;
    for i in 0..rings as u16 {
        for j in 0..segs as u16 {
            let a = i * w + j;
            let (b, c, d) = (a + 1, a + w, a + w + 1);
            if i != 0 {
                m.tri(a, b, c);
            }
            if i as usize != rings - 1 {
                m.tri(b, d, c);
            }
        }
    }
    m
}

/// Icosphere with `sub` subdivisions (0 -> 20 triangles, 1 -> 80).
pub fn icosphere(sub: usize) -> Mesh {
    let t = (1.0 + 5f32.sqrt()) / 2.0;
    let mut p: Vec<[f32; 3]> = vec![
        [-1.0, t, 0.0], [1.0, t, 0.0], [-1.0, -t, 0.0], [1.0, -t, 0.0],
        [0.0, -1.0, t], [0.0, 1.0, t], [0.0, -1.0, -t], [0.0, 1.0, -t],
        [t, 0.0, -1.0], [t, 0.0, 1.0], [-t, 0.0, -1.0], [-t, 0.0, 1.0],
    ];
    let mut f: Vec<[usize; 3]> = vec![
        [0, 11, 5], [0, 5, 1], [0, 1, 7], [0, 7, 10], [0, 10, 11], [1, 5, 9], [5, 11, 4], [11, 10, 2], [10, 7, 6], [7, 1, 8],
        [3, 9, 4], [3, 4, 2], [3, 2, 6], [3, 6, 8], [3, 8, 9], [4, 9, 5], [2, 4, 11], [6, 2, 10], [8, 6, 7], [9, 8, 1],
    ];
    let norm = |v: [f32; 3]| {
        let l = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        [v[0] / l, v[1] / l, v[2] / l]
    };
    for q in p.iter_mut() {
        *q = norm(*q);
    }
    for _ in 0..sub {
        let mut nf = vec![];
        for tri in &f {
            let mid = |a: usize, b: usize, p: &mut Vec<[f32; 3]>| {
                let m = norm([(p[a][0] + p[b][0]) / 2.0, (p[a][1] + p[b][1]) / 2.0, (p[a][2] + p[b][2]) / 2.0]);
                p.push(m);
                p.len() - 1
            };
            let (a, b, c) = (tri[0], tri[1], tri[2]);
            let ab = mid(a, b, &mut p);
            let bc = mid(b, c, &mut p);
            let ca = mid(c, a, &mut p);
            nf.extend_from_slice(&[[a, ab, ca], [b, bc, ab], [c, ca, bc], [ab, bc, ca]]);
        }
        f = nf;
    }
    let mut m = Mesh::default();
    for tri in f {
        let ids: Vec<u16> = tri.iter().map(|&i| m.v(p[i], p[i])).collect();
        m.tri(ids[0], ids[1], ids[2]);
    }
    m
}

pub fn cube() -> Mesh {
    let mut m = Mesh::default();
    let faces: [([f32; 3], [f32; 3], [f32; 3]); 6] = [
        ([1.0, 0.0, 0.0], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]),
        ([-1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]),
        ([0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]),
        ([0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
        ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        ([0.0, 0.0, -1.0], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
    ];
    for (n, u, v) in faces {
        let c = |a: f32, b: f32| [n[0] + u[0] * a + v[0] * b, n[1] + u[1] * a + v[1] * b, n[2] + u[2] * a + v[2] * b];
        let i0 = m.v(c(-1.0, -1.0), n);
        let i1 = m.v(c(1.0, -1.0), n);
        let i2 = m.v(c(1.0, 1.0), n);
        let i3 = m.v(c(-1.0, 1.0), n);
        m.tri(i0, i1, i2);
        m.tri(i0, i2, i3);
    }
    m
}

pub fn cylinder(segs: usize) -> Mesh {
    let mut m = Mesh::default();
    for j in 0..=segs {
        let a = std::f32::consts::TAU * j as f32 / segs as f32;
        let (c, s) = (a.cos(), a.sin());
        m.v([c, -1.0, s], [c, 0.0, s]);
        m.v([c, 1.0, s], [c, 0.0, s]);
    }
    for j in 0..segs as u16 {
        let (b0, t0, b1, t1) = (2 * j, 2 * j + 1, 2 * j + 2, 2 * j + 3);
        m.tri(b0, t1, b1);
        m.tri(b0, t0, t1);
    }
    for (y, ny) in [(1.0f32, 1.0f32), (-1.0, -1.0)] {
        let c = m.v([0.0, y, 0.0], [0.0, ny, 0.0]);
        let first = m.verts.len() as u16;
        for j in 0..=segs {
            let a = std::f32::consts::TAU * j as f32 / segs as f32;
            m.v([a.cos(), y, a.sin()], [0.0, ny, 0.0]);
        }
        for j in 0..segs as u16 {
            if ny > 0.0 {
                m.tri(c, first + j + 1, first + j);
            } else {
                m.tri(c, first + j, first + j + 1);
            }
        }
    }
    m
}

pub fn octahedron() -> Mesh {
    let mut m = Mesh::default();
    for sx in [1.0f32, -1.0] {
        for sy in [1.0f32, -1.0] {
            for sz in [1.0f32, -1.0] {
                let l = 3f32.sqrt();
                let n = [sx / l, sy / l, sz / l];
                let (a, b, c) = ([sx, 0.0, 0.0], [0.0, sy, 0.0], [0.0, 0.0, sz]);
                let (ia, ib, ic) = (m.v(a, n), m.v(b, n), m.v(c, n));
                // orientation depends on the sign product
                if sx * sy * sz > 0.0 {
                    m.tri(ia, ib, ic);
                } else {
                    m.tri(ia, ic, ib);
                }
            }
        }
    }
    m
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every triangle's geometric normal agrees with the stored vertex normals (outward, CCW).
    fn check(m: &Mesh, name: &str) {
        assert!(!m.idx.is_empty());
        assert!(m.idx.iter().all(|&i| (i as usize) < m.verts.len()));
        for t in m.idx.chunks(3) {
            let (a, b, c) = (m.verts[t[0] as usize], m.verts[t[1] as usize], m.verts[t[2] as usize]);
            let e1 = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
            let e2 = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
            let n = [e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2], e1[0] * e2[1] - e1[1] * e2[0]];
            let area2 = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
            assert!(area2 > 1e-9, "{name}: degenerate triangle");
            let sn = [a[3] + b[3] + c[3], a[4] + b[4] + c[4], a[5] + b[5] + c[5]];
            let dot = n[0] * sn[0] + n[1] * sn[1] + n[2] * sn[2];
            assert!(dot > 0.0, "{name}: triangle faces inward ({dot})");
        }
    }

    #[test]
    fn all_meshes_have_outward_ccw_triangles() {
        check(&sphere(12, 20), "sphere");
        check(&icosphere(0), "ico0");
        check(&icosphere(1), "ico1");
        check(&cube(), "cube");
        check(&cylinder(20), "cylinder");
        check(&octahedron(), "octa");
        assert_eq!(icosphere(1).tri_count(), 80);
        assert_eq!(cube().tri_count(), 12);
        assert_eq!(octahedron().tri_count(), 8);
    }

    #[test]
    fn meshes_match_the_pick_shapes() {
        for v in &cube().verts {
            assert!(v[0].abs() <= 1.0 && v[1].abs() <= 1.0 && v[2].abs() <= 1.0);
        }
        for v in &octahedron().verts {
            assert!((v[0].abs() + v[1].abs() + v[2].abs() - 1.0).abs() < 1e-6);
        }
        for v in &cylinder(20).verts {
            assert!(v[1].abs() <= 1.0 && (v[0] * v[0] + v[2] * v[2]).sqrt() <= 1.0 + 1e-6);
        }
        for v in &sphere(12, 20).verts {
            assert!(((v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt() - 1.0).abs() < 1e-5);
        }
    }
}
