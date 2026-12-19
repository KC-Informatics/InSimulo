//! f64 vector / matrix maths. World positions are f64 metres; only camera-relative, scaled values go to f32.
use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub};

#[derive(Copy, Clone, Debug, PartialEq, Default)]
pub struct V3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

#[inline]
pub const fn v3(x: f64, y: f64, z: f64) -> V3 {
    V3 { x, y, z }
}

impl V3 {
    pub const ZERO: V3 = v3(0.0, 0.0, 0.0);
    #[inline]
    pub fn dot(self, o: V3) -> f64 {
        self.x * o.x + self.y * o.y + self.z * o.z
    }
    #[inline]
    pub fn cross(self, o: V3) -> V3 {
        v3(
            self.y * o.z - self.z * o.y,
            self.z * o.x - self.x * o.z,
            self.x * o.y - self.y * o.x,
        )
    }
    #[inline]
    pub fn len(self) -> f64 {
        self.dot(self).sqrt()
    }
    #[inline]
    pub fn len2(self) -> f64 {
        self.dot(self)
    }
    #[inline]
    pub fn norm(self) -> V3 {
        let l = self.len();
        if l > 0.0 {
            self / l
        } else {
            self
        }
    }
    #[inline]
    pub fn lerp(self, o: V3, t: f64) -> V3 {
        self + (o - self) * t
    }
    pub fn arr(self) -> [f64; 3] {
        [self.x, self.y, self.z]
    }
}
impl Add for V3 {
    type Output = V3;
    #[inline]
    fn add(self, o: V3) -> V3 {
        v3(self.x + o.x, self.y + o.y, self.z + o.z)
    }
}
impl AddAssign for V3 {
    #[inline]
    fn add_assign(&mut self, o: V3) {
        *self = *self + o;
    }
}
impl Sub for V3 {
    type Output = V3;
    #[inline]
    fn sub(self, o: V3) -> V3 {
        v3(self.x - o.x, self.y - o.y, self.z - o.z)
    }
}
impl Mul<f64> for V3 {
    type Output = V3;
    #[inline]
    fn mul(self, s: f64) -> V3 {
        v3(self.x * s, self.y * s, self.z * s)
    }
}
impl Div<f64> for V3 {
    type Output = V3;
    #[inline]
    fn div(self, s: f64) -> V3 {
        v3(self.x / s, self.y / s, self.z / s)
    }
}
impl Neg for V3 {
    type Output = V3;
    #[inline]
    fn neg(self) -> V3 {
        v3(-self.x, -self.y, -self.z)
    }
}

/// Column-major 4x4 matrix, m[col*4 + row] (same layout WGSL expects).
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct Mat4(pub [f64; 16]);

impl Mat4 {
    pub const IDENTITY: Mat4 = Mat4([
        1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0,
    ]);
    pub fn mul(&self, o: &Mat4) -> Mat4 {
        let mut r = [0.0; 16];
        for c in 0..4 {
            for row in 0..4 {
                let mut s = 0.0;
                for k in 0..4 {
                    s += self.0[k * 4 + row] * o.0[c * 4 + k];
                }
                r[c * 4 + row] = s;
            }
        }
        Mat4(r)
    }
    /// Transform a point (w = 1) and return homogeneous clip coords.
    pub fn transform4(&self, p: V3) -> [f64; 4] {
        let m = &self.0;
        [
            m[0] * p.x + m[4] * p.y + m[8] * p.z + m[12],
            m[1] * p.x + m[5] * p.y + m[9] * p.z + m[13],
            m[2] * p.x + m[6] * p.y + m[10] * p.z + m[14],
            m[3] * p.x + m[7] * p.y + m[11] * p.z + m[15],
        ]
    }
    pub fn to_f32(&self) -> [f32; 16] {
        let mut o = [0f32; 16];
        for i in 0..16 {
            o[i] = self.0[i] as f32;
        }
        o
    }
    /// Reversed-Z perspective, right-handed view space (camera looks down -Z), WebGPU clip (z in [0,1],
    /// 1 at near, 0 at far).
    pub fn perspective_reversed_z(fovy: f64, aspect: f64, near: f64, far: f64) -> Mat4 {
        let f = 1.0 / (fovy * 0.5).tan();
        let mut m = [0.0; 16];
        m[0] = f / aspect;
        m[5] = f;
        // z_clip = (near*far/(far-near)) * ... derived for reversed depth: depth = near*(far - z)/(z*(far-near))? use
        // standard: z_ndc = near*(far + zv)/(zv*(far-near)) with zv negative distance. Write as A*zv + B over w=-zv.
        m[10] = near / (far - near);
        m[14] = near * far / (far - near);
        m[11] = -1.0;
        Mat4(m)
    }
}

/// Orthonormal camera basis from yaw / pitch. yaw = rotation about +Y (0 looks toward -Z, i.e. from the front the camera
/// sits at +Z looking back at the body), pitch positive = camera above looking down.
#[derive(Copy, Clone, Debug)]
pub struct Basis {
    pub right: V3,
    pub up: V3,
    pub forward: V3,
}

/// `yaw = 0, pitch = 0` -> camera in front of the body (at +Z) looking toward -Z. forward = direction camera looks.
pub fn basis_from_angles(yaw: f64, pitch: f64) -> Basis {
    let (sy, cy) = yaw.sin_cos();
    let (sp, cp) = pitch.sin_cos();
    // direction from focus to camera: dir_to_cam = (sy*cp, sp, cy*cp)
    let to_cam = v3(sy * cp, sp, cy * cp);
    let forward = -to_cam;
    let right = v3(cy, 0.0, -sy); // horizontal, independent of pitch
    let up = right.cross(forward).norm();
    // right x forward gives up for a right-handed set where right=+X,forward=-Z: (1,0,0)x(0,0,-1) = (0*-1-0*0, 0*0-1*-1,0)=(0,1,0)
    Basis { right, up, forward }
}

/// Rotation quaternion (x, y, z, w) -> three column axes.
pub fn quat_axes(q: [f32; 4]) -> [[f64; 3]; 3] {
    let (x, y, z, w) = (q[0] as f64, q[1] as f64, q[2] as f64, q[3] as f64);
    [
        [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y + z * w), 2.0 * (x * z - y * w)],
        [2.0 * (x * y - z * w), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z + x * w)],
        [2.0 * (x * z + y * w), 2.0 * (y * z - x * w), 1.0 - 2.0 * (x * x + y * y)],
    ]
}

pub fn smoothstep(e0: f64, e1: f64, x: f64) -> f64 {
    let t = ((x - e0) / (e1 - e0)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn basis_is_orthonormal_right_handed() {
        for &(y, p) in &[(0.0, 0.0), (1.0, 0.4), (-2.5, -1.2), (3.0, 1.5)] {
            let b = basis_from_angles(y, p);
            assert!((b.right.len() - 1.0).abs() < 1e-12);
            assert!((b.up.len() - 1.0).abs() < 1e-12);
            assert!((b.forward.len() - 1.0).abs() < 1e-12);
            assert!(b.right.dot(b.up).abs() < 1e-12);
            assert!(b.right.dot(b.forward).abs() < 1e-12);
            assert!(b.up.dot(b.forward).abs() < 1e-12);
            assert!((b.right.cross(b.up) - (-b.forward)).len() < 1e-12);
        }
        let b = basis_from_angles(0.0, 0.0);
        assert!((b.right - v3(1.0, 0.0, 0.0)).len() < 1e-12);
        assert!((b.up - v3(0.0, 1.0, 0.0)).len() < 1e-12);
        assert!((b.forward - v3(0.0, 0.0, -1.0)).len() < 1e-12);
    }
    #[test]
    fn reversed_z_maps_near_to_one_far_to_zero() {
        let m = Mat4::perspective_reversed_z(0.8, 1.7, 0.01, 100.0);
        let n = m.transform4(v3(0.0, 0.0, -0.01));
        let f = m.transform4(v3(0.0, 0.0, -100.0));
        assert!((n[2] / n[3] - 1.0).abs() < 1e-9, "near {}", n[2] / n[3]);
        assert!((f[2] / f[3]).abs() < 1e-9, "far {}", f[2] / f[3]);
    }
    #[test]
    fn quat_identity() {
        let a = quat_axes([0.0, 0.0, 0.0, 1.0]);
        assert_eq!(a[0], [1.0, 0.0, 0.0]);
        assert_eq!(a[1], [0.0, 1.0, 0.0]);
        assert_eq!(a[2], [0.0, 0.0, 1.0]);
    }
}
