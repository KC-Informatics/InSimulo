//! Subject switching: keep the body-relative position. A point is described by its height fraction and its x/z offset
//! from the body-box centre, both in units of the body height, so a point in the heart of the 1.57 m female maps to the
//! heart of the 1.75 m male (same relative height, offsets scaled) and the screen width scales with the body.

use crate::camera::CameraState;
use crate::math::{v3, V3};

#[derive(Copy, Clone, Debug)]
pub struct BodyBox {
    pub min: V3,
    pub max: V3,
}

impl BodyBox {
    pub fn height(&self) -> f64 {
        (self.max.y - self.min.y).max(1e-6)
    }
    pub fn centre_xz(&self) -> (f64, f64) {
        ((self.min.x + self.max.x) * 0.5, (self.min.z + self.max.z) * 0.5)
    }
    /// Home view focus: box centre.
    pub fn centre(&self) -> V3 {
        (self.min + self.max) * 0.5
    }
    pub fn width(&self) -> f64 {
        (self.max.x - self.min.x).max(1e-6)
    }
}

/// Scale factor from `a` to `b` (height ratio).
pub fn scale(a: &BodyBox, b: &BodyBox) -> f64 {
    b.height() / a.height()
}

pub fn map_point(p: V3, a: &BodyBox, b: &BodyBox) -> V3 {
    let s = scale(a, b);
    let (ax, az) = a.centre_xz();
    let (bx, bz) = b.centre_xz();
    v3(bx + (p.x - ax) * s, b.min.y + (p.y - a.min.y) * s, bz + (p.z - az) * s)
}

pub fn map_state(c: &CameraState, a: &BodyBox, b: &BodyBox) -> CameraState {
    let s = scale(a, b);
    CameraState::new(map_point(c.focus, a, b), c.yaw, c.pitch, c.w() * s)
}

/// The default whole-body view: focus the body centre, fit the height (with margin) and the width.
pub fn home_state(b: &BodyBox, aspect: f64) -> CameraState {
    let w = (1.30 * b.height() * aspect).max(1.05 * b.width());
    CameraState::new(b.centre(), 0.0, 0.0, w)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bx(h: f64, w: f64) -> BodyBox {
        BodyBox { min: v3(-w / 2.0 + 0.01, 0.0, -0.1), max: v3(w / 2.0 + 0.01, h, 0.12) }
    }

    #[test]
    fn heights_map_by_fraction_and_roundtrip() {
        let (f, m) = (bx(1.57, 0.8), bx(1.75, 0.9));
        let p = v3(0.1, 1.2, 0.03);
        let q = map_point(p, &f, &m);
        assert!(((q.y / m.height()) - (p.y / f.height())).abs() < 1e-12);
        let r = map_point(q, &m, &f);
        assert!((r - p).len() < 1e-12);
        // box floor and top land on the other box's floor and top
        assert!((map_point(v3(0.0, 0.0, 0.0), &f, &m).y - 0.0).abs() < 1e-12);
        assert!((map_point(v3(0.0, 1.57, 0.0), &f, &m).y - 1.75).abs() < 1e-12);
    }

    #[test]
    fn state_scales_zoom_with_body_and_keeps_orientation() {
        let (f, m) = (bx(1.57, 0.8), bx(1.75, 0.9));
        let c = CameraState::new(v3(0.05, 1.25, 0.03), 0.4, 0.2, 0.05);
        let d = map_state(&c, &f, &m);
        assert!((d.w() / c.w() - 1.75 / 1.57).abs() < 1e-9);
        assert_eq!((d.yaw, d.pitch), (c.yaw, c.pitch));
    }

    #[test]
    fn home_fits_the_whole_body_in_view() {
        let b = bx(1.75, 0.9);
        let h = home_state(&b, 16.0 / 9.0);
        // visible height at the focus = W / aspect >= body height
        assert!(h.w() / (16.0 / 9.0) >= b.height());
        // portrait window: width limited
        let h2 = home_state(&b, 0.5);
        assert!(h2.w() >= b.width());
    }
}
