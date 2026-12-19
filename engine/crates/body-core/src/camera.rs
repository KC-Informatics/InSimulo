//! Orbit camera: f64 focus, yaw, pitch and log-space zoom, critically damped smoothing (frame-rate independent),
//! zoom toward the cursor, grab-and-pan, fly-to, keyboard pan.

use crate::flyto::Flight;
use crate::math::{basis_from_angles, v3, Basis, Mat4, V3};
use crate::scales::{W_MAX, W_MIN};

pub const FOV_Y: f64 = std::f64::consts::FRAC_PI_4; // 45 degrees vertical
/// Smoothing: mean delay of the critically damped response is 2/omega = 120 ms.
pub const OMEGA: f64 = 2.0 / 0.12;
/// One wheel notch scales the visible width by this.
pub const NOTCH: f64 = 0.8;
pub const PITCH_LIMIT: f64 = 1.5;

thread_local! {
    /// Rotation applied to every camera basis (None = none). The body seated on the bike is drawn in its trunk's frame
    /// (organs stay where they are); this turns the view by the inverse of the trunk's lean so the world (floor, bike)
    /// stays level on screen. Set by the viewer while posed; tests and the standing body never set it.
    static VIEW_TILT: std::cell::Cell<Option<[[f64; 3]; 3]>> = const { std::cell::Cell::new(None) };
}

/// Set (Some(rotation rows)) or clear the view tilt (see `VIEW_TILT`).
pub fn set_view_tilt(m: Option<[[f64; 3]; 3]>) {
    VIEW_TILT.with(|t| t.set(m));
}

#[derive(Copy, Clone, Debug, PartialEq)]
pub struct CameraState {
    pub focus: V3,
    pub yaw: f64,
    pub pitch: f64,
    /// log10 of the screen width W (metres across the viewport at the focus point).
    pub log_w: f64,
}

impl CameraState {
    pub fn new(focus: V3, yaw: f64, pitch: f64, w: f64) -> Self {
        CameraState { focus, yaw, pitch, log_w: w.clamp(W_MIN, W_MAX).log10() }
    }
    pub fn w(&self) -> f64 {
        10f64.powf(self.log_w)
    }
    pub fn tan_half_y(&self) -> f64 {
        (FOV_Y * 0.5).tan()
    }
    /// Distance from camera to focus: W = 2 d tan(fovy/2) * aspect.
    pub fn distance(&self, aspect: f64) -> f64 {
        self.w() / (2.0 * self.tan_half_y() * aspect)
    }
    pub fn basis(&self) -> Basis {
        let b = basis_from_angles(self.yaw, self.pitch);
        match VIEW_TILT.with(|t| t.get()) {
            None => b,
            Some(m) => {
                let r = |v: V3| v3(m[0][0] * v.x + m[0][1] * v.y + m[0][2] * v.z, m[1][0] * v.x + m[1][1] * v.y + m[1][2] * v.z, m[2][0] * v.x + m[2][1] * v.y + m[2][2] * v.z);
                Basis { right: r(b.right), up: r(b.up), forward: r(b.forward) }
            }
        }
    }
    pub fn position(&self, aspect: f64) -> V3 {
        self.focus - self.basis().forward * self.distance(aspect)
    }
    /// Ray through NDC point (nx right, ny up, both -1..1). Returns (origin, unit direction).
    pub fn ray(&self, aspect: f64, nx: f64, ny: f64) -> (V3, V3) {
        let b = self.basis();
        let ty = self.tan_half_y();
        let tx = ty * aspect;
        let d = (b.forward + b.right * (nx * tx) + b.up * (ny * ty)).norm();
        (self.position(aspect), d)
    }
    /// Forward depth of world point p in front of the camera.
    pub fn depth_of(&self, aspect: f64, p: V3) -> f64 {
        (p - self.position(aspect)).dot(self.basis().forward)
    }
    /// Project a world point to NDC (x, y) using exact f64 maths.
    pub fn project_ndc(&self, aspect: f64, p: V3) -> Option<(f64, f64)> {
        let b = self.basis();
        let rel = p - self.position(aspect);
        let z = rel.dot(b.forward);
        if z <= 0.0 {
            return None;
        }
        let ty = self.tan_half_y();
        Some((rel.dot(b.right) / (z * ty * aspect), rel.dot(b.up) / (z * ty)))
    }
    pub fn clamp(&mut self) {
        self.log_w = self.log_w.clamp(W_MIN.log10(), W_MAX.log10());
        self.pitch = self.pitch.clamp(-PITCH_LIMIT, PITCH_LIMIT);
    }

    /// Everything the renderer needs, in camera-relative, d-scaled units: origin = focus, 1 unit = d (distance).
    pub fn frame(&self, aspect: f64, scene_far_bound: Option<f64>) -> Frame {
        let d = self.distance(aspect);
        let b = self.basis();
        // Camera sits one unit behind the focus. view = R * T(-cam), R rows = (right, up, -forward).
        let cam = -b.forward; // render units
        let (r, u, f) = (b.right, b.up, b.forward);
        let tr = |a: V3| -a.dot(cam);
        let view = Mat4([
            r.x, u.x, -f.x, 0.0, //
            r.y, u.y, -f.y, 0.0, //
            r.z, u.z, -f.z, 0.0, //
            tr(r), tr(u), tr(-f), 1.0,
        ]);
        let near = 1.0 / 200.0;
        let mut far = 200.0;
        if let Some(b) = scene_far_bound {
            far = (b / d + 1.0).clamp(2.0, 200.0);
        }
        let proj = Mat4::perspective_reversed_z(FOV_Y, aspect, near, far);
        Frame { d, near, far, aspect, view_proj: proj.mul(&view), focus: self.focus, cam_dir: f }
    }
}

#[derive(Copy, Clone, Debug)]
pub struct Frame {
    /// Distance camera-focus in metres; render units are metres / d.
    pub d: f64,
    pub near: f64,
    pub far: f64,
    pub aspect: f64,
    pub view_proj: Mat4,
    pub focus: V3,
    pub cam_dir: V3,
}

impl Frame {
    /// World (f64 metres) -> render space (f32), relative to the focus and scaled by 1/d. This is exactly the quantity
    /// the GPU instance data holds.
    pub fn to_render(&self, p: V3) -> [f32; 3] {
        let r = (p - self.focus) / self.d;
        [r.x as f32, r.y as f32, r.z as f32]
    }
    /// Project a world point the way the GPU does it: f32 render-space position times the f32 view-projection.
    /// Returns pixel coordinates (origin top-left) and reversed-Z depth.
    pub fn project_f32(&self, p: V3, width_px: f64, height_px: f64) -> Option<(f64, f64, f64)> {
        let q = self.to_render(p);
        let m = self.view_proj.to_f32();
        let c = |row: usize| m[row] * q[0] + m[4 + row] * q[1] + m[8 + row] * q[2] + m[12 + row];
        let (x, y, z, w) = (c(0), c(1), c(2), c(3));
        if w <= 0.0 {
            return None;
        }
        let (nx, ny, nz) = (x / w, y / w, z / w);
        Some((
            (nx as f64 * 0.5 + 0.5) * width_px,
            (0.5 - ny as f64 * 0.5) * height_px,
            nz as f64,
        ))
    }
    pub fn project_f64(&self, p: V3, width_px: f64, height_px: f64) -> Option<(f64, f64)> {
        let q = (p - self.focus) / self.d;
        let c = self.view_proj.transform4(q);
        if c[3] <= 0.0 {
            return None;
        }
        Some(((c[0] / c[3] * 0.5 + 0.5) * width_px, (0.5 - c[1] / c[3] * 0.5) * height_px))
    }
}

/// Exact critically damped spring step (frame-rate independent).
pub fn spring_step(x: &mut f64, v: &mut f64, target: f64, omega: f64, dt: f64) {
    let e0 = *x - target;
    let j = *v + omega * e0;
    let ex = (-omega * dt).exp();
    *x = target + (e0 + j * dt) * ex;
    *v = (*v - omega * j * dt) * ex;
}

#[derive(Copy, Clone, Debug)]
struct ZoomAnchor {
    p: V3,
    f_a: V3,
    w_a: f64,
    nx: f64,
    ny: f64,
    /// made by a zoom out: wide out it eases toward the home view (see `home_pull`)
    out: bool,
}

/// Wheel zoom out returns the way the zoom in came. The zoom in does not run along one line: its anchor is re-picked
/// as the cursor moves and is pulled into the tissue (dive points, nearest tissue, the skin), so backing straight off
/// along the last cursor ray ended far from where the zoom began. A zoom in records the focus along the way (by log
/// width, widest first); a zoom out follows that record back. Panning drops it (the path no longer leads here).
const TRAIL_STEP: f64 = 0.002;

#[derive(Copy, Clone, Debug)]
struct PanGrab {
    depth: f64,
}

pub struct OrbitCamera {
    pub cur: CameraState,
    pub tgt: CameraState,
    vel: [f64; 6],
    anchor: Option<ZoomAnchor>,
    pan: Option<PanGrab>,
    pub flight: Option<Flight>,
    pub aspect: f64,
    /// the zoom-in path: (log width, focus), widest first
    trail: Vec<(f64, V3)>,
    /// zooming out along `trail`: the focus follows it
    retrace: bool,
    /// the whole-body view (set by the viewer): zooming out past the width a zoom began at eases toward it, so the
    /// body comes back into frame instead of the camera backing off along a line to somewhere beside it
    pub home: Option<CameraState>,
}

impl OrbitCamera {
    pub fn new(state: CameraState, aspect: f64) -> Self {
        OrbitCamera { cur: state, tgt: state, vel: [0.0; 6], anchor: None, pan: None, flight: None, aspect, trail: vec![], retrace: false, home: None }
    }

    pub fn is_moving(&self) -> bool {
        self.flight.is_some()
            || self.vel.iter().any(|v| v.abs() > 1e-9)
            || (self.cur.focus - self.tgt.focus).len() > 1e-9 * self.cur.w()
            || (self.cur.log_w - self.tgt.log_w).abs() > 1e-9
            || (self.cur.yaw - self.tgt.yaw).abs() > 1e-9
            || (self.cur.pitch - self.tgt.pitch).abs() > 1e-9
    }

    fn cancel_flight(&mut self) {
        if self.flight.take().is_some() {
            self.tgt = self.cur;
            self.vel = [0.0; 6];
        }
    }

    fn anchor_focus_raw(a: &ZoomAnchor, w: f64) -> V3 {
        a.p + (a.f_a - a.p) * (w / a.w_a)
    }

    fn anchor_focus(&self, a: &ZoomAnchor, w: f64) -> V3 {
        let f = Self::anchor_focus_raw(a, w);
        if a.out {
            self.home_pull(f, w.log10(), a.w_a.log10())
        } else {
            f
        }
    }

    /// Wide out the focus eases to the home view's: no pull up to 4x narrower than home (or up to where the zoom out
    /// began, if wider), all of it at the home width and beyond. Nothing when the zoom began at or beyond home width.
    fn home_pull(&self, f: V3, lw: f64, lw_start: f64) -> V3 {
        let Some(h) = self.home else { return f };
        let lo = lw_start.max(h.log_w - 0.6);
        if lw_start >= h.log_w - 1e-9 || lw <= lo {
            return f;
        }
        let t = ((lw - lo) / (h.log_w - lo)).clamp(0.0, 1.0);
        let t = t * t * (3.0 - 2.0 * t);
        f + (h.focus - f) * t
    }

    /// The recorded zoom-in focus at log width `lw` (interpolated in log width; the widest entry beyond the record),
    /// then eased toward home beyond the record's start.
    fn trail_focus(&self, lw: f64) -> V3 {
        let tr = &self.trail;
        let f = if lw >= tr[0].0 {
            tr[0].1
        } else if lw <= tr[tr.len() - 1].0 {
            tr[tr.len() - 1].1
        } else {
            let i = tr.partition_point(|e| e.0 > lw).max(1);
            let (a, b) = (tr[i - 1], tr[i]);
            let t = if a.0 > b.0 { (a.0 - lw) / (a.0 - b.0) } else { 0.0 };
            a.1.lerp(b.1, t)
        };
        self.home_pull(f, lw, tr[0].0)
    }

    /// Drop the record (a pan, a flight, a jump: the path no longer leads to where the camera is).
    fn drop_trail(&mut self) {
        self.trail.clear();
        self.retrace = false;
    }

    /// Wheel / pinch zoom toward the point `p` (world, f64) that lies under the cursor at NDC (nx, ny).
    /// `notches` > 0 zooms in (each notch scales W by 0.8).
    pub fn zoom_at(&mut self, notches: f64, p: V3, nx: f64, ny: f64) {
        self.cancel_flight();
        let lw = (self.tgt.log_w + notches * NOTCH.log10()).clamp(W_MIN.log10(), W_MAX.log10());
        if notches < 0.0 && !self.trail.is_empty() {
            // back out the way the zoom in came
            if !self.retrace {
                self.retrace = true;
                self.anchor = None;
                // the deepest point reached (the record steps every TRAIL_STEP)
                let last = self.trail[self.trail.len() - 1].0;
                if self.cur.log_w < last - 1e-9 {
                    self.trail.push((self.cur.log_w, self.cur.focus));
                }
            }
            self.tgt.log_w = lw;
            self.tgt.focus = self.trail_focus(lw);
            return;
        }
        if notches > 0.0 {
            // zooming in (again): the record keeps the path down to here and goes on from here
            if self.retrace {
                self.retrace = false;
                self.anchor = None;
            }
            let here = self.cur.log_w;
            self.trail.retain(|e| e.0 > here + 1e-9);
            self.trail.push((here, self.cur.focus));
        }
        let out = notches < 0.0;
        let same = self
            .anchor
            .map(|a| (a.nx - nx).abs() < 1e-9 && (a.ny - ny).abs() < 1e-9 && a.out == out)
            .unwrap_or(false);
        if !same {
            self.anchor = Some(ZoomAnchor { p, f_a: self.cur.focus, w_a: self.cur.w(), nx, ny, out });
        }
        self.tgt.log_w = lw;
        let a = self.anchor.unwrap();
        self.tgt.focus = self.anchor_focus(&a, self.tgt.w());
        self.vel[0] = 0.0;
        self.vel[1] = 0.0;
        self.vel[2] = 0.0;
    }

    /// Move the active zoom anchor to another point `p` that lies on the same cursor ray (so nothing jumps on screen).
    /// Used when cutaway reveals a deeper surface under the cursor: further zoom then heads for that surface.
    /// Does nothing when no zoom anchor is active or a flight is running.
    pub fn reanchor(&mut self, p: V3) {
        if self.flight.is_some() {
            return;
        }
        if let Some(a) = self.anchor {
            let na = ZoomAnchor { p, f_a: self.cur.focus, w_a: self.cur.w(), nx: a.nx, ny: a.ny, out: a.out };
            self.anchor = Some(na);
            self.tgt.focus = self.anchor_focus(&na, self.tgt.w());
        }
    }

    /// Glide the focus to `p` (it comes to the screen centre at the same width): a click locks the zoom on a structure.
    /// The zoom-in record is dropped (a sideways move); a later zoom out retraces from here and eases home wide out.
    pub fn center_on(&mut self, p: V3) {
        self.cancel_flight();
        self.anchor = None;
        self.drop_trail();
        self.tgt.focus = p;
    }

    /// End a focus glide now (center_on still on its way): the camera is where the glide was heading.
    pub fn finish_glide(&mut self) {
        if self.flight.is_none() && self.anchor.is_none() && !self.retrace {
            self.cur.focus = self.tgt.focus;
            self.vel[0] = 0.0;
            self.vel[1] = 0.0;
            self.vel[2] = 0.0;
        }
    }

    /// The wheel / pinch zoom under way is a zoom out (about its anchor, or retracing the zoom-in record).
    pub fn zooming_out(&self) -> bool {
        self.retrace || self.anchor.map(|a| a.out).unwrap_or(false)
    }

    /// The world point the current zoom is aimed at, if a zoom anchor is active.
    pub fn anchor_point(&self) -> Option<V3> {
        self.anchor.map(|a| a.p)
    }
    /// The material coordinate and screen location captured by the current zoom.
    pub fn zoom_cursor(&self) -> Option<(V3,f64,f64)> {
        self.anchor.map(|a| (a.p,a.nx,a.ny))
    }

    /// Begin dragging the point `p` (world); remembers its depth so the grabbed point follows the cursor.
    pub fn pan_begin(&mut self, p: V3) {
        self.cancel_flight();
        let depth = self.cur.depth_of(self.aspect, p).max(1e-30);
        self.pan = Some(PanGrab { depth });
    }
    pub fn pan_end(&mut self) {
        self.pan = None;
    }
    /// Cursor moved by (dnx, dny) in NDC units (full screen width = 2). The grabbed point follows the cursor exactly.
    pub fn pan_drag(&mut self, dnx: f64, dny: f64) {
        let Some(g) = self.pan else { return };
        let b = self.cur.basis();
        let ty = self.cur.tan_half_y();
        let tx = ty * self.aspect;
        let delta = (b.right * (dnx * tx) + b.up * (dny * ty)) * g.depth;
        self.cur.focus = self.cur.focus - delta;
        self.tgt.focus = self.cur.focus;
        self.vel[0] = 0.0;
        self.vel[1] = 0.0;
        self.vel[2] = 0.0;
        self.anchor = None;
        if delta.len() > 0.0 {
            self.drop_trail();
        }
    }

    /// Orbit: pixel deltas of a left drag.
    pub fn orbit(&mut self, dx_px: f64, dy_px: f64) {
        self.cancel_flight();
        const K: f64 = 0.0055;
        self.tgt.yaw -= dx_px * K;
        self.tgt.pitch = (self.tgt.pitch + dy_px * K).clamp(-PITCH_LIMIT, PITCH_LIMIT);
    }

    /// Keyboard pan: right/up in -1..1, `dt` seconds held. Speed is half a screen per second.
    pub fn key_pan(&mut self, right: f64, up: f64, dt: f64) {
        self.cancel_flight();
        let b = self.cur.basis();
        let w = self.cur.w();
        self.tgt.focus = self.tgt.focus + (b.right * right + b.up * up) * (w * 0.5 * dt);
        self.anchor = None;
        self.drop_trail();
    }

    pub fn fly_to(&mut self, to: CameraState) {
        let mut to = to;
        to.clamp();
        self.anchor = None;
        self.pan = None;
        self.vel = [0.0; 6];
        self.drop_trail();
        self.flight = Some(Flight::new(self.cur, to));
    }

    pub fn fly_to_with_duration(&mut self, to: CameraState, dur: f64) {
        self.fly_to(to);
        if let Some(f) = self.flight.take() {
            self.flight = Some(f.with_duration(dur));
        }
    }

    /// Jump (instantly) to a state, cancelling everything.
    pub fn set_state(&mut self, s: CameraState) {
        self.flight = None;
        self.anchor = None;
        self.pan = None;
        self.vel = [0.0; 6];
        self.drop_trail();
        self.cur = s;
        self.cur.clamp();
        self.tgt = self.cur;
    }

    pub fn update(&mut self, dt: f64) {
        self.update_with_flight_rate(dt, 1.0);
    }

    /// Advance camera state by `dt` seconds. When a guided flight is actively zooming in, its progress rate is scaled
    /// by `flight_rate` (clamped to `[0.20, 1.0]`) so thin layers stay readable without reversing or stalling.
    pub fn update_with_flight_rate(&mut self, dt: f64, flight_rate: f64) {
        if dt <= 0.0 {
            return;
        }
        if let Some(f) = self.flight.as_mut() {
            let rate = if f.is_zooming_in() { flight_rate.clamp(0.20, 1.0) } else { 1.0 };
            self.cur = f.advance(dt * rate);
            self.tgt = self.cur;
            if f.done() {
                self.flight = None;
            }
            return;
        }
        let o = OMEGA;
        spring_step(&mut self.cur.log_w, &mut self.vel[5], self.tgt.log_w, o, dt);
        spring_step(&mut self.cur.yaw, &mut self.vel[3], self.tgt.yaw, o, dt);
        spring_step(&mut self.cur.pitch, &mut self.vel[4], self.tgt.pitch, o, dt);
        if self.retrace && !self.trail.is_empty() {
            // backing out: the focus follows the zoom-in record at the current width
            self.cur.focus = self.trail_focus(self.cur.log_w);
            self.tgt.focus = self.trail_focus(self.tgt.log_w);
        } else if let Some(a) = self.anchor {
            // focus is slaved to the zoom so the anchored point stays exactly under the cursor
            self.cur.focus = self.anchor_focus(&a, self.cur.w());
            self.tgt.focus = self.anchor_focus(&a, self.tgt.w());
            // a zoom in records its path (each TRAIL_STEP of log width)
            if !a.out && !self.trail.is_empty() && self.cur.log_w < self.trail[self.trail.len() - 1].0 - TRAIL_STEP {
                self.trail.push((self.cur.log_w, self.cur.focus));
            }
        } else {
            let t = self.tgt.focus;
            let (mut x, mut y, mut z) = (self.cur.focus.x, self.cur.focus.y, self.cur.focus.z);
            spring_step(&mut x, &mut self.vel[0], t.x, o, dt);
            spring_step(&mut y, &mut self.vel[1], t.y, o, dt);
            spring_step(&mut z, &mut self.vel[2], t.z, o, dt);
            self.cur.focus = v3(x, y, z);
        }
        self.cur.clamp();
        // settle tiny residuals so is_moving() goes false
        let settled = (self.cur.log_w - self.tgt.log_w).abs() < 1e-7
            && (self.cur.yaw - self.tgt.yaw).abs() < 1e-7
            && (self.cur.pitch - self.tgt.pitch).abs() < 1e-7
            && (self.cur.focus - self.tgt.focus).len() < 1e-7 * self.cur.w()
            && self.vel.iter().all(|v| v.abs() < 1e-5);
        if settled {
            self.cur = self.tgt;
            self.vel = [0.0; 6];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const ASPECT: f64 = 1920.0 / 1080.0;
    const PW: f64 = 1920.0;
    const PH: f64 = 1080.0;

    fn cam(focus: V3, w: f64) -> OrbitCamera {
        OrbitCamera::new(CameraState::new(focus, 0.4, 0.2, w), ASPECT)
    }

    #[test]
    fn screen_width_definition() {
        // two points W apart on the focus plane, perpendicular to the view, must be exactly one screen wide
        let c = CameraState::new(v3(0.1, 1.0, 0.0), 0.7, -0.3, 0.123);
        let b = c.basis();
        let a = c.focus - b.right * (c.w() / 2.0);
        let z = c.focus + b.right * (c.w() / 2.0);
        let pa = c.project_ndc(ASPECT, a).unwrap();
        let pz = c.project_ndc(ASPECT, z).unwrap();
        assert!((pa.0 + 1.0).abs() < 1e-12 && (pz.0 - 1.0).abs() < 1e-12);
    }

    #[test]
    fn minimum_width_is_two_nm_and_still_precise() {
        assert_eq!(W_MIN, 2e-9);
        // the camera cannot go below it, however it is asked
        let c = CameraState::new(v3(0.21, 1.31, 0.07), 0.3, 0.2, 1e-12);
        assert!((c.w() - 2e-9).abs() < 1e-18, "clamped to {}", c.w());
        let f = v3(0.21, 1.31, 0.07);
        let fr = c.frame(ASPECT, None);
        let b = c.basis();
        // at W = 2 nm a 1 nm step is half the screen: 960 px; the f32 camera-relative path must agree with f64
        let a = fr.project_f32(f, PW, PH).unwrap();
        let r = fr.project_f32(f + b.right * 1e-9, PW, PH).unwrap();
        let t = fr.project_f64(f + b.right * 1e-9, PW, PH).unwrap();
        assert!(((r.0 - a.0) - 960.0).abs() < 0.5, "1 nm = {} px", r.0 - a.0);
        assert!(((r.0 - t.0).powi(2) + (r.1 - t.1).powi(2)).sqrt() < 0.5);
    }

    #[test]
    fn precision_one_nm_feature_projects_within_half_pixel() {
        // Camera looks at a 1 nm feature at (0.21, 1.31, 0.07) m from 5 nm screen width. A second point 1 nm to its
        // right must land the correct number of pixels away, through the f32 camera-relative pipeline.
        let f = v3(0.21, 1.31, 0.07);
        for &(yaw, pitch) in &[(0.0, 0.0), (0.9, 0.3), (-2.0, -0.7)] {
            let c = CameraState::new(f, yaw, pitch, 5e-9);
            let fr = c.frame(ASPECT, None);
            let b = c.basis();
            let pts = [
                f,
                f + b.right * 1e-9,
                f + b.up * 1e-9,
                f - b.right * 2.5e-9 + b.up * 1.0e-9,
                f + b.right * 2.4e-9 - b.up * 1.3e-9,
            ];
            for p in pts {
                let g = fr.project_f32(p, PW, PH).unwrap();
                let t = fr.project_f64(p, PW, PH).unwrap();
                let err = ((g.0 - t.0).powi(2) + (g.1 - t.1).powi(2)).sqrt();
                assert!(err < 0.5, "f32 vs f64 projection error {err} px");
            }
            // and the absolute geometry: 1 nm at W=5 nm is 384 px
            let a = fr.project_f32(f, PW, PH).unwrap();
            let r = fr.project_f32(f + b.right * 1e-9, PW, PH).unwrap();
            assert!((a.0 - 960.0).abs() < 0.5 && (a.1 - 540.0).abs() < 0.5);
            assert!(((r.0 - a.0) - 384.0).abs() < 0.5, "1 nm = {} px", r.0 - a.0);
        }
    }

    #[test]
    fn naive_f32_world_coordinates_would_fail() {
        // sanity: this is why we go camera-relative. Absolute f32 coordinates lose the nm.
        let x = 0.21f32;
        let dx = (x + 1e-9f32) - x;
        assert_eq!(dx, 0.0);
    }

    #[test]
    fn near_far_and_reversed_z_depth_resolve_nm_features() {
        // Two 1 nm-apart depths at W = 5 nm must have distinct, ordered depths (nearer = larger value).
        let f = v3(0.21, 1.31, 0.07);
        let c = CameraState::new(f, 0.3, 0.2, 5e-9);
        let fr = c.frame(ASPECT, None);
        let b = c.basis();
        let near_pt = f - b.forward * 1e-9;
        let far_pt = f + b.forward * 1e-9;
        let dn = fr.project_f32(near_pt, PW, PH).unwrap().2;
        let df = fr.project_f32(far_pt, PW, PH).unwrap().2;
        assert!(dn > df, "reversed-z: nearer must be larger ({dn} vs {df})");
        assert!(dn - df > 1e-5, "depth gap too small: {}", dn - df);
        assert!((fr.near - 1.0 / 200.0).abs() < 1e-15 && fr.far <= 200.0);
        let fr2 = c.frame(ASPECT, Some(3e-7));
        assert!(fr2.far < 200.0, "far follows scene bound: {}", fr2.far);
    }

    #[test]
    fn zoom_to_cursor_keeps_point_under_cursor_over_whole_range() {
        // Off-centre cursor, whole range 3.6 m -> 5 nm and back, stepped at 60 fps with a notch every 4 frames.
        for &(nx, ny) in &[(0.55, -0.35), (-0.8, 0.7), (0.0, 0.0)] {
            let mut c = cam(v3(0.0, 1.0, 0.0), 3.6);
            c.cur.yaw = 0.3;
            c.tgt.yaw = 0.3;
            let (o, dir) = c.cur.ray(ASPECT, nx, ny);
            let p = o + dir * (c.cur.distance(ASPECT) * 0.8); // some point on the ray
            let mut max_drift: f64 = 0.0;
            let mut frames = 0;
            let mut notches = 0;
            while c.tgt.w() > W_MIN * 1.01 && notches < 400 {
                for k in 0..4 {
                    if k == 0 {
                        c.zoom_at(1.0, p, nx, ny);
                        notches += 1;
                    }
                    c.update(1.0 / 60.0);
                    let fr = c.cur.frame(ASPECT, None);
                    let px = fr.project_f64(p, PW, PH).unwrap();
                    let want = ((nx * 0.5 + 0.5) * PW, (0.5 - ny * 0.5) * PH);
                    let drift = ((px.0 - want.0).powi(2) + (px.1 - want.1).powi(2)).sqrt();
                    max_drift = max_drift.max(drift);
                    // and through the f32 path the GPU uses
                    let g = fr.project_f32(p, PW, PH).unwrap();
                    let gd = ((g.0 - want.0).powi(2) + (g.1 - want.1).powi(2)).sqrt();
                    max_drift = max_drift.max(gd);
                    frames += 1;
                }
            }
            for _ in 0..120 {
                c.update(1.0 / 60.0);
            }
            assert!(c.cur.w() < W_MIN * 1.2, "reached {}", c.cur.w());
            assert!(max_drift < 1.0, "cursor drift {max_drift} px over {frames} frames ({nx},{ny})");
            // zoom back out
            let mut notches = 0;
            while c.tgt.w() < 3.0 && notches < 400 {
                for k in 0..4 {
                    if k == 0 {
                        c.zoom_at(-1.0, p, nx, ny);
                        notches += 1;
                    }
                    c.update(1.0 / 60.0);
                    let fr = c.cur.frame(ASPECT, None);
                    let px = fr.project_f64(p, PW, PH).unwrap();
                    let want = ((nx * 0.5 + 0.5) * PW, (0.5 - ny * 0.5) * PH);
                    let drift = ((px.0 - want.0).powi(2) + (px.1 - want.1).powi(2)).sqrt();
                    assert!(drift < 1.0, "outward drift {drift}");
                }
            }
        }
    }

    #[test]
    fn zoom_pivot_change_on_same_ray_keeps_invariance() {
        // the viewer re-picks every notch; the pick can move along the ray. Invariance must hold for the line.
        let mut c = cam(v3(0.0, 1.0, 0.0), 1.0);
        let (nx, ny) = (0.3, 0.2);
        let (o, dir) = c.cur.ray(ASPECT, nx, ny);
        let p0 = o + dir * 1.5;
        let mut p = p0;
        for i in 0..60 {
            c.zoom_at(1.0, p, nx, ny);
            for _ in 0..3 {
                c.update(1.0 / 60.0);
            }
            // next pivot: a different point on the same cursor ray
            let (o2, d2) = c.cur.ray(ASPECT, nx, ny);
            p = o2 + d2 * (c.cur.distance(ASPECT) * (0.5 + 0.03 * (i % 7) as f64));
            let fr = c.cur.frame(ASPECT, None);
            let px = fr.project_f64(p0, PW, PH).unwrap();
            let want = ((nx * 0.5 + 0.5) * PW, (0.5 - ny * 0.5) * PH);
            assert!(((px.0 - want.0).powi(2) + (px.1 - want.1).powi(2)).sqrt() < 1.0);
        }
    }

    #[test]
    fn smoothing_is_frame_rate_independent() {
        let run = |dt: f64| {
            let mut c = cam(v3(0.1, 1.2, 0.0), 0.5);
            c.zoom_at(3.0, v3(0.1, 1.2, -0.2), 0.2, -0.1);
            c.orbit(120.0, -40.0);
            let steps = (0.5 / dt).round() as usize;
            for _ in 0..steps {
                c.update(dt);
            }
            c.cur
        };
        let a = run(1.0 / 30.0);
        let b = run(1.0 / 60.0);
        let d = run(1.0 / 144.0);
        let e = run(0.5 / 240.0);
        for o in [b, d, e] {
            assert!((a.log_w - o.log_w).abs() < 1e-9, "log_w {} vs {}", a.log_w, o.log_w);
            assert!((a.yaw - o.yaw).abs() < 1e-9);
            assert!((a.pitch - o.pitch).abs() < 1e-9);
            assert!((a.focus - o.focus).len() < 1e-9 * a.w().max(1.0));
        }
    }

    #[test]
    fn smoothing_converges_without_overshoot_and_settles() {
        let mut c = cam(v3(0.0, 1.0, 0.0), 1.0);
        c.zoom_at(5.0, v3(0.0, 1.0, -0.1), 0.0, 0.0);
        let start = c.cur.log_w;
        let target = c.tgt.log_w;
        let mut prev = start;
        for _ in 0..600 {
            c.update(1.0 / 60.0);
            assert!(c.cur.log_w <= prev + 1e-12, "overshoot / reversal");
            assert!(c.cur.log_w >= target - 1e-9);
            prev = c.cur.log_w;
        }
        assert!(!c.is_moving());
        assert!((c.cur.log_w - target).abs() < 1e-12);
        // critically damped with omega = 2/0.12: 99.95 % of the way after 0.6 s (95 % after ~0.29 s)
        let mut c = cam(v3(0.0, 1.0, 0.0), 1.0);
        c.zoom_at(5.0, v3(0.0, 1.0, -0.1), 0.0, 0.0);
        for _ in 0..36 {
            c.update(1.0 / 60.0);
        }
        let frac = (start - c.cur.log_w) / (start - target);
        assert!(frac > 0.999 && frac < 0.9999, "after 0.6s: {frac}");
    }

    #[test]
    fn pan_keeps_grabbed_point_under_cursor() {
        for &w in &[3.6, 1e-3, 1e-7, 5e-9] {
            let mut c = cam(v3(0.2, 1.1, 0.05), w);
            let (nx, ny) = (0.4, -0.3);
            let (o, d) = c.cur.ray(ASPECT, nx, ny);
            let p = o + d * (c.cur.distance(ASPECT) * 1.7);
            c.pan_begin(p);
            let (mut cx, mut cy) = (nx, ny);
            for i in 0..50 {
                let (dx, dy) = (0.013 * ((i % 5) as f64 - 1.0), 0.007);
                cx += dx;
                cy += dy;
                c.pan_drag(dx, dy);
                let fr = c.cur.frame(ASPECT, None);
                let px = fr.project_f64(p, PW, PH).unwrap();
                let want = ((cx * 0.5 + 0.5) * PW, (0.5 - cy * 0.5) * PH);
                let err = ((px.0 - want.0).powi(2) + (px.1 - want.1).powi(2)).sqrt();
                assert!(err < 0.05, "pan error {err} px at W={w}");
            }
            c.pan_end();
        }
    }

    #[test]
    fn fly_to_via_camera_arrives_and_clears() {
        let mut c = cam(v3(0.0, 1.0, 0.0), 3.6);
        let to = CameraState::new(v3(0.04, 1.31, 0.05), 0.0, 0.0, 5e-9);
        c.fly_to(to);
        let mut t = 0.0;
        while c.flight.is_some() {
            c.update(1.0 / 60.0);
            t += 1.0 / 60.0;
            assert!(t < 3.0);
        }
        assert_eq!(c.cur, to);
        assert!(!c.is_moving());
        assert!(t < 2.0, "took {t}");
    }

    #[test]
    fn input_cancels_flight() {
        let mut c = cam(v3(0.0, 1.0, 0.0), 3.6);
        c.fly_to(CameraState::new(v3(0.04, 1.31, 0.05), 0.0, 0.0, 1e-3));
        for _ in 0..10 {
            c.update(1.0 / 60.0);
        }
        let mid = c.cur;
        c.orbit(10.0, 0.0);
        assert!(c.flight.is_none());
        assert_eq!(c.cur, mid);
    }


    // ---- zoom out retraces the zoom in ----
    fn run(c: &mut OrbitCamera, secs: f64) {
        let mut t = 0.0;
        while t < secs {
            c.update(1.0 / 60.0);
            t += 1.0 / 60.0;
        }
    }

    #[test]
    fn zooming_out_tells_the_wheel_direction() {
        // in, then out about an anchor (no record: a sideways move dropped it), then out retracing, then in again
        let start = CameraState::new(v3(0.0, 0.9, 0.0), 0.0, 0.0, 0.01);
        let mut c = OrbitCamera::new(start, ASPECT);
        assert!(!c.zooming_out());
        c.zoom_at(1.0, start.focus, 0.0, 0.0);
        assert!(!c.zooming_out());
        c.center_on(v3(0.001, 0.9, 0.0));
        c.zoom_at(-1.0, start.focus, 0.0, 0.0);
        assert!(c.zooming_out());
        c.zoom_at(1.0, start.focus, 0.0, 0.0);
        assert!(!c.zooming_out());
        c.zoom_at(-1.0, start.focus, 0.0, 0.0);
        assert!(c.zooming_out());
    }

    #[test]
    fn wheel_out_returns_along_the_wheel_in_path() {
        // zoom in 60 notches (whole body to ~3 um) with the cursor wandering and the anchor pulled deeper (as the
        // viewer's dive points do), then out 60 notches: back where it began, and at every width on the way out the
        // focus is where it was at that width on the way in
        let start = CameraState::new(v3(0.01, 0.9, 0.02), 0.3, 0.1, 1.2);
        let mut c = OrbitCamera::new(start, ASPECT);
        c.home = Some(start);
        let mut seen: Vec<(f64, V3)> = vec![];
        for k in 0..60 {
            let (nx, ny) = (0.3 * (k as f64 * 0.37).sin(), 0.25 * (k as f64 * 0.23).cos());
            let (o, dir) = c.cur.ray(ASPECT, nx, ny);
            let p = o + dir * (c.cur.distance(ASPECT) * 1.02);
            c.zoom_at(1.0, p, nx, ny);
            if k % 7 == 3 {
                let (o, dir) = c.cur.ray(ASPECT, nx, ny);
                c.reanchor(o + dir * (c.cur.distance(ASPECT) * 1.3));
            }
            run(&mut c, 0.05);
            seen.push((c.cur.log_w, c.cur.focus));
        }
        run(&mut c, 1.0);
        assert!(c.cur.w() < 1e-5, "deep {}", c.cur.w());
        for _ in 0..60 {
            c.zoom_at(-1.0, v3(5.0, 5.0, 5.0), 0.9, -0.9);
            run(&mut c, 0.05);
        }
        run(&mut c, 1.0);
        assert!((c.cur.log_w - start.log_w).abs() < 1e-6, "width {} vs {}", c.cur.w(), start.w());
        assert!((c.cur.focus - start.focus).len() < 1e-6 * start.w(), "focus off by {}", (c.cur.focus - start.focus).len());
        // the record agrees with the path taken in, at widths in between
        for &(lw, f) in seen.iter().step_by(5) {
            let g = c.trail_focus(lw);
            assert!((g - f).len() < 0.01 * 10f64.powf(lw), "at w {} off by {}", 10f64.powf(lw), (g - f).len());
        }
    }

    #[test]
    fn wheel_out_after_a_pan_comes_back_to_the_whole_body() {
        let start = CameraState::new(v3(0.0, 0.9, 0.0), 0.0, 0.0, 1.0);
        let mut c = OrbitCamera::new(start, ASPECT);
        c.home = Some(start);
        for _ in 0..30 {
            c.zoom_at(1.0, v3(0.12, 1.2, 0.05), 0.4, 0.3);
            run(&mut c, 0.05);
        }
        run(&mut c, 1.0);
        // a pan deep in: the zoom-in path no longer leads here
        c.pan_begin(c.cur.focus);
        c.pan_drag(0.5, 0.2);
        c.pan_end();
        for _ in 0..40 {
            c.zoom_at(-1.0, c.cur.focus + v3(0.0, 0.0, 0.001), -0.7, 0.6);
            run(&mut c, 0.05);
        }
        run(&mut c, 1.0);
        assert!(c.cur.w() >= start.w(), "w {}", c.cur.w());
        assert!((c.cur.focus - start.focus).len() < 1e-6, "focus off by {}", (c.cur.focus - start.focus).len());
    }

    #[test]
    fn wheel_in_again_after_part_way_out_starts_a_new_path() {
        let start = CameraState::new(v3(0.0, 0.9, 0.0), 0.0, 0.0, 1.0);
        let mut c = OrbitCamera::new(start, ASPECT);
        c.home = Some(start);
        for _ in 0..20 {
            c.zoom_at(1.0, v3(0.1, 1.0, 0.0), 0.2, 0.1);
            run(&mut c, 0.05);
        }
        for _ in 0..8 {
            c.zoom_at(-1.0, v3(0.0, 0.0, 0.0), 0.0, 0.0);
            run(&mut c, 0.05);
        }
        run(&mut c, 0.6);
        for _ in 0..15 {
            c.zoom_at(1.0, v3(-0.2, 0.7, 0.0), -0.5, -0.4);
            run(&mut c, 0.05);
        }
        run(&mut c, 0.6);
        for _ in 0..27 {
            c.zoom_at(-1.0, v3(0.0, 0.0, 0.0), 0.0, 0.0);
            run(&mut c, 0.05);
        }
        run(&mut c, 1.0);
        assert!((c.cur.log_w - start.log_w).abs() < 1e-6, "w {}", c.cur.w());
        assert!((c.cur.focus - start.focus).len() < 1e-6, "focus off by {}", (c.cur.focus - start.focus).len());
    }

    #[test]
    fn center_on_brings_the_point_to_the_screen_centre_at_the_same_width() {
        let mut c = cam(v3(0.0, 1.0, 0.0), 0.2);
        let p = v3(0.05, 1.1, 0.02);
        c.center_on(p);
        run(&mut c, 3.0);
        assert!((c.cur.focus - p).len() < 1e-8 && (c.cur.w() - 0.2).abs() < 1e-9, "focus off by {}", (c.cur.focus - p).len());
        let (o, dir) = c.cur.ray(ASPECT, 0.0, 0.0);
        let q = o + dir * ((p - o).dot(dir) / dir.dot(dir));
        assert!((q - p).len() < 1e-8);
    }

    #[test]
    fn zoom_is_clamped() {
        let mut c = cam(v3(0.0, 1.0, 0.0), 1e-8);
        c.zoom_at(50.0, v3(0.0, 1.0, 0.0), 0.0, 0.0);
        for _ in 0..300 {
            c.update(1.0 / 60.0);
        }
        assert!(c.cur.w() >= W_MIN * 0.999999);
        c.zoom_at(-500.0, v3(0.0, 1.0, 0.0), 0.0, 0.0);
        for _ in 0..300 {
            c.update(1.0 / 60.0);
        }
        assert!(c.cur.w() <= W_MAX * 1.000001);
    }

    #[test]
    fn reanchor_keeps_the_screen_point_fixed_and_aims_deeper() {
        // zoom at a surface point, then re-anchor 0.2 m deeper along the same cursor ray: nothing may move on screen,
        // and continued zoom keeps the NEW point under the cursor.
        let mut c = cam(v3(0.0, 1.0, 0.0), 1.0);
        let (nx, ny) = (0.3, -0.2);
        let (o, d) = c.cur.ray(ASPECT, nx, ny);
        let p1 = o + d * 2.0;
        c.zoom_at(1.0, p1, nx, ny);
        for _ in 0..120 {
            c.update(1.0 / 60.0);
        }
        let (o, d) = c.cur.ray(ASPECT, nx, ny);
        let p1b = o + d * (p1 - o).len();
        let before = c.cur.project_ndc(ASPECT, p1b).unwrap();
        let p2 = p1b + d * 0.2;
        let f0 = c.cur.focus;
        c.reanchor(p2);
        assert!((c.cur.focus - f0).len() < 1e-12);
        for _ in 0..3 {
            c.zoom_at(3.0, p2, nx, ny);
            for _ in 0..90 {
                c.update(1.0 / 60.0);
            }
            let q = c.cur.project_ndc(ASPECT, p2).unwrap();
            assert!((q.0 - before.0).abs() < 1e-9 && (q.1 - before.1).abs() < 1e-9, "{q:?} vs {before:?}");
        }
        assert!(c.anchor_point().is_some());
    }

    #[test]
    fn flight_rate_slows_inward_leg_monotonically_without_reversal() {
        let to = CameraState::new(v3(0.0, 1.0, 0.0), 0.0, 0.0, 1e-4);
        let mut fast = cam(v3(0.0, 1.0, 0.0), 1.0);
        fast.fly_to(to);
        let mut slow = cam(v3(0.0, 1.0, 0.0), 1.0);
        slow.fly_to(to);
        let (mut nf, mut ns) = (0, 0);
        while fast.flight.is_some() {
            fast.update_with_flight_rate(1.0 / 60.0, 1.0);
            nf += 1;
        }
        let mut prev_w = f64::INFINITY;
        while slow.flight.is_some() {
            let w = slow.cur.w();
            // slow down only inside [1e-4, 1e-3]
            let rate = if w <= 1e-3 { 0.35 } else { 1.0 };
            slow.update_with_flight_rate(1.0 / 60.0, rate);
            assert!(slow.cur.w() <= prev_w + 1e-12, "width reversed");
            prev_w = slow.cur.w();
            ns += 1;
            assert!(ns < 600);
        }
        assert_eq!(slow.cur, to);
        assert!(ns > nf, "slowed flight should take more frames ({ns} vs {nf})");
        // Outward flight ignores flight_rate < 1.0
        let out_to = CameraState::new(v3(0.0, 1.0, 0.0), 0.0, 0.0, 2.0);
        let mut out_a = cam(v3(0.0, 1.0, 0.0), 1e-4);
        let mut out_b = cam(v3(0.0, 1.0, 0.0), 1e-4);
        out_a.fly_to(out_to);
        out_b.fly_to(out_to);
        let (mut na, mut nb) = (0, 0);
        while out_a.flight.is_some() {
            out_a.update_with_flight_rate(1.0 / 60.0, 1.0);
            na += 1;
        }
        while out_b.flight.is_some() {
            out_b.update_with_flight_rate(1.0 / 60.0, 0.30);
            nb += 1;
        }
        assert_eq!(na, nb);
    }
}
