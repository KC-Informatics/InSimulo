//! Smooth zoom-and-pan flights (van Wijk & Nuij 2003, "Smooth and efficient zooming and panning").
//!
//! The path is expressed in (position along the straight line between the two foci, visible width `w`). Zooming out
//! only as far as needed is a property of the optimal path (rho = sqrt(2)).

use crate::camera::CameraState;
use crate::math::V3;

pub const RHO: f64 = std::f64::consts::SQRT_2;

#[derive(Copy, Clone, Debug)]
pub struct VanWijk {
    pub u: f64,
    pub w0: f64,
    pub w1: f64,
    r0: f64,
    #[allow(dead_code)]
    r1: f64,
    s_total: f64,
    pure_zoom: bool,
}

impl VanWijk {
    pub fn new(u: f64, w0: f64, w1: f64) -> Self {
        let pure_zoom = u <= 1e-6 * w0.max(w1);
        if pure_zoom {
            return VanWijk { u, w0, w1, r0: 0.0, r1: 0.0, s_total: (w1 / w0).ln().abs() / RHO, pure_zoom };
        }
        let r2 = RHO * RHO;
        let r4 = r2 * r2;
        let b0 = (w1 * w1 - w0 * w0 + r4 * u * u) / (2.0 * w0 * r2 * u);
        let b1 = (w1 * w1 - w0 * w0 - r4 * u * u) / (2.0 * w1 * r2 * u);
        // ln(sqrt(b^2+1) - b) == -asinh(b); asinh is stable for the huge b of deep-to-deep hops.
        let r0 = -b0.asinh();
        let r1 = -b1.asinh();
        VanWijk { u, w0, w1, r0, r1, s_total: (r1 - r0) / RHO, pure_zoom }
    }

    /// Path length (dimensionless, "optimal-speed" units). Bigger = longer / more zoom involved.
    pub fn length(&self) -> f64 {
        self.s_total
    }

    /// (fraction of the way along the focus line in 0..=1, visible width) at path parameter `s` in 0..=length.
    pub fn at(&self, s: f64) -> (f64, f64) {
        let s = s.clamp(0.0, self.s_total);
        if self.pure_zoom {
            let k = if self.s_total > 0.0 { s / self.s_total } else { 1.0 };
            let w = self.w0 * (self.w1 / self.w0).powf(k);
            return (k, w);
        }
        let r2 = RHO * RHO;
        let x = RHO * s + self.r0;
        let uu = (self.w0 / r2) * (self.r0.cosh() * x.tanh() - self.r0.sinh());
        let w = self.w0 * self.r0.cosh() / x.cosh();
        ((uu / self.u).clamp(0.0, 1.0), w)
    }
}

/// Duration in seconds for a flight of path length `s`: about 0.6 s for a x8 zoom or short hop, growing slowly so a
/// whole-body-to-protein flight takes about 1.5 s and the longest deep-to-deep hop stays under 2 s.
pub fn duration_for(s: f64) -> f64 {
    (0.6 * (s / 1.47).max(1e-9).powf(0.39)).clamp(0.5, 1.9)
}

pub fn ease(x: f64) -> f64 {
    let x = x.clamp(0.0, 1.0);
    x * x * (3.0 - 2.0 * x)
}

fn wrap_pi(a: f64) -> f64 {
    let mut a = a % (2.0 * std::f64::consts::PI);
    if a > std::f64::consts::PI {
        a -= 2.0 * std::f64::consts::PI;
    }
    if a < -std::f64::consts::PI {
        a += 2.0 * std::f64::consts::PI;
    }
    a
}

#[derive(Copy, Clone, Debug)]
pub struct Flight {
    pub from: CameraState,
    pub to: CameraState,
    pub t: f64,
    pub dur: f64,
    path: VanWijk,
}

impl Flight {
    pub fn new(from: CameraState, to: CameraState) -> Flight {
        let u = (to.focus - from.focus).len();
        let path = VanWijk::new(u, from.w(), to.w());
        let dur = duration_for(path.length());
        Flight { from, to, t: 0.0, dur, path }
    }
    pub fn with_duration(mut self, dur: f64) -> Flight {
        self.dur = dur;
        self
    }
    pub fn length(&self) -> f64 {
        self.path.length()
    }
    pub fn done(&self) -> bool {
        self.t >= self.dur
    }
    /// True when advancing the flight from its current parameter shrinks the visible width (zooming in).
    pub fn is_zooming_in(&self) -> bool {
        if self.done() || self.dur <= 0.0 {
            return false;
        }
        let x0 = (self.t / self.dur).clamp(0.0, 1.0);
        let x1 = (x0 + 0.005).min(1.0);
        if x1 <= x0 {
            return false;
        }
        self.state_at(x1).log_w < self.state_at(x0).log_w - 1e-9
    }
    /// Camera state at time-fraction x in 0..=1 (before easing).
    pub fn state_at(&self, x: f64) -> CameraState {
        let e = ease(x);
        if e >= 1.0 {
            return self.to;
        }
        let (frac, w) = self.path.at(e * self.path.length());
        let dir: V3 = self.to.focus - self.from.focus;
        CameraState {
            focus: self.from.focus + dir * frac,
            yaw: self.from.yaw + wrap_pi(self.to.yaw - self.from.yaw) * e,
            pitch: self.from.pitch + (self.to.pitch - self.from.pitch) * e,
            log_w: w.log10(),
        }
    }
    pub fn advance(&mut self, dt: f64) -> CameraState {
        self.t = (self.t + dt).min(self.dur);
        self.state_at(self.t / self.dur)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::v3;

    fn st(f: V3, w: f64) -> CameraState {
        CameraState { focus: f, yaw: 0.0, pitch: 0.0, log_w: w.log10() }
    }

    #[test]
    fn endpoints_exact() {
        for &(u, w0, w1) in &[(1.5, 3.6, 5e-9), (0.2, 1e-3, 1e-3), (1e-3, 1e-6, 0.3), (1.0, 5e-9, 5e-9), (0.0, 0.3, 0.0375)] {
            let p = VanWijk::new(u, w0, w1);
            let (f0, a) = p.at(0.0);
            let (f1, b) = p.at(p.length());
            assert!(f0.abs() < 1e-9);
            assert!((a / w0 - 1.0).abs() < 1e-9, "start w {a} vs {w0}");
            assert!((b / w1 - 1.0).abs() < 1e-6, "end w {b} vs {w1} (u={u})");
            if u > 0.0 {
                assert!((f1 - 1.0).abs() < 1e-9, "end frac {f1}");
            }
        }
    }

    #[test]
    fn pan_fraction_monotonic_and_width_unimodal() {
        // deep to deep, cross-body: width must go up then down (one peak), position monotonic.
        let p = VanWijk::new(1.4, 5e-9, 5e-9);
        let n = 4000;
        let mut prev_f = -1.0;
        let mut wmax = 0.0f64;
        let mut peak_i = 0;
        let mut ws = vec![];
        for i in 0..=n {
            let (f, w) = p.at(p.length() * i as f64 / n as f64);
            assert!(f >= prev_f - 1e-12, "position went backwards at {i}");
            prev_f = f;
            if w > wmax {
                wmax = w;
                peak_i = i;
            }
            ws.push(w);
        }
        for i in 1..=peak_i {
            assert!(ws[i] >= ws[i - 1] * (1.0 - 1e-9));
        }
        for i in peak_i + 1..=n {
            assert!(ws[i] <= ws[i - 1] * (1.0 + 1e-9));
        }
        // zooms out only as far as needed: peak is of the order of the hop distance, not the whole body or more.
        assert!(wmax < 1.4 * 1.5 && wmax > 0.2, "peak width {wmax}");
    }

    #[test]
    fn short_hop_does_not_zoom_out_much() {
        // 2 cm hop while looking 1 mm wide: should widen to roughly the hop scale, not to body scale.
        let p = VanWijk::new(0.02, 1e-3, 1e-3);
        let mut wmax = 0.0f64;
        for i in 0..=2000 {
            wmax = wmax.max(p.at(p.length() * i as f64 / 2000.0).1);
        }
        assert!(wmax < 0.05, "peak {wmax}");
        assert!(wmax > 0.005, "peak {wmax}");
    }

    #[test]
    fn pure_zoom_is_log_linear_and_monotonic() {
        let p = VanWijk::new(0.0, 0.3, 0.3 / 8.0);
        let mut prev = f64::MAX;
        for i in 0..=100 {
            let (_, w) = p.at(p.length() * i as f64 / 100.0);
            assert!(w <= prev);
            prev = w;
        }
        assert!((p.length() - 8f64.ln() / RHO).abs() < 1e-12);
    }

    #[test]
    fn durations_on_time() {
        // x8 zoom ~ 0.6 s; whole body to 5 nm below 2 s; longest deep hop below 2 s; short hops at least 0.5 s.
        let f = Flight::new(st(v3(0.0, 1.0, 0.0), 0.3), st(v3(0.0, 1.0, 0.0), 0.3 / 8.0));
        assert!((f.dur - 0.6).abs() < 0.05, "x8 zoom {}", f.dur);
        let f = Flight::new(st(v3(0.0, 1.0, 0.0), 3.6), st(v3(0.04, 1.31, 0.05), 5e-9));
        assert!(f.dur < 2.0 && f.dur > 1.0, "body->protein {}", f.dur);
        let f = Flight::new(st(v3(0.04, 1.31, 0.05), 5e-9), st(v3(0.09, 0.05, 0.1), 5e-9));
        assert!(f.dur <= 1.9 + 1e-12, "deep hop {}", f.dur);
        let f = Flight::new(st(v3(0.0, 1.0, 0.0), 0.05), st(v3(0.02, 1.0, 0.0), 0.05));
        assert!(f.dur >= 0.5 && f.dur < 0.8, "short hop {}", f.dur);
    }

    #[test]
    fn flight_arrives_exactly_on_time_regardless_of_frame_rate() {
        let a = st(v3(0.04, 1.31, 0.05), 5e-9);
        let b = st(v3(0.09, 0.05, 0.1), 5e-9);
        for &dt in &[1.0 / 30.0, 1.0 / 60.0, 1.0 / 144.0, 0.0137] {
            let mut f = Flight::new(a, b);
            let mut t = 0.0;
            let mut last = a;
            let mut n = 0;
            while !f.done() {
                last = f.advance(dt);
                t += dt;
                n += 1;
                assert!(n < 100_000);
            }
            assert!(t >= f.dur && t < f.dur + dt + 1e-9);
            assert_eq!(last.focus, b.focus);
            assert_eq!(last.log_w, b.log_w);
        }
    }

    #[test]
    fn yaw_takes_shortest_way() {
        let mut a = st(V3::ZERO, 1.0);
        a.yaw = 3.0;
        let mut b = st(V3::ZERO, 1.0);
        b.yaw = -3.0;
        let f = Flight::new(a, b);
        let mid = f.state_at(0.5);
        assert!(mid.yaw.abs() > 3.0, "went the long way: {}", mid.yaw);
    }

    #[test]
    fn zooming_in_distinguishes_inward_vs_outward_legs() {
        let mut f_in = Flight::new(st(V3::ZERO, 2.0), st(V3::ZERO, 1e-4));
        assert!(f_in.is_zooming_in());
        let _ = f_in.advance(f_in.dur * 0.5);
        assert!(f_in.is_zooming_in());

        let f_out = Flight::new(st(V3::ZERO, 1e-4), st(V3::ZERO, 2.0));
        assert!(!f_out.is_zooming_in());

        // Cross-body deep hop zooms out first, then zooms back in
        let mut f_hop = Flight::new(st(v3(0.0, 1.0, 0.0), 1e-3), st(v3(0.4, 1.0, 0.0), 1e-3));
        assert!(!f_hop.is_zooming_in());
        let _ = f_hop.advance(f_hop.dur * 0.75);
        assert!(f_hop.is_zooming_in());
    }
}
