//! Friston 2000 (10988040). Normalised venous volume and deoxyhaemoglobin.
//! The evoked transient has explicit history. Rest uses a small-signal
//! stationary solution so advancing years never damps a stable limit cycle.
use super::{MM, MNI, N, WEIGHTS};
use std::f64::consts::TAU;
const E0: f64 = 0.34;
const V0: f64 = 0.02;
const ALPHA_V: f64 = 0.32;
const TAU_V: f64 = 0.98;
// Weak-coupling phase reduction of a Hopf E/I mode. Use the two
// cellular time scales from the rate equations to set the natural
// frequency. Delayed afferents alter both phase and collective rate.
// This is a stationary rotating-wave approximation, not nonstationary EEG.
fn mode(c: f64, speed: f64) -> (f64, [f64; N]) {
    type Entry = (f64, f64, (f64, [f64; N]));
    // Network-only coefficients. No patient, trajectory or readout
    // caching. Alternating conduction speeds should not evict each other.
    thread_local! {static MODES:std::cell::RefCell<std::collections::VecDeque<Entry>>=
    const{std::cell::RefCell::new(std::collections::VecDeque::new())};}
    if let Some(hit) = MODES.with(|m| {
        m.borrow()
            .iter()
            .find(|(g, v, _)| *g == c && *v == speed)
            .map(|e| e.2)
    }) {
        return hit;
    }
    let natural = (0.55_f64 * 0.50 / (0.01203 * 0.0059)).sqrt();
    let mut omega = natural;
    let mut phase = [0.; N];
    if c == 0. {
        phase = std::array::from_fn(|i| i as f64 * 2.4);
    } else {
        // Jacobi iteration in the rotating frame. Remove the neutral
        // global phase each step. Delay in seconds, omega in rad/s.
        for _ in 0..20 {
            let mut torque = [0.; N];
            for j in 0..N {
                for k in 0..N {
                    if WEIGHTS[j][k] > 0. {
                        torque[j] += WEIGHTS[j][k]
                            * (phase[k] - phase[j] - omega * MM[j][k] / (speed * 1000.)).sin();
                    }
                }
            }
            let mean = torque.iter().sum::<f64>() / N as f64;
            omega = natural + c * 6. * mean;
            for j in 0..N {
                phase[j] += 0.55 * (torque[j] - mean);
            }
        }
    }
    let out = (omega, phase);
    MODES.with(|m| {
        let mut m = m.borrow_mut();
        if m.len() == 16 {
            m.pop_front();
        }
        m.push_back((c, speed, out));
    });
    out
}
#[derive(Clone, Copy)]
pub(super) struct Balloon(pub [f64; 4]);
impl Default for Balloon {
    fn default() -> Self {
        Self([0., 1., 1., 1.])
    }
}
impl Balloon {
    pub fn advance(&mut self, neural: f64, supply: f64, steady: bool) -> f64 {
        let [s, f, v, q] = self.0;
        let drive = 0.41 * (supply - 1.) + 0.6 * neural;
        // E(1) / E0 is exactly one, including on equilibrium restart.
        let extraction = |f: f64| {
            if f == 1. {
                1.
            } else {
                f * (1. - (1. - E0).powf(1. / f)) / E0
            }
        };
        let eq = (1. + drive / 0.41).clamp(0.05, 5.);
        self.0 = if steady {
            let v = eq.powf(ALPHA_V);
            [0., eq, v, v * extraction(eq) / eq]
        } else {
            let out = v.powf(1. / ALPHA_V);
            let dt = 0.01;
            [
                s + dt * (drive - 0.65 * s - 0.41 * (f - 1.)),
                (f + dt * s).clamp(0.05, 5.),
                v + dt * (f - out) / TAU_V,
                q + dt * (extraction(f) - out * q / v) / TAU_V,
            ]
        };
        let [_, _, v, q] = self.0;
        V0 * (7. * E0 * (1. - q) + 2. * (1. - q / v) + (2. * E0 - 0.2) * (1. - v))
    }
}
pub(super) struct Oscillations {
    pub signal: [f64; N],
    pub quadrature: [f64; N],
    pub rest_bold: [f64; N],
    pub hz: f64,
    pub power: f64,
    pub lead: f64,
    pub fc: [[f64; N]; N],
}
// Each area has an independent slow rhythm modulating the gain of
// its cortical E/I alpha oscillator. Resting covariance integrates a
// 400-second period analytically over orthogonal envelope harmonics.
// Linearised s,f,v,q transfer at each envelope frequency, complex gain.
fn response(w: f64) -> (f64, f64) {
    let divide = |(x, y): (f64, f64), a: f64, b: f64| {
        (
            (x * a + y * b) / (a * a + b * b),
            (y * a - x * b) / (a * a + b * b),
        )
    };
    let f = divide((0.6, 0.), 0.41 - w * w, 0.65 * w);
    let v = divide(f, 1. / ALPHA_V, w * TAU_V);
    let de = 1. + (1. - E0) * (1. - E0).ln() / E0;
    let a = 1. / ALPHA_V - 1.;
    let q = divide((de * f.0 - a * v.0, de * f.1 - a * v.1), 1., w * TAU_V);
    let read = |v: f64, q: f64| V0 * ((2.2 - 2. * E0) * v - (7. * E0 + 2.) * q);
    (read(v.0, q.0), read(v.1, q.1))
}
pub(super) fn oscillations(
    us: u64,
    c: f64,
    speed: f64,
    e: &[f64; N],
    viable: &[f64; N],
    shift_hz: f64,
) -> Oscillations {
    let t = (us % 400_000_000) as f64 * 1e-6;
    let (omega, phases) = mode(c, speed);
    let omega = omega + TAU * shift_hz;
    let mut o = Oscillations {
        hz: omega / TAU,
        signal: [0.; N],
        quadrature: [0.; N],
        rest_bold: [0.; N],
        lead: 0.,
        power: 0.,
        fc: [[0.; N]; N],
    };
    let mut weights = [[0.; N]; N];
    let mut envelope = [0.; N];
    for k in 0..N {
        let w = TAU * (6. + k as f64) / 400.;
        let (a, b) = response(w);
        let (sn, cs) = (w * t + k as f64 * 2.4).sin_cos();
        let source = viable[k] * e[k] * 0.05;
        for j in 0..N {
            let x = source
                * if k == j {
                    1.
                } else {
                    c * WEIGHTS[j][k] * viable[j]
                };
            envelope[j] += x * cs;
            o.rest_bold[j] += x * (a * cs - b * sn);
            weights[j][k] = x * (a * a + b * b).sqrt();
        }
    }
    let mut norm = [0.; N];
    let (mut real, mut imag) = (0., 0.);
    for j in 0..N {
        norm[j] = weights[j].iter().map(|x| x * x).sum::<f64>().sqrt();
        // Exact limit cycle of dz/dt=(mu-|z|²+i omega)z. Slow E/I
        // populations set mu. Tract delays rotate the afferent phasors.
        let amp = 0.08 * e[j] * viable[j];
        let phase = phases[j];
        let scale = amp * (1. + 10. * envelope[j]);
        let (sn, cs) = (omega * (us as f64 * 1e-6) + phase).sin_cos();
        o.signal[j] = scale * cs;
        o.quadrature[j] = scale * sn;
        let lead = MNI[j][0] / 600.;
        real += lead * o.signal[j];
        imag += lead * o.quadrature[j];
    }
    o.lead = real;
    o.power = 0.5 * (real * real + imag * imag);
    for j in 0..N {
        for k in 0..=j {
            let cov = weights[j]
                .iter()
                .zip(weights[k])
                .map(|(x, y)| x * y)
                .sum::<f64>();
            let corr = (cov / (norm[j] * norm[k]).max(1e-30)).clamp(-1., 1.);
            o.fc[j][k] = corr;
            o.fc[k][j] = corr;
        }
    }
    o
}
