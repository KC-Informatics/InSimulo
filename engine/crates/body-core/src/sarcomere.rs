//! Crank-synchronous, reduced cross-bridge model. See tools/motion/sarcomere.py.
//! Units in field names use um for micrometres (Ca in micromolar) and mm for millimolar.
use crate::muscles::{MuscleEntry, MuscleSample};
use serde::{Deserialize, Serialize};
use std::sync::OnceLock;

#[derive(Deserialize)]
pub struct Params {
    pub thick_um: f64,
    pub thin_um: f64,
    pub bare_half_um: f64,
    pub crown_nm: f64,
    pub stroke_nm: f64,
    ca_rest_um: f64,
    ca_peak_um: f64,
    ca_rise_s: f64,
    ca_decay_s: f64,
    bind_s: f64,
    release_s: f64,
    heads_mm: f64,
    pump_share: f64,
    pcr_rest_mm: f64,
    pcr_draw_mm: f64,
    pi_rest_mm: f64,
    atp_mm: f64,
    ph_rest: f64,
    ph_drop: f64,
    tau_s: f64,
    rest_po2: f64,
    active_po2: f64,
    mb_p50: f64,
    cadence: f64,
    pub watts: f64,
}
pub fn params() -> &'static Params {
    static PARAMS: OnceLock<Params> = OnceLock::new();
    #[derive(Deserialize)]
    struct Route {
        params: Params,
    }
    PARAMS.get_or_init(|| {
        serde_json::from_str::<Route>(include_str!(
            "../../../../data/routes/motion/sarcomere.json"
        ))
        .expect("invalid sarcomere route")
        .params
    })
}

#[derive(Default, Clone, Copy, Debug)]
pub struct Effort {
    pub turns: f64,
    pub working: bool,
    pub elapsed_s: f64,
    pub recovery_s: f64,
}
#[derive(Serialize, Clone, Copy, Debug)]
pub struct Cell {
    pub ls_um: f64,
    pub velocity_um_s: f64,
    pub activation: f64,
    pub ca_um: f64,
    pub overlap_um: f64,
    pub duty: f64,
    pub attached: f64,
    pub rate_s: f64,
    pub phase: f64,
    pub atpase_mm_s: f64,
    pub pump_mm_s: f64,
    pub total_mm_s: f64,
    pub pcr_mm: f64,
    pub pi_mm: f64,
    pub atp_mm: f64,
    pub ph: f64,
    pub po2: f64,
    pub mbo2: f64,
}
#[derive(Debug, Clone, Copy)]
struct Bin {
    c: f64,
    a: f64,
    v: f64,
    phase: f64,
    rate: f64,
}
#[derive(Debug, Clone)]
pub struct Cycle {
    dt: f64,
    bins: Vec<Bin>,
    total: f64,
}

impl Params {
    fn calcium(&self, c: f64, a: f64, t: f64) -> f64 {
        let goal = self.ca_rest_um + (self.ca_peak_um - self.ca_rest_um) * a;
        let tau = if goal > c {
            self.ca_rise_s
        } else {
            self.ca_decay_s
        };
        goal + (c - goal) * (-t / tau).exp()
    }
    fn gates(&self, c: f64, v: f64) -> (f64, f64) {
        let x = (c - self.ca_rest_um) / (self.ca_peak_um - self.ca_rest_um);
        let f = self.bind_s * (x * x / (0.25 * 0.25 + x * x));
        let g = self.release_s + (-v).max(0.) * 500. / self.stroke_nm;
        (f / (f + g), g * f / (f + g))
    }
}

impl Cycle {
    pub fn new(entry: &MuscleEntry) -> Self {
        Self::at_cadence(entry,params().cadence)
    }

    pub fn at_cadence(entry: &MuscleEntry, cycles_per_minute: f64) -> Self {
        let p = params();
        let rows = &entry.rows;
        let dt = 60. / cycles_per_minute / rows.len() as f64;
        let mut bins = Vec::with_capacity(rows.len());
        let (mut c, mut phase) = (p.ca_rest_um, 0.);
        // Warm up to periodic calcium. Integrate cycle frequency instead of
        // multiplying phase by the current rate, which can run backwards.
        for _ in 0..3 {
            bins.clear();
            phase = 0.;
            for (i, r) in rows.iter().enumerate() {
                let q = rows[(i + 1) % rows.len()];
                let a = (0.5 * (r[2] + q[2]) - 0.02).max(0.);
                let v = (q[1] - r[1]) / dt;
                let rate = p.gates(p.calcium(c, a, dt * 0.5), v).1;
                bins.push(Bin {
                    c,
                    a,
                    v,
                    phase,
                    rate,
                });
                phase += rate * dt;
                c = p.calcium(c, a, dt);
            }
        }
        Self {
            dt,
            bins,
            total: phase,
        }
    }
    pub fn sample(&self, state: MuscleSample, angle: f64, e: Effort) -> Cell {
        let p = params();
        let z = angle.rem_euclid(360.) * self.bins.len() as f64 / 360.;
        let b = self.bins[z.floor() as usize % self.bins.len()];
        let t = self.dt * z.fract();
        let c = if e.working {
            p.calcium(b.c, b.a, t)
        } else {
            p.ca_rest_um
        };
        let (duty, rate) = p.gates(c, b.v);
        let ls = state.ls_um;
        let ol = (p.thick_um / 2. - p.bare_half_um.max(ls / 2. - p.thin_um)).max(0.);
        let available = ol / (p.thick_um / 2. - p.bare_half_um);
        let atpase = available * rate * p.heads_mm;
        let pump = atpase * p.pump_share / (1. - p.pump_share);
        let load = -(-e.elapsed_s / p.tau_s).exp_m1() * (-e.recovery_s / p.tau_s).exp();
        let draw = load * p.pcr_draw_mm;
        let po2 = p.rest_po2 + (p.active_po2 - p.rest_po2) * load;
        Cell {
            ls_um: ls,
            velocity_um_s: if e.working { b.v } else { 0. },
            activation: if e.working { state.act } else { 0. },
            ca_um: c,
            overlap_um: ol,
            duty,
            attached: duty * available,
            rate_s: rate,
            phase: (e.turns * self.total + b.phase + b.rate * t).rem_euclid(1.),
            atpase_mm_s: atpase,
            pump_mm_s: pump,
            total_mm_s: atpase + pump,
            pcr_mm: p.pcr_rest_mm - draw,
            pi_mm: p.pi_rest_mm + draw,
            atp_mm: p.atp_mm,
            ph: p.ph_rest - p.ph_drop * load,
            po2,
            mbo2: po2 / (po2 + p.mb_p50),
        }
    }
}

/// Per-motor asynchronous clock after adding a deterministic crown offset.
/// Return detached, weak, power stroke or release, and swing in nm.
pub fn head(phase: f64, duty: f64) -> (u8, f64) {
    if duty <= 0. || phase >= duty {
        return (0, 0.);
    }
    let x = phase / duty;
    (
        if x < 0.2 {
            1
        } else if x < 0.85 {
            2
        } else {
            3
        },
        params().stroke_nm * ((x - 0.2) / 0.65).clamp(0., 1.),
    )
}
