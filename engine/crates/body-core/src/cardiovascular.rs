//! Closed eight-compartment periodic circulation. Reduced three-wall
//! pressure interaction, not a fibre-stress CircAdapt implementation.
//! Passive exponential filling, shared pericardium and atrial activation.
//! ADAVN-style chamber scaling (sim/circulation/female_ref_params.json,
//! PMC7734766), Ea convention PMC3809068. Illustrative loads, not a patient fit.
use serde::Deserialize;

/// Private physical boundary. Never writable in the wire request.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct HeatLossCardiacBoundary {
    pub vo2_reserve_frac: f64,
    pub blood_volume_delta_ml: f64,
    pub venous_hct_override: Option<f64>,
    pub beta_block: f64,
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq)]
#[serde(default, deny_unknown_fields)]
pub struct Input {
    #[serde(skip)]
    pub(crate) thermal: HeatLossCardiacBoundary,
    // Scale compliance, chamber volumes and valve conductance together.
    // Stressed and unstressed pools remain fractions of the same blood volume.
    #[serde(skip)]
    pub(crate) adult_scale: f64,
    /// Effective reverse-flow orifice areas, not prescribed fractions.
    pub mitral_eroa_cm2: f64,
    pub aortic_eroa_cm2: f64,
    pub systemic_resistance_scale: f64,
    /// Shift of unstressed venous volume to stressed volume (no new blood).
    pub venous_recruitment_ml: f64,
    pub contractility_scale: f64,
    pub pulmonary_resistance_scale: f64,
    pub atrial_activation: f64,
}
impl Default for Input {
    fn default() -> Self {
        Self {
            thermal: Default::default(),
            adult_scale: 1.,
            mitral_eroa_cm2: 0.,
            aortic_eroa_cm2: 0.,
            systemic_resistance_scale: 1.,
            venous_recruitment_ml: 0.,
            contractility_scale: 1.,
            pulmonary_resistance_scale: 1.,
            atrial_activation: 1.,
        }
    }
}
impl Input {
    pub(crate) fn validate(self) -> Result<(), String> {
        if !(0.0..=0.8).contains(&self.mitral_eroa_cm2)
            || !(0.0..=0.8).contains(&self.aortic_eroa_cm2)
            || !(0.5..=2.0).contains(&self.systemic_resistance_scale)
            || !(-120.0..=240.0).contains(&self.venous_recruitment_ml)
            || !(0.25..=8.).contains(&self.pulmonary_resistance_scale)
            || !(0.0..=1.).contains(&self.atrial_activation)
            || !(0.5..=1.8).contains(&self.contractility_scale)
        {
            return Err(
                "cardiovascular: invalid valve area, resistance, recruitment or contractility"
                    .into(),
            );
        }
        Ok(())
    }
}

const N: usize = 96;
const PEAK: usize = 30;
const SAMPLE: usize = 4;
const Q: f64 = 1073741824.; // binary fixed-point transfer unit, 2^-30 mL
fn transfer(v: f64) -> f64 {
    (v * Q).round() / Q
}
fn r(x: f64) -> f64 {
    (x * 1e5).round() / 1e5
}

#[derive(Clone, Copy, PartialEq)]
struct Host {
    input: Input,
    male: bool,
    hr: f64,
    svr: f64,
    lv_scale: f64,
    exercise: f64,
    pool: f64,
}
#[derive(Clone, Copy, Default)]
struct Pump {
    ed: f64,
    es: f64,
    pes: f64,
    work: f64,
    ees: f64,
    emin: f64,
    v0: f64,
}
impl Pump {
    fn observe(&mut self, v: f64, p: f64, dv: f64, next_p: f64, k: usize, apex: f64) {
        self.ed = self.ed.max(v);
        if k == 0 || v < self.es {
            self.es = v;
        }
        // Pressure at maximum activation, interpolated between the two
        // bracketing samples. Nearest-neighbour PES would still jump even
        // if the integrated pressure waveform were smooth.
        let distance = (k as f64 - apex).abs();
        if distance < 1. {
            self.pes += (1. - distance) * p;
        }
        self.work -= 0.5 * (p + next_p) * dv;
    }
    fn report(self) -> Chamber {
        let sv = self.ed - self.es;
        Chamber {
            ea_mmhg_ml: r(self.pes / sv.max(1e-9)),
            ed_elastance_mmhg_ml: r(self.emin),
            edv_ml: r(self.ed),
            ees_mmhg_ml: r(self.ees),
            ef_pct: r(100. * sv / self.ed),
            end_systolic_pressure_mmhg: r(self.pes),
            espvr_v0_ml: self.v0,
            espvr_volume_ml: r(self.v0 + self.pes / self.ees),
            esv_ml: r(self.es),
            stroke_volume_ml: r(sv),
            stroke_work_j: r(self.work * 0.000133322),
        }
    }
}

#[derive(Clone, Copy, Default)]
struct Beat {
    // Phase-zero volumes before the convergence-check cycle, in mL.
    start: [f64; 8],
    lv: Pump,
    rv: Pump,
    trace: [[f64; 4]; N / SAMPLE],
    ao: f64,
    ar: f64,
    mr: f64,
    mv: f64,
    pulmonary: f64,
    map: f64,
    la: f64,
    cvp: f64,
    drift: f64,
    periodic_error: f64,
    volume: f64,
    wave: Wave,
    peak_la: f64,
    pulmonary_vein: f64,
    peak_ra: f64,
    a_wave: f64,
    peri: f64,
    septum: f64,
    pa: f64,
}

#[derive(Clone, Copy, PartialEq)]
pub(crate) struct Wave {
    pub flow: [f64; N],
    pub lv: [f64; N],
    pub edp: f64,
    pub ra: f64,
    pub aortic_compliance: f64,
}
impl Default for Wave {
    fn default() -> Self {
        Self {
            flow: [0.; N],
            lv: [0.; N],
            edp: 0.,
            ra: 0.,
            aortic_compliance: 0.,
        }
    }
}

// dp in mmHg, R in mmHg s/mL. Implicit pressure equalization prevents
// a conducting valve overshooting equilibrium in a single timestep.
// Reverse jet via simplified Bernoulli v=50*sqrt(dp) cm/s.
#[inline]
fn valve(dp: f64, el: f64, dt: f64, res: f64, area: f64) -> f64 {
    if dp >= 0. {
        dp / (res / dt + el)
    } else if area > 0. {
        let a = dt * 50. * area;
        // Solve |dV| = a sqrt(|dp| - el |dV|) using the stable positive root.
        -(2. * a * (-dp)) / ((a * el).hypot(2. * (-dp).sqrt()) + a * el)
    } else {
        0.
    }
}

// Stressed-volume roots for the healthy female and male reference arms.
// Recompute from the original 34 bisections in tests whenever physics changes.
// These are calibration scalars, never precomputed challenge responses.
const REST: [f64; 2] = [1.071556833318027, 0.9393097659849445];

// REST was solved with the reference apex on a grid point. Use that
// fixed phase origin, then carry the entire rate-dependent displacement
// in fractional bins. Never round a patient's phase or switch timing laws
// at exercise onset. This translation leaves the HR slope unchanged.
fn activation_apex(male: bool, systolic: f64) -> f64 {
    let reference_hr: f64 = if male { 66. } else { 72. };
    let reference = PEAK as f64 * (reference_hr / 66.).powf(0.45);
    reference.round() + (PEAK as f64 * systolic - reference)
}

#[cfg(test)]
fn bisect_reference(male: bool) -> f64 {
    let (hr, sv, map) = if male {
        (66., 76., 92.)
    } else {
        (72., 64., 88.)
    };
    let basal = Host {
        input: Input::default(),
        male,
        lv_scale: 1.,
        exercise: 0.,
        hr,
        // Same four-decimal resistance boundary exported by autonomic.
        svr: (((map - 4.) * 1000. / (hr * sv)) * 1e4_f64).round() / 1e4,
        pool: 0.,
    };
    // Nonlinear filling requires a scalar root, not linear scaling.
    let (mut lo, mut hi) = (0.5, 1.65);
    for _ in 0..34 {
        let m = 0.5 * (lo + hi);
        if circuit(basal, m, None).ao < sv {
            lo = m;
        } else {
            hi = m;
        }
    }
    (lo + hi) * 0.5
}

#[cfg(test)]
fn solve(h: Host) -> Beat {
    circuit(h, REST[h.male as usize], None)
}

fn circuit(h: Host, stressed_scale: f64, seed: Option<[f64; 8]>) -> Beat {
    run_circuit(h, stressed_scale, seed, Projection::Waveform)
}

#[derive(Clone, Copy)]
enum Projection {
    PhaseZero,
    Waveform,
    RateKnot,
}

fn run_circuit(
    h: Host, stressed_scale: f64, seed: Option<[f64; 8]>, projection: Projection,
) -> Beat {
    // Keep the calibrated fixed-point map exactly at the legacy resting boundary.
    let dynamic = h.exercise > 0. || h.input.thermal.blood_volume_delta_ml != 0. || h.lv_scale != 1.;
    if dynamic || h.hr != (if h.male { 66. } else { 72. }) {
        periodic_map::<true, true>(h, stressed_scale, seed, projection)
    } else {
        periodic_map::<false, false>(h, stressed_scale, seed, projection)
    }
}

fn periodic_map<const PRECISE: bool, const ACCEL: bool>(
    h: Host, stressed_scale: f64, seed: Option<[f64; 8]>, projection: Projection,
) -> Beat {
    // The fine binary lattice keeps each edge exactly paired. At 2^-40 mL
    // the eight-pool sums still fit exactly in the mantissa.
    let quantize = |x: f64| if PRECISE {
        const UNIT: f64 = Q * 1024.;
        (x * UNIT).round() / UNIT
    } else { transfer(x) };
    let scale = h.input.adult_scale * if h.male { 1.0 } else { 0.794 };
    let resting_volume = h.input.adult_scale * if h.male { 5300.0 } else { 3900.0 };
    let change = h.input.thermal.blood_volume_delta_ml;
    let volume = resting_volume + change;
    let recruitment = crate::autonomic::work_recruitment(h.exercise);
    let adrenergic = recruitment * (1. - h.input.thermal.beta_block);
    // Developmental reserve gains. Exercise recruits venous return,
    // lung vessels and effective inflow conductance alongside inotropy.
    let valve_scale = scale * (1. + 1.6 * recruitment);
    let dt = 60. / (h.hr * N as f64);
    // RV, PA, pulmonary veins, LV, systemic artery, systemic veins, LA, RA.
    // Stressed volumes above vascular unstressed capacity and ventricular V0.
    let es_lv = 2.05 * h.lv_scale * h.input.contractility_scale * (1. + 1.6 * adrenergic) / scale;
    let es_rv = 0.54 * h.input.contractility_scale * (1. + 1.6 * adrenergic) / scale;
    let ed_lv = 0.061 / scale;
    let ed_rv = 0.030 / scale;
    // All trial cycles see identical phase coefficients. Keep the original
    // multiply/divide order, including for the separate atrial pressure terms.
    let mut e = [[0.; 7]; N];
    // Systole shortens less than the RR interval as rate increases.
    let systolic = (h.hr / 66.).powf(0.45 - 0.39 * adrenergic).clamp(0.8, 1.45);
    let apex = activation_apex(h.male, systolic);
    for (i, a) in e.iter_mut().enumerate() {
        let t = i as f64;
        let x = if t <= apex {
            t / apex
        } else {
            (1. - (t - apex) / (18. * systolic)).max(0.)
        };
        let kick = ((i as f64 - 74.) / 22.).clamp(0., 1.);
        let active = 0.5 - 0.5 * (std::f64::consts::PI * x).cos();
        let kick = h.input.atrial_activation * (std::f64::consts::PI * kick).sin().powi(2);
        *a = [
            (1. - active) / (1. + adrenergic),
            0.72 + 2. * active,
            active * es_lv,
            active * es_rv,
            kick,
            0.19 * kick / scale,
            0.095 * kick / scale,
        ];
    }
    let ea = 1. / (1.55 * scale);
    let ev = (1. + 0.25 * recruitment) / (72. * scale);
    let ep = 1. / (5. * scale);

    let rs = h.svr * 0.06 * h.input.systemic_resistance_scale;
    let rp = 0.095 * h.input.pulmonary_resistance_scale / scale / (1. + 1.8 * recruitment);
    let mut v =
        [120., 85., 65., 130., 140., 350., 46., 48.].map(|x| transfer(x * scale * stressed_scale));
    // Venous recruitment redistributes existing blood. Withdrawal alone
    // changes total volume, with the remaining loss in the unstressed pool.
    let mobilisation = (0.08 * resting_volume * recruitment)
        .min(0.65 * (volume - v.iter().sum::<f64>()).max(0.));
    let shift_ml = h.input.venous_recruitment_ml + mobilisation - h.pool + 0.28 * change;
    let recruit = transfer(if change < 0. { shift_ml.max(10. - v[5]) } else { shift_ml });
    v[5] += recruit;
    let unstressed = volume - v.iter().sum::<f64>();
    if let Some(initial) = seed {
        // Seed keys always have identical recruitment and stressed volume.
        // Every transfer is a binary 2^-30 mL multiple, including at restart.
        let mut initial = initial;
        if matches!(projection, Projection::RateKnot) {
            initial[5] += v.iter().sum::<f64>() - initial.iter().sum::<f64>();
        }
        if initial[5] > 0. {
            debug_assert_eq!(initial.iter().sum::<f64>(), v.iter().sum::<f64>());
            v = initial;
        }
    }
    let mut beat = Beat::default();
    let mut capture = false;
    let mut last_shift = 0.;
    let mut prior = [[0.; 8]; 3];
    for cycle in 0..192 {
        let start = v;
        capture |= cycle == 191;
        if capture {
            // Interpolation consumes only the start of the *preceding*
            // cycle. The reporting cycle never writes it, even when the
            // iteration cap forces capture. Do not return the newer v.
            if matches!(projection, Projection::PhaseZero) {
                return beat;
            }
            beat.lv = Pump {
                ees: es_lv,
                emin: ed_lv,
                v0: 10. * scale,
                ..Default::default()
            };
            beat.rv = Pump {
                ees: es_rv,
                emin: ed_rv,
                v0: 12. * scale,
                ..Default::default()
            };
            beat.volume = volume;
        }
        for k in 0..N {
            let [pass, stiffness, lv_active, rv_active, kick, la_active, ra_active] = e[k];
            let [vr, _, _, vl, _, _, al, ar] = v.map(|x| x / scale);
            // A compliant septum responds to relative loading. Positive
            // displacement reduces LV capacity at fixed contained volume.
            let peri = 0.55 * ((vr + vl + al + ar - 330.) / 49.).clamp(-10., 5.).exp();
            let wall = |x: f64, b: f64, p: f64| {
                let exp = (b * x).clamp(-5., 8.).exp();
                (p * (exp - 1.), p * b * exp / scale)
            };
            // Reduced three-wall force balance in diastole. Solve the
            // pressure difference about a pre-stressed reference shape
            // against the septal tangent stiffness (mmHg/mL) and a
            // cubic strain stiffening term. Active tension stiffens the
            // septum. This does not reconstruct full TriSeg fibre geometry.
            let mut shift = if ACCEL { last_shift } else { 0. };
            let (mut lp, mut dlv) = wall(vl + shift, 0.035, 0.085);
            let (mut rpv, mut drv) = wall(vr - shift, 0.019, 0.42);
            for _ in 0..if PRECISE { 12 } else { 4 } {
                let force = rpv - lp + 4.5 - shift * (stiffness + 0.005 * shift * shift);
                let next =
                    shift + force / (stiffness + 0.015 * shift * shift + (dlv + drv) * scale);
                // Require a representable fixed point too. A residual-only
                // shortcut can flip a binary transfer at its rounding midpoint.
                if force.abs() < 1e-11 && (PRECISE || next == shift) {
                    break;
                }
                shift = next;
                (lp, dlv) = wall(vl + shift, 0.035, 0.085);
                (rpv, drv) = wall(vr - shift, 0.019, 0.42);
            }
            last_shift = shift;
            let (lap, dla) = wall(al, 0.052, 0.80);
            let (rap, dra) = wall(ar, 0.023, 1.9);
            let lv = pass * dlv + lv_active;
            let rv = pass * drv + rv_active;
            let ph = peri + pass * lp + lv_active * v[3];
            let pr = peri + pass * rpv + rv_active * v[0];
            let pl = peri + lap + 0.19 * al * kick;
            let pv = peri + rap + 0.095 * ar * kick;
            let la = dla + la_active;
            let ra = dra + ra_active;
            let pp = ep * v[1];
            let pa = ea * v[4];
            let (ven_l, el) = wall(v[2] / scale, 0.024, 2.8);
            let inlet_l = quantize((ven_l - pl) / (0.018 / valve_scale / dt + el + la));
            let inlet_r = quantize((ev * v[5] - pv) / (0.012 / valve_scale / dt + ev + ra));
            let pulmonary = quantize(valve(pr - pp, rv + ep, dt, 0.009 / valve_scale, 0.));
            let lung = quantize((pp - ven_l) / (rp / dt + ep + el));
            let mitral = quantize(valve(
                pl - ph,
                lv + la,
                dt,
                0.007 / valve_scale,
                h.input.mitral_eroa_cm2,
            ));
            let aorta = quantize(valve(
                ph - pa,
                lv + ea,
                dt,
                0.012 / valve_scale,
                h.input.aortic_eroa_cm2,
            ));
            let peripheral = quantize((pa - ev * v[5]) / (rs / dt + ea + ev));
            let tricuspid = quantize(valve(pv - pr, rv + ra, dt, 0.004 / valve_scale, 0.));
            let dl = mitral - aorta;
            let dr = tricuspid - pulmonary;
            if capture {
                beat.lv
                    .observe(v[3] + beat.lv.v0, ph, dl, ph + lv * dl, k, apex);
                beat.rv
                    .observe(v[0] + beat.rv.v0, pr, dr, pr + rv * dr, k, apex);
                if k % SAMPLE == 0 {
                    beat.trace[k / SAMPLE] = [v[3] + beat.lv.v0, ph, v[0] + beat.rv.v0, pr].map(r);
                }
                beat.wave.flow[k] = aorta / dt;
                beat.wave.lv[k] = ph;
                if k == 0 {
                    beat.wave.edp = ph;
                    beat.septum = shift * scale;
                }
                if kick > 0.01 {
                    beat.a_wave += mitral.max(0.);
                }
                beat.peak_la = beat.peak_la.max(pl);
                beat.peak_ra = beat.peak_ra.max(pv);
                beat.peri += peri / N as f64;
                beat.pa += pp / N as f64;
                beat.ao += aorta.max(0.);
                beat.ar += (-aorta).max(0.);
                beat.mv += mitral.max(0.);
                beat.mr += (-mitral).max(0.);
                beat.pulmonary += pulmonary;
                beat.pulmonary_vein += ven_l / N as f64;
                beat.la += pl / N as f64;
                beat.cvp += pv / N as f64;
                beat.map += pa / N as f64;
            }
            v[0] += dr;
            v[1] += pulmonary - lung;
            v[2] += lung - inlet_l;
            v[6] += inlet_l - mitral;
            v[3] += dl;
            v[4] += aorta - peripheral;
            v[5] += peripheral - inlet_r;
            v[7] += inlet_r - tricuspid;
        }
        beat.drift = beat
            .drift
            .max((unstressed + v.iter().sum::<f64>() - volume).abs());
        beat.periodic_error = (0..8).map(|i| (v[i] - start[i]).abs()).fold(0., f64::max);
        if capture {
            break;
        }
        capture = beat.periodic_error < if matches!(projection, Projection::RateKnot) {
            1e-12
        } else if PRECISE { 1e-11 } else { 1e-7 };
        if ACCEL && !capture {
            let step: [f64; 8] = std::array::from_fn(|i| v[i] - start[i]);
            // Every fourth beat, eliminate up to three residual modes by
            // orthogonalised Anderson extrapolation. Carry the associated
            // image differences through the same basis change.
            let index = cycle % 4;
            if index < 3 {
                prior[index] = step;
            } else {
                let mut q = [[0.; 8]; 3];
                let mut y = [[0.; 8]; 3];
                let mut correction = [0.; 8];
                let dot = |a: &[f64; 8], b: &[f64; 8]| a.iter().zip(b).map(|(x,y)| x*y).sum::<f64>();
                for j in 0..3 {
                    let after = if j < 2 { prior[j+1] } else { step };
                    let mut col = std::array::from_fn(|i| prior[j][i] - after[i]);
                    let mut change = after;
                    for k in 0..j {
                        let factor = dot(&col, &q[k]);
                        for i in 0..8 {
                            col[i] -= factor * q[k][i];
                            change[i] -= factor * y[k][i];
                        }
                    }
                    let norm = dot(&col,&col).sqrt();
                    if norm <= 1e-12 { continue; }
                    q[j] = col.map(|v| v / norm);
                    y[j] = change.map(|v| v / norm);
                    let ratio = dot(&step, &q[j]);
                    for i in 0..8 { correction[i] += ratio * y[j][i]; }
                }
                // Pair every correction with the systemic venous pool.
                // Reject ill-conditioned or nonphysical extrapolations.
                let mut next = v;
                for i in [0,1,2,3,4,6,7] {
                    let dv = quantize(correction[i]);
                    next[i] += dv;
                    next[5] -= dv;
                }
                if (0..8).all(|i| next[i] > 0. && (next[i]-v[i]).abs() < 10.*beat.periodic_error) {
                    v = next;
                }
            }
        }
        beat.start = start;
    }
    beat.wave.ra = beat.cvp;
    beat.wave.aortic_compliance = 1. / ea;
    beat
}

// Reuse only exact periodic solutions at identical boundary conditions.
// The beat clock is sampled separately and never memoised.
thread_local! {
    static BEATS: std::cell::RefCell<std::collections::VecDeque<(Host,Beat)>> =
        const { std::cell::RefCell::new(std::collections::VecDeque::new()) };
}
thread_local! {
    static SEEDS: std::cell::RefCell<std::collections::VecDeque<(Host, [f64; 8])>> =
        const { std::cell::RefCell::new(std::collections::VecDeque::new()) };
}

// Predict only phase-zero volumes, not pressure, flow or a finished beat.
// Changing renal preload is an independent axis. The initial guess uses
// the enclosing rectangle at fixed valve and afterload settings. Each
// corner is solved cold on exactly the same grid regardless of history, so
// a different caller, cache eviction or checkpoint replay cannot change the
// result. The requested host still has to pass the periodicity test.
fn seed(h: Host) -> Option<[f64; 8]> {
    if (Input { venous_recruitment_ml: 0., ..h.input }) != Input::default()
        || h.lv_scale == r(h.lv_scale) || (h.exercise > 0. && h.input.venous_recruitment_ml != 0.) {
        return None;
    }
    let scaled = h.lv_scale * 1e5;
    let lower = scaled.floor();
    let weight = scaled - lower;
    let preload = h.input.venous_recruitment_ml;
    let low = (preload * 128.).floor() / 128.;
    let knot = |i: f64, venous_recruitment_ml| {
        let key = Host {
            input: Input { venous_recruitment_ml, ..h.input },
            lv_scale: i / 1e5,
            ..h
        };
        SEEDS.with(|seeds| {
            let mut seeds = seeds.borrow_mut();
            if let Some((_, start)) = seeds.iter().find(|(k, _)| *k == key) {
                return *start;
            }
            let start = run_circuit(key, REST[key.male as usize], None, Projection::PhaseZero).start;
            if seeds.len() == 32 {
                seeds.pop_front();
            }
            seeds.push_back((key, start));
            start
        })
    };
    let along_lv = |recruit| {
        let a = knot(lower, recruit);
        let b = knot(lower + 1., recruit);
        std::array::from_fn::<_, 8, _>(|i| a[i] + weight * (b[i] - a[i]))
    };
    let a = along_lv(low);
    let b = if preload == low { a } else { along_lv(low + 1. / 128.) };
    let mut total = knot(lower, low).iter().sum::<f64>();
    if preload != low { total += transfer(preload - h.pool) - transfer(low - h.pool); }
    let mut v = std::array::from_fn(|i| {
        let guess = a[i] + 128. * (preload - low) * (b[i] - a[i]);
        (guess * (Q * 1024.)).round() / (Q * 1024.)
    });
    // Assign rounding to the venous pool so the requested (not predicted)
    // stressed volume is exactly conserved.
    v[5] += total - v.iter().sum::<f64>();
    Some(v)
}

// A structural trajectory can visit hundreds of distinct, slowly
// changing LV states. Keep these separate from the short valve/tilt
// working set. The index is only a lookup hint. Require exact equality
// of all boundary conditions before reusing a periodic solution.
#[derive(Default)]
struct StructuralBeats {
    by_lv: std::collections::BTreeMap<(bool, u64), Box<(Host, Beat)>>,
    fifo: std::collections::VecDeque<(bool, u64)>,
}
thread_local! {
    static STRUCTURAL: std::cell::RefCell<StructuralBeats> = Default::default();
}
fn periodic(h: Host) -> Beat {
    if h.lv_scale != 1. && h.input == Input::default() {
        let index = (h.male, h.lv_scale.to_bits());
        return STRUCTURAL.with_borrow_mut(|memo| {
            if let Some(pair) = memo.by_lv.get(&index) {
                if pair.0 == h {
                    return pair.1;
                }
            } else {
                // Two reference trajectories of at most 913 four-day steps.
                if memo.fifo.len() == 2048 {
                    if let Some(old) = memo.fifo.pop_front() { memo.by_lv.remove(&old); }
                }
                memo.fifo.push_back(index);
            }
            let beat = circuit(h, REST[h.male as usize], seed(h));
            memo.by_lv.insert(index, Box::new((h, beat)));
            beat
        });
    }
    BEATS.with(|cache| {
        let mut c = cache.borrow_mut();
        if let Some((_, beat)) = c.iter().find(|(key, _)| *key == h) {
            return *beat;
        }
        let beat = circuit(h, REST[h.male as usize], seed(h));
        // A day includes both forward and reverse tilt trajectories.
        if c.len() == 256 {
            c.pop_front();
        }
        c.push_back((h, beat));
        beat
    })
}

// QT history consumes only HR. Without a pressure reflex coupled()
// cannot change the input rate. Keep the same reporting precision.
pub(crate) fn held_rate(input: Input, a: &crate::autonomic::AutonomicOutput, rate_scale: f64) -> Option<f64> {
    if a.json["chemoreflex_and_ventilation"]["airway_obstruction_fraction"]
        .as_f64().is_some_and(|x| x > 0.) {
        return None;
    }
    held_sinus_rate(input, a.hr_bpm, a.exercise_drive, rate_scale)
}

// Only for an unobstructed airway. A pressure response requires the
// original full beat. The rate scale and rounding belong to this reader.
pub(crate) fn held_sinus_rate(input: Input, sinus: f64, drive: f64, rate_scale: f64) -> Option<f64> {
    if input.thermal.blood_volume_delta_ml < 0. || input.mitral_eroa_cm2 > 0.
        || input.aortic_eroa_cm2 > 0. || input.pulmonary_resistance_scale != 1. {
        return None;
    }
    let hr = (sinus * rate_scale).clamp(30., 220.);
    Some(if input.thermal.vo2_reserve_frac.max(drive) > 0. { hr } else { r(hr) })
}

// A damped baroreceptor response to the incremental valve / lung load.
// Venoconstriction recruits existing unstressed volume. Keep the baseline
// exercise, tilt and drug effects from the host controller exactly once.
fn coupled(h: Host, gain: f64) -> (Host, Beat) {
    let mut trial = h;
    let mut beat = periodic(h);
    let loss = h.input.thermal.blood_volume_delta_ml < 0.;
    if loss || h.input.mitral_eroa_cm2 > 0.
        || h.input.aortic_eroa_cm2 > 0.
        || h.input.pulmonary_resistance_scale != 1.
    {
        let baseline = periodic(Host {
            input: Input {
                mitral_eroa_cm2: 0.,
                aortic_eroa_cm2: 0.,
                pulmonary_resistance_scale: 1.,
                thermal: HeatLossCardiacBoundary { blood_volume_delta_ml: 0., ..h.input.thermal },
                ..h.input
            },
            ..h
        });
        let mut reflex = 0.;
        for _ in 0..4 {
            // Mean arterial and low-pressure volume reflexes. Use
            // effective forward stroke volume; regurgitant volume is internal.
            let pressure_loss = 1. - beat.map / baseline.map.max(1.);
            let stroke_loss = 1. - (beat.ao - beat.ar) / baseline.ao.max(1.);
            let error = (2. * pressure_loss + stroke_loss) / 3.;
            reflex += 0.38 * (gain * (error * 4.).tanh() - reflex);
            // The unstressed share of withdrawal has already buffered
            // preload. Only recruit a small additional venous reserve.
            let hr_gain = if loss { 0.32 } else { 0.48 };
            trial.hr = (h.hr * (1. + hr_gain * reflex)).clamp(30., 220.);
            trial.svr = h.svr * (1. + 0.32 * reflex);
            trial.pool = h.pool - h.input.adult_scale * (if h.male { 5300. } else { 3900. }) * (if loss { 0.02 } else { 0.10 }) * reflex;
            beat = periodic(trial);
        }
    }
    (trial, beat)
}
// One integration call owns its phase-zero guesses. No beat or response is
// reused. A failed warm solve always falls back to the ordinary cold solver.
#[derive(Default)]
pub(crate) struct RateSeeds(std::cell::Cell<[Option<(f64, [f64;8])>;4]>);

impl RateSeeds {
    fn beat(&self, h: Host) -> Beat {
        let mut slots = self.0.get();
        let slot = slots.iter().position(|s| s.is_some_and(|x| x.0 == h.exercise))
            .or_else(|| slots.iter().position(Option::is_none)).unwrap_or(3);
        let b = periodic_map::<true,true>(h, REST[h.male as usize],
            slots[slot].map(|v| v.1), Projection::RateKnot);
        if b.periodic_error < 1e-12 && b.start.iter().all(|v| *v > 0.) {
            slots[slot] = Some((h.exercise, b.start));
            self.0.set(slots);
            b
        } else {
            periodic(h)
        }
    }
}

pub(crate) fn evaluate(
    input: Input,
    male: bool,
    autonomic: &crate::autonomic::AutonomicOutput,
    lv_scale: f64,
    clock_us: u64,
    pressure_scale: f64,
    rate_scale: f64,
    reflex_gain: f64,
) -> (Report, Option<f64>, Wave) {
    evaluate_pump::<false>(None, input, male, autonomic, lv_scale, clock_us, pressure_scale, rate_scale, reflex_gain)
}

// The conserved host must never iterate on display-rounded operating
// points. The public snapshot keeps the historical presentation convention.
pub(crate) fn evaluate_pump<const FEEDBACK: bool>(
    seeds: Option<&RateSeeds>,
    input: Input,
    male: bool,
    autonomic: &crate::autonomic::AutonomicOutput,
    lv_scale: f64,
    clock_us: u64,
    pressure_scale: f64,
    rate_scale: f64,
    reflex_gain: f64,
) -> (Report, Option<f64>, Wave) {
    let mut input = input;
    if autonomic.json["chemoreflex_and_ventilation"]["airway_obstruction_fraction"]
        .as_f64().is_some_and(|x| x > 0.) {
        // Smooth HPV recruitment by hypoxic units. Arterial O2 is a
        // whole-lung proxy for regional alveolar oxygen tension.
        let deficit = (90. - autonomic.pao2_mmhg.unwrap_or(15.)).max(0.);
        input.pulmonary_resistance_scale *= 1. + 2. * deficit.powi(2) / (25_f64.powi(2) + deficit.powi(2));
    }
    let exercise = input.thermal.vo2_reserve_frac.max(autonomic.exercise_drive);
    let h = Host {
        input,
        male,
        lv_scale,
        exercise,
        hr: (autonomic.hr_bpm * rate_scale).clamp(30., 220.),
        svr: autonomic.pump_svr_mmhg_min_l
            .clamp(if exercise > 0. { 2. } else { 5. }, 45.)
            * pressure_scale,
        pool: autonomic.pooled_venous_ml.clamp(0., 800.) * 0.25,
    };
    let (h, b) = if let Some(s) = seeds.filter(|_| rate_scale != 1. && h.lv_scale == 1.
        && input.thermal.blood_volume_delta_ml == 0. && input.mitral_eroa_cm2 == 0.
        && input.aortic_eroa_cm2 == 0. && input.pulmonary_resistance_scale == 1.) {
        (h, s.beat(h))
    } else {
        coupled(h, reflex_gain)
    };
    let forward = b.ao - b.ar;
    let total = b.ao + b.mr;
    let full = FEEDBACK || h.exercise > 0.;
    let sample = |v: f64| if full { v } else { r(v) };
    let co = if full {
        forward * h.hr / 1000.
    } else {
        (forward * h.hr * 1e4).round() / 1e7
    };
    let delivery = Some(co);
    let frame =
        ((clock_us as u128 * (h.hr * 1e5).round() as u128) % 6_000_000_000_000u128) as f64 / 6e12;
    let valve = |area: f64, reverse: f64, sv: f64| {
        let f = reverse / sv.max(1e-12);
        let grade = if area == 0. {
            "none"
        } else if f < 0.3 {
            "mild"
        } else if f < 0.5 {
            "moderate"
        } else {
            "severe"
        };
        Valve {
            eroa_cm2: area,
            regurgitant_fraction: f,
            regurgitant_ml: reverse,
            rf_band: grade,
        }
    };
    (
        Report {
            aortic: valve(input.aortic_eroa_cm2, b.ar, b.ao),
            aortic_forward_ml: b.ao,
            atrial_window_inflow_ml: b.a_wave,
            blood_volume_ml: b.volume,
            end_diastolic_lv_mmhg: b.wave.edp,
            forward_co_l_min: co,
            hr_bpm: sample(h.hr),
            la_peak_mmhg: b.peak_la,
            r#loop: b.trace,
            loop_columns: ["lv_ml", "lv_mmhg", "rv_ml", "rv_mmhg"],
            lv: b.lv.report(),
            map_mmhg: sample(b.map),
            max_beat_drift_ml: b.drift,
            mean_la_pulmonary_venous_mmhg: sample(b.la),
            mean_pulmonary_vein_mmhg: b.pulmonary_vein,
            mean_ra_mmhg: sample(b.cvp),
            mitral: valve(input.mitral_eroa_cm2, b.mr, total),
            mitral_inflow_ml: b.mv,
            model: "periodic_8_pool_v2",
            net_forward_sv_ml: forward,
            pericardial_mean_mmhg: b.peri,
            periodic_error_ml: b.periodic_error,
            phase: frame,
            pulmonary_arterial_mean_mmhg: b.pa,
            pulmonary_forward_ml: b.pulmonary,
            ra_peak_mmhg: b.peak_ra,
            rv: b.rv.report(),
            scope: "Periodic host snapshot. RF bands alone are not clinical grades.",
            septal_displacement_ml: b.septum,
            svr_mmhg_min_l: h.svr * input.systemic_resistance_scale,
            total_lv_ejected_ml: total,
            venous_mobilisation_ml: -h.pool + input.venous_recruitment_ml
                + 0.08 * h.input.adult_scale * (if h.male { 5300. } else { 3900. })
                    * crate::autonomic::work_recruitment(exercise),
        },
        delivery,
        b.wave,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exercise_pump_crosses_fractional_apex_without_a_pressure_step() {
        let effort = 0.8;
        for male in [false, true] {
            let pump = |hr| coupled(Host {
                male, hr, exercise: effort, svr: 5.4, lv_scale: 1., pool: 0.,
                input: Input { aortic_eroa_cm2: 0.6, ..Default::default() },
            }, 1.).1;
            // Retain the previous regression point as well as the new apex.
            for recruitment in [2. * effort / (1. + effort), crate::autonomic::work_recruitment(effort)] {
                let rate = 66. * (31.5 / PEAK as f64).powf(1. / (0.45 - 0.39 * recruitment));
                let a = pump(rate - 1e-9);
                let b = pump(rate + 1e-9);
                for beat in [a, b] {
                    assert!(beat.drift < 1e-12 && beat.periodic_error < 1e-7);
                }
                for (x, y) in [(a.map, b.map), (a.cvp, b.cvp), (a.la, b.la), (a.ao, b.ao)] {
                    assert!((x - y).abs() < 1e-6, "{male}: {x} vs {y}");
                }
            }
        }
    }

    #[test]
    fn fractional_timing_is_continuous_with_and_without_work() {
        for male in [false, true] {
            let hr: f64 = if male { 66. } else { 72. };
            let svr = if male { 17.5439 } else { 18.2292 };
            let at = |hr, exercise| solve(Host {
                male, hr, exercise, svr, lv_scale: 1., pool: 0., input: Input::default(),
            });
            let compare = |a: Beat, b: Beat| {
                for (x, y) in [(a.map,b.map), (a.ao,b.ao), (a.la,b.la),
                               (a.lv.pes,b.lv.pes), (a.rv.pes,b.rv.pes)] {
                    assert!((x-y).abs() < 1e-6, "{male}: {x} vs {y}");
                }
            };
            compare(at(hr, 0.), at(hr, 1e-12));
            for work in [0., 0.8] {
                for recruitment in [2. * work / (1. + work), crate::autonomic::work_recruitment(work)] {
                    let power = 0.45 - 0.39 * recruitment;
                    // Cover both the former boundary and the translated half bin.
                    for shift in [0., activation_apex(male, 1.) - PEAK as f64] {
                        let rate = 66. * ((31.5 - shift) / PEAK as f64).powf(1. / power);
                        compare(at(rate - 1e-9, work), at(rate + 1e-9, work));
                    }
                }
            }
        }
    }

    #[test]
    fn rate_knot_warm_starts_conserve_and_track_cold() {
        for male in [false,true] {
            let seeds = RateSeeds::default();
            let mut peak = 0_f64;
            let mut residual = 0_f64;
            for exercise in [0., 0.1, 0.3] {
                for hr in [63., 63.01, 62.8, 63.13] {
                    let h = Host {male,hr,svr:17.,lv_scale:1.,exercise,pool:0.,input:Input::default()};
                    let warm = seeds.beat(h);
                    let cold = periodic_map::<true,true>(h, REST[male as usize], None, Projection::RateKnot);
                    assert!(warm.drift < 1e-12);
                    residual = residual.max(warm.periodic_error);
                    for (a,b) in [(warm.ao,cold.ao),(warm.map,cold.map),(warm.cvp,cold.cvp)] {
                        peak = peak.max((a-b).abs());
                    }
                }
            }
            eprintln!("PUMP124 male={male} delta={peak:e} residual={residual:e}");
            assert!(peak < 1e-9 && residual < 1e-12);
        }
    }

    #[test]
    fn acceleration_matches_converged_unaccelerated_circulation() {
        for male in [false, true] {
            let hr = if male { 66. } else { 72. };
            let r = if male { 17.5439 } else { 18.2292 };
            for (rate,svr,lv,work,loss) in [(hr,r,1.,0.,0.), (hr,r,0.5,0.,0.),
                (100.,9.,0.81,0.,0.), (hr,r*190./120.,0.986641,0.,0.),
                (172.,5.4,1.,0.94,0.), (84.,21.,1.,0.,-800.)] {
                let mut host=Host {male,hr:rate,svr,lv_scale:lv,exercise:work,
                    pool:0.,input:Input::default()};
                host.input.thermal.blood_volume_delta_ml = loss;
                if lv == 0.986641 { host.input.venous_recruitment_ml = -12.99899; }
                let scale = REST[male as usize];
                let a = periodic_map::<true,true>(host,scale,seed(host),Projection::Waveform);
                let b = periodic_map::<true,false>(host,scale,None,Projection::Waveform);
                assert!(a.drift < 1e-12 && a.periodic_error < 1e-9);
                for (x,y) in [(a.ao,b.ao),(a.map,b.map),(a.pa,b.pa),(a.cvp,b.cvp),
                    (a.la,b.la),(a.mv,b.mv),(a.lv.ed,b.lv.ed),(a.rv.ed,b.rv.ed)] {
                    assert!((x-y).abs()<1e-9, "male {male}, HR {rate}: {x} vs {y}");
                }
            }
        }
    }

    #[test]
    fn resting_roots_match_full_bisection() {
        for male in [false, true] {
            assert_eq!(REST[male as usize], bisect_reference(male));
        }
    }

    #[test]
    fn phase_zero_matches_full_cold_knot_bitwise() {
        for male in [false, true] {
            // Include both sides of the precise / legacy boundary, a
            // nonzero preload rectangle, and the exercise seed path.
            for (lv_scale, preload, exercise) in [
                (1., 0., 0.), (0.99999, 0., 0.), (0.98664, -13., 0.),
                (0.98665, -13. + 1. / 128., 0.), (0.81, 0., 0.1),
            ] {
                let h = Host {
                    input: Input { venous_recruitment_ml: preload, ..Input::default() },
                    male, lv_scale, exercise, pool: 0.,
                    hr: if male { 66. } else { 72. },
                    svr: if male { 17.5439 } else { 18.2292 },
                };
                let fast = run_circuit(h, REST[male as usize], None, Projection::PhaseZero);
                let full = solve(h);
                assert_eq!(fast.start.map(f64::to_bits), full.start.map(f64::to_bits));
                assert!(fast.wave == Wave::default());
                assert!(full.ao > 0.);
            }
        }
    }

    #[test]
    fn periodic_seeds_are_history_independent_and_resolve_distinct_drives() {
        for male in [false, true] {
            let h = Host {
                input: Input::default(),
                male,
                hr: 71.000001,
                svr: 17.712341,
                lv_scale: 0.810001,
                exercise: 0.1,
                pool: 21.,
            };
            let adjacent = Host {
                lv_scale: 0.810004,
                ..h
            };
            assert!(seed(h).is_some());
            let a = periodic(h);
            let b = periodic(adjacent);
            assert_ne!(a.ao, b.ao);
            assert_eq!(a.drift, 0.);
            assert!(a.periodic_error < 1e-7);
            assert_eq!(b.drift, 0.);
            BEATS.with(|c| c.borrow_mut().clear());
            STRUCTURAL.with_borrow_mut(|c| *c = StructuralBeats::default());
            SEEDS.with(|c| c.borrow_mut().clear());
            let replay = periodic(adjacent);
            assert_eq!(b.trace, replay.trace);
            assert_eq!(b.ao, replay.ao);
            assert!(b.wave == replay.wave);
            let cold = solve(h);
            assert!((cold.ao - a.ao).abs() < 1e-6);
            assert!((cold.map - a.map).abs() < 1e-6);
        }
    }

    #[test]
    fn closed_circuit_and_valve_budgets() {
        for male in [false, true] {
            for mr in [0., 0.15, 0.4, 0.8] {
                for ar in [0., 0.1, 0.3, 0.8] {
                    let h = Host {
                        input: Input {
                            mitral_eroa_cm2: mr,
                            aortic_eroa_cm2: ar,
                            ..Default::default()
                        },
                        male,
                        hr: if male { 66. } else { 72. },
                        lv_scale: 1.,
                        svr: 18.,
                        exercise: 0.,
                        pool: 0.,
                    };
                    let b = solve(h);
                    assert!(b.drift <= 1e-11 && b.periodic_error < 1e-5);
                    assert!(b.ao > b.ar && (b.ao - b.ar - b.pulmonary).abs() < 1e-5);
                    assert!((b.mv - b.mr - b.ao + b.ar).abs() < 1e-5);
                    assert!(b.lv.work > 0. && b.rv.work > 0.);
                }
            }
        }
    }
}

// The field order matches the canonical, sorted JSON object.
#[derive(Clone, serde::Serialize)]
struct Chamber {
    ea_mmhg_ml: f64,
    ed_elastance_mmhg_ml: f64,
    edv_ml: f64,
    ees_mmhg_ml: f64,
    ef_pct: f64,
    end_systolic_pressure_mmhg: f64,
    espvr_v0_ml: f64,
    espvr_volume_ml: f64,
    esv_ml: f64,
    stroke_volume_ml: f64,
    stroke_work_j: f64,
}

#[derive(Clone, serde::Serialize)]
struct Valve {
    eroa_cm2: f64,
    regurgitant_fraction: f64,
    regurgitant_ml: f64,
    rf_band: &'static str,
}

#[derive(Clone, serde::Serialize)]
pub(crate) struct Report {
    aortic: Valve,
    aortic_forward_ml: f64,
    atrial_window_inflow_ml: f64,
    blood_volume_ml: f64,
    end_diastolic_lv_mmhg: f64,
    pub(crate) forward_co_l_min: f64,
    pub(crate) hr_bpm: f64,
    la_peak_mmhg: f64,
    r#loop: [[f64; 4]; N / SAMPLE],
    loop_columns: [&'static str; 4],
    lv: Chamber,
    pub(crate) map_mmhg: f64,
    max_beat_drift_ml: f64,
    pub(crate) mean_la_pulmonary_venous_mmhg: f64,
    mean_pulmonary_vein_mmhg: f64,
    pub(crate) mean_ra_mmhg: f64,
    mitral: Valve,
    mitral_inflow_ml: f64,
    model: &'static str,
    pub(crate) net_forward_sv_ml: f64,
    pericardial_mean_mmhg: f64,
    periodic_error_ml: f64,
    phase: f64,
    pub(crate) pulmonary_arterial_mean_mmhg: f64,
    pulmonary_forward_ml: f64,
    ra_peak_mmhg: f64,
    rv: Chamber,
    scope: &'static str,
    septal_displacement_ml: f64,
    pub(crate) svr_mmhg_min_l: f64,
    total_lv_ejected_ml: f64,
    venous_mobilisation_ml: f64,
}

impl Report {
    /// Transport the periodic solution to the committed operating point.
    /// The beat shape and regurgitant fractions remain those of the valve
    /// solve; all stroke integrals have the same forward-flow multiplier.
    pub(crate) fn project(&mut self, bus:&crate::conservation_bus::active::Outcome, us:u64, frozen:bool) {
        let v=bus.snapshot.derived;
        let h=if frozen {self.hr_bpm} else {v.hr_bpm};
        let sv=v.co_l_min*1000./h;
        let ratio=sv/self.net_forward_sv_ml;
        self.forward_co_l_min=v.co_l_min;
        self.hr_bpm=h;
        self.phase=((us as u128 * (h * 1e5).round() as u128) % 6_000_000_000_000u128) as f64 / 6e12;
        self.map_mmhg=v.map_mmhg;
        self.svr_mmhg_min_l=v.svr_mmhg_min_l;
        self.la_peak_mmhg+=v.la_pcwp_mmhg-self.mean_la_pulmonary_venous_mmhg;
        self.mean_pulmonary_vein_mmhg+=v.la_pcwp_mmhg-self.mean_la_pulmonary_venous_mmhg;
        self.mean_la_pulmonary_venous_mmhg=v.la_pcwp_mmhg;
        self.ra_peak_mmhg+=v.cvp_mmhg-self.mean_ra_mmhg;
        self.mean_ra_mmhg=v.cvp_mmhg;
        self.pulmonary_arterial_mean_mmhg=v.pa_mean_mmhg;
        self.net_forward_sv_ml=sv;
        self.pulmonary_forward_ml*=ratio;
        self.aortic_forward_ml*=ratio;
        self.mitral_inflow_ml*=ratio;
        self.atrial_window_inflow_ml*=ratio;
        self.total_lv_ejected_ml*=ratio;
        self.mitral.regurgitant_ml*=ratio;
        self.aortic.regurgitant_ml*=ratio;
        for (col, ch) in [(0,&mut self.lv),(2,&mut self.rv)] {
            for point in &mut self.r#loop {
                point[col]=ch.esv_ml+(point[col]-ch.esv_ml)*ratio;
            }
            ch.stroke_volume_ml*=ratio;
            ch.stroke_work_j*=ratio;
            ch.edv_ml=ch.esv_ml+ch.stroke_volume_ml;
            ch.ef_pct=100.*ch.stroke_volume_ml/ch.edv_ml;
            ch.ea_mmhg_ml/=ratio;
        }
        self.project_volume(bus);
        self.scope="Periodic valve waveform projected onto committed flow and pressures. RF bands alone are not clinical grades.";
    }

    pub(crate) fn project_volume(&mut self, bus: &crate::conservation_bus::active::Outcome) {
        let s = bus.snapshot.stocks;
        self.blood_volume_ml=1000.*(s.rbc_volume_l+s.plasma_volume_l);
    }
}
