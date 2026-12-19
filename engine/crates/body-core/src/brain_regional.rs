//! Always-on, reduced AAL2 network. See tools/build_brain_connectome.py for
//! the empirical graph. Local gains and disease maps are illustrative.
//! States are population fractions, not spike counts or cognitive scores.
mod atlas;
use atlas::{FRACTION, IDS, MM, MNI, N, WEIGHTS};
use serde::{Deserialize, Serialize};

// Kety-Schmidt equilibrium corrections in PMID 8314918. The larger
// 54/3.5 pair is explicitly identified there as a tracer artefact.
const FLOW: f64 = 46.; // mL blood per 100 g per minute
const OXYGEN: f64 = 3.; // mL O2 per 100 g per minute
const GLUCOSE: f64 = FLOW * 5.0 / 1000. * 0.10; // resting extraction, PMID 41355185
const REST_E: f64 = 0.20;
const REST_I: f64 = 0.15;
const HISTORY: usize = 73; // ceil(178.4 mm / 2.5 m/s) = 72 ms
const DAY_US: f64 = 86_400_000_000.0;
const SETTLE_MS: u64 = 60_000;

#[derive(Debug, Clone, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Input {
    /// External mean arterial pressure boundary for the regional solve.
    pub map_mmhg: Option<f64>,
    pub coupling: f64,
    pub acetylcholine_tone: f64,
    pub pulse: Option<Pulse>,
    /// Opt in to unrounded correlations for numerical validation or export.
    pub full_precision_fc: bool,
}
impl Default for Input {
    fn default() -> Self {
        Self {
            map_mmhg: None,
            coupling: 0.45,
            acetylcholine_tone: 1.,
            pulse: None,
            full_precision_fc: false,
        }
    }
}
/// Absolute regional-clock milliseconds. Re-supply the forcing on continuation.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Pulse {
    pub region_id: String,
    pub start_ms: u64,
    pub duration_ms: u64,
    pub amplitude: f64,
}
impl Input {
    pub fn validate(&self) -> Result<(), String> {
        if !(0.0..=1.0).contains(&self.coupling) || !(0.0..=2.0).contains(&self.acetylcholine_tone)
        {
            return Err("invalid regional coupling [0,1] or acetylcholine_tone [0,2]".into());
        }
        if self.map_mmhg.is_some_and(|v| !v.is_finite() || v < 0.) {
            return Err("regional pressure must be finite and nonnegative".into());
        }
        if let Some(p) = &self.pulse {
            if !IDS.contains(&p.region_id.as_str())
                || !(-1.0..=1.0).contains(&p.amplitude)
                || !(1..=315_576_000_000).contains(&p.duration_ms)
                || p.start_ms > 9_000_000_000_000
            {
                return Err("invalid regional pulse id, timing or amplitude".into());
            }
        }
        Ok(())
    }
}

#[derive(Clone, Debug)]
pub(crate) struct Signals {
    pub continuing: bool,
    pub velocity: f64,
    pub glucose: f64,
    pub dopamine: f64,
    pub gaba: f64,
    pub nmda: f64,
    pub ad: f64,
}
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub(crate) struct Lesion {
    pub territory: usize,
    pub occlusion: f64,
    pub onset_ms: u64,
    pub release_ms: u64,
}
impl Lesion {
    pub fn new(t: usize, occlusion: f64, day: f64, hours: f64, offset_us: u64) -> Self {
        let onset_ms = (offset_us + (day * DAY_US).round() as u64).div_ceil(1000);
        Self {
            territory: t,
            occlusion,
            onset_ms,
            release_ms: onset_ms + (hours * 3_600_000.).round() as u64,
        }
    }
    fn weight(&self, j: usize) -> f64 {
        let k = j % 10;
        if self.territory == 2 {
            return match k {
                4 => 1.,
                3 => 0.65,
                7 => 0.4,
                _ => 0.,
            };
        }
        if self.territory != j / 10 {
            return 0.;
        }
        match k {
            0 | 5 | 8 => 1.,
            1 | 6 => 0.7,
            _ => 0.,
        }
    }
}

/// Exact continuation. Decimal *strings* avoid fast-JSON double rounding.
/// Equilibrated histories store one row instead of 73 repeated rows.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub(crate) struct Checkpoint {
    pub elapsed_us: u64,
    pub slow: crate::brain_neuro::SlowMemory,
    // How long the same external drive has been active, including
    // earlier calls. Never reset a settling window at a save boundary.
    constant_since_ms: u64,
    forcing: String,
    atlas: String,
    stocks: String,
    pub(crate) lesions: Vec<Lesion>,
}
impl Checkpoint {
    pub(crate) fn validate(&self) -> Result<(), String> {
        State::load(self)?;
        self.slow.validate(self.elapsed_us)
    }
}
mod forward;
use forward::Balloon;
struct State {
    hemo: [Balloon; N],
    e: [f64; N],
    i: [f64; N],
    tone: [f64; N],
    bold: [f64; N],
    past: Vec<[f64; N]>,
    eeg: [f64; 2],
}
impl State {
    fn rest() -> Self {
        Self {
            e: [REST_E; N],
            i: [REST_I; N],
            tone: [1.; N],
            hemo: [Balloon::default(); N],
            bold: [0.; N],
            past: vec![[REST_E; N]; HISTORY],
            eeg: [0.; 2],
        }
    }
    fn save(
        &self,
        elapsed_us: u64,
        lesions: Vec<Lesion>,
        slow: crate::brain_neuro::SlowMemory,
        constant_since_ms: u64,
        forcing: String,
    ) -> Checkpoint {
        let rows = if self.past.iter().all(|r| r == &self.e) {
            1
        } else {
            HISTORY
        };
        let stocks = self
            .e
            .iter()
            .chain(&self.i)
            .chain(&self.tone)
            .chain(&self.bold)
            .chain(&self.eeg)
            .chain(self.hemo.iter().flat_map(|b| &b.0))
            .chain(self.past[..rows].iter().flatten())
            .map(f64::to_string)
            .collect::<Vec<_>>()
            .join(",");
        Checkpoint {
            elapsed_us,
            slow,
            constant_since_ms,
            forcing,
            atlas: "aal2_20_v1".into(),
            stocks,
            lesions,
        }
    }
    fn load(cp: &Checkpoint) -> Result<Self, String> {
        let invalid = "invalid regional checkpoint";
        if cp.atlas != "aal2_20_v1"
            || cp.stocks.len() > 64000
            || cp.constant_since_ms > cp.elapsed_us / 1000
            || cp.forcing.len() > 8192
            || cp.elapsed_us > 9_007_199_254_740_991
            || cp.lesions.iter().any(|x| {
                x.territory > 2
                    || !(0.0..=1.).contains(&x.occlusion)
                    || x.release_ms < x.onset_ms
                    || x.onset_ms > cp.elapsed_us.div_ceil(1000)
                    || x.release_ms - x.onset_ms > 259_200_000
            })
        {
            return Err(invalid.into());
        }
        let values = cp
            .stocks
            .split(',')
            .map(|s| s.parse::<f64>().map_err(|_| invalid))
            .collect::<Result<Vec<_>, _>>()?;
        let mut state = Self::rest();
        let mut vals = values.iter();
        for (a, lo, hi) in [
            (&mut state.e[..], 0., 1.),
            (&mut state.i[..], 0., 1.),
            (&mut state.tone[..], 0.5, 2.),
            (&mut state.bold[..], -10., 10.),
            (&mut state.eeg[..], -100., 100.),
        ] {
            for x in a {
                *x = *vals.next().ok_or(invalid)?;
                if !(lo..=hi).contains(x) {
                    return Err(invalid.into());
                }
            }
        }
        // Older v1 saves carry only the scalar BOLD trace. Their
        // unobserved venous states must start at the resting reference.
        if vals.len() == 5 * N || vals.len() == 4 * N + N * HISTORY {
            for state in &mut state.hemo {
                for (j, x) in state.0.iter_mut().enumerate() {
                    *x = *vals.next().ok_or(invalid)?;
                    if !x.is_finite() || x.abs() > 10. || (j != 0 && *x <= 0.) {
                        return Err(invalid.into());
                    }
                }
            }
        }
        let ring = vals.as_slice();
        if (ring.len() != N && ring.len() != N * HISTORY)
            || !ring.iter().all(|v| (0.0..=1.).contains(v))
        {
            return Err(invalid.into());
        }
        for (j, row) in state.past.iter_mut().enumerate() {
            let i = j * N % ring.len();
            row.copy_from_slice(&ring[i..i + N]);
        }
        if state.past[(cp.elapsed_us / 1000 % HISTORY as u64) as usize] != state.e {
            return Err(invalid.into());
        }
        Ok(state)
    }
}

pub(crate) struct Host<'a> {
    pub hepatic: crate::bus_liver_coag_brain::EncephalopathyEffect,
    pub brain: &'a crate::brain_neuro::BrainNeuroOutput,
    pub oxygen_ml_dl: f64,
    pub flow_scale: f64,
    pub autonomic_co_l_min: Option<f64>,
    pub pump_at_ms: Option<&'a dyn Fn(u64) -> Option<f64>>,
    pub pump_regime: Option<String>,
    pub subject: &'a str,
}

struct Network<'a> {
    host: Host<'a>,
    input: &'a Input,
    delay: [[usize; N]; N],
    mean_ms: [f64; N],
    burden: [f64; N],
    viable: [f64; N],
    perfusion: [f64; N],
    metabolic: [f64; N],
    cardiac_ml_min: f64,
    rest_cbf: f64,
    reference_co: f64,
    pressure: Perfusion,
    units: f64,
}
#[derive(Default, Copy, Clone)]
struct Flux {
    cbf: f64,
    o2: f64,
    glucose: f64,
    atp: f64,
    dilate: f64,
    bold: f64,
    demand: f64,
}
// Static adult autoregulation, a reduced Lassen approximation. Limits
// are scenario assumptions, not universal human thresholds (33769101).
// Above the upper limit arterioles cannot constrict further. Below the
// lower limit perfusion becomes pressure passive and oxygen extraction
// reserve is exhausted progressively as capillaries derecruit.
#[derive(Clone, Copy)]
struct Perfusion {
    cpp: f64,
    capacity: f64,
    oxidative: f64,
}
impl Perfusion {
    fn at(map: f64, icp: f64) -> Self {
        let cpp = (map - icp).max(0.);
        let capacity = if cpp < 60. {
            cpp / 60.
        } else if cpp > 150. {
            cpp / 150.
        } else {
            1.
        };
        let oxidative = (cpp / 50.).min(1.);
        Self {
            cpp,
            capacity,
            oxidative,
        }
    }
    fn resting_cbf(self, units: f64, co: f64) -> f64 {
        (FLOW * units * self.capacity).min(0.5 * co)
    }
}

impl<'a> Network<'a> {
    fn new(host: Host<'a>, input: &'a Input) -> Self {
        let velocity = host.brain.regional_signals.velocity;
        let mut delay = [[0; N]; N];
        let mut mean_ms = [0.; N];
        for j in 0..N {
            for k in 0..N {
                let ms = MM[j][k] / velocity;
                mean_ms[j] += WEIGHTS[j][k] * ms;
                delay[j][k] = ms.ceil() as usize;
                debug_assert!(delay[j][k] < HISTORY);
            }
        }
        // Illustrative adult reference masses in hundreds of grams. One
        // shared flow budget (PMID 8314918), not a second organ withdrawal.
        let units = if host.subject == "female_ref" {
            12.5
        } else {
            14.
        };
        // Use one pump. Match autonomic.rs HR * SV when the optional
        // baroreflex window is absent. Never scale measured output twice.
        let reference_co = if host.subject == "female_ref" {
            72. * 64.
        } else {
            66. * 76.
        };
        let cardiac_ml_min = host
            .autonomic_co_l_min
            .map_or(reference_co * host.flow_scale, |co| co * 1000.);
        // Same unrounded oedema and pressure law as brain_neuro.
        let icp = 10. + 24. * host.brain.cerebral_oedema_index;
        let pressure = if let Some(map) = input.map_mmhg {
            Perfusion::at(map, icp)
        } else {
            // No pressure boundary in an older host. Preserve its CO
            // estimate without presenting an inferred MAP as a measurement.
            Perfusion {
                cpp: 0.,
                capacity: (cardiac_ml_min / reference_co).powf(0.4),
                oxidative: 1.,
            }
        };
        let rest_cbf = pressure.resting_cbf(units, cardiac_ml_min);
        Self {
            input,
            host,
            delay,
            mean_ms,
            burden: [0.; N],
            viable: [1.; N],
            perfusion: [1.; N],
            metabolic: [1.; N],
            cardiac_ml_min,
            rest_cbf,
            reference_co,
            pressure,
            units,
        }
    }
    fn territory(&mut self, time: u64, lesions: &[Lesion]) {
        let brain = self.host.brain;
        // The slow disease projection is sampled at the host's reported
        // precision. Do not let sub-second changes in years-long pathology
        // create different external drives on adjacent short calls.
        let dopamine = (brain.regional_signals.dopamine * 1e4).round() / 1e4;
        let nigral = (brain.snc_dopaminergic_neuron_fraction * 1e4).round() / 1e4;
        for j in 0..N {
            let mut deficit: f64 = 0.;
            for x in lesions.iter().filter(|x| time >= x.onset_ms) {
                let rem = if time < x.release_ms {
                    1.
                } else {
                    0.45 * (1. - (-((x.release_ms - x.onset_ms) as f64) / 14_400_000.).exp())
                };
                deficit = deficit.max(x.weight(j) * x.occlusion * rem);
            }
            let k = j % 10;
            let ad = brain
                .regional_signals
                .ad
                .max(brain.hippocampal_atrophy_fraction)
                * match k {
                    3 => 1.,
                    2 => 0.8,
                    1 => 0.2,
                    _ => 0.,
                };
            let pd = match k {
                9 => 1. - nigral,
                6 => 1. - dopamine,
                7 => 0.55 * (1. - dopamine),
                0 => 0.25 * (1. - dopamine),
                _ => 0.,
            };
            self.perfusion[j] = 1. - 0.96 * deficit;
            self.viable[j] = (1. - 0.65 * ad) * (1. - 0.55 * pd);
            self.metabolic[j] = 1. - 0.35 * ad;
            self.burden[j] = deficit.max(ad).max(pd).max(1. - brain.myelin_integrity);
        }
    }
    fn flux(&self, s: &State, observation: bool) -> [Flux; N] {
        let sample=self.host.brain.report.cerebral_autoreg.filter(|_|observation);
        let glycaemia=sample.map_or(self.host.brain.regional_signals.glucose, |v|v.glucose_mmol_l);
        let mut f = [Flux::default(); N];
        // Accumulate changes about rest so atlas decimal rounding cannot
        // generate a nonzero BOLD signal for a null stimulus.
        let mut change = 0.;
        for j in 0..N {
            let conductance = s.tone[j] * self.perfusion[j];
            f[j].cbf = FRACTION[j] * conductance;
            change += FRACTION[j] * (conductance - 1.);
        }
        // Parallel conductances. Activation recruits blood from the
        // extracerebral bed. Occluded flow is not forced back into brain.
        // Recruit against the resting bed fraction within the plateau.
        // A change in afterload must not reverse the pressure-flow slope
        // via the denominator. Keep non-cerebral delivery nonnegative.
        let fraction = if self.input.map_mmhg.is_some() {
            FLOW * self.units / self.reference_co
        } else {
            self.rest_cbf / self.cardiac_ml_min
        };
        let cbf = self.host.hepatic.cbf_scale * self.rest_cbf;
        let scale =
            (cbf / (1. + fraction * change)).min(self.cardiac_ml_min / (1. + change));
        let relative_flow = scale / (FLOW * self.units);
        for (j, r) in f.iter_mut().enumerate() {
            let basal = FRACTION[j] * self.units;
            r.cbf *= scale;
            r.demand =
                self.metabolic[j] * (1. + 1.25 * (s.e[j] - REST_E) + 0.5 * (s.i[j] - REST_I));
            let oxygen = OXYGEN * basal * r.demand * self.host.hepatic.cmro2_scale;
            // Apply substrate substitution to demand as well as uptake.
            // Ketone-supported oxygen use must not require a second
            // glucose extraction for the same share of the demand.
            let glucose = GLUCOSE * basal * r.demand * sample.map_or(1.,|v|1.-v.ketone_share);
            let available_o = r.cbf * self.host.oxygen_ml_dl / 100.;
            let available_g = r.cbf * glycaemia / 1000.;
            r.o2 = (oxygen * self.pressure.oxidative).min(0.8 * available_o);
            r.glucose = glucose.min(0.30 * available_g);
            let fuel=sample.map_or(self.host.brain.cerebral_atp_fraction,|v|v.cerebral_atp_fraction);
            r.atp = fuel.min(r.o2 / oxygen).min(r.glucose / glucose);
            if sample.is_some() {
                r.o2 = oxygen * r.atp;
                r.glucose = glucose * r.atp;
            }
            // Once maximal autoregulatory dilation has been recruited,
            // ATP feedback cannot create a second vasodilatory reserve.
            let reserve = self.pressure.oxidative;
            r.dilate =
                (1. + reserve * (0.85 * (r.demand - 1.) + 0.65 * (1. - r.atp))).clamp(0.5, 2.);
            r.bold = relative_flow * s.tone[j] * self.perfusion[j];
        }
        f
    }
    fn afferent(&self, s: &State, j: usize, t: u64, steady: bool) -> f64 {
        let mut input = 0.;
        for k in 0..N {
            let source = if steady {
                s.e[k]
            } else {
                s.past[((t % HISTORY as u64) as usize + HISTORY - self.delay[j][k]) % HISTORY][k]
            };
            input += WEIGHTS[j][k] * (source - REST_E);
        }
        self.input.coupling * input
    }
}

pub(crate) use balance::{simulate, PerfusedExchange as CerebralExchange};

mod balance {
use super::*;

impl<'a> Network<'a> {
    fn step(
        &self,
        s: &mut State,
        t: u64,
        stim: Option<(usize, f64)>,
        steady: bool,
        sample_bold: bool,
    ) {
        // Wilson-Cowan style bounded rate relaxation. Human pyramidal
        // membrane and mouse PV potential timescales are proxies, not
        // fitted regional population constants (28968789, 12213962).
        let (ae, ai, av) = if steady {
            (0.65, 0.65, 0.5)
        } else {
            (
                1. - (-1_f64 / 12.03).exp(),
                1. - (-1_f64 / 5.9).exp(),
                1. - (-1_f64 / 900.).exp(),
            )
        };
        let flux = self.flux(s,false);
        let mut next_e = s.e;
        let mut lead = 0.;
        let sig = &self.host.brain.regional_signals;
        for j in 0..N {
            let r = flux[j];
            let net = self.afferent(s, j, t, steady);
            let pulse = stim.filter(|x| x.0 == j).map_or(0., |x| x.1);
            let exc = sig.nmda * (0.18 * s.e[j] + net + pulse) - 0.18 * REST_E;
            let inh = 0.34 * (sig.gaba * s.i[j] - REST_I);
            let drive = exc - inh + 0.06 * (self.input.acetylcholine_tone - 1.);
            let target = (REST_E + 0.6 * drive.tanh()).clamp(0., 1.) * r.atp * self.viable[j];
            let interneuron = (REST_I + 0.55 * (s.e[j] - REST_E)).clamp(0., 1.) * r.atp;
            next_e[j] += ae * (target - s.e[j]);
            let di = ai * (interneuron - s.i[j]);
            // Signed left-right scalp lead, attenuated with source depth.
            lead += (next_e[j] - s.e[j] - di) * MNI[j][0] / 600.;
            s.i[j] += di;
            s.tone[j] += av * (r.dilate - s.tone[j]);
            if sample_bold {
                let neural = (s.e[j] - REST_E) * self.viable[j];
                s.bold[j] = s.hemo[j].advance(neural, r.bold, steady);
            }
        }
        s.e = next_e;
        if !steady {
            s.past[((t + 1) % HISTORY as u64) as usize] = next_e;
            // 10 Hz damped quadrature detector, AC input. Not EEG in uV.
            let [re, im] = s.eeg;
            let (sn, cs) = (std::f64::consts::TAU / 100.).sin_cos();
            s.eeg = [
                0.99 * (cs * re - sn * im) + lead,
                0.99 * (cs * im + sn * re),
            ];
        }
    }
}

#[derive(Serialize, Debug, Clone)]
pub(crate) struct CerebralExchange {
    arterial_glucose_mmol_min: f64,
    arterial_o2_ml_min: f64,
    brain_flow_ml_min: f64,
    brain_uptake_glucose_mmol_min: f64,
    brain_uptake_o2_ml_min: f64,
    cardiac_output_ml_min: f64,
    cerebral_venous_glucose_mmol_l: f64,
    cerebral_venous_o2_ml_dl: f64,
    nonbrain_delivery_glucose_mmol_min: f64,
    nonbrain_delivery_o2_ml_min: f64,
    nonbrain_flow_ml_min: f64,
    pump_source: &'static str,
}

// Segment on every external discontinuity. A constant drive lasting >=24
// haemodynamic time constants is evaluated at equilibrium, never by an
// oversized Euler step. Short calls use the same physical millisecond grid.
#[derive(Debug, Clone)]
pub(crate) struct Output {
    pub network: Observation,
    pub exchange: CerebralExchange,
}
pub(crate) fn simulate<T: From<super::CerebralExchange>>(
    host: Host<'_>,
    input: &Input,
    duration_days: f64,
    offset_us: u64,
    cp: Option<&Checkpoint>,
    mut lesions: Vec<Lesion>,
    save: bool,
) -> Result<(Projection<T>, Option<Checkpoint>), String> {
    let end_us = offset_us
        .checked_add((duration_days * DAY_US).round() as u64)
        .filter(|t| *t <= 9_007_199_254_740_991)
        .ok_or("regional clock out of range")?;
    let mut s = if let Some(x) = cp {
        lesions.extend_from_slice(&x.lesions);
        State::load(x)?
    } else {
        State::rest()
    };
    let mut net = Network::new(host, input);
    let endpoint_flow = (net.cardiac_ml_min, net.rest_cbf, net.pressure);
    let mut t = offset_us / 1000;
    let end = end_us / 1000;
    let mut constant_since_ms = cp.map_or(t, |c| c.constant_since_ms);
    // A new host or treatment commits the preceding interval. Otherwise
    // slow disease drift is part of the same regime, not a new stimulus.
    let mut forcing = cp
        .filter(|_| net.host.brain.regional_signals.continuing)
        .map_or_else(String::new, |c| c.forcing.clone());
    let mut bounds = vec![end];
    for x in &lesions {
        bounds.extend([x.onset_ms, x.release_ms]);
    }
    let pulse = input.pulse.as_ref().filter(|p| p.amplitude != 0.);
    if let Some(p) = pulse {
        bounds.extend([p.start_ms, p.start_ms + p.duration_ms]);
    }
    bounds.sort_unstable();
    for stop in bounds {
        if stop <= t || stop > end {
            continue;
        }
        net.territory(t, &lesions);
        let stim = pulse
            .filter(|p| t >= p.start_ms && t < p.start_ms + p.duration_ms)
            .map(|p| {
                (
                    IDS.iter().position(|id| *id == p.region_id).unwrap(),
                    p.amplitude,
                )
            });
        if save {
            let sig = &net.host.brain.regional_signals;
            let key = format!(
                "{:?}/{:?}/{:?}",
                stim,
                net.perfusion,
                [
                    input.coupling,
                    input.acetylcholine_tone,
                    net.host.oxygen_ml_dl,
                    if net.host.pump_at_ms.is_some() {
                        0.
                    } else {
                        net.cardiac_ml_min
                    },
                    net.input.map_mmhg.map_or(1., |_| net.pressure.capacity),
                    net.host.brain.cerebral_atp_fraction,
                    sig.glucose,
                    sig.gaba,
                    sig.nmda
                ]
            );
            let key = match &net.host.pump_regime {
                Some(drive) => format!("{key}/{drive}"),
                None => key,
            };
            if key != forcing {
                constant_since_ms = t;
                forcing = key;
            }
        } else {
            constant_since_ms = t;
        }
        // The default healthy equilibrium is invariant, including the
        // delay line and forward signals. Avoid stepping a quiescent minute.
        let sig = &net.host.brain.regional_signals;
        if cp.is_none()
            && t == offset_us / 1000
            && stim.is_none()
            && net.perfusion == [1.; N]
            && net.viable == [1.; N]
            && net.metabolic == [1.; N]
            && input.acetylcholine_tone == 1.
            && sig.gaba == 1.
            && sig.nmda == 1.
            && net.host.brain.cerebral_atp_fraction == 1.
            && net.host.pump_at_ms.is_none()
            && net.rest_cbf == FLOW * net.units
            && net.host.oxygen_ml_dl >= 10.
            && sig.glucose >= 3.5
        {
            constant_since_ms = constant_since_ms.max(stop.saturating_sub(SETTLE_MS));
            t = stop;
        } else if stop - constant_since_ms >= SETTLE_MS {
            // Canonical age for a fully settled drive. Older history no
            // longer affects this equilibrium, even across a save boundary.
            constant_since_ms = stop - SETTLE_MS;
            s = State::rest();
            // Steady Balloon observations are algebraic and never feed
            // back into the neural solve. Evaluate them at the same final
            // pre-update state as the full iteration, including the cap.
            let mut fixed = false;
            for i in 0..56 {
                let last = (s.e, s.i, s.tone);
                net.step(&mut s, t, stim, true, fixed || i == 55);
                if fixed {
                    break;
                }
                fixed = last == (s.e, s.i, s.tone);
            }
            s.past.fill(s.e);
            t = stop;
        } else {
            // Only transient integration needs a time series. Sample cardiac
            // effect sites on absolute seconds, independent of save frequency.
            while t < stop {
                let next = if let Some(pump) = net.host.pump_at_ms {
                    let at = t / 1000 * 1000;
                    if let Some(co) = pump(at) {
                        net.cardiac_ml_min = co * 1000.;
                        if net.input.map_mmhg.is_none() {
                            net.pressure.capacity =
                                (net.cardiac_ml_min / net.reference_co).powf(0.4);
                        }
                        net.rest_cbf = net.pressure.resting_cbf(net.units, net.cardiac_ml_min);
                    }
                    stop.min(at + 1000)
                } else {
                    stop
                };
                while t < next {
                    net.step(&mut s, t, stim, false, t % 10 == 9);
                    t += 1;
                }
            }
            (net.cardiac_ml_min, net.rest_cbf, net.pressure) = endpoint_flow;
        }
    }
    net.territory(end, &lesions);
    // Replace the historical pressure boundary at the endpoint. Applying
    // both pressure curves here would square the low-flow penalty.
    let observation=net.host.brain.report.cerebral_autoreg;
    if let Some(v)=observation {
        net.pressure=Perfusion {
            cpp:v.cpp_mmhg, capacity:v.pressure_flow_scale,
            oxidative:(v.cpp_mmhg/50.).min(1.)
        };
        net.rest_cbf=(v.cbf_ml_100g_min*net.units).min(0.5*net.cardiac_ml_min);
    }
    let f = net.flux(&s,true);
    let signals = &net.host.brain.regional_signals;
    let arterial_glucose=observation.map_or(signals.glucose,|v|v.glucose_mmol_l);
    let total_cbf: f64 = f.iter().map(|r| r.cbf).sum();
    let total_o = total_cbf * net.host.oxygen_ml_dl / 100.;
    let total_g = total_cbf * arterial_glucose / 1000.;
    let oxygen: f64 = f.iter().map(|r| r.o2).sum();
    let glucose: f64 = f.iter().map(|r| r.glucose).sum();
    // Slower oxidative recovery lengthens both E/I time scales. Dilate
    // the oscillator clock as well as its displayed frequency. Preserve
    // the exact original phase on the plateau.
    let rate = net.pressure.oxidative.sqrt();
    let clock = (end_us as f64 * rate).round() as u64;
    let mut alpha =
        forward::oscillations(clock, input.coupling, signals.velocity, &s.e, &net.viable,
            net.host.hepatic.eeg_alpha_shift_hz);
    alpha.hz *= rate;
    let mut regions = Vec::with_capacity(N);
    for (j, r) in f.iter().enumerate() {
        regions.push(Region {
            afferent_change: net.afferent(&s, j, end, false),
            alpha_e: alpha.signal[j],
            alpha_i: alpha.quadrature[j],
            atp_reserve: r.atp,
            balloon_s_f_v_q: s.hemo[j].0,
            bold_proxy: s.bold[j] + alpha.rest_bold[j],
            cbf_ml_min: r.cbf,
            cmrglc_mmol_min: r.glucose,
            cmro2_ml_min: r.o2,
            delay_ms: net.mean_ms[j],
            disease_burden: net.burden[j],
            e_activity: s.e[j],
            evoked_bold: s.bold[j],
            hemisphere: if j < 10 { "left" } else { "right" },
            i_activity: s.i[j],
            mni_mm: MNI[j],
            region_id: IDS[j],
            vascular_tone: s.tone[j],
        });
    }
    let mut value = Observation {
        atlas: "aal2_20_v1",
        cmrglc_mmol_min: glucose,
        cmro2_ml_min: oxygen,
        coupling: input.coupling,
        elapsed_us: end_us,
        evidence_status: "illustrative",
        forward: Forward {
            alpha_hz: alpha.hz,
            balloon_states: ["signal", "inflow", "volume", "deoxy"],
            bold_proxy_by_region: true,
            derived_forward_model: true,
            eeg_alpha_10hz_power_au: alpha.power + s.eeg[0].powi(2) + s.eeg[1].powi(2),
            eeg_au: alpha.lead,
            evidence_status: "illustrative",
            fc_method: "stationary slow envelope covariance, linearised balloon response",
            // Round only the displayed FC, never the neuronal or vascular state.
            rest_bold_fc: if input.full_precision_fc {
                alpha.fc
            } else {
                alpha.fc.map(|row| row.map(|x| (x * 1e4).round() / 1e4))
            },
        },
        glucose_delivery_mmol_min: total_g,
        glucose_return_mmol_min: total_g - glucose,
        outgoing: None,
        oxygen_delivery_ml_min: total_o,
        oxygen_return_ml_min: total_o - oxygen,
        regions,
        systemic_cbf_ml_min: total_cbf,
        velocity_m_s: signals.velocity,
    };
    if let Some(p) = input.pulse.as_ref() {
        let k = IDS.iter().position(|id| *id == p.region_id).unwrap();
        value.outgoing = Some(
            (0..N)
                .filter(|&j| WEIGHTS[j][k] > 0.)
                .map(|j| Edge {
                    delay_ms: MM[j][k] / signals.velocity,
                    from: p.region_id.clone(),
                    length_mm: MM[j][k],
                    to: IDS[j],
                    weight: WEIGHTS[j][k],
                })
                .collect(),
        );
    }
    // Systemic boundary after *one* pass through the cerebral branch.
    // Non-cerebral arterial delivery is not a mixed venous measurement.
    let co = net.cardiac_ml_min;
    let other = co - total_cbf;
    let exchange = CerebralExchange {
        arterial_glucose_mmol_min: co * arterial_glucose / 1000.,
        arterial_o2_ml_min: co * net.host.oxygen_ml_dl / 100.,
        brain_flow_ml_min: total_cbf,
        brain_uptake_glucose_mmol_min: glucose,
        brain_uptake_o2_ml_min: oxygen,
        cardiac_output_ml_min: co,
        cerebral_venous_glucose_mmol_l: (total_g - glucose) * 1000. / total_cbf,
        cerebral_venous_o2_ml_dl: (total_o - oxygen) * 100. / total_cbf,
        nonbrain_delivery_glucose_mmol_min: other * arterial_glucose / 1000.,
        nonbrain_delivery_o2_ml_min: other * net.host.oxygen_ml_dl / 100.,
        nonbrain_flow_ml_min: other,
        pump_source: if net.host.autonomic_co_l_min.is_some() {
            "autonomic"
        } else {
            "reference_hr_sv_scaled_by_lvef"
        },
    };
    Ok((
        Output {
            network: value,
            exchange,
        }.project(input.map_mmhg.map(|_| net.pressure)),
        save.then(|| {
            s.save(
                end_us,
                lesions,
                net.host.brain.slow.clone(),
                constant_since_ms,
                forcing,
            )
        }),
    ))
}

pub(crate) struct Projection<T> {
    pub network: Observation,
    pub exchange: T,
}

#[derive(Debug, Clone)]
pub(crate) struct PerfusedExchange {
    gases: CerebralExchange,
    cpp_mmhg: Option<f64>,
    pressure_flow_scale: Option<f64>,
}


// Stream the combined report in the same lexical key order as the JSON map.
impl Serialize for PerfusedExchange {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        use serde::ser::SerializeMap;
        let mut row = serializer.serialize_map(None)?;
        row.serialize_entry("arterial_glucose_mmol_min", &self.gases.arterial_glucose_mmol_min)?;
        row.serialize_entry("arterial_o2_ml_min", &self.gases.arterial_o2_ml_min)?;
        row.serialize_entry("brain_flow_ml_min", &self.gases.brain_flow_ml_min)?;
        row.serialize_entry("brain_uptake_glucose_mmol_min", &self.gases.brain_uptake_glucose_mmol_min)?;
        row.serialize_entry("brain_uptake_o2_ml_min", &self.gases.brain_uptake_o2_ml_min)?;
        row.serialize_entry("cardiac_output_ml_min", &self.gases.cardiac_output_ml_min)?;
        row.serialize_entry("cerebral_venous_glucose_mmol_l", &self.gases.cerebral_venous_glucose_mmol_l)?;
        row.serialize_entry("cerebral_venous_o2_ml_dl", &self.gases.cerebral_venous_o2_ml_dl)?;
        if let Some(value) = self.cpp_mmhg {
            row.serialize_entry("cpp_mmhg", &value)?;
        }
        row.serialize_entry("nonbrain_delivery_glucose_mmol_min", &self.gases.nonbrain_delivery_glucose_mmol_min)?;
        row.serialize_entry("nonbrain_delivery_o2_ml_min", &self.gases.nonbrain_delivery_o2_ml_min)?;
        row.serialize_entry("nonbrain_flow_ml_min", &self.gases.nonbrain_flow_ml_min)?;
        if let Some(value) = self.pressure_flow_scale {
            row.serialize_entry("pressure_flow_scale", &value)?;
        }
        row.serialize_entry("pump_source", &self.gases.pump_source)?;
        row.end()
    }
}

impl From<PerfusedExchange> for serde_json::Value {
    fn from(report: PerfusedExchange) -> Self {
        serde_json::to_value(report).expect("cerebral exchange")
    }
}

impl Output {
    fn project<T: From<PerfusedExchange>>(self, pressure: Option<Perfusion>) -> Projection<T> {
        let mut gases = self.exchange;
        if gases.brain_flow_ml_min == 0. {
            gases.cerebral_venous_glucose_mmol_l = 0.;
            gases.cerebral_venous_o2_ml_dl = 0.;
        }
        Projection {
            network: self.network,
            exchange: PerfusedExchange {
                gases,
                cpp_mmhg: pressure.map(|p| p.cpp),
                pressure_flow_scale: pressure.map(|p| p.capacity),
            }.into(),
        }
    }
}
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn atlas_order_lengths_and_normalization() {
        let mut edges = 0;
        for i in 0..N {
            assert_eq!(IDS[i].starts_with("L_"), i < 10);
            assert_eq!(MNI[i][0] < 0., i < 10);
            assert!((WEIGHTS[i].iter().sum::<f64>() - 1.).abs() < 1e-9);
            for j in 0..N {
                assert_eq!(MM[i][j], MM[j][i]);
                assert_eq!(WEIGHTS[i][j] > 0., MM[i][j] > 0.);
                if MM[i][j] > 0. {
                    edges += 1;
                    assert!((MM[i][j] / (8. * 0.1_f64.sqrt())).ceil() < HISTORY as f64);
                }
            }
        }
        assert_eq!(edges, 314);
        assert!((FRACTION.iter().sum::<f64>() - 1.).abs() < 1e-12);
    }
}

// The field order matches the canonical, sorted JSON object.
#[derive(Debug, Clone, serde::Serialize)]
struct Region {
    afferent_change: f64,
    alpha_e: f64,
    alpha_i: f64,
    atp_reserve: f64,
    balloon_s_f_v_q: [f64; 4],
    bold_proxy: f64,
    cbf_ml_min: f64,
    cmrglc_mmol_min: f64,
    cmro2_ml_min: f64,
    delay_ms: f64,
    disease_burden: f64,
    e_activity: f64,
    evoked_bold: f64,
    hemisphere: &'static str,
    i_activity: f64,
    mni_mm: [f64; 3],
    region_id: &'static str,
    vascular_tone: f64,
}

#[derive(Debug, Clone, serde::Serialize)]
struct Forward {
    alpha_hz: f64,
    balloon_states: [&'static str; 4],
    bold_proxy_by_region: bool,
    derived_forward_model: bool,
    eeg_alpha_10hz_power_au: f64,
    eeg_au: f64,
    evidence_status: &'static str,
    fc_method: &'static str,
    rest_bold_fc: [[f64; N]; N],
}

#[derive(Debug, Clone, serde::Serialize)]
pub(crate) struct Observation {
    atlas: &'static str,
    cmrglc_mmol_min: f64,
    pub(crate) cmro2_ml_min: f64,
    coupling: f64,
    elapsed_us: u64,
    evidence_status: &'static str,
    forward: Forward,
    glucose_delivery_mmol_min: f64,
    glucose_return_mmol_min: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    outgoing: Option<Vec<Edge>>,
    oxygen_delivery_ml_min: f64,
    oxygen_return_ml_min: f64,
    regions: Vec<Region>,
    systemic_cbf_ml_min: f64,
    velocity_m_s: f64,
}

#[derive(Debug, Clone, serde::Serialize)]
struct Edge {
    delay_ms: f64,
    from: String,
    length_mm: f64,
    to: &'static str,
    weight: f64,
}
