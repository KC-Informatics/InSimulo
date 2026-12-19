//! Dalla Man plasma/tissue and portal insulin dynamics with a shared ACAT
//! bolus tracer. Stocks in mg equivalents unless explicitly per kilogram.
//! Reference adult hypotheses, not a clinically validated simulator.
use super::GiTransitInput;
use serde_json::{json, Value};

const GB: f64 = 91.76; // mg/dL
const IB: f64 = 25.49; // pmol/L
const EGP: f64 = 1.92; // mg/kg/min
const VG: f64 = 1.88; // dL/kg
const ISR: f64 = 1.5434194999999997; // pmol/kg/min

// Dimensionless epinephrine proxy at full aerobic reserve. Use the same
// scale for its production and the hepatic response to circulating signal.
const EPI_MAX: f64 = 2.5;
const EPI_HALF: f64 = 0.45;

// Glucose-equivalent rates (mg/kg/min). Lactate and alanine share the
// pyruvate -> PEP pathway. Glycerol enters downstream at triose phosphate.
// The pool is a flux proxy, so Km = Vmax preserves the low-supply slope.
// The flow range follows the rest/intense contrast in PMID 11896037.
// Scaling clearance by adrenergic tone is a model assumption.
fn pyruvate_uptake(supply: f64, capacity: f64, tone: f64) -> f64 {
    let max_tone = EPI_MAX / (EPI_HALF + EPI_MAX);
    let flow_fraction = 1. - (1. - 0.7 / 1.6) * tone / max_tone;
    let vmax = capacity * flow_fraction;
    vmax * (supply / (vmax + supply))
}

// Relative diurnal gains, Saad et al. Table 2 (PMID 22751690).
// Interpolation, transfer to the reduced adult model and amplitude of
// the dawn drive are illustrative. No personal CGM or T1D calibration.
fn gains(hour: f64) -> [f64; 3] {
    let h = if hour < 7. { hour + 24. } else { hour };
    let (k, u) = if h < 13. {
        (0, (h - 7.) / 6.)
    } else if h < 19. {
        (1, (h - 13.) / 6.)
    } else {
        (2, (h - 19.) / 12.)
    };
    let f = 0.5 * (1. - (std::f64::consts::PI * u).cos());
    let ratio = |a, b, c| {
        let v = [a, b, c, a];
        (v[k] + f * (v[k + 1] - v[k])) / a
    };
    [
        ratio(11.2, 7.9, 8.1),
        ratio(46., 41., 38.4),
        ratio(748.3, 519.7, 579.3),
    ]
}

pub(crate) fn fasting_glucose(hour: f64) -> f64 {
    GB * (1. + 0.04 * dawn(hour))
}

// Early morning production precedes rising glucose and insulin. Single
// daily pulse, not an evening harmonic (PMID 6389230, direction only).
fn dawn(hour: f64) -> f64 {
    if hour > 2. && hour < 8. {
        ((hour - 5.) * std::f64::consts::PI / 6.).cos().powi(2)
    } else {
        0.
    }
}

// Plasma and tissue glucose pools are mg/kg, insulin amounts pmol/kg.
// DM2007 basal equilibrium and the overt T2D reference in dallaman.py.
// Input to this solver is the existing seven-segment gastrointestinal
// tracer's actual output. A second meal enters a separate gastric stock.
#[derive(Default)]
struct Metabolism {
    gp: f64,
    gt: f64,
    il: f64,
    ip: f64,
    i1: f64,
    id: f64,
    x: f64,
    ipo: f64,
    y: f64,
    sr: f64,
    h: f64,
    xh: f64,
    inc: f64,
    nefa: f64,
    prime: f64,
    ampk: f64,
    epi: f64,
    cori: f64,
    glycerol: f64,
    gly_l: f64,
    gly_m: f64,
    gng: f64,
    splanchnic_gng: f64,
    work_up: f64,
    work_gly: f64,
    second_pending: f64,
    second_dose: f64,
    isr: f64,
    pre_second: f64,
    iv_counter_ipo: f64,
    iv_counter_isr: f64,
    work_o2: f64,
    peak_inc: f64,
}
#[derive(Default)]
pub(crate) struct Params {
    pub(crate) gb: f64,
    pub(crate) ib: f64,
    pub(crate) vg: f64,
    pub(crate) vi: f64,
    pub(crate) k1: f64,
    pub(crate) k2: f64,
    pub(crate) egp: f64,
    pub(crate) m1: f64,
    pub(crate) m2: f64,
    pub(crate) m4: f64,
    pub(crate) m5: f64,
    pub(crate) sb: f64,
    pub(crate) vm: f64,
    pub(crate) km: f64,
    pub(crate) vx: f64,
    kp2: f64,
    kp3: f64,
    kp4: f64,
    ki: f64,
    koff: f64,
    pub(crate) p2: f64,
    pub(crate) alpha: f64,
    pub(crate) beta: f64,
    pub(crate) k: f64,
    ke: f64,
    threshold: f64,
    pub(crate) f: f64,
    abs: f64,
    gng0: f64,
    cap: f64,
}
impl Params {
    pub(crate) const fn adult(t2: bool) -> Self {
        if t2 {
            Self {
                gb: 164.18,
                ib: 54.81,
                vg: 1.49,
                vi: 0.04,
                k1: 0.042,
                k2: 0.071,
                egp: 2.42,
                m1: 0.379,
                m2: 0.673,
                m4: 0.269,
                m5: 0.0526,
                sb: 3.6876168,
                vm: 6.728476578,
                km: 466.21,
                vx: 0.034,
                kp2: 0.0008401468984248652,
                kp3: 0.006001049274463322,
                kp4: 0.09433649459456343,
                ki: 0.0066,
                koff: 0.0066,
                p2: 0.084,
                alpha: 0.013,
                beta: 0.05,
                k: 0.,
                ke: 0.0007,
                threshold: 269.,
                f: 0.90,
                abs: 0.023,
                gng0: 1.522482383565459,
                cap: 2.327419672131148,
            }
        } else {
            Self {
                gb: GB,
                ib: IB,
                vg: VG,
                vi: 0.05,
                k1: 0.065,
                k2: 0.079,
                egp: EGP,
                m1: 0.19,
                m2: 0.484,
                m4: 0.194,
                m5: 0.0304,
                sb: ISR,
                vm: 2.5129045478356753,
                km: 225.59,
                vx: 0.047,
                kp2: 0.0021,
                kp3: 0.009,
                kp4: 0.0618,
                ki: 0.07,
                koff: 0.025,
                p2: 0.0331,
                alpha: 0.05,
                beta: 0.11,
                k: 2.3,
                ke: 0.0005,
                threshold: 339.,
                f: 0.73,
                abs: 0.057,
                gng0: 0.9024,
                cap: 1.4487,
            }
        }
    }
}

// The tracer owns absorption and first pass. The circulating host owns
// insulin turnover, glycogen mobilisation, utilisation and glycosuria.
// Carry only cumulative exogenous transfers, never concentrations or the
// standalone model's endogenous glucose or insulin secretion.
const FIRST_PASS_STORAGE: f64 = 0.6875;
const MINUTE_US: f64 = 60_000_000.;

// The whole-gut kabs coefficient already lumps mucosal uptake into
// appearance. With explicit proximal transport, expose the opening lumen
// once to the transporter instead of adding a second serial supply limit.
// Both clipped and full intervals use the same donor and rate.
fn available(proximal: bool, k: f64, dt: f64) -> f64 {
    if proximal { 1. } else { 1. - (-k * dt).exp() }
}

// Proximal segment mass proxy (mg) from data/routes/gut/l1_drink_r4.json.
// V1 and earlier: fixed capacity. V2: transit-limited Michaelis flux.
// V3: saturable transport of the accessible glucose, donor-limited.
fn absorption(lumen: f64, fraction: f64, dt: f64, saturable: bool) -> f64 {
    let ceiling = if saturable { 743.16 * lumen / (1591.93 + lumen) } else { 743.16 };
    (lumen * fraction).min(ceiling * dt)
}

#[test]
fn clearance127_transport_limit_and_clipped_receipt() {
    let route: serde_json::Value = serde_json::from_str(include_str!(
        "../../../../../data/routes/gut/l1_drink_r4.json"
    )).unwrap();
    let km = route["glucose_km_mg"]["value"].as_f64().unwrap();
    let vmax = route["glucose_vmax_mg_min"]["value"].as_f64().unwrap();
    assert_eq!(absorption(0., 1., 1., true), 0.);
    assert!((absorption(km, 1., 1., true) - vmax / 2.).abs() < 1e-12);
    // In the full host, a sufficiently small donor stays transit limited.
    assert_eq!(absorption(km, 0.01, 1., true), km * 0.01);
    let q = GiTransitInput { meal_kcal: 300., digestible_carb_g: Some(75.), ..Default::default() };
    let mut trace = MealTrace::new(&q, 0, false, &super::MotorHistory::default(), 1.).unwrap();
    trace.use_live_liquid(None);
    trace.daily_step(0., 0.);
    trace.daily_step(0.125, 12. * km);
    trace.daily_step(0.25, 0.);
    let half = trace.cumulative(11_250_000).0;
    assert!((half - (vmax * 12. / 13.) * 0.0625).abs() < 1e-12);
    assert_eq!(trace.cumulative(15_000_000).0, 2. * half);
    assert_eq!(trace.final_lumen_mg() + 2. * half, 12. * km);
}

struct Sample {
    time: f64,
    portal: f64,
    lumen: f64,
    iv: f64,
}

pub(crate) struct MealTrace {
    pub(super) legacy_gastric_law: bool,
    pub(super) common_brake: bool,
    pub(super) dissolved: bool,
    pub(super) saturable: bool,
    pub(super) proximal: bool,
    // Transport version, selected once per live challenge before any receipt.
    pub(super) sieved: bool,
    pub(crate) response: Option<crate::bus_metabolism_acidbase::fed::Gains>,
    onset: u64,
    samples: Vec<Sample>,
    fraction: f64,
    abs: f64,
    infusion_per_kg: f64,
    kg: f64,
    duration: f64,
    pub(crate) key: String,
}

#[derive(Default, Clone, Copy, serde::Serialize)]
pub(crate) struct MealReceipt {
    pub(crate) portal_mg: f64,
    pub(crate) systemic_mg: f64,
    pub(crate) first_pass_storage_mg: f64,
    pub(crate) first_pass_disposal_mg: f64,
    pub(crate) iv_glucose_mg: f64,
    pub(crate) iv_insulin_pmol: f64,
}

impl MealTrace {
    // Mixed daily meals share this same portal law and first-pass partition.
    // Their insulin and glucose stocks live exclusively on the common bus.
    pub(super) fn daily(
        q: &GiTransitInput, male: bool, motor: &super::MotorHistory,
    ) -> Result<Self, String> {
        let mut trace = Self::new_inner(q, 0, male, motor, 1., true).ok_or("missing mixed meal")?;
        trace.use_common_brake();
        Ok(trace)
    }
    pub(super) fn daily_step(&mut self, t: f64, incoming_mg: f64) {
        let (portal, lumen) = if let Some(left) = self.samples.last() {
            // self.abs is per minute. A clipped observation and a full
            // interval must use the same fraction of the opening donor.
            let dt = t - left.time;
            let moved = absorption(left.lumen, available(self.proximal, self.abs, dt), dt, self.saturable);
            (left.portal + moved, left.lumen - moved + incoming_mg)
        } else { (0.,0.) };
        self.samples.push(Sample { time: t, portal, lumen, iv: 0. });
    }

    pub(crate) fn final_lumen_mg(&self) -> f64 {
        self.samples.last().map_or(0., |sample| sample.lumen)
    }

    pub(crate) fn new(
        input: &GiTransitInput,
        onset: u64,
        male: bool,
        motor: &super::MotorHistory,
        age_rate: f64,
    ) -> Option<Self> {
        Self::new_inner(input, onset, male, motor, age_rate, false)
    }
    fn new_inner(
        input: &GiTransitInput, onset: u64, male: bool, motor: &super::MotorHistory,
        age_rate: f64, daily: bool,
    ) -> Option<Self> {
        if !input.is_engaged()
            || input.elapsed_minutes.is_some()
            || (!daily && input.digestible_carb_g.unwrap_or(input.meal_kcal * 0.125) == 0.
                && input.second_meal_carb_g == 0.
                && input.insulin_iv_pmol_kg_min == 0.
                && input.clamp_target_mg_dl.is_none())
        {
            return None;
        }
        // Horizon-independent identity. A changed delivery law must never
        // replay a pending preview under different absorption parameters.
        let transport = (
            input.meal_kcal,
            input.meal_solid_fraction,
            input.digestible_carb_g,
            input.meal_water_ml,
            input.second_meal_carb_g,
            input.second_meal_min,
            input.glp1_agonist_load,
            input.opioid_motility_load,
            input.type2_diabetes,
            input.insulin_iv_pmol_kg_min,
            input.insulin_infusion_min,
        );
        let clamp = input.clamp_target_mg_dl.map(|_| format!("{input:?}"));
        let response = (!input.type2_diabetes && input.clamp_target_mg_dl.is_none())
            .then_some(crate::bus_metabolism_acidbase::fed::Gains {
                beta: input.beta_cell_gain,
                peripheral: input.peripheral_insulin_gain,
                hepatic: input.hepatic_insulin_gain,
                biphasic: false,
            });
        // A partial checkpoint must not replay an old unbraked interval
        // under the corrected law. Fully measured primary drinks and
        // homogeneous no-volume meals retain their original protocol key.
        let mixed = input.meal_solid_fraction > 0. && input.meal_solid_fraction < 1.;
        let partial = input.meal_water_ml > 0. && input.meal_water_ml < super::FULL_DRINK_ML;
        let revised = (input.meal_kcal > 0. && (partial || (mixed && input.meal_water_ml == 0.)))
            || (mixed && input.second_meal_carb_g > 0.);
        let version = if revised { "meal-v2" } else { "meal-v1" };
        let key = format!("{version}:{onset}:{male}:{}:{age_rate:?}:{transport:?}:{clamp:?}", motor.key());
        let p = Params::adult(input.type2_diabetes);
        Some(Self {
            legacy_gastric_law: false,
            common_brake: false,
            dissolved: false,
            saturable: false,
            proximal: false,
            sieved: false,
            onset,
            response,
            key,
            samples: Vec::new(),
            abs: p.abs,
            fraction: p.f,
            infusion_per_kg: input.insulin_iv_pmol_kg_min,
            kg: 0.,
            duration: input.insulin_infusion_min,
        })
    }

    // A legacy clock already credited the prefix. Changing the cumulative
    // appearance law now would duplicate or lose part of the same meal.
    pub(crate) fn continue_gastric_law(&mut self, saved: &crate::conservation_bus::active::Saved) {
        if self.key.starts_with("meal-v2:") && saved.prior_gastric_law(self.onset) {
            self.legacy_gastric_law = true;
            self.key.replace_range(0.."meal-v2".len(), "meal-v1");
        }
    }

    // The controller is locked before any shared meal is credited.
    pub(crate) fn use_live_liquid(&mut self, saved: Option<&crate::conservation_bus::active::Saved>) {
        if !saved.is_some_and(|s| s.prior_linear_meal(self.onset, "")) {
            self.dissolved = true;
            // Preserve the previously credited solution-v1 lumen trajectory.
            self.saturable = !saved.is_some_and(|s| s.prior_linear_meal(self.onset, "solution-v1:"));
            self.proximal = self.saturable
                && !saved.is_some_and(|s| s.prior_linear_meal(self.onset, "solution-v2:"));
            // A resumed pre-v4 meal must retain its original beta kinetics
            // as well as its credited appearance law.
            let biphasic = self.proximal && self.response.is_some()
                && !saved.is_some_and(|s| s.prior_linear_meal(self.onset, "solution-v3:"));
            if let Some(response) = &mut self.response {
                response.biphasic = biphasic;
            }
            // v4 has the same islet response but a different gastric history.
            // Keep both its grinding and its outlet for every credited prefix.
            self.sieved = biphasic
                && !saved.is_some_and(|s| s.prior_linear_meal(self.onset, "solution-v4:"));
            self.key.insert_str(0, if self.sieved { "solution-v5:" }
                else if biphasic { "solution-v4:" }
                else if self.proximal { "solution-v3:" }
                else if self.saturable { "solution-v2:" } else { "solution-v1:" });
        }
        self.use_common_brake();
    }

    pub(crate) fn use_common_brake(&mut self) {
        self.common_brake = true;
        self.key.insert_str(0, "linear:");
    }

    pub(super) fn reserve(&mut self, n: usize) {
        self.samples.reserve(n);
    }

    pub(super) fn record(&mut self, e: &Exchange) {
        self.kg = e.kg;
        self.samples.push(Sample {
            time: e.time,
            portal: e.portal,
            lumen: e.lumen,
            iv: e.iv,
        });
    }

    pub(crate) fn end_us(&self) -> u64 {
        self.onset + 4320 * 60_000_000
    }

    // Report the prescribed rate during delivery, independent of the solver
    // interval used to account for the corresponding amount.
    pub(crate) fn insulin_rate(&self, start: u64, end: u64) -> f64 {
        if end > start.max(self.onset)
            && (start.saturating_sub(self.onset) as f64) < self.duration * MINUTE_US
        {
            self.infusion_per_kg * self.kg * 60.
        } else { 0. }
    }

    fn upper_bound(&self, t: f64) -> usize {
        // Standalone traces typically have 8 knots/minute. Daily traces
        // usually end in a minute grid after a denser prefix. Both guesses
        // must prove the same upper bound as partition_point, even with
        // fractional meals, restored donors and extra motor edges.
        let samples = &self.samples;
        let bracket = |j: usize| {
            samples.get(j).is_some_and(|s| s.time <= t)
                && samples.get(j + 1).is_none_or(|s| s.time > t)
        };
        let fine = (t * 8.) as usize;
        if bracket(fine) {
            fine + 1
        } else if let Some(j) = samples.last().and_then(|last| {
            let back = (last.time - t).ceil() as usize;
            (samples.len() - 1).checked_sub(back)
        }).filter(|&j| bracket(j))
        {
            j + 1
        } else {
            samples.partition_point(|s| s.time <= t)
        }
    }

    fn cumulative(&self, at: u64) -> (f64, f64, f64) {
        let t = (at.min(self.end_us()).saturating_sub(self.onset)) as f64 / MINUTE_US;
        let i = self.upper_bound(t);
        // Before the first recorded sample no transfer has been observed.
        if i == 0 {
            return (0., 0., 0.);
        }
        let a = &self.samples[i - 1];
        // At a clipped restart use the original exponential on the left
        // lumen stock. Linear interpolation of cumulative absorption would
        // change the already observed amount as the horizon grows.
        let (portal, iv) = if let Some(b) = self.samples.get(i) {
            let dt = t - a.time;
            (
                a.portal + absorption(a.lumen, available(self.proximal, self.abs, dt), dt, self.saturable),
                a.iv + (b.iv - a.iv) * (dt / (b.time - a.time)),
            )
        } else {
            (a.portal, a.iv)
        };
        (
            portal,
            iv,
            self.infusion_per_kg * self.kg * t.min(self.duration),
        )
    }

    pub(crate) fn receipt(&self, start: u64, end: u64) -> MealReceipt {
        let (p0, g0, i0) = self.cumulative(start);
        let (p1, g1, i1) = self.cumulative(end);
        let portal = p1 - p0;
        let extracted = (1. - self.fraction) * portal;
        let stored = FIRST_PASS_STORAGE * extracted;
        MealReceipt {
            portal_mg: portal,
            systemic_mg: portal - extracted,
            first_pass_storage_mg: stored,
            first_pass_disposal_mg: extracted - stored,
            iv_glucose_mg: g1 - g0,
            iv_insulin_pmol: i1 - i0,
        }
    }
}

#[test]
fn speed125_trace_upper_bound_matches_search_at_irregular_edges() {
    let q = GiTransitInput { meal_kcal: 300., digestible_carb_g: Some(75.), ..Default::default() };
    for male in [false, true] {
        let mut trace = MealTrace::daily(&q, male, &super::MotorHistory::default()).unwrap();
        for t in [0., 0.125, 0.25, 0.5, 1., 1.25, 1.5, 1.75, 2., 3., 4., 5.,
                  5.125, 5.125, 6., 7., 8., 9., 10., 10.25] {
            trace.daily_step(t, 0.);
            for knot in &trace.samples {
                for at in [knot.time.next_down(), knot.time, knot.time.next_up()] {
                    assert_eq!(trace.upper_bound(at), trace.samples.partition_point(|s| s.time <= at));
                }
            }
        }
    }
}

#[derive(Default)]
pub(super) struct Exchange {
    pub(super) saturable: bool,
    pub(super) proximal: bool,
    state: Metabolism,
    p: Params,
    kg: f64,
    start_hour: f64,
    gains: [f64; 3],
    muscle_store: f64,
    muscle_disposed: f64,
    liver_disposed: f64,
    initial_plasma: f64,
    dose: f64,
    fiber: f64,
    water: f64,
    lumen: f64,
    portal: f64,
    glycogen: f64,
    new_glucose: f64,
    hepatic: f64,
    muscle: f64,
    other: f64,
    urine: f64,
    iv: f64,
    plasma: f64,
    water_lumen: f64,
    water_uptake: f64,
    secretion_ml: f64,
    arrived: f64,
    substrate: f64,
    scfa: f64,
    scavenged: f64,
    residue: f64,
    fermentation_rate: f64,
    pub(super) time: f64,
    insulin: f64,
    production: f64,
    glc_peak: f64,
    ins_peak: f64,
    glc_time: f64,
    ins_time: f64,
    pub(super) appearance: f64,
}

impl Exchange {
    pub(super) fn new(input: &GiTransitInput, male: bool, start_hour: f64) -> Self {
        let kg = if male { 73.0 } else { 60.0 };
        let p = Params::adult(input.type2_diabetes);
        let pulse = dawn(start_hour);
        let fasting_g = p.gb * (1. + 0.04 * pulse);
        let fasting_i = p.ib * (1. + 0.10 * pulse);
        let ip = fasting_i * p.vi;
        let gp = fasting_g * p.vg;
        let gt = (1. + p.k1 * gp - p.egp) / p.k2;
        let liver = 207. * 1.44 * 180.16 / kg;
        let state = Metabolism {
            gp,
            gt,
            il: (p.m2 + p.m4) * ip / p.m1,
            ip,
            i1: fasting_i,
            id: fasting_i,
            ipo: p.sb * 2.,
            iv_counter_ipo: p.sb * 2.,
            sr: 13.95,
            h: 93.,
            nefa: 0.51,
            gly_l: liver,
            gly_m: 83.3 * 0.4 * 180.16,
            gng: p.gng0 * input.gng_reserve,
            ..Default::default()
        };
        Self {
            kg,
            start_hour,
            gains: gains(start_hour),
            initial_plasma: (gp + gt) * kg,
            dose: 1000. * input.digestible_carb_g.unwrap_or(input.meal_kcal * 0.125),
            fiber: input.meal_fiber_g,
            water: input.meal_water_ml,
            plasma: (gp + gt) * kg,
            insulin: fasting_i,
            production: (p.egp - p.gng0 * (1. - input.gng_reserve)) * (1. + 0.1 * pulse),
            glc_peak: fasting_g,
            ins_peak: fasting_i,
            state,
            p,
            ..Self::default()
        }
    }
    pub(super) fn start_second(&mut self, carb_g: f64) {
        let m = &mut self.state;
        m.second_dose = carb_g * 1000.;
        m.second_pending = m.second_dose;
        m.prime = ((0.51 - m.nefa) / 0.38).clamp(0., 1.);
        m.pre_second = m.isr;
        self.gains = gains((self.start_hour + self.time / 60.) % 24.);
    }
    #[inline]
    pub(super) fn absorption_fraction(&self, dt: f64) -> f64 {
        available(self.proximal, self.p.abs, dt)
    }
    #[inline]
    pub(super) fn absorb(&mut self, dt: f64, gastric: f64, fraction: f64) -> f64 {
        let absorbed = absorption(self.lumen, fraction, dt, self.saturable);
        self.lumen += self.dose * gastric - absorbed;
        self.portal += absorbed;
        absorbed
    }

    pub(super) fn step(
        &mut self,
        dt: f64,
        gastric: f64,
        second: f64,
        ileal: f64,
        input: &GiTransitInput,
    ) {
        // Transfer out of pre-step stocks only. Gastric and ileal fractions
        // are fluxes of the same meal tracer, never independent doses.
        // Liquid carbohydrate as glucose equivalents. Signed solvent flux
        // uses the sodium-free drink law from sim/gut/drink.py. Book
        // hypertonic secretion as lumen input, never as negative absorption.
        let mm = self.lumen / 180.16 * 1000.0 / self.water_lumen.max(1.0);
        let drive = 0.9 * 1.022823244180176 * (mm / 111.01243339253996).min(1.0);
        let cost =
            0.002269503546099291 * mm.min(300.0) + 0.006695524399606837 * (mm - 300.0).max(0.0);
        let factor = (1.0 + drive - cost).max(-1.0);
        let transfer = self.water_lumen * (1.0 - (-0.9944563743324317 * factor * dt).exp());
        self.water_lumen += self.water * gastric - transfer;
        self.water_uptake += transfer.max(0.0);
        self.secretion_ml += (-transfer).max(0.0);
        let absorbed = self.absorb(dt, gastric, self.absorption_fraction(dt));
        let first_pass = (1. - self.p.f) * absorbed;
        let ra = absorbed - first_pass;
        self.appearance = ra / (self.kg * dt);

        // Illustrative fermentation and extraction kinetics. SCFA delivery
        // needs both ileal arrival and fermentation, then mucosal uptake.
        let converted = self.substrate * (1.0 - (-dt / 960.0).exp());
        let host = self.scfa * (1.0 - (-dt / 60.0).exp());
        self.arrived += self.fiber * ileal;
        self.substrate += self.fiber * ileal - converted;
        self.residue += 0.35 * converted;
        self.scfa += 0.65 * converted - host;
        self.scavenged += host;
        self.fermentation_rate = converted / dt;

        let m = &mut self.state;
        let p = &self.p;
        let kg = self.kg;
        let delivered = (m.second_dose * second).min(m.second_pending);
        m.second_pending -= delivered;
        self.lumen += delivered;
        let g = m.gp / p.vg;
        let i = m.ip / p.vi;
        let [si, stat, dyn_beta] = self.gains;
        let ra = self.appearance;
        let day = dawn((self.start_hour + self.time / 60.) % 24.);
        let work = input.exercise_reserve();
        // Reference 50 mL/kg/min. Recruitment follows relative intensity,
        // while transport capacity scales with absolute aerobic reserve.
        // Sublinear scaling approximates mixed perfusion/GLUT4 limitation
        // (directional rationale PMID 2017604, exponent illustrative).
        let capacity = ((input.vo2max_ml_min_kg - 3.5) / (50. - 3.5)).sqrt();
        let stock = 0.2 * 83.3 * 180.16;
        let fill = ((m.gly_m - stock) / stock).clamp(0., 1.);
        let perf = work / (work + 0.22);
        let energy = work * (input.vo2max_ml_min_kg - 3.5) * 0.84 * 180.16 / (6. * 22.414);
        let carb = energy * (0.24 + 0.76 * work) * (0.45 + 0.55 * fill);
        let uptake = (5. * capacity * perf * m.ampk * (1. + 0.5 * (1. - fill)) * 1.5 * g
            / (0.5 * p.gb + g))
            .min(carb);
        let glyc = ((carb - uptake) * fill).min(fill * stock / dt);
        let ratio = (m.h / 93. - m.ipo / (p.sb * 2.)).clamp(0., 2.);
        // Neural feed-forward follows work before muscle GLUT4 recruitment.
        // Neural and sustained sympathetic drive recruit ONE finite hepatic
        // response. Smooth recruitment across heterogeneous thresholds, with
        // characteristic signal at half aerobic reserve. No fixed %VO2 cut.
        // Petersen (PMID 15356077): hormone and intensity dependence.
        // Recruitment shape and time scales are reduced-model assumptions.
        let recruitment = work / (work + 0.23);
        let adrenergic = m.epi / (EPI_HALF + m.epi);
        let mut precursor_gain = 1.;
        let exercise = if work > 0. {
            let neural = 3.6 * perf * recruitment;
            let reserve = 3.6 - neural;
            let signal = m.epi / (EPI_MAX * 0.5_f64.powi(4));
            let sympathetic = -(-signal.powi(2)).exp_m1();
            // Delayed precursor supply follows the same recruitment signal.
            precursor_gain += -(-self.time / 20.).exp_m1() * sympathetic;

            // Constant work from t=0. Step response of two serial first-order
            // lags (mean transit 30 min) transfers the acute phosphorylase
            // drive to sustained hormonal and substrate-supported production.
            // Biphasic response motivated by epinephrine infusion (PMID
            // 19458062), not a measurement of the exercise time constants.
            let t = self.time / 15.;
            let early = (1. + t) * (-t).exp();
            let acute = m.epi * (1. + 0.25 * ratio);
            let sustained = sympathetic * reserve + 0.4 * ratio + 0.35 * (m.cori + m.glycerol);
            neural + early * acute + (1. - early) * sustained
        } else {
            0.
        };
        // Exercise already recruits hepatic glucagon via the portal ratio.
        // Couple its delayed counterregulatory action to glucose deficit.
        let low = ((p.gb - g) / (p.gb - 68.)).clamp(0., 1.);
        let hypo = ((68. - g) / 17.).clamp(0., 1.);
        let systemic = (-ra / (p.egp - 1.)).exp() * (100. / g.max(1.)).powi(2).min(1.);
        let portal = p.kp4 * (m.ipo - 2. * (p.sb + m.y.max(0.))).max(0.);
        let remote = p.kp3 * (m.id - p.ib);
        let suppression = remote
            + p.kp4 * (m.ipo - 2. * p.sb)
            + (portal - 0.2 * remote.max(0.) * systemic) * (-m.y.max(0.) / p.sb).exp();
        let t2_excess = if input.type2_diabetes {
            0.40368594447 * ra / (p.egp + ra)
        } else {
            0.
        };
        let demand = (p.egp
            - p.kp2 * (m.gp - p.gb * p.vg)
            - input.hepatic_insulin_gain * suppression
            - t2_excess)
            .max(0.)
            + 0.1 * p.egp * day
            + 0.009 * m.xh * low * low * (3. - 2. * low)
            + hypo * 1.5 * p.egp
            + exercise;
        let base_l = 207. * 1.44 * 180.16 / kg;
        let rel = m.gly_l / base_l;
        let saturation = rel * (89.674 + 207.) / (89.674 + 207. * rel);
        let mut gly =
            (demand * (demand / p.egp).min(1.) * (1. - p.gng0 / p.egp) * saturation).min(demand);
        let mut gng = (demand - gly).min(p.cap);
        gly += (demand - gly - gng) * saturation.min(1.);
        let renal = 0.225 * p.egp;
        let mut circulating_fraction = 0.;
        if work > 0. {
            // Mild work: glucagon with insulin withdrawal can recruit spare
            // fasting GNG capacity (human pancreatic clamp, PMID 9101062).
            // As epinephrine rises, the acute response favours glycogen;
            // lactate/glycerol supply subsequently supports additional GNG.
            // Repartition the available release, never add GNG twice to Ra.
            let available = gly + gng;
            let mobilised = (p.cap - p.gng0) * ratio.min(1.) * (1. - adrenergic);
            // Ahlborg (PMID 4815076) estimated precursor uptake across the
            // splanchnic bed. Only the circulating component enters this
            // proxy. As liver stores fall, increase alanine extraction.
            let lactate = precursor_gain * 1.05 * m.cori;
            let alanine = (p.cap - p.gng0) * (1. - saturation).max(0.);
            let glycerol = precursor_gain * 0.9 * m.glycerol;
            let external =
                (p.gng0 - renal) + pyruvate_uptake(lactate + alanine, p.cap, adrenergic) + glycerol;

            // Attribute basal hepatic supply to circulating precursors and
            // the recruited local reserve to endogenous turnover. This split
            // is a hypothesis, not identifiable from net MRS or AV alone.
            // Apply both demand and hepatic reserve limits proportionally.
            let hepatic = external + mobilised;
            circulating_fraction = external / hepatic;
            gng = (renal + hepatic).min(available);
            gly = available - gng;
        } else if rel > 1. {
            let load = ra / (p.f * (p.egp - p.gng0));
            let gate = rel / (1. + (rel - 1.) * load * load);
            gly *= gate;
            gng -= (gng - 0.225 * p.egp).max(0.) * (1. - gate).max(0.);
        }
        // Hepatic capacity affects only hepatic GNG, sparing renal production.
        let hepatic_gng = (gng - renal).max(0.);
        let indirect = (p.gng0 - gng).max(0.) * input.gng_reserve;
        gng += hepatic_gng * (input.gng_reserve - 1.);
        gly = gly.min(m.gly_l / dt);
        m.gng = gng;
        m.splanchnic_gng = (gng - renal).max(0.) * circulating_fraction;
        self.production = gly + gng;
        let hgo = self.production * kg * dt;
        let stored = FIRST_PASS_STORAGE * first_pass + indirect * kg * dt;
        let mobilised = self.glycogen.min(gly * kg * dt);
        self.glycogen += stored - mobilised;
        m.gly_l += stored / kg - gly * dt;
        self.liver_disposed += first_pass * (1. - FIRST_PASS_STORAGE);
        self.new_glucose += hgo - mobilised + indirect * kg * dt;
        self.hepatic += hgo;

        let gain = p.vx
            * (1.
                + if input.type2_diabetes { 0.75 } else { 0.25 }
                    * (systemic + (1. - systemic) * m.prime));
        let vm = if m.x > 0. {
            gain * (1. - 0.41 * hypo)
        } else {
            p.vx
        };
        let uid = ((p.vm + si * (1. + 1.2 * m.prime) * vm * m.x * input.peripheral_insulin_gain)
            * m.gt
            / (p.km + m.gt))
            .clamp(0., m.gt / dt);
        let excreted = p.ke * (m.gp - p.threshold).max(0.);
        let transport = p.k1 * m.gp - p.k2 * m.gt;
        let supply = self.production + ra;
        let demand = 1. + excreted + transport + uptake;
        let iv = input
            .clamp_target_mg_dl
            .map_or(0., |goal| ((goal * p.vg - m.gp) + demand - supply).max(0.));
        // Positivity limiter for extreme depletion. All sinks use the same
        // available glucose. Bidirectional tissue exchange cancels exactly.
        let fraction = if demand > 0. {
            ((m.gp / dt + supply + iv) / demand).min(1.)
        } else {
            1.
        };
        let dg = supply + iv - demand * fraction;
        m.gp = (m.gp + dt * dg).max(0.);
        m.gt += dt * (transport * fraction - uid);
        self.iv += iv * dt * kg;
        self.plasma = (m.gp + m.gt) * kg;
        self.other += fraction * dt * kg;
        self.urine += fraction * dt * kg * excreted;
        self.muscle += (uid + uptake * fraction) * dt * kg;
        let fed = (ra / (p.f * p.egp)).min(1.);
        let storage = 0.82 - 0.27 * fed * (1. - 0.4 * ((0.51 - m.nefa) / 0.51).max(0.));
        let synth = (uid - (p.egp - 1.)).max(0.) * storage;
        let turnover =
            0.00666 * (m.gly_m - 2. * stock).max(0.) * (1. - fed) / (1. + m.x.max(0.) / p.ib);
        m.gly_m += dt * (synth - turnover - glyc);
        self.muscle_store = (m.gly_m - 2. * stock).max(0.) * kg;
        self.muscle_disposed = self.muscle - self.muscle_store;
        m.work_up = uptake * fraction;
        m.work_o2 = energy * 6. / 180.16;
        m.work_gly = glyc;

        // Portal and liver insulin, two delayed hepatic signals, remote
        // peripheral action, static and dynamic secretion, alpha cells.
        let secretion = 0.5 * m.ipo;
        let he = (0.6 + p.m5 * (p.sb - secretion)).clamp(0., 0.95);
        let il_rate = p.m2 * m.ip + secretion - p.m1 * m.il / (1. - he);
        let infusion = input.insulin_iv_pmol_kg_min
            * ((input.insulin_infusion_min - self.time) / dt).clamp(0., 1.);
        m.ip += dt * (p.m1 * m.il - (p.m2 + p.m4) * m.ip + infusion);
        m.il += dt * il_rate;
        m.id += dt * (if m.i1 >= m.id { p.ki } else { p.koff }) * (m.i1 - m.id);
        // The circulating IV input mixes directly. Do not apply slow
        // hepatic deactivation a second time to its distribution delay.
        let mixing = if i >= m.i1 || input.insulin_iv_pmol_kg_min > 0. {
            p.ki
        } else {
            p.koff
        };
        m.i1 += dt * mixing * (i - m.i1);
        m.x += dt * p.p2 * (i - p.ib - m.x);
        let mut target = m.y + p.k * dyn_beta * (dg / p.vg).max(0.);
        let oral = if input.type2_diabetes { 0.2 } else { 0.5 };
        // Matched glucose history, removing the gut signal only. This is
        // a secretion counterfactual, not a second infusion into the host.
        let iv_target = target.min(0.) + target.max(0.) * (1. - oral);
        if self.dose + m.second_dose > 0. || input.isoglycaemic_iv {
            target = target.min(0.) + target.max(0.) * (1. - oral + oral * m.inc / 0.8);
        }
        let adrenergic = if work > 0. {
            (1. - 0.45 * (input.exercise_pct_vo2max / 35.).min(1.)) / (1. + 1.5 * m.epi)
        } else {
            1.
        };
        let iv_secretion = m.iv_counter_ipo * 0.5;
        m.iv_counter_ipo +=
            dt * ((p.sb + input.beta_cell_gain * iv_target).max(0.) * adrenergic - iv_secretion);
        m.iv_counter_isr += dt * iv_secretion * kg / 1000.;
        m.ipo += dt * ((p.sb + input.beta_cell_gain * target).max(0.) * adrenergic - secretion);
        m.y += dt
            * p.alpha
            * ((p.beta * (g - p.gb) * if g > p.gb { stat } else { 1. }).max(-p.sb) - m.y);
        m.isr += secretion * kg * dt / 1000.;
        m.inc += dt * (input.tgr5_gain * ra / (ra + 0.5) - m.inc) / 7.;
        m.peak_inc = m.peak_inc.max(m.inc);
        let lipolysis = 0.13 + 0.38 / (1. + 3. * (i - p.ib).max(0.) / p.ib);
        m.nefa += dt * (lipolysis - m.nefa) / if lipolysis < m.nefa { 35. } else { 330. };
        let excess = (secretion / p.sb - 1.).max(0.);
        // Tonic glucose sensing through basal glucose, plus progressively
        // recruited defences below the counterregulatory threshold (PMC424197).
        // The extra cubic term and its slope both vanish at 68 mg/dL.
        let h_target = 1.093
            * ((p.gb - g) * (1. + excess) / (1. + p.ib)
                + (68. - g) * hypo.powi(2) / (1. + p.ib * excess));
        m.xh += dt * 0.16 * ((m.h - 93.).max(0.) - m.xh);
        m.h += dt * (m.sr + 0.682 * (-dg / p.vg).max(0.) - 0.15 * m.h);
        m.sr += dt * 0.57 * ((13.95 + h_target).max(0.) + 13.95 * 0.4 * work - m.sr);
        m.ampk += dt * (recruitment - m.ampk) / 6.;
        m.epi += dt * (EPI_MAX * work.powi(4) - m.epi) / 5.;
        m.cori += dt * (2. * work * work - m.cori) / 30.;
        m.glycerol += dt * (work * (1. - 0.5 * work) - m.glycerol) / 45.;
        self.insulin = m.ip / p.vi;
        self.time += dt;
        let end = m.gp / p.vg;
        if end > self.glc_peak {
            self.glc_peak = end;
            self.glc_time = self.time;
        }
        if self.insulin > self.ins_peak {
            self.ins_peak = self.insulin;
            self.ins_time = self.time;
        }
    }

    pub(super) fn scfa_signal(&self) -> f64 {
        // Normalize available microbial products to a 25 g substrate meal.
        (self.fermentation_rate * 960.0 + self.scfa / 0.65) / 25.0
    }

    pub(super) fn report(&self, upper: f64, timed: bool) -> Value {
        let initial = self.initial_plasma;
        let m = &self.state;
        let pending = self.dose * upper + m.second_pending;
        let total = initial + self.dose + m.second_dose + self.new_glucose + self.iv;
        let accounted = pending
            + self.lumen
            + self.glycogen
            + self.plasma
            + self.muscle
            + self.other
            + self.liver_disposed
            + self.urine;
        let mut out = json!({
            "model": "adult_dm_exchange_v2",
            "mass_kg": self.kg,
            "glucose_mg_dl": m.gp/self.p.vg,
            // The plasma dawn adjustment belongs to concentration. Report
            // secretion from the same portal pool even on the first read.
            "insulin_pmol_l": self.insulin, "insulin_secretion_pmol_kg_min": 0.5 * m.ipo,
            "hepatic_output_mg_kg_min": self.production,
            "glucose_peak_mg_dl": self.glc_peak, "glucose_peak_min": self.glc_time,
            "insulin_peak_pmol_l": self.ins_peak, "insulin_peak_min": self.ins_time,
            "carb_mg": {
                "dose": self.dose+m.second_dose, "upper": pending, "small_bowel": self.lumen,
                "portal_transfer": self.portal, "hepatic_release": self.hepatic,
                "endogenous_input": self.new_glucose, "iv_input": self.iv,
                "liver_storage": self.glycogen, "initial_plasma": initial,
                "plasma": self.plasma, "muscle_uptake": self.muscle, "other_uptake": self.other+self.liver_disposed,
                "urinary_loss": self.urine, "residual": total - accounted
            },
            "water_ml": {"dose": self.water, "upper": self.water * upper,
                "intestine": self.water_lumen, "absorbed": self.water_uptake, "secreted": self.secretion_ml,
                "residual": self.water * (1.0 - upper) - self.water_lumen - self.water_uptake + self.secretion_ml},
            "fiber_equivalent_g": {"dose": self.fiber, "arrived": self.arrived,
                "unarrived": self.fiber - self.arrived, "colon_substrate": self.substrate,
                "scfa": self.scfa, "host_uptake": self.scavenged, "non_scfa": self.residue,
                "residual": self.arrived - self.substrate - self.scfa - self.scavenged - self.residue}
        });
        out["dynamics"] = json!({
            "role":"illustrative_coupled_adult","plasma_mg":m.gp*self.kg,"interstitial_mg":m.gt*self.kg,
            "portal_insulin_pmol_kg":m.ipo,"liver_insulin_pmol_kg":m.il,
            "glucagon_pg_ml":m.h,"incretin_signal":m.inc,"peak_incretin":m.peak_inc,
            "nefa_mmol_l":m.nefa,"second_meal_priming":m.prime,
            "matched_glucose_without_gut_isr_nmol":m.iv_counter_isr,
            "basal_isr_nmol":self.time*self.kg*self.p.sb/1000.,
            "isr_nmol":m.isr,"pre_second_isr_nmol":m.pre_second,
            "muscle_glycogen_mmol_kg":m.gly_m/(0.4*180.16),
            "liver_glycogen_mmol_l":m.gly_l*self.kg/(1.44*180.16),
            "gng_mg_kg_min":m.gng,"ampk_glut4":m.ampk,"epinephrine_signal":m.epi,
            "cori_signal":m.cori,"glycerol_signal":m.glycerol,
            "contraction_uptake_mg_kg_min":m.work_up,"working_glycogen_use_mg_kg_min":m.work_gly
        });
        if m.work_o2 > 0. {
            // Petersen (PMID 15356077) compares net liver glycogen loss
            // with whole-body production. Keep renal GNG in that denominator,
            // but exclude it from both sides of the splanchnic comparison.
            let renal = m.gng.min(0.225 * self.p.egp);
            let hepatic = m.gng - renal;
            out["dynamics"]["exercise_gng_mg_kg_min"] = json!({
                "role":"illustrative_precursor_partition",
                "renal":renal,
                "hepatic":hepatic,
                "splanchnic_av":m.splanchnic_gng,
                "intrahepatic_residual":hepatic-m.splanchnic_gng
            });
            // Reduced steady-state oxidative balance, mmol/kg/min. Solve
            // the residual oxygen budget with palmitate as the lipid proxy.
            // One NADH or FADH2 pair consumes half an O2. ATP includes
            // substrate-level phosphorylation and fatty-acid activation.
            let glucose = (m.work_up + m.work_gly) / 180.16;
            let fat = ((m.work_o2 - 6. * glucose) / 23.).max(0.);
            let nadh = 10. * glucose + 31. * fat;
            let fadh2 = 2. * glucose + 15. * fat;
            let co2 = 6. * glucose + 16. * fat;
            out["dynamics"]["oxidation_mmol_kg_min"] = json!({
                "glucose_equivalents":glucose,"palmitate":fat,"o2":m.work_o2,"co2":co2,
                "nadh":nadh,"fadh2":fadh2,"atp":2.5*nadh+1.5*fadh2+4.*glucose+6.*fat,
                "oxygen_residual":m.work_o2-0.5*(nadh+fadh2),
                "respiratory_quotient":co2/m.work_o2
            });
        }
        // Untimed fasting uses the established wire shape. Its glucose,
        // insulin and HGO still come from the current circadian phase.
        if timed {
            out["circadian"] = json!({
                "hour": (self.start_hour+self.time/60.)%24.,
                "onset_hour":self.start_hour,
                "insulin_sensitivity":self.gains[0],
                "static_beta_gain":self.gains[1],"dynamic_beta_gain":self.gains[2],
                "evidence_status":"illustrative"
            });
            out["glycogen_mg"] = json!({
                "incremental_liver": self.glycogen, "incremental_muscle":self.muscle_store,
                "muscle_nonstorage":self.muscle_disposed,
                "muscle_residual":self.muscle-self.muscle_store-self.muscle_disposed,
                "liver_nonstorage":self.liver_disposed
            });
        }
        out
    }
}

#[cfg(test)]
mod exercise_tests {
    use super::*;

    #[test]
    fn pyruvate_extraction_is_supply_and_perfusion_limited() {
        let max_tone = EPI_MAX / (EPI_HALF + EPI_MAX);
        for t2 in [false, true] {
            let cap = Params::adult(t2).cap;
            let uptake = |s| pyruvate_uptake(s, cap, max_tone);
            assert_eq!(uptake(0.), 0.);
            let mut previous = 0.;
            for supply in [0.001, 0.5, 1., 5., 100., 1e6] {
                let flux = uptake(supply);
                assert!(previous < flux && flux < supply);
                assert!(flux < cap * 0.7 / 1.6);
                assert!(flux < pyruvate_uptake(supply, cap, 0.));
                previous = flux;
            }
        }
    }
}

#[test]
fn daily_transfer_matches_full_trace123b() {
    use super::{evaluate_traced, trace_daily, GastricDrive, MotorEdge, MotorHistory};
    for male in [false, true] {
        for (kcal, grams, minutes, dated) in [
            (498., 62., 4320., false),
            (840., 103., 990.073, false),
            (3000., 210., 366.071, true),
        ] {
            let mut q = GiTransitInput {
                active: true, meal_kcal: kcal, digestible_carb_g: Some(grams), ..Default::default()
            };
            let mut history = MotorHistory::default();
            if dated {
                let at = 1_235_432_100;
                history.0.push(MotorEdge { from_us: at, prescribed_us: at, scale: 1. });
            }
            let make = || {
                let mut t = MealTrace::new(&q, 0, male, &history, 1.).unwrap();
                t.use_common_brake();
                t
            };
            let (mut daily, mut full) = (make(), make());
            q.elapsed_minutes = Some(minutes);
            let drive = GastricDrive::Meal { history: &history, origin_us: 0 };
            trace_daily(&q, male, drive, &mut daily);
            evaluate_traced(&q, male, drive, false, 1., 12.5, Some(&mut full));
            assert_eq!(daily.kg, full.kg);
            assert_eq!(daily.samples.len(), full.samples.len());
            for (a, b) in daily.samples.iter().zip(&full.samples) {
                assert_eq!([a.time, a.lumen, a.portal, a.iv].map(f64::to_bits),
                           [b.time, b.lumen, b.portal, b.iv].map(f64::to_bits));
            }
        }
    }
}
