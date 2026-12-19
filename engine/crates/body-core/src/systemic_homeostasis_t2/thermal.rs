//! Regional boundary conditions and repeated exposures for the adult exchange model.
//! Compartments, filtration and temperature advance on the same clock. Areas and
//! distribution weights aggregate Stolwijk Table 11 (hands/feet join limbs).
use super::{HeatLossInput, Posture};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};

#[derive(Clone, Copy, Debug, Deserialize, Serialize)]
#[serde(default, deny_unknown_fields)]
pub struct Layer {
    clo: f64,
    im: f64,
}
impl Default for Layer {
    fn default() -> Self {
        Self { clo: 0., im: 0.45 }
    }
}

#[derive(Clone, Copy, Debug, Default, Deserialize, Serialize)]
#[serde(default, deny_unknown_fields)]
pub struct Garments {
    head: Layer,
    torso: Layer,
    arms: Layer,
    legs: Layer,
}
// Surface fractions from Stolwijk, with separate acral sites.
// Sweat shares are reduced maps. The female distal redistribution is
// a sensitivity assumption based on Smith & Havenith, not digitised data.
const A: [f64; 6] = [0.07, 0.36, 0.135, 0.05, 0.315, 0.07];
const GROUP: [usize; 6] = [0, 1, 2, 2, 3, 3];
const LABEL: [&str; 6] = ["head", "trunk", "arms", "hands", "legs", "feet"];
const SWEAT: [f64; 6] = [0.081, 0.481, 0.154, 0.031, 0.218, 0.035];
const SWEAT_F: [f64; 6] = [0.081, 0.451, 0.166, 0.034, 0.229, 0.039];

impl Garments {
    fn layers(&self) -> [Layer; 4] {
        [self.head, self.torso, self.arms, self.legs]
    }
}

/// Start and duration use half-minute grid boundaries. Drinking is oral,
/// uniformly over the interval. Gaps restore the baseline environment.
#[derive(Clone, Copy, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Period {
    start_min: f64,
    duration_min: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    posture: Option<Posture>,
    #[serde(default)]
    air_temp_c: Option<f64>,
    #[serde(default)]
    mechanical_power_w: f64,
    #[serde(default)]
    prescribed_sweat_rate_ml_min: Option<f64>,
    #[serde(default)]
    drink_ml: f64,
    #[serde(default)]
    drink_na_mmol_l: f64,
    #[serde(default)]
    drink_k_mmol_l: f64,
    #[serde(default)]
    restriction_fraction: f64,
}
/// A closed prefix of the thermal trajectory. Only a real pose change
/// closes an interval. Sampling one twice must not commit a clipped step.
#[derive(Clone, Copy, Debug, Deserialize, Serialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub(crate) struct PostureSpan {
    pub until_us: u64,
    pub posture: Posture,
}

impl PostureSpan {
    pub(crate) fn valid_tail(spans: &[Self], stimulus: &Value) -> bool {
        let Some(last) = spans.last() else { return true };
        // A scalar prefix cannot be spliced into a signed schedule, and
        // adjacent identical poses cannot create extra integration knots.
        stimulus.get("history").is_none()
            && serde_json::from_value::<Option<Posture>>(stimulus["posture"].clone())
                .is_ok_and(|p| p.unwrap_or_default() != last.posture)
    }
}

pub(super) struct ThermalTick {
    pub minute: f64,
    pub dt: f64,
    pub elapsed: f64,
    pub posture: Option<Posture>,
    pub parcel_start: bool,
}

impl HeatLossInput {
    // A scalar assay distributes its interval over ceil(2 * minutes)
    // equal steps. Preserve that exact partition *per uninterrupted pose*,
    // including at fractional switches. A shared sweat source instead owns
    // fixed half-minute parcels. A geometry cut splits heat exchange inside
    // that parcel, never the secretion controller or the bus receipt.
    pub(super) fn thermal_ticks(&self, trace_grid: bool) -> impl Iterator<Item = ThermalTick> + '_ {
        let grid = trace_grid || !self.history.is_empty() || self.shared_sweat.is_some();
        let mut start = 0.;
        self.posture_prefix.iter().map(|s| (s.until_us as f64 / 60_000_000., Some(s.posture)))
            .chain(std::iter::once((self.elapsed_min, self.posture)))
            .flat_map(move |(end, posture)| {
                let base = std::mem::replace(&mut start, end);
                let first = if grid { (base * 2.).floor() as usize } else { 0 };
                // Closed intervals originate on the microsecond clock.
                // Subtract before converting to minutes so that e.g. 30 s
                // after a fractional switch cannot round up to two steps.
                let duration = if base == 0. { end } else {
                    ((end * 60_000_000.).round() - (base * 60_000_000.).round()) / 60_000_000.
                };
                let count = if duration <= 0. { 0 } else if grid {
                    (end * 2.).ceil() as usize - first
                } else {
                    (duration * 2.).ceil() as usize
                };
                let width = duration / count.max(1) as f64;
                (0..count).map(move |i| {
                    if grid {
                        let edge = (first + i) as f64 * 0.5;
                        let minute = edge.max(base);
                        let dt = super::drink::step_minutes(end.min(edge + 0.5), minute);
                        ThermalTick { minute, dt, elapsed: minute + dt, posture, parcel_start: minute == edge }
                    } else {
                        ThermalTick { minute: base + i as f64 * width, dt: width,
                            elapsed: base + (i + 1) as f64 * width, posture, parcel_start: true }
                    }
                })
            })
    }

    // Report the instantaneous boundary. A period starting at this instant
    // has not yet transferred any heat. Gaps use the baseline posture.
    pub(super) fn observed_posture(&self) -> Posture {
        self.history.iter().find(|p| p.start_min <= self.elapsed_min
            && self.elapsed_min < p.start_min + p.duration_min)
            .and_then(|p| p.posture).or(self.posture).unwrap_or_default()
    }

    pub(crate) fn has_scheduled_work(&self) -> bool {
        self.history.iter().any(|period| period.mechanical_power_w > 0.)
    }

    // Half-open absolute intervals. Keep exact scalar cutoffs, including
    // those between two pump samples. A save never resets the time origin.
    pub(crate) fn cycling_bouts(&self, origin: u64, male: bool) -> Vec<(u64, u64, f64)> {
        let at = |minutes: f64| origin + (minutes * 60_000_000.).round() as u64;
        let mut bouts: Vec<(u64, u64, f64)> = Vec::new();
        if self.mechanical_power_w > 0. {
            let stop = self.work_duration_min.map_or(u64::MAX, at);
            if stop > origin {
                bouts.push((origin, stop, self.cycling_fraction(male, self.mechanical_power_w)));
            }
        }
        for p in self.history.iter().filter(|p| p.mechanical_power_w > 0.) {
            let start = at(p.start_min);
            let stop = at(p.start_min + p.duration_min);
            let effort = self.cycling_fraction(male, p.mechanical_power_w);
            if let Some(last) = bouts.last_mut().filter(|v| v.1 == start && v.2 == effort) {
                last.1 = stop;
            } else {
                bouts.push((start, stop, effort));
            }
        }
        bouts
    }

    // A completed schedule may yield to a new one. This checks prescribed
    // time only. The signed source must still prove its gut is empty.
    pub(crate) fn schedule_ended(&self, us: u64) -> bool {
        self.history.last().is_none_or(|p| {
            ((p.start_min + p.duration_min) * 60_000_000.) as u64 <= us
        })
    }

    pub(crate) fn first_drink_us(&self) -> Option<u64> {
        self.history.iter().find(|p| p.drink_ml > 0.).map(|p| (p.start_min * 60_000_000.) as u64)
    }

    pub(super) fn last_sip_us(&self) -> Option<u64> {
        self.history.iter().rev().find(|p| p.drink_ml > 0.)
            .map(|p| ((p.start_min + p.duration_min) * 60_000_000.) as u64)
    }

    pub(crate) fn has_elapsed_work(&self) -> bool {
        self.history.iter().any(|p| p.mechanical_power_w > 0. && p.start_min < self.elapsed_min)
    }

    pub(crate) fn check_schedule(&self) -> Result<(), String> {
        if let Some(g) = self.garments {
            if self.water_temp_c.is_some()
                || g.layers()
                    .iter()
                    .any(|l| !(0.0..=5.).contains(&l.clo) || !(l.im > 0. && l.im <= 1.))
            {
                return Err("invalid dry garment or competing immersion".into());
            }
        }
        if self.history.is_empty() {
            return Ok(());
        }
        if self.history.len() > 128
            || self.fluid_replacement_ml != 0.
            || self.whole_blood_loss_ml != 0.
            || self.mechanical_power_w != 0.
            || self.work_duration_min.is_some()
            || self.unloaded_vo2_ml_min.is_some()
            || self.water_temp_c.is_some()
            || self.excess_metabolic_w != 0.
            || self.prescribed_sweat_rate_ml_min.is_some()
        {
            return Err("conflicting or excessive heat history".into());
        }
        let mut end = 0.;
        for p in &self.history {
            if p.start_min < end
                || p.duration_min < 0.5
                || p.start_min + p.duration_min > 10080.
                || (2. * p.start_min).fract() != 0.
                || (2. * p.duration_min).fract() != 0.
                || !(-30.0..=55.).contains(&p.air_temp_c.unwrap_or(28.35))
                || !(0.0..=400.).contains(&p.mechanical_power_w)
                || !(0.0..=60.).contains(&p.prescribed_sweat_rate_ml_min.unwrap_or(0.))
                || !(0.0..=1.).contains(&p.restriction_fraction)
                || !(0.0..=10000.).contains(&p.drink_ml)
                || !(0.0..=200.).contains(&p.drink_na_mmol_l)
                || !(0.0..=60.).contains(&p.drink_k_mmol_l)
                || p.drink_ml == 0. && (p.drink_na_mmol_l != 0. || p.drink_k_mmol_l != 0.)
            {
                return Err("heat history requires ordered, disjoint, valid half-minute intervals within seven days".into());
            }
            end = p.start_min + p.duration_min;
        }
        Ok(())
    }
}

#[derive(Default)]
pub(super) struct Skin {
    pub male: bool,
    // Skin offsets from neutral in C. Central blood is the shared
    // core boundary. Return heat is transferred only once.
    temp: [f64; 6],
    flow: [f64; 6],
    counter: [f64; 6],
    pub perfusion: f64,
    pub filtration_flow: f64,
    pub thermal_error_j: f64,
    area_m2: f64,
    film: [f64; 6],
    secreted: [f64; 6],
    evap: [f64; 6],
    drip: [f64; 6],
    pub hot: f64,
    pub peak: f64,
    pub recruited: f64,
    pub adaptation: f64,
    pub restricted: f64,
    pub restriction: f64,
    pub gut_na: f64,
    pub gut_k: f64,
    pub oral: [f64; 3],
    pub snapshots: Vec<Value>,
    next: usize,
}
// Buck (1996), saturation pressure over liquid water in kPa.
fn saturation_kpa(c: f64) -> f64 {
    0.61121 * ((18.678 - c / 234.5) * c / (257.14 + c)).exp()
}

impl Skin {
    // Both previews use the same left edge. Selecting power alone does
    // not advance heat, restriction or drink inventories.
    pub(super) fn select_work<'a>(
        &mut self,
        h: &'a HeatLossInput,
        current: &mut HeatLossInput,
        t: f64,
    ) -> Option<&'a Period> {
        while self.next < h.history.len() && {
            let p = h.history[self.next];
            t >= p.start_min + p.duration_min
        } {
            self.next += 1;
        }
        let period = h.history.get(self.next).filter(|p| p.start_min <= t);
        current.mechanical_power_w = period.map_or(0., |p| p.mechanical_power_w);
        period
    }

    pub fn interval(
        &mut self,
        h: &HeatLossInput,
        current: &mut HeatLossInput,
        t: f64,
        dt: f64,
    ) -> f64 {
        let period = self.select_work(h, current, t);
        current.posture = period.and_then(|p| p.posture).or(h.posture);
        current.air_temp_c = period.and_then(|p| p.air_temp_c).or(h.air_temp_c);
        current.prescribed_sweat_rate_ml_min = period.and_then(|p| p.prescribed_sweat_rate_ml_min);
        self.restriction = period.map_or(0., |p| p.restriction_fraction);
        if let Some(p) = period {
            let v = p.drink_ml * (dt / p.duration_min);
            let na = v * p.drink_na_mmol_l / 1000.;
            let k = v * p.drink_k_mmol_l / 1000.;
            self.oral[0] += v;
            self.oral[1] += na;
            self.oral[2] += k;
            self.gut_na += na;
            self.gut_k += k;
            return v;
        }
        0.
    }
    pub fn warm(&mut self, tc: f64, skin: f64, dt: f64) {
        self.hot = (2. * ((tc - 37.).max(0.) + 0.1 * (skin - 34.).max(0.))).min(1.);
        // Residual filtering area after the external load ends. Only
        // instantaneous heat and baroreceptor drive enter renal resistance.
        self.recruited = self.hot.max(self.recruited * (-dt / 30.).exp());
        self.peak = self.peak.max(self.hot);
        // Effective heat hours, leaky memory. Direction from PMID 29301696.
        // Whole-body magnitude and 10-day washout are illustrative.
        self.adaptation = self.adaptation * (-dt / 14400.).exp() + self.hot * dt / 60.;
    }
    fn acclimation(&self) -> f64 {
        1. - (-(self.adaptation - 2.).max(0.) / 8.).exp()
    }
    pub fn salt_fraction(&self) -> f64 {
        1. - 0.30 * self.acclimation()
    }
    // Six separate storage equations. Solve skin/environment and
    // arterial/venous exchange implicitly at the old core temperature.
    // Countercurrent effectiveness = NTU/(1+NTU), equal capacities.
    // The shunt opens preferentially in hands and feet. All gains
    // illustrative. No external energy added by recuperation.
    pub fn exchange(
        &mut self,
        h: &HeatLossInput,
        dt: f64,
        tc: f64,
        kg: f64,
        area: f64,
        air_h: f64,
        neutral: f64,
    ) -> (f64, f64, f64) {
        let layers = h.garments.unwrap_or_default().layers();
        self.area_m2 = area;
        let air = h.air_temp_c.unwrap_or(28.35);
        let mut transfer = 0.;
        let mut loss = 0.;
        let mut average = 0.;
        self.perfusion = 0.;
        for i in 0..6 {
            let limb = i >= 2;
            let acral = i == 3 || i == 5;
            let t = 33.5 + self.temp[i];
            let cold = ((33.5 - t) / 10.).clamp(0., 1.);
            let ava = if acral { self.hot * 2. } else { 0. };
            let q = A[i] * (0.2 * (1. - 0.85 * cold) + 3.5 * self.hot + ava);
            self.flow[i] = q;
            self.perfusion += q;
            let effectiveness = if limb {
                cold / (1. + q / (0.3 * A[i]))
            } else {
                0.
            };
            let fat = if self.male { 0.004 } else { 0.007 };
            // Reference conductance includes resting blood flow. Cold
            // vasoconstriction uncovers subcutaneous tissue resistance.
            let k0 = neutral / 3.5;
            let conduct = (k0 * 0.90) / (1. + k0 * 0.90 / area * fat * cold / 0.21);
            let blood = (k0 * 0.10 / 0.2) * q;
            let g = conduct * A[i] + blood * (1. - effectiveness);
            let wet = h.water_temp_c.is_some() && i != 0;
            let (sink, external) = if wet {
                let film = if acral { 0. } else { h.wet_clo };
                (h.water_temp_c.unwrap(), 1. / (1. / 54. + 0.155 * film))
            } else {
                (air, 1. / (1. / air_h + 0.155 * layers[GROUP[i]].clo))
            };
            let u = external * area * A[i];
            let mass = kg * 3470. * 0.08 * A[i];
            let sec = dt * 60.;
            // Keep the solved increment for the storage audit. Recovering
            // it by subtracting two absolute temperatures loses precision.
            let delta = sec * (g * (tc - t) - u * (t - sink)) / (mass + sec * (g + u));
            let next = t + delta;
            self.temp[i] = next - 33.5;
            self.counter[i] = blood * effectiveness * (tc - next);
            let incoming = g * ((tc - t) - delta);
            let outgoing = u * ((t - sink) + delta);
            self.thermal_error_j = self
                .thermal_error_j
                .max((delta * mass - sec * (incoming - outgoing)).abs());
            transfer += incoming;
            loss += outgoing;
            average += A[i] * next;
        }
        self.filtration_flow = (self.perfusion - 0.2).max(self.filtration_flow * (-dt / 30.).exp());
        (average, transfer, loss)
    }
    pub fn surface(&mut self, h: &HeatLossInput, s: f64, dt: f64) -> (f64, f64, f64) {
        let mut hc = (8.3 * h.air_speed_m_s.powf(0.6)).max(3.);
        let vapour = match (h.evaporative_capacity_ml_min, h.air_temp_c, h.ambient_rh_01) {
            (None, Some(air), Some(rh)) => {
                // Cramer & Jay, doi:10.1152/japplphysiol.00191.2018.
                // Pedalling stirs still air. Limit the low-speed correlation
                // to its range and let forced convection dominate in wind.
                if matches!(h.activity, super::Activity::Cycling) && h.mechanical_power_w > 0. {
                    hc = hc.max(5.5 + 1.96 * h.air_speed_m_s.min(0.2).powf(0.86));
                }
                Some(rh * saturation_kpa(air))
            }
            _ => None,
        };
        let mut evap = 0.;
        let mut drip = 0.;
        let layers = h.garments.unwrap_or_default().layers();
        let sweat = if self.male { SWEAT } else { SWEAT_F };
        for i in 0..6 {
            let l = layers[GROUP[i]];
            let local = s * sweat[i];
            self.secreted[i] += local;
            self.film[i] += local;
            // Preserve a prescribed whole-body evaporation ceiling under
            // uniform exposure. Occlusion cannot move sweat to another site.
            let potential = match vapour {
                Some(_) if h.water_temp_c.is_some() && i != 0 => 0.,
                Some(pa) => {
                    // Saturated wet skin, Lewis relation 16.5 K/kPa.
                    // Capacity scales with exposed area, not sweat share.
                    let gradient = (saturation_kpa(33.5 + self.temp[i]) - pa).max(0.);
                    // ISO 7933:2004 B.3 maximum skin wettedness 0.85
                    // (unacclimated) to 1 (acclimated). Interpolate with
                    // the existing heat memory, no second adaptation clock.
                    let wetted = 0.85 + 0.15 * self.acclimation();
                    let watts = wetted * 16.5 * hc * self.area_m2 * A[i] * gradient;
                    watts * (dt * 60.) / super::LATENT_HEAT_WATER_J_PER_G
                }
                None => h.evaporative_capacity_ml_min.unwrap_or_else(super::default_evap_cap)
                    * dt * sweat[i],
            };
            let e = (potential / (1. + hc * 0.155 * l.clo / l.im)).min(self.film[i]);
            self.film[i] -= e;
            let d = (self.film[i] - 35. * sweat[i]).max(0.);
            self.film[i] -= d;
            self.evap[i] += e;
            self.drip[i] += d;
            evap += e;
            drip += d;
        }
        (evap, drip, self.film.iter().sum())
    }
    pub fn regions(&self, skin_flow: f64) -> Value {
        let mut v = json!({});
        let sum = |a: [f64; 6], g| (0..6).filter(|&i| GROUP[i] == g).map(|i| a[i]).sum::<f64>();
        for (g, key) in ["head", "torso", "arms", "legs"].iter().enumerate() {
            v[*key] = json!({"secreted_ml":sum(self.secreted,g),"evaporated_ml":sum(self.evap,g),
                "dripped_ml":sum(self.drip,g),"film_ml":sum(self.film,g),
                "skin_flow_l_min":skin_flow*sum(self.flow,g)/self.perfusion.max(1e-12)});
        }
        v
    }
    pub fn sites(&self, flow: f64) -> Value {
        let mut out = json!({});
        for (i, key) in LABEL.iter().enumerate() {
            out[*key] = json!({"temperature_c":33.5+self.temp[i],"area_fraction":A[i],
                "secreted_ml":self.secreted[i],"evaporated_ml":self.evap[i],
                "skin_flow_l_min":flow*self.flow[i]/self.perfusion.max(1e-12),
                "countercurrent_w":self.counter[i]});
        }
        out
    }
}

// The duct removes a larger fraction of salt at low secretion rates.
// Explicit assays keep their concentration and the same acclimation law.
pub(super) fn sweat_na_at_rate(q: f64, salt_fraction: f64, prescribed: Option<f64>) -> f64 {
    prescribed.unwrap_or_else(|| 20. + 40. * q / (q + 10.)) * salt_fraction
}
