//! Adult, lumped heat and fluid coupling. This shares the sweat clock,
//! imposes mechanical work at the boundary, and exposes mass and energy
//! ledgers. Rates and gains are developmental, not subject calibration.
use super::{HeatLossInput, SystemicHomeostasisT2Context};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};

#[derive(Clone, Copy, Debug, Default, Deserialize, Serialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum Posture {
    #[default]
    Standing,
    Sitting,
    #[serde(alias = "supine")]
    Lying,
}

#[derive(Clone, Copy, Debug, Default, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Activity {
    #[default]
    Cycling,
    Running,
}

/// Strain beyond compensated cycling. This is a *redistribution* of the
/// existing warm skin bed, not a second sweat loss or a haemorrhage.
/// Gains and onset are illustrative, not fitted to an exposure protocol.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct ExerciseHeat {
    pub rise_c: f64,
    pub pool_ml: f64,
    pub skin_l_min: f64,
}

impl ExerciseHeat {
    fn sample(b: &Balance, tc: f64, h: &HeatLossInput) -> Self {
        // The work controller already covers ordinary exercise warming.
        // Recruit the extra cutaneous load smoothly above compensated core
        // temperature, only while skin is warm and muscle work is present.
        // Fraction of the neutral skin-air gradient lost to external heat.
        // A missing air boundary is the legacy compensated work assay.
        let air = h.air_temp_c.unwrap_or(28.35);
        let load = ((air - 28.35) / (33.5 - 28.35)).clamp(0., 1.);
        let warm = ((b.skin - 33.5) / (37. - 33.5)).clamp(0., 1.);
        let rise_c = (tc - 37.8).max(0.) * warm * load;
        if b.power <= 0. || rise_c == 0. { return Self::default(); }
        // A saturating fraction of the EXISTING skin capacitance and
        // perfusion (not an unbounded linear pool per degree). At high
        // temperature shorter diastolic filling also reduces SV (29745802).
        let fraction = rise_c / (1. + rise_c);
        Self {
            rise_c,
            pool_ml: fraction * (0.035 * b.skin_bed.hot * b.kg * 70.),
            skin_l_min: fraction * (b.skin_bed.perfusion - 0.2).max(0.),
        }
    }

    pub(crate) fn key(self) -> [u64; 3] {
        [self.rise_c.to_bits(), self.pool_ml.to_bits(), self.skin_l_min.to_bits()]
    }

    // Q10 ~2 (PMID 31920722, walking). Apply to non-locomotor demand
    // only. No multiplication of imposed pedal work or oxygen debt.
    fn extra_o2(self, rest: f64, work: f64) -> f64 {
        (rest + 0.15 * work) * (self.rise_c * std::f64::consts::LN_2 / 10.).exp_m1()
    }
}

#[derive(Default)]
pub(crate) struct HeatTrace {
    pub end: ExerciseHeat,
    knots: Vec<(u64, ExerciseHeat)>,
    pub(super) fixed_grid: bool,
}

impl HeatTrace {
    pub(super) fn evaluate(h: &HeatLossInput, ctx: SystemicHomeostasisT2Context,
        source: Option<&super::drink::Trace>) -> (Value, f64, Self) {
        let mut trace = Self::default();
        let (result, residual) = super::eval_heat_loss_traced(h, ctx, None, source, Some(&mut trace));
        // A scalar assay divides each uninterrupted posture into equal
        // widths. Preserve its endpoint, but never use a clipped width to
        // drive past beats. Only fractional scalar legs need a second grid.
        if h.mechanical_power_w > 0. && h.air_temp_c.is_some_and(|a| a > 28.35)
            && h.history.is_empty() && h.shared_sweat.is_none()
            && ((h.elapsed_min * 2.).fract() != 0.
                || h.posture_prefix.iter().any(|p| p.until_us % 30_000_000 != 0))
        {
            let mut held = Self { fixed_grid: true, ..Default::default() };
            super::eval_heat_loss_traced(h, ctx, None, source, Some(&mut held));
            trace.knots = held.knots;
        }
        (result, residual, trace)
    }

    pub(super) fn record(&mut self, minute: f64, heat: ExerciseHeat) {
        if self.end != heat {
            self.end = heat;
            self.knots.push(((minute * 60e6).round() as u64, heat));
        }
    }

    pub(crate) fn at(&self, us: u64) -> ExerciseHeat {
        let n = self.knots.partition_point(|(t, _)| *t <= us);
        self.knots[..n].last().map_or(ExerciseHeat::default(), |x| x.1)
    }
}

impl crate::cardiovascular::HeatLossCardiacBoundary {
    /// Project the endpoint sample once, after the pump/renal iteration.
    /// Balance starts at reference venous Hct. Transfer its relative change
    /// in cell and plasma fractions without erasing independent host changes
    /// (e.g. chronic EPO loss) or booking another volume flux.
    pub(crate) fn project_venous_hct(
        &self, host: &mut crate::pk_barrier::ClosedLoopClinicalState, male: bool,
        heat: &HeatLossInput, exchange: &Value,
    ) {
        let Some(mut sample) = self.venous_hct_override else { return };
        // At passive rest posture changes skin heat exchange even in the
        // default room. The host's resting reference already includes that
        // background. Transfer only the haemorrhagic deficit (including
        // refill), leaving the raw postural sample and inventories intact.
        if !heat.imposed_exchange() {
            let lost = exchange["blood_withdrawn_ml"].as_f64().unwrap_or(0.);
            if exchange["circulating_deficit_ml"].as_f64().is_some_and(|d| d > lost) {
                if let (Some(red), Some(removed)) =
                    (exchange["initial_rbc_ml"].as_f64(), exchange["rbc_withdrawn_ml"].as_f64())
                {
                    let kg = if male { 75. } else { 63. };
                    sample = Balance::sample_venous(kg, red, removed, lost, lost);
                }
            }
        }
        let reference = reference_venous_hct(male);
        let cells = sample * (host.hct_fraction / reference);
        let plasma = (1. - sample) * ((1. - host.hct_fraction) / (1. - reference));
        let hct = cells / (cells + plasma);
        host.hct_fraction = hct;
        // Same acute constitutive laws as ClosedLoopClinicalState, without
        // reapplying its unrelated renal or albumin adjustments.
        host.arterial_o2_content_ml_dl = 100. * crate::gen::oxygen::blood_o2_content(host.pao2_mmhg, hct);
        host.blood_viscosity_mpa_s = (1.2 * (1. + 2.15 * hct / (1. - 0.85 * hct))).clamp(2., 10.5);
    }
}

fn reference_venous_hct(male: bool) -> f64 {
    if male { 0.44 } else { 0.40 }
}

impl HeatLossInput {
    pub(crate) const WORK_RQ: f64 = 0.9;
    const WORK_J_PER_ML: f64 = (3.941 + 1.106 * Self::WORK_RQ) * 4.184;
    pub(crate) fn pump_challenge(&self) -> bool {
        self.mechanical_power_w > 0. || self.excess_metabolic_w > 0. ||
            self.whole_blood_loss_ml > 0. || self.isotonic_volume_loss_ml > 0. || !self.history.is_empty()
    }

    // Incremental cycling demand (mL O2/min). The unloaded cost represents
    // internal limb work while pedalling. A zero-watt period means rest.
    fn cycling_demand(&self, kg: f64, watts: f64) -> f64 {
        if watts <= 0. { return 0.; }
        watts * 10. + self.unloaded_vo2_ml_min.unwrap_or(151. + 2.3 * kg)
    }

    // The muscle stimulus tracks the task, independently of the slower
    // measured uptake and oxygen-debt repayment. Use the heat solver's
    // reference mass and bound only the fractional contraction input.
    pub(super) fn cycling_fraction(&self, male: bool, watts: f64) -> f64 {
        let kg = if male { 75. } else { 63. };
        (self.cycling_demand(kg, watts) / ((50. - 3.5) * kg)).min(1.)
    }

    // The heat input is imposed continuously for this local window. The
    // same Weir equivalent and onset curve drive the pump and gas demand.
    fn metabolic_oxygen(&self, minutes: f64) -> (f64, f64) {
        let target = self.excess_metabolic_w * 60. / Self::WORK_J_PER_ML;
        let reached = target * -(-minutes / 0.5).exp_m1();
        (reached, (minutes * target - 0.5 * reached).max(0.))
    }

    fn work_reserve(&self, kg: f64, total: f64, minutes: f64) -> f64 {
        // These two prescriptions are mutually exclusive. A sample may
        // already contain the imposed demand. Never add it a second time.
        let oxygen = if self.excess_metabolic_w > 0. {
            self.metabolic_oxygen(minutes).0
        } else { (total - 3.5 * kg).max(0.) };
        (oxygen / ((50. - 3.5) * kg)).min(1.25)
    }

    // Left samples on the existing half-minute mechanical work grid. Use
    // only complete ticks, never redistribute them over a clipped interval.
    // No sweat, fluid, renal or skin exchanges are advanced in this preview.
    pub(crate) fn work_samples(&self, ctx: SystemicHomeostasisT2Context, age_us: u64)
        -> impl Iterator<Item = (u64, f64)> + '_
    {
        const TICK: u64 = 30_000_000;
        let mut b = Balance::new(ctx, self);
        let mut current = (!self.history.is_empty()).then(|| self.clone());
        (0..=age_us / TICK).map(move |i| {
            let t = i as f64 * 0.5;
            if i > 0 {
                if let Some(step) = current.as_mut() {
                    let _ = b.skin_bed.select_work(self, step, t - 0.5);
                }
                b.advance_work(current.as_ref().unwrap_or(self), 0.5, t - 0.5);
            }
            (i * TICK, self.work_reserve(b.kg, 3.5 * b.kg + b.oxygen, t))
        })
    }

    pub(crate) fn pump_preview(&self, ctx: SystemicHomeostasisT2Context)
        -> (crate::cardiovascular::HeatLossCardiacBoundary, HeatTrace) {
        let (result, _, trace) = HeatTrace::evaluate(self, ctx, None);
        (self.pump_boundary(ctx, &result["exchange"]), trace)
    }

    pub(crate) fn pump_boundary(&self, ctx: SystemicHomeostasisT2Context, exchange: &Value)
        -> crate::cardiovascular::HeatLossCardiacBoundary {
        let mut out = crate::cardiovascular::HeatLossCardiacBoundary::default();
        // Concentration depends on both stocks, even with zero withdrawal.
        // Only the preload debit below needs a matched no-loss replay.
        // Skip dormant exchange and unchanged opening stocks at exact rest.
        if (self.imposed_exchange() || self.whole_blood_loss_ml > 0.)
            && (exchange["circulating_deficit_ml"].as_f64().is_some_and(|v| v != self.renal_delta.plasma_ml)
                || exchange["rbc_withdrawn_ml"].as_f64().is_some_and(|v| v > 0.))
        {
            out.venous_hct_override = exchange["venous_hct"].as_f64();
        }
        if !self.pump_challenge() { return out; }
        let kg = if ctx.is_male { 75. } else { 63. };
        // Thermal overhead is not a stronger muscle contraction.
        let total = exchange["exercise_heat_strain"]["isothermal_vo2_ml_min"].as_f64()
            .or_else(|| exchange["vo2_ml_min"].as_f64()).unwrap_or(0.);
        out.vo2_reserve_frac = self.work_reserve(kg, total, self.elapsed_min);
        if self.whole_blood_loss_ml > 0. || self.isotonic_volume_loss_ml > 0. {
            // Subtract a matched no-loss control so basal urine, sweat, a
            // renal intervention and any drink are never charged twice.
            let mut matched = self.clone();
            matched.whole_blood_loss_ml = 0.;
            matched.isotonic_volume_loss_ml = 0.;
            matched.bleed_duration_min = None;
            matched.enabled = true;
            let (rest, _) = super::eval_heat_loss(&matched, ctx);
            let field = "circulating_deficit_ml";
            out.blood_volume_delta_ml = rest["exchange"][field].as_f64().unwrap_or(0.)
                - exchange[field].as_f64().unwrap_or(0.);
        }
        out
    }

    pub(crate) fn physical_request(&self) -> bool {
        self.enabled || self.posture.is_some() || self.whole_blood_loss_ml > 0. || self.imposed_exchange()
    }

    // A posture-only control defines the resting reference. A prescribed
    // external load, including work, sweat or a drink, perturbs that reference.
    fn imposed_exchange(&self) -> bool {
        self.garments.is_some()
            || !self.history.is_empty()
            || self.mechanical_power_w > 0.
            || !self.adh_effector_enabled
            || self.air_temp_c.is_some()
            || self.water_temp_c.is_some()
            || self.glucose_mmol_l != 5.
            || self.prescribed_sweat_rate_ml_min.is_some()
            || self.fluid_replacement_ml > 0.
            || self.hypertonic_na_load_mmol > 0.
            || self.isotonic_volume_loss_ml > 0.
            || self.excess_metabolic_w > 0.
            || self.renal_perfusion_drop_mmhg > 0.
            || self.air_speed_m_s != 0.1
    }
    pub(crate) fn check_physics(&self) -> Result<(), String> {
        self.check_schedule()?;
        let valid_duration = |v: f64| v > 0. && v <= 1440.;
        if !(0.0..=1200.).contains(&self.whole_blood_loss_ml)
            || (self.whole_blood_loss_ml > 0.) != self.bleed_duration_min.is_some()
            || self
                .bleed_duration_min
                .is_some_and(|t| !valid_duration(t) || self.isotonic_volume_loss_ml > 0.)
            || self
                .drink_duration_min
                .is_some_and(|t| !valid_duration(t) || self.fluid_replacement_ml <= 0.)
            || !(0.0..=1.).contains(&self.wet_clo)
            || self.wet_clo > 0. && self.water_temp_c.is_none()
        {
            return Err("invalid oral, blood loss or immersion protocol".into());
        }
        if !(0.0..=600.).contains(&self.unloaded_vo2_ml_min.unwrap_or(0.))
            || self.unloaded_vo2_ml_min.unwrap_or(0.) > 0. && self.mechanical_power_w <= 0.
            || !(0.0..=400.).contains(&self.mechanical_power_w)
            || !(0.0..=1440.).contains(&self.work_duration_min.unwrap_or(0.))
            || !(-30.0..=55.).contains(&self.air_temp_c.unwrap_or(28.35))
            || !(0.0..=45.).contains(&self.water_temp_c.unwrap_or(28.))
            || !(0.0..=20.).contains(&self.air_speed_m_s)
            || !(1.0..=45.).contains(&self.glucose_mmol_l)
            || self.mechanical_power_w > 0. && self.excess_metabolic_w > 0.
            || self.water_temp_c.is_some() && self.mechanical_power_w > 0.
        {
            return Err("invalid heat/work or duplicate energy source".into());
        }
        Ok(())
    }
}

pub(super) struct Balance {
    pub skin_bed: super::thermal::Skin,
    adapted_protein_g: f64,
    current_gfr: f64,
    avp_log: f64,
    metabolic_j: f64,
    kg: f64,
    area: f64,
    gfr: f64,
    pub gut_ml: f64,
    pub rbc_lost: f64,
    initial_rbc_ml: f64,
    blood_lost: f64,
    oxygen_used_ml: f64,
    glucose_urine_mmol: f64,
    pub skin: f64,
    pub work_heat: f64,
    pub sweat_drive: f64,
    oxygen: f64,
    power: f64,
    metabolism: f64,

    work_j: f64,
    heat_j: f64,
    out_w: f64,
    pub urine_ml: f64,
    pub urine_na: f64,
    filtered_ml: f64,
    filtered_na: f64,
    renin: f64,
    aldo: f64,
    pub(super) deficit_ml: f64,
    plasma_protein_g: f64,
    interstitial_protein_g: f64,
    subglyco_mmhg: f64,
    net_refill_ml: f64,
    unloading: f64,
    bleed_drive: f64,
    distal_na_rel: f64,
    pub stress_glucose: f64,
    pub urine_k: f64,
    working_min: f64,
    slow: f64,
    peak_vo2: f64,
    strain: ExerciseHeat,
    peak_urine: f64,
    water_diuresis: f64,
    floor_hit: bool,
    pub(super) invalid_stocks: bool,
    elapsed: f64,
    delta_ml: f64,
    delta_na: f64,
}
impl Balance {
    pub(super) fn new(ctx: SystemicHomeostasisT2Context, h: &HeatLossInput) -> Self {
        let kg = if ctx.is_male { 75. } else { 63. };
        let red = kg * 70. * 0.91 * reference_venous_hct(ctx.is_male);
        let plasma = kg * 70. - red;
        let ecf = if ctx.is_male { 14000. } else { 11200. };
        let mut skin_bed = super::thermal::Skin::default();
        skin_bed.male = ctx.is_male;
        Self {
            skin_bed,
            adapted_protein_g: 0.,
            current_gfr: ctx.gfr_ml_min.max(0.),
            avp_log: 0.,
            metabolic_j: 0.,
            kg,
            area: if ctx.is_male { 1.9 } else { 1.7 },
            gfr: ctx.gfr_ml_min.max(0.),
            gut_ml: 0.,
            rbc_lost: 0.,
            initial_rbc_ml: red,
            blood_lost: 0.,
            oxygen_used_ml: 0.,
            glucose_urine_mmol: 0.,
            skin: 33.5,
            work_heat: 0.,
            sweat_drive: 0.,
            oxygen: 0.,
            power: 0.,
            metabolism: 0.,

            work_j: 0.,
            heat_j: 0.,
            out_w: 0.,
            urine_ml: 0.,
            urine_na: 0.,
            filtered_ml: 0.,
            filtered_na: 0.,
            renin: 1.,
            aldo: 1.,
            deficit_ml: h.isotonic_volume_loss_ml + h.renal_delta.plasma_ml,
            plasma_protein_g: 0.07 * (plasma - h.isotonic_volume_loss_ml),
            interstitial_protein_g: 0.0315 * (ecf - plasma),
            subglyco_mmhg: Self::oncotic(3.15),
            net_refill_ml: 0.,
            unloading: 0.,
            bleed_drive: 0.,
            distal_na_rel: 1.,
            stress_glucose: 0.,
            urine_k: 0.,
            working_min: 0.,
            slow: 0.,
            peak_vo2: 0.,
            strain: ExerciseHeat::default(),
            peak_urine: 0.,
            water_diuresis: 0.,
            floor_hit: false,
            invalid_stocks: false,
            elapsed: 0.,
            delta_ml: 0.,
            delta_na: 0.,
        }
    }
    // Rest is the analytical fixed point of the same fluxes. Expose
    // filtration and balanced basal intake even with no challenge flags.
    pub(super) fn resting(ctx: SystemicHomeostasisT2Context, h: &HeatLossInput) -> Value {
        let mut b = Self::new(ctx, h);
        let t = h.elapsed_min;
        b.filtered_ml = b.gfr * t;
        b.filtered_na = b.filtered_ml * 0.14;
        b.urine_ml = (Self::W_BASE * t).min(b.filtered_ml);
        b.urine_na = (Self::NA_BASE * t).min(b.filtered_na);
        if h.renal_delta.active() {
            b.urine_ml = h.renal_delta.urine_ml_min * t;
        }
        b.output(h)
    }
    // Saturated gastric outflow with a 12 minute dilute tail. See
    // sim/fluids/exchange.py. All replacement solutes share the parcel.
    pub(super) fn ingest(&mut self, h: &HeatLossInput, t: f64, dt: f64) -> f64 {
        let Some(duration) = h.drink_duration_min else {
            // Difference the prescribed cumulative infusion to avoid summing
            // hundreds of copies of a rounded constant dose.
            // The extracellular chloride stock is updated incrementally.
            // Put cumulative NaCl on its native binary grid (one ulp at
            // 4096 mmol) before differencing so repeated sub-ulp errors
            // cannot accumulate. Deliver the exact remainder on the last tick.
            let c = h.replacement_na_mmol_l / 1000.;
            let steps = (h.elapsed_min / dt).round();
            let infused = |tick: f64| {
                if tick >= steps {
                    return h.fluid_replacement_ml;
                }
                let ml = h.fluid_replacement_ml * (tick / steps);
                const QUANTUM: f64 = 4096. * f64::EPSILON;
                if c < 0.001 {
                    ml // Water and trace salt: avoid amplifying round-off.
                } else {
                    ((ml * c / QUANTUM).round() * QUANTUM / c).min(h.fluid_replacement_ml)
                }
            };
            let tick = (t / dt).round();
            return infused(tick + 1.) - infused(tick);
        };
        self.gut_ml += h.fluid_replacement_ml * ((duration - t).clamp(0., dt) / duration);
        self.absorb(dt)
    }

    pub fn drink(&mut self, volume: f64, dt: f64) -> (f64, f64, f64) {
        self.gut_ml += volume;
        let before = self.gut_ml;
        if before == 0. {
            return (0., 0., 0.);
        }
        let water = self.absorb(dt);
        let f = water / before;
        let na = self.skin_bed.gut_na * f;
        let k = self.skin_bed.gut_k * f;
        self.skin_bed.gut_na -= na;
        self.skin_bed.gut_k -= k;
        (water, na, k)
    }

    fn absorb(&mut self, dt: f64) -> f64 {
        if self.gut_ml <= 0. {
            return 0.;
        }
        let expansion = (-self.deficit_ml / (self.kg * 3.)).clamp(0., 1.);
        super::drink::absorb_water(&mut self.gut_ml, dt, expansion)
    }

    fn venous_hct(&self) -> f64 {
        Self::sample_venous(self.kg, self.initial_rbc_ml, self.rbc_lost, self.blood_lost, self.deficit_ml)
    }

    fn sample_venous(kg: f64, initial_rbc_ml: f64, rbc_lost: f64, blood_lost: f64, deficit_ml: f64) -> f64 {
        let v0 = kg * 70.;
        let total = v0 - deficit_ml;
        let red = initial_rbc_ml - rbc_lost;
        let reserve0 = 0.017 * initial_rbc_ml;
        let resting_excess = v0 - reserve0 / 0.8 - 0.91 * v0 * (1. - 0.017);
        let reference = (red - reserve0) / (total - resting_excess - reserve0 / 0.8);
        if blood_lost == 0. {
            return reference;
        }
        // Same internal sampling partition as sim/fluids/exchange.py.
        // The reserve remains part of the total red stock. Its release
        // changes the sampled haematocrit, never the total inventory.
        let released = deficit_ml.max(0.).min(blood_lost).min(0.1 * v0);
        let reserve = reserve0 * (1. - released / (0.1 * v0));
        let micro_excess = resting_excess / (1. + 0.15 * released / (0.10 * v0));
        let venous = (red - reserve) / (total - micro_excess - reserve / 0.8);
        // Only apply the sampling shift to the haemorrhagic share of a
        // simultaneous deficit. A trace withdrawal cannot change a sweat run.
        if deficit_ml > blood_lost {
            reference + (venous - reference) * blood_lost / deficit_ml
        } else if deficit_ml <= 0. {
            reference
        } else {
            venous
        }
    }

    pub(super) fn bleed(&mut self, h: &HeatLossInput, t: f64, dt: f64) -> f64 {
        let Some(duration) = h.bleed_duration_min else {
            return 0.;
        };
        let ml = h.whole_blood_loss_ml * ((duration - t).clamp(0., dt) / duration);
        let red = ml * self.venous_hct().clamp(0., 1.);
        self.plasma_protein_g *= 1. - (ml - red) / self.plasma();
        self.rbc_lost += red;
        self.blood_lost += ml;
        self.deficit_ml += ml;
        ml - red
    }

    // The activity label describes the protocol. At equal external work and
    // measured internal cost use one oxygen demand and one Weir heat ledger.
    fn advance_work(&mut self, h: &HeatLossInput, dt: f64, time: f64) {
        let active = (h.work_duration_min.unwrap_or(h.elapsed_min) - time).clamp(0., dt);
        self.power = h.mechanical_power_w * active / dt;
        let j_per_ml = HeatLossInput::WORK_J_PER_ML;
        let tau = 0.5;
        let working = h.mechanical_power_w > 0. && active > 0.;
        self.working_min = if working {
            self.working_min + active
        } else {
            0.
        };
        // After a scalar cutoff, adding and subtracting the old demand
        // cancels the last bits of the remaining oxygen debt. Use the
        // same zero-demand recovery as a stopped scheduled bout.
        let primary = if working { h.cycling_demand(self.kg, h.mechanical_power_w) } else { 0. };
        // Slow recruitment above LT, with a two-minute delay.
        let t = (self.working_min - 2.).max(0.).min(active);
        let target = 0.30 * (primary + 3.5 * self.kg - 0.55 * 50. * self.kg).max(0.);
        let before_slow = self.slow;
        self.slow += (target - self.slow) * -(-t / 2.5).exp_m1();
        let slow_ml = target * t + 2.5 * (before_slow - self.slow);
        if !working {
            self.slow = 0.;
        }
        let on = primary + if active > 0. { slow_ml / active } else { 0. };
        let before = self.oxygen;
        self.oxygen = on + (self.oxygen - on) * (-active / tau).exp();
        self.peak_vo2 = self.peak_vo2.max(self.oxygen);
        self.oxygen *= (-(dt - active) / tau).exp();
        // Integral of tau*dVO2/dt = demand - VO2. Recovery repays
        // existing oxygen debt and must not charge the imposed heat twice.
        self.oxygen_used_ml += on * active + tau * (before - self.oxygen);
        self.metabolism = on * active / dt * j_per_ml / 60.;
        self.work_heat = self.metabolism - self.power;

        self.work_j += self.power * dt * 60.;
        self.metabolic_j += self.metabolism * dt * 60.;
        self.heat_j = self.metabolic_j - self.work_j;
    }

    pub(super) fn heat(&mut self, h: &HeatLossInput, dt: f64, time: f64, tc: f64) -> f64 {
        self.advance_work(h, dt, time);
        // Local heat fluxes sum to the core debit.
        let (rad, contact) = match h.posture.unwrap_or_default() {
            Posture::Standing => (0.73, 0.01),
            Posture::Sitting => (0.72, 0.035),
            Posture::Lying => (0.72, 0.15),
        };

        let hc = (8.3 * h.air_speed_m_s.powf(0.6)).max(3.0);
        let dry = |ts: f64, ta: f64, area: f64, c: f64, speed: f64| {
            let hr = 0.95 * area * 4. * 5.670374419e-8 * (273.15 + 0.5 * (ts + ta)).powi(3);
            self.area * ((1. - c) * (hr + speed) + c * 2.) * (ts - ta)
        };
        let neutral = dry(33.5, 28.35, 0.73, 0.01, 3.);
        let mean = 0.5 * (self.skin + h.air_temp_c.unwrap_or(28.35));
        let air_h = dry(mean + 0.5, mean - 0.5, rad, contact, hc) / self.area;
        self.skin_bed.warm(tc, self.skin, dt);
        let (skin, core_skin, loss) = self
            .skin_bed
            .exchange(h, dt, tc, self.kg, self.area, air_h, neutral);
        self.skin = skin;
        self.out_w = loss;
        let mut cold_w = 0.;
        if let Some(tw) = h.water_temp_c {
            let stim = ((30. - tw) / 20.).clamp(0., 1.);
            let plateau = ((33. - self.skin) / 15.).clamp(0., 1.5);
            let ceiling = 86.5 * (plateau + (3.9 - plateau) * (-stim * (time / 38.).powi(2)).exp());
            cold_w = (35. * (37. - tc) + 9. * (33. - self.skin)).clamp(0., ceiling);
        }
        self.sweat_drive = self.work_heat + (neutral - core_skin).max(0.);
        self.work_heat + cold_w + neutral - core_skin
    }

    pub(super) fn sample_strain(&mut self, tc: f64, h: &HeatLossInput) -> ExerciseHeat {
        self.strain = ExerciseHeat::sample(self, tc, h);
        if self.strain.rise_c > 0. {
            let extra = self.strain.extra_o2(3.5 * self.kg, self.oxygen);
            self.peak_vo2 = self.peak_vo2.max(self.oxygen + extra);
        }
        self.strain
    }

    pub(super) fn plasma(&self) -> f64 {
        self.kg * 70. - self.deficit_ml - self.initial_rbc_ml + self.rbc_lost
    }

    // Landis-Pappenheimer colloid pressure, total protein in g/dL.
    fn oncotic(c: f64) -> f64 {
        c * (2.1 + c * (0.16 + 0.009 * c))
    }

    // Reduced version of sim/fluids/starling.py and SlowBody.pressures.
    // The glycocalyx pressure relaxes towards a nonnegative steady filtration
    // root. Only transient reabsorption is permitted. Lymph is one return
    // flux. Plasma is a subvolume of ECF; interstitial water is the remainder.
    fn starling(&mut self, dt: f64, ecf_ml: f64, ecf0_ml: f64) {
        const KF: f64 = 4.27e-3 * 600.;
        const J0: f64 = 8000. / 1440.;
        const SIGMA: f64 = 0.9;
        let onc = Self::oncotic;
        let vp = self.plasma();
        let vi = ecf_ml - vp;
        if vp < 100. || vi < 100. || !vp.is_finite() || !vi.is_finite() {
            self.invalid_stocks = true;
            self.bound();
            return;
        }
        if self.deficit_ml == 0.
            && ecf_ml == ecf0_ml
            && self.unloading == 0.
            && self.net_refill_ml == 0.
            && self.skin_bed.recruited == 0.
        {
            return;
        }
        let cp = 100. * self.plasma_protein_g / vp;
        let ci = 100. * self.interstitial_protein_g / vi;
        let delta = vi - (ecf0_ml - self.kg * 70. + self.initial_rbc_ml);
        let soft = 1000. * (((-delta / 1000.).exp()).ln_1p() - std::f64::consts::LN_2);
        let pi = -2. + delta / 7000. - (1. / 700. - 1. / 7000.) * soft;
        let dp0 = SIGMA * (onc(7.) - onc(3.15)) + J0 / KF;
        let lost_l = self.deficit_ml / 1000.;
        let ven = 10. - 4.7 * lost_l;
        let tone = (self.deficit_ml.max(0.).min(self.blood_lost) / (0.15 * self.kg * 70.)).min(1.);
        let ratio =
            ((1. + 0.08 * lost_l).max(0.25) / 0.2 - 1.) * (1. + 0.6 * tone) / (1. + 0.15 * tone);
        let dp = dp0 - 2. - pi + (ven + (93. - 2.2 * lost_l - ven) / (1. + ratio) - 26.6);
        let target = 15. * tone;
        let tau = if target > self.stress_glucose {
            45.
        } else {
            240.
        };
        self.stress_glucose += (target - self.stress_glucose) * -(-dt / tau).exp_m1();
        let pip = onc(cp);
        let j = KF * (dp - SIGMA * (pip - self.subglyco_mmhg));
        // Michel-Weinbaum sieving with Cg/Cp=0.45 at rest. Jss is
        // monotone in the pressure difference, bracketed by [0,Kf*dP].
        let pe0 = -((1. - (1. - SIGMA) / 0.45) / SIGMA).ln();
        let (mut lo, mut hi) = (0., (KF * dp).max(0.));
        for _ in 0..32 {
            let mid = (lo + hi) * 0.5;
            let cg = cp * (1. - SIGMA) / (1. - SIGMA * (-pe0 * mid / J0).exp());
            if mid < KF * (dp - SIGMA * (pip - onc(cg))) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let pig = pip - (dp - (lo + hi) * 0.5 / KF) / SIGMA;
        self.subglyco_mmhg += (pig - self.subglyco_mmhg) * -(-dt / 2.).exp_m1();
        // Haemorrhage produces delayed lymph recruitment and slower
        // recovery (animal timing priors, PMIDs 8799953, 7137372).
        // Partition the deficit before feeding a single lymph flux.
        let bleed_l = lost_l.max(0.).min(self.blood_lost / 1000.);
        let bleed = bleed_l / (self.kg * 0.07);
        let tau = if bleed > self.bleed_drive { 180. } else { 720. };
        self.bleed_drive += (bleed - self.bleed_drive) * -(-dt / tau).exp_m1();
        let other = lost_l - bleed_l;
        self.unloading +=
            ((other / (self.kg * 0.07)).max(0.) - self.unloading) * -(-dt / 120.).exp_m1();
        let pump = 1. + 2.5 * ((0.5 * other).max(4. * self.unloading) + 4. * self.bleed_drive);
        let lymph = J0 * pump * (1. + (1.77_f64 / 1.4).exp()) / (1. + (-(pi + 0.23) / 1.4).exp());
        let transfer = (lymph * ci - J0 * 0.45 * cp * dp.max(0.) / dp0) * dt / 100.;
        self.plasma_protein_g += transfer;
        self.interstitial_protein_g -= transfer;
        // Extra recruited skin filtration leaves protein in the vascular
        // compartment. Only incremental positive Starling pressure filters.
        let flow = self.skin_bed.filtration_flow / 0.30;
        let ra_rv = 4. / (1. + 0.20 * flow / (1. + flow));
        let local = 80. * (1. / (1. + ra_rv) - 0.20);
        let skin_j = KF * flow.powf(0.75) * (dp - dp0 + SIGMA * (onc(7.) - pip) + local).max(0.);
        // Slow interstitial protein mobilisation promotes refill on repeated
        // days. Bounded by both donor stocks. Illustrative, no new protein.
        let target = 0.05
            * (self.plasma_protein_g + self.interstitial_protein_g)
            * (1. - (-(self.skin_bed.adaptation - 2.).max(0.) / 8.).exp());
        let shift = ((target - self.adapted_protein_g) * -(-dt / 360.).exp_m1()).clamp(
            -self.plasma_protein_g.max(0.),
            self.interstitial_protein_g.max(0.),
        );
        self.plasma_protein_g += shift;
        self.interstitial_protein_g -= shift;
        self.adapted_protein_g += shift;
        let refill = (lymph - j - skin_j) * dt;
        self.deficit_ml -= refill;
        self.net_refill_ml += refill;
    }

    // Quasi-steady venous return meets a saturating Frank-Starling pump.
    // Directions from PMC5407541. Compliance, reflex gains and mobilisation
    // reserve are reduced-model assumptions, not estimates from that study.
    fn circulation(&self, h: &HeatLossInput) -> (f64, f64, f64) {
        let loss = self.deficit_ml / (self.kg * 70.) + 0.035 * self.skin_bed.hot;
        // Contracting muscle recruits pooled venous blood up to a finite
        // reserve. Neither this redistribution nor venoconstriction adds water.
        let pump = 0.15 * self.oxygen / (self.oxygen + 3.5 * self.kg);
        let unloading = loss - loss.max(0.).min(pump);
        // Reference filling pressure 10, CVP 4, zero-flow intercept -2 mmHg.
        // Stressed pressure varies smoothly with effective circulating volume
        // (local slope 30 mmHg per blood volume), remaining above the intercept.
        let z = unloading / 0.4;
        let filling = 2. / (z.hypot(1.) + z);
        // u = (CVP + 2)/6. Normalised Q = filling - u = 2u/(1+u).
        // Take the smaller quadratic root without subtractive cancellation.
        let q_rel = 4. * filling / (3. + filling + ((filling - 1.).powi(2) + 8.).sqrt());
        let cvp = 6. * (filling - q_rel) - 2.;
        // Low-pressure baroreceptor unloading raises resistance, expansion
        // relaxes it. Apply the independent pressure challenge only once.
        let resistance = 1. + 0.25 * ((4. - cvp) / 4.).tanh();
        let map = (cvp + 89. * q_rel * resistance - h.renal_perfusion_drop_mmhg).max(30.);
        (q_rel, cvp, map)
    }

    pub(super) fn renal(
        &mut self,
        h: &HeatLossInput,
        dt: f64,
        ecf: f64,
        ecf0: f64,
        na: f64,
        replacement_ml: f64,
    ) {
        // The independent pressure challenge acts on filtration and distal
        // delivery. Plasma losses also drive the arterial volume reflex.
        let hot = self.skin_bed.hot;
        // Cutaneous venous pooling unloads central receptors without
        // destroying plasma. Partial renal autoregulation spares filtration.
        let loss = (self.deficit_ml + 0.035 * hot * self.kg * 70.) / (self.kg * 70.);
        let (_, _, map) = self.circulation(h);
        let filtration = (map / 93.).min(1.) * (1. - 0.1 * hot);
        let delivered = filtration * na / 140.;
        // Reduced NaCl sensor at constant proximal extraction. Apply the
        // Hallow nominal loop-outflow scale, not an additional plasma-Na
        // suppression. This dimensionless signal is not an absolute PRA.
        self.distal_na_rel += (delivered - self.distal_na_rel) * -(-dt / 2.).exp_m1();
        let target = (6. * loss + 3. * 0.875 * (1. - self.distal_na_rel))
            .clamp(-2., 2.)
            .exp();
        self.renin += (target - self.renin) * (1. - (-dt / 20.).exp());
        self.aldo += (self.renin - self.aldo) * (1. - (-dt / 35.).exp());
        let osm = 2. * na + h.glucose_mmol_l + self.stress_glucose;
        let avp = if h.adh_effector_enabled {
            let signal = 0.22 * (osm - 285.);
            (signal + 6. * loss + (2. * hot).min(1.) * (0.44 * hot - signal).max(0.)).clamp(-3., 3.)
        } else {
            0.
        };
        let gfr = self.gfr * filtration;
        self.current_gfr = gfr;
        self.avp_log = avp;
        let salt = Self::NA_BASE * ((na - 140.) * 0.12).clamp(-2., 2.).exp() / self.aldo;
        // Average excess filtered mass across a uniform spread of
        // proximal transport maxima. Healthy clamp anchors in PMC3781504.
        let filtered = gfr * h.glucose_mmol_l * 0.18016;
        let first = (self.gfr * 9.5 * 0.18016).min(317.);
        let span = 2. * (317. - first);
        let spill = if filtered <= first {
            0.
        } else if filtered >= first + span {
            filtered - 317.
        } else {
            (filtered - first).powi(2) / (2. * span)
        };
        self.glucose_urine_mmol += spill * dt / 180.16;
        // AVP withdrawal recruits collecting-duct free water clearance.
        // The 284.3 mOsm/L threshold includes the same 5 mmol/L urea as
        // eval_heat_loss. A dilute oral reservoir provides an anticipatory
        // signal (PMID 6507654), never a second fluid input. Magnitude and
        // five-minute effector time are developmental assumptions.
        let dilute = (1. - h.replacement_na_mmol_l / 140.).clamp(0., 1.);
        let cue = 0.5 * (self.gut_ml * dilute / (10. * self.kg)).clamp(0., 1.);
        // Volume expansion permits brisk aquaresis. With no excess ECF
        // (e.g. replacing hypotonic sweat) retain the basal osmotic response.
        // Smoothly recruit the diluting segment over 0.5% ECF expansion.
        let expansion = ((ecf / ecf0 - 1.) / 0.005).clamp(0., 1.);
        let withdrawal = if h.adh_effector_enabled {
            expansion * (cue - avp / (0.22 * 5.7)).clamp(0., 1.)
        } else {
            0.
        };
        self.water_diuresis += (withdrawal - self.water_diuresis) * -(-dt / 5.).exp_m1();
        // Limit by distal water supply and a 50 mOsm/L dilution floor
        // with an assumed 0.7 mOsm/min total solute load.
        let dilute_limit = (0.15 * gfr).min(0.7 * 1000. / 50.);
        let basal = if h.adh_effector_enabled {
            Self::W_BASE * (-avp).exp()
        } else {
            1.15
        };
        let water = basal + (dilute_limit - basal).max(0.) * self.water_diuresis;
        // Glycosuria constrains the same urine stream (PMID 9398128).
        // Accompanying Na estimated separately from K, as in SlowBody.
        let glucose_water = spill / 180.16 * 1000. / 350.;
        let salt = salt + glucose_water * 0.030;
        let q = water.max(glucose_water).min(20.).min(gfr);
        self.urine_k += glucose_water.min(q) * 0.030 * dt;
        self.peak_urine = self.peak_urine.max(q);
        self.starling(dt, ecf * 1000., ecf0 * 1000.);
        let restricted = Self::W_BASE * dt * self.skin_bed.restriction;
        self.skin_bed.restricted += restricted;
        self.deficit_ml += (q - Self::W_BASE) * dt - replacement_ml + restricted;
        self.filtered_ml += gfr * dt;
        self.filtered_na += gfr * na * dt / 1000.;
        self.elapsed += dt;
        self.delta_ml += (q - Self::W_BASE) * dt;
        self.delta_na += (salt.min(gfr * na / 1000.) - Self::NA_BASE) * dt;
        self.urine_ml = Self::W_BASE * self.elapsed + self.delta_ml;
        self.urine_na = Self::NA_BASE * self.elapsed + self.delta_na;
    }
    // Basal urine and intake are matched at the existing 290 mOsm/L AVP equilibrium.
    pub const W_BASE: f64 = 1.15 * (1. - 0.72 * 5.7 / 13.7);
    pub const NA_BASE: f64 = 100. / 1440.;
    pub fn bound(&mut self) {
        self.floor_hit = true;
    }
    pub fn output(&self, h: &HeatLossInput) -> Value {
        // The thermal integrator already debits this heat. Reflect it in
        // the energy account here without another core temperature change.
        let imposed_j = h.excess_metabolic_w * 60. * h.elapsed_min;
        let input_j = self.metabolic_j + imposed_j;
        let heat_j = self.heat_j + imposed_j;
        let rest = self.kg * 3.5;
        let (oxygen, peak, used) = if let Some(s) = h.daily {
            (s.extra_ml_kg_min*self.kg, s.peak_extra_ml_kg_min*self.kg, s.used_ml_kg*self.kg)
        } else if h.excess_metabolic_w > 0. {
            let (rate, used) = h.metabolic_oxygen(h.elapsed_min);
            (rate, rate, used)
        } else {
            (self.oxygen, self.peak_vo2, self.oxygen_used_ml)
        };
        let overhead = self.strain.extra_o2(rest, oxygen);
        let total = rest + oxygen + overhead;
        // Reference output at rest, 70 mL per kg per minute.
        let q0 = self.kg * 0.07;
        // Stringer et al. (PMID 9074981), ramp cycle ergometry,
        // total A-V O2 difference in mL/dL, converted to mL/L.
        // Interpolate from the existing resting state to 40% VO2max.
        // At supramaximal demand retain the peak extraction ceiling.
        let vmax = 50. * self.kg;
        let av = |v: f64| 57.2 + 105. * (v / vmax).min(1.);
        let start = 0.4 * vmax;
        let demand = if total < start {
            q0 + (oxygen + overhead) * (start / av(start) - q0) / (start - rest)
        } else {
            total / av(total)
        };
        let (q_rel, cvp, map) = self.circulation(h);
        let q = demand * q_rel;
        // Give the working fraction its oxygen once. Extra leg extraction
        // must rise at heavy workloads to preserve the non-leg O2 supply.
        let other_o2 = rest * 0.8 + 0.15 * oxygen + overhead;
        let legs = q_rel * (0.2 * q0 + 0.85 * oxygen / 150.).min(demand - other_o2 / 180.);
        let kidney =
            0.20 * q0 * q_rel * (map / 93.).clamp(0.4, 1.) * (1. - 0.2 * self.skin_bed.hot);
        let other = q - legs - kidney;
        let mut out = json!({
            "elapsed_min":h.elapsed_min,
            "interstitial_ml":(if self.kg==75. {14000.} else {11200.}) - self.plasma(),
            "unabsorbed_water_ml":self.gut_ml,
            "unabsorbed_na_mmol":self.gut_ml*h.replacement_na_mmol_l/1000.,
            "slow_component_ml_min":self.slow,"stress_glucose_mmol_l":self.stress_glucose,
            "osmotic_urine_k_mmol":self.urine_k,
            "rbc_withdrawn_ml":self.rbc_lost,"venous_hct":self.venous_hct(),
            "plasma_volume_ml":self.plasma(),
            "plasma_oncotic_mmhg":Self::oncotic(100.*self.plasma_protein_g/self.plasma()),
            "distal_na_delivery_rel": self.distal_na_rel,
            "net_transcapillary_refill_ml":self.net_refill_ml,
            "blood_withdrawn_ml":self.blood_lost,
            "urinary_glucose_mmol":self.glucose_urine_mmol,"wet_clo":h.wet_clo,
            "extra_oxygen_used_ml":used,
            "av_o2_ml_dl":total/(10.*q),"above_reference_vo2max":total>vmax,
            "leg_av_o2_ml_dl":(0.2*rest+0.85*oxygen)/(10.*legs),
        });
        let Value::Object(physical) = json!({
            "model":"reduced_adult_exchange_v1","activity":h.activity,"posture":h.observed_posture(),
            "skin_temp_c":self.skin,"dry_exchange_w":self.out_w,"body_mass_kg":self.kg,
            "mechanical_w":self.power,"extra_metabolic_w":self.metabolism+h.excess_metabolic_w,
            "exercise_heat_w":self.work_heat+h.excess_metabolic_w,
            "energy_input_j":input_j,"external_work_j":self.work_j,"heat_j":heat_j,
            "work_residual_j":input_j-self.work_j-heat_j,
            "vo2_ml_min":total,"peak_vo2_ml_min":rest+peak,
            "exercise_muscle_vo2_ml_min":oxygen*0.85,"oxygen_debt_ml":oxygen*0.5,
            "required_cardiac_output_l_min":q,"left_leg_l_min":legs*0.5,"right_leg_l_min":legs*0.5,
            "renal_flow_l_min":kidney,"other_flow_l_min":other,"flow_residual_l_min":q-legs-kidney-other,
            "map_mmhg":map,"svr_mmhg_min_l":(map-cvp)/q,
            "circulating_deficit_ml":self.deficit_ml,"renin_fold":self.renin,"aldosterone_fold":self.aldo,
            "urine_ml":self.urine_ml,"urine_na_mmol":self.urine_na,
            "filtered_ml":self.filtered_ml,"filtered_na_mmol":self.filtered_na,
            "reabsorbed_ml":self.filtered_ml-self.urine_ml,"reabsorbed_na_mmol":self.filtered_na-self.urine_na,
            "basal_input_ml":Self::W_BASE*h.elapsed_min-self.skin_bed.restricted,"basal_input_na_mmol":Self::NA_BASE*h.elapsed_min,
            "constraint_hit":self.floor_hit
        }) else {
            unreachable!()
        };
        if overhead > 0. {
            // Avoid a one-ULP inversion from grouping rest + (work + overhead).
            out["peak_vo2_ml_min"] = json!((rest + peak).max(total));
            out["exercise_heat_strain"] = json!({
                "effective_excess_c":self.strain.rise_c,
                "cutaneous_pool_target_ml":self.strain.pool_ml,
                "recruited_skin_flow_l_min":self.strain.skin_l_min,
                "isothermal_vo2_ml_min":rest + oxygen,
                "additional_vo2_ml_min":overhead,
                "scope":"Local thermal oxygen demand. Work energy, cumulative oxygen and heat balance retain the imposed exercise protocol. A conserved gas receipt, when present, keeps its own substrate fluxes. Skin pooling redistributes existing blood."
            });
        }
        if cvp != 4. {
            out["cvp_mmhg"] = json!(cvp);
        }
        if h.renal_delta.active() {
            out["serum_k_mmol_l"] = json!(4.2 + h.renal_delta.delta_k);
            out["serum_hco3_mmol_l"] = json!(24. + h.renal_delta.delta_base);
            out["interstitial_ml"] = json!(
                (if self.kg == 75. { 14000. } else { 11200. })
                    - 5. * h.renal_delta.plasma_ml
                    - self.plasma()
            );
        }
        if h.bleed_duration_min.is_some() {
            let red = self.initial_rbc_ml - self.rbc_lost;
            let whole = red / (self.kg * 70. - self.deficit_ml);
            out["rbc_stock_ml"] = json!(red);
            out["initial_rbc_ml"] = json!(self.initial_rbc_ml);
            out["whole_blood_hct"] = json!(whole);
            out["f_cell"] = json!(whole / self.venous_hct());
        }
        if h.drink_duration_min.is_some() {
            out["peak_urine_ml_min"] = json!(self.peak_urine);
        }
        out.as_object_mut().unwrap().extend(physical);
        if let Some(sample)=h.daily {
            out["daily_observation"]=json!({
                "elapsed_us":sample.elapsed_us,
                "thermal_posture":h.observed_posture(),
                "scope":"Activity, posture and oxygen describe the daily routine. Thermal posture, heat, local fluids and elapsed_min belong to the separate heat window. Inspect the ventilation controller for an activity estimate. Gravitational pooling remains independent."
            });
            out["activity"]=json!(sample.activity);
            out["posture"]=json!(sample.posture);
        }
        if h.physical_request()
            || self.skin_bed.peak > 0.
            || h.garments.is_some()
            || h.prescribed_sweat_rate_ml_min.is_some()
            || !h.history.is_empty()
        {
            let bed = &self.skin_bed;
            let skin = bed.perfusion.min(0.8 * other);
            out["thermal_sites"] = bed.sites(skin);
            out["thermal_residual_j"] = json!(bed.thermal_error_j);
            out["regional_skin"] = bed.regions(skin);
            out["skin_share_of_other_l_min"] = json!(skin);
            out["peak_warm_signal"] = json!(bed.peak);
            out["effective_gfr_ml_min"] = json!(self.current_gfr);
            out["log_antidiuresis"] = json!(self.avp_log);
            out["central_pooling_ml"] = json!(0.035 * bed.hot * self.kg * 70.);
            out["heat_hours"] = json!(bed.adaptation);
            out["adapted_protein_transfer_g"] = json!(self.adapted_protein_g);
            out["sweat_na_factor"] = json!(bed.salt_fraction());
            if !h.history.is_empty() {
                out["unabsorbed_na_mmol"] = json!(bed.gut_na);
                out["unabsorbed_k_mmol"] = json!(bed.gut_k);
                out["oral_input_ml"] = json!(bed.oral[0]);
                out["restricted_ml"] = json!(bed.restricted);
                out["daily"] = json!(bed.snapshots);
            }
        }
        out
    }
}

/// Positive root of (2 Na / E + G) (TBW - E) = intracellular osmoles.
/// Conjugate form avoids cancellation. No sodium is moved into cells.
pub(super) fn equilibrium_ecf(tbw: f64, na: f64, intracellular: f64, glucose: f64) -> f64 {
    let a = 2. * na;
    let b = a + intracellular - glucose * tbw;
    let root = (b * b + 4. * glucose * a * tbw).sqrt();
    if b >= 0. {
        2. * a * tbw / (root + b)
    } else {
        (root - b) / (2. * glucose)
    }
}
