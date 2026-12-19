//! Pure-Rust, first-principles Segmented GI Peristalsis, Descriptive Gastric Breakdown
//! & Oral Meal/Drug Transit Engine (7-segment ACAT-style biophysical spine).
//!
//! Zero RNG, zero external runtime APIs, zero curve-fitting. Strictly mass-conserving
//! (`sum(segment_masses) + excreted_fraction == 1.0` in float64; rounded 4-decimal JSON
//! agrees within `<= 0.0004`), fail-closed on invalid/non-finite inputs, and strictly
//! continuous at `0 -> 1e-9` for all motility/meal loads once an episode is engaged.
//!
//! 7 ACAT-style anatomical segments:
//!   1. `oesophagus`      (2-4 cm/s peristaltic bolus propagation, pH ~6.8)
//!   2. `stomach`         (solid->liquid first-order trituration & liquid emptying; descriptive
//!                         fed/fasted pH 1.8->4.5, pepsin activity index, and particle-size proxy
//!                         computed after fixed-rate transfer — not enzyme-gated mass flux)
//!   3. `duodenum`        (pH ~6.0, ~1.8 cm/min, upper-SB absorption window e.g. metformin)
//!   4. `jejunum`         (pH ~6.6, ~1.5 cm/min, primary nutrient & oral drug absorption)
//!   5. `ileum`           (pH ~7.3, ~1.2 cm/min, bile-acid reabsorption & distal SB window)
//!   6. `proximal_colon`  (pH ~6.4, haustral/mass-movement transit, dietary fibre -> SCFA)
//!   7. `distal_colon`    (pH ~6.8, storage & distal transit, colonic water reabsorption)
//!
//! Live NCBI PubMed XML-verified, ZERO-retraction, ZERO-EoC, ZERO-erratum references:
//! - Tougas et al. 2000 Am J Gastroenterol (PMID 10894578; human multicenter study):
//!   international scintigraphic control values for solid gastric emptying.
//! - Wang et al. 2015 Aliment Pharmacol Ther (PMID 26223837; human multicenter study, n=215):
//!   regional GI transit times and intraluminal pH via wireless motility capsule (SmartPill).
//! - Timm et al. 2011 Br J Nutr (PMID 21138605; human study):
//!   SmartPill wireless motility capsule measurement of GI transit and dietary fibre effects.
//! - Fallingborg 1999 Dan Med Bull (PMID 10421978; review):
//!   intraluminal pH profile along the human gastrointestinal tract.
//! - Meyer et al. 1988 Gastroenterology (PMID 3360258; human physiological study):
//!   human postprandial gastric emptying and 1-3 mm particle sieving.
//! - Hjerpsted et al. 2018 Diabetes Obes Metab (PMID 28941314; human clinical trial):
//!   semaglutide (GLP-1 receptor agonist) delays postprandial gastric emptying.
//! - Qamar & Read 1988 Scand J Gastroenterol (PMID 2964080; human controlled trial):
//!   postprandial superior mesenteric / splanchnic blood flow hyperaemia after meal ingestion.
//! - Camilleri et al. 2021 J Pain Res (PMID 34295186; human clinical study):
//!   opioid-induced constipation and bowel transit slowing.
//!
//! Scope: Illustrative mechanistic GI transit, gastric breakdown & oral absorption-coupling
//! ODEs grounded in published human gastroenterology benchmarks — numerical kinetic constants
//! are illustrative model choices, NOT clinical motility diagnostics or patient dosing guidance.

mod exchange;
pub(crate) mod nutrients;
#[cfg(test)]
mod linear116;
#[cfg(test)]
mod oral_timing;
pub(crate) use exchange::{fasting_glucose, MealReceipt, MealTrace};
pub(crate) use exchange::Params as GlucoseParams;
use exchange::Exchange;
use serde::Deserialize;
use serde_json::{json, Value};

// Only the meal's motor history belongs to this clock. A change of
// prescription on resume may affect future grinding and emptying, never
// regrind the already transferred prefix. Store times relative to meal
// origin except the absolute prescription date used by the existing PD law.
const MIN_US: f64 = 60_000_000.;
const FULL_DRINK_ML: f64 = 100.;
const DAY_US: f64 = 86_400_000_000.;
const TRACER_US: u64 = 4320 * 60_000_000;

#[derive(Clone, Debug, serde::Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct MotorEdge {
    from_us: u64,
    prescribed_us: u64,
    #[serde(with = "exact_scale")]
    scale: f64,
}

mod exact_scale {
    use serde::{Deserialize, Deserializer, Serializer};
    pub(super) fn serialize<S: Serializer>(v: &f64, s: S) -> Result<S::Ok, S::Error> {
        s.serialize_str(&v.to_string())
    }
    pub(super) fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<f64, D::Error> {
        let v = String::deserialize(d)?
            .parse::<f64>()
            .map_err(serde::de::Error::custom)?;
        if !(0. ..=10.).contains(&v) {
            return Err(serde::de::Error::custom("invalid meal motor dose"));
        }
        Ok(v)
    }
}

#[derive(Clone, Debug, Default, serde::Serialize, Deserialize)]
#[serde(transparent)]
pub(crate) struct MotorHistory(Vec<MotorEdge>);

impl MotorHistory {
    pub(crate) fn empty(&self) -> bool {
        self.0.is_empty()
    }

    pub(crate) fn resume(
        mut self,
        origin_us: u64,
        offset_us: u64,
        rx: Option<&crate::living_body::LivingDrugInput>,
    ) -> Result<Self, String> {
        if self.0.windows(2).any(|w| w[0].from_us >= w[1].from_us)
            || self.0.iter().any(|e| {
                e.from_us >= offset_us.min(TRACER_US)
                    || e.prescribed_us > origin_us.saturating_add(e.from_us)
            })
        {
            return Err("invalid GI motor history".into());
        }
        if offset_us >= TRACER_US {
            return Ok(self);
        }
        let (date, scale) = rx.filter(|d| d.dose_scale > 0.).map_or((0, 0.), |d| {
            ((d.start_day * DAY_US).round() as u64, d.dose_scale)
        });
        let at = date.saturating_sub(origin_us).max(offset_us);
        if let Some(last) = self.0.last() {
            if last.prescribed_us == date && last.scale == scale {
                return Ok(self);
            }
            if last.scale != 0. && (scale == 0. || at > offset_us) {
                self.0.push(MotorEdge {
                    from_us: offset_us,
                    prescribed_us: 0,
                    scale: 0.,
                });
            }
        }
        if scale > 0. && at < TRACER_US {
            self.0.push(MotorEdge {
                from_us: at,
                prescribed_us: date,
                scale,
            });
        }
        Ok(self)
    }

    pub(crate) fn through(mut self, elapsed_us: u64) -> Self {
        self.0.retain(|e| e.from_us < elapsed_us);
        self
    }

    // Preserve the key of an undated comparator. A dated course is keyed
    // by its schedule, never today's ramp value or the horizon length.
    pub(super) fn key(&self) -> String {
        match self.0.as_slice() {
            [] => "0.0".into(),
            [e] if e.from_us == 0 && e.prescribed_us == 0 => format!("{:?}", e.scale),
            _ => format!("glp-v2:{:?}", self.0),
        }
    }
}

#[derive(Clone, Copy)]
pub(crate) enum GastricDrive<'a> {
    Fixed(f64),
    Meal {
        history: &'a MotorHistory,
        origin_us: u64,
    },
}

impl GastricDrive<'_> {
    // Evaluate at the primary meal clock, including for a second bolus.
    // A t50 projection has access only to the treatment observed so far.
    fn at(self, minute: f64, observed: f64) -> f64 {
        let (history, origin) = match self {
            Self::Fixed(v) => return v,
            Self::Meal { history, origin_us } => (history, origin_us),
        };
        let us = (minute.min(observed) * MIN_US).round() as u64;
        let i = history.0.partition_point(|e| e.from_us <= us);
        if i == 0 {
            return 0.;
        }
        let e = &history.0[i - 1];
        if e.prescribed_us == 0 {
            return e.scale;
        }
        use crate::research::oncology::{drug_onset_factor, drug_pd_onset_tau_days};
        e.scale
            * drug_onset_factor(
                (origin + us) as f64 / DAY_US,
                e.prescribed_us as f64 / DAY_US,
                drug_pd_onset_tau_days("semaglutide"),
            )
    }

    fn clip(self, t: f64, end: f64, observed: f64) -> f64 {
        if let Self::Meal { history, .. } = self {
            let i = history
                .0
                .partition_point(|e| e.from_us as f64 / MIN_US <= t);
            if let Some(e) = history.0.get(i) {
                let at = e.from_us as f64 / MIN_US;
                if at < observed {
                    return end.min(at);
                }
            }
        }
        end
    }
}

pub const GI_TRANSIT_PMIDS: [&str; 8] = [
    "10894578", // Tougas 2000 Am J Gastroenterol (human multicenter scintigraphy gastric emptying)
    "26223837", // Wang 2015 Aliment Pharmacol Ther (n=215 healthy humans SmartPill regional transit & pH)
    "21138605", // Timm 2011 Br J Nutr (human SmartPill GI transit & dietary fibre)
    "10421978", // Fallingborg 1999 Dan Med Bull (review — intraluminal pH of human GI tract)
    "3360258",  // Meyer 1988 Gastroenterology (human postprandial gastric sieving of 1-3 mm particles)
    "28941314", // Hjerpsted 2018 Diabetes Obes Metab (human trial — semaglutide delays gastric emptying)
    "2964080",  // Qamar & Read 1988 Scand J Gastroenterol (human trial — postprandial mesenteric blood flow)
    "34295186", // Camilleri 2021 J Pain Res (human clinical study — opioid-induced constipation)
];

fn default_solid_fraction() -> f64 {
    0.70
}
fn default_window() -> String {
    "broad_small_bowel".to_owned()
}
fn round3(x: f64) -> f64 {
    (x * 1000.0).round() / 1000.0
}
fn round4(x: f64) -> f64 {
    (x * 10000.0).round() / 10000.0
}

#[derive(Debug, Clone, Deserialize)]
#[serde(default)]
pub struct GiTransitInput {
    pub active: bool,
    pub meal_kcal: f64,
    #[serde(default = "default_solid_fraction")]
    pub meal_solid_fraction: f64,
    pub meal_fiber_g: f64,
    /// Digestible (excludes fibre); default 50% of meal energy.
    pub digestible_carb_g: Option<f64>,
    /// Omitted and zero both mean no measured solvent load. Positive
    /// volumes supply that many mL and engage the volume-dependent rate.
    pub meal_water_ml: f64,
    pub type2_diabetes: bool,
    pub exercise_pct_vo2max: f64,
    pub vo2max_ml_min_kg: f64,
    /// Protocol metadata only. Oxygen demand is specified by fitness and intensity.
    pub running: bool,
    pub second_meal_carb_g: f64,
    pub second_meal_min: f64,
    pub isoglycaemic_iv: bool,
    #[serde(skip)]
    pub(crate) gng_reserve: f64,
    #[serde(skip)]
    pub(crate) tgr5_gain: f64,
    pub beta_cell_gain: f64,
    pub peripheral_insulin_gain: f64,
    pub hepatic_insulin_gain: f64,
    pub insulin_infusion_min: f64,
    pub insulin_iv_pmol_kg_min: f64,
    pub clamp_target_mg_dl: Option<f64>,
    pub oral_pill_attached: bool,
    #[serde(default = "default_window")]
    pub oral_absorption_window: String,
    pub glp1_agonist_load: f64,
    pub opioid_motility_load: f64,
    pub diarrhoea_motility_load: f64,
    pub elapsed_minutes: Option<f64>,
}

impl Default for GiTransitInput {
    fn default() -> Self {
        Self {
            active: false,
            meal_kcal: 0.0,
            meal_solid_fraction: default_solid_fraction(),
            meal_fiber_g: 0.0,
            digestible_carb_g: None,
            meal_water_ml: 0.0,
            type2_diabetes:false, exercise_pct_vo2max:0., vo2max_ml_min_kg:50., running:false,
            second_meal_carb_g:0., second_meal_min:240., isoglycaemic_iv:false,
            gng_reserve:1., tgr5_gain:1.,
            beta_cell_gain: 1.0,
            peripheral_insulin_gain: 1.0,
            hepatic_insulin_gain: 1.0,
            insulin_infusion_min: 0.0,
            insulin_iv_pmol_kg_min: 0.0,
            clamp_target_mg_dl: None,
            oral_pill_attached: false,
            oral_absorption_window: default_window(),
            glp1_agonist_load: 0.0,
            opioid_motility_load: 0.0,
            diarrhoea_motility_load: 0.0,
            elapsed_minutes: None,
        }
    }
}

impl GiTransitInput {
    /// Returns true if any GI transit feature was explicitly requested; when false, the engine
    /// is a strict no-op (exact zero physiological delta to all existing living-body outputs).
    pub fn is_engaged(&self) -> bool {
        self.active || self.type2_diabetes || self.exercise_pct_vo2max>0. || self.second_meal_carb_g>0.
            || self.meal_kcal > 0.0
            || self.meal_fiber_g > 0.0
            || self.meal_water_ml > 0.0
            || self.insulin_iv_pmol_kg_min > 0.0
            || self.clamp_target_mg_dl.is_some()
            || self.oral_pill_attached
            || self.glp1_agonist_load > 0.0
            || self.opioid_motility_load > 0.0
            || self.diarrhoea_motility_load > 0.0
            || self.elapsed_minutes.is_some()
    }

    pub(crate) fn exercise_reserve(&self) -> f64 {
        ((self.exercise_pct_vo2max * 0.01 * self.vo2max_ml_min_kg - 3.5)
            / (self.vo2max_ml_min_kg - 3.5))
            .clamp(0., 1.)
    }

    pub fn validate(&self) -> Result<(), String> {
        if !(0.0..=100.).contains(&self.exercise_pct_vo2max)
            || !(10.0..=95.).contains(&self.vo2max_ml_min_kg)
            || !(0.0..=250.).contains(&self.second_meal_carb_g)
            || !(1.0..=4320.).contains(&self.second_meal_min) {
            return Err("invalid exercise or second meal protocol".into());
        }
        if self.digestible_carb_g.is_some_and(|g| !(0.0..=self.meal_kcal / 4.0).contains(&g))
            || !(0.0..=3000.0).contains(&self.meal_water_ml)
            || [self.beta_cell_gain, self.peripheral_insulin_gain, self.hepatic_insulin_gain]
                .iter().any(|x| !(0.0..=4.0).contains(x))
            || !(0.0..=4320.0).contains(&self.insulin_infusion_min)
            || !(0.0..=50.0).contains(&self.insulin_iv_pmol_kg_min)
            || (self.insulin_infusion_min > 0.0) != (self.insulin_iv_pmol_kg_min > 0.0)
            || self.clamp_target_mg_dl.is_some_and(|g| !(60.0..=180.0).contains(&g))
        {
            return Err("invalid GI carbohydrate, water, gain or infusion protocol".into());
        }
        if !self.meal_kcal.is_finite() || !(0.0..=3000.0).contains(&self.meal_kcal) {
            return Err("gi_transit.meal_kcal must be finite and within 0..=3000".into());
        }
        if !self.meal_solid_fraction.is_finite() || !(0.0..=1.0).contains(&self.meal_solid_fraction) {
            return Err("gi_transit.meal_solid_fraction must be finite and within 0..=1".into());
        }
        if !self.meal_fiber_g.is_finite() || !(0.0..=120.0).contains(&self.meal_fiber_g) {
            return Err("gi_transit.meal_fiber_g must be finite and within 0..=120".into());
        }
        if !self.glp1_agonist_load.is_finite() || !(0.0..=3.0).contains(&self.glp1_agonist_load) {
            return Err("gi_transit.glp1_agonist_load must be finite and within 0..=3".into());
        }
        if !self.opioid_motility_load.is_finite() || !(0.0..=3.0).contains(&self.opioid_motility_load) {
            return Err("gi_transit.opioid_motility_load must be finite and within 0..=3".into());
        }
        if !self.diarrhoea_motility_load.is_finite()
            || !(0.0..=3.0).contains(&self.diarrhoea_motility_load)
        {
            return Err("gi_transit.diarrhoea_motility_load must be finite and within 0..=3".into());
        }
        if let Some(m) = self.elapsed_minutes {
            if !m.is_finite() || !(0.0..=4320.0).contains(&m) {
                return Err("gi_transit.elapsed_minutes must be finite and within 0..=4320".into());
            }
        }
        let w = self.oral_absorption_window.trim().to_ascii_lowercase();
        if !matches!(
            w.as_str(),
            "upper_small_bowel" | "broad_small_bowel" | "ileocolonic_delayed"
        ) {
            return Err(format!(
                "gi_transit.oral_absorption_window '{w}' invalid (expected upper_small_bowel, broad_small_bowel, or ileocolonic_delayed)"
            ));
        }
        Ok(())
    }
}

#[derive(Debug, Clone)]
pub struct GiTransitOutput {
    pub active: bool,
    pub json: Value,
    /// Postprandial splanchnic hyperaemia multiplier (`1.0` when inactive or fasted; up to ~1.35x fed).
    pub portal_flow_fold: f64,
    /// Oral drug fraction-absorbed modifier (`1.0` when inactive; reduced under rapid diarrhoea flushing).
    pub oral_drug_fa_modifier: f64,
    /// Oral drug Tmax shift in minutes (`0.0` when inactive; positive with meal/GLP-1 delay).
    pub oral_drug_tmax_shift_min: f64,
    /// Colonic dietary-fibre SCFA delivery multiplier (`1.0` when inactive; >1.0 when meal fibre reaches colon).
    pub colon_fiber_scfa_scale: f64,
    /// Systemic appearance after intestinal absorption and first pass, averaged over the last substep.
    pub postprandial_glucose_flux_mg_kg_min: f64,
}

impl GiTransitOutput {
    pub fn inactive() -> Self {
        Self {
            active: false,
            json: json!({
                "active": false,
                "elapsed_minutes": 0.0,
                "bolus_progress_01": 0.0,
                "excreted_fraction": 0.0,
                "mass_conservation_sum": 1.0,
                "portal_flow_fold": 1.0,
                "colon_fiber_scfa_scale": 1.0,
                "oral_drug_fa_modifier": 1.0,
                "oral_drug_tmax_shift_min": 0.0,
                "postprandial_glucose_flux_mg_kg_min": 0.0,
                "stomach_breakdown": {
                    "solid_bolus_fraction": 0.0,
                    "liquid_chyme_fraction": 0.0,
                    "particle_size_mm": 0.0,
                    "gastric_acid_ph": 1.8,
                    "pepsin_activity_index": 0.25,
                    "antral_contraction_hz": 0.05,
                    "gastric_t50_min": 24.0,
                    "gastric_liquid_t50_min": 24.0,
                    "gastric_solid_t50_min": 85.0,
                },
                "segments": [],
                "pmids": GI_TRANSIT_PMIDS,
                "role": "illustrative_mechanistic_gi_transit_model",
            }),
            portal_flow_fold: 1.0,
            oral_drug_fa_modifier: 1.0,
            oral_drug_tmax_shift_min: 0.0,
            colon_fiber_scfa_scale: 1.0,
            postprandial_glucose_flux_mg_kg_min: 0.0,
        }
    }
}

/// Evaluate the 7-segment ACAT-style GI peristalsis, visible gastric breakdown, and oral
/// meal/drug transit engine. Strictly returns `GiTransitOutput::inactive()` with zero
/// physiological delta when `input` is not engaged.
pub fn evaluate_gi_transit(
    input: &GiTransitInput,
    is_male: bool,
    semaglutide_dose_scale: f64,
    ibs_d_active: bool,
) -> GiTransitOutput {
    evaluate_gi_transit_with_age_scale(input, is_male, semaglutide_dose_scale, ibs_d_active, 1.0)
}

/// Evaluate GI transit with an optional age liquid gastric-emptying rate factor (`1 - 0.10*S(50,85,a)`,
/// Section A9; Kao 1994 PMID 8039312). Solid grinding stays neutral; exact 1.0 when ageing is disabled.
pub fn evaluate_gi_transit_with_age_scale(
    input: &GiTransitInput,
    is_male: bool,
    semaglutide_dose_scale: f64,
    ibs_d_active: bool,
    age_liquid_rate_scale: f64,
) -> GiTransitOutput {
    evaluate_at(input,is_male,semaglutide_dose_scale,ibs_d_active,age_liquid_rate_scale,8.)
}

pub(crate) fn evaluate_at(
    input: &GiTransitInput,
    is_male: bool,
    semaglutide_dose_scale: f64,
    ibs_d_active: bool,
    age_liquid_rate_scale: f64,
    origin_hour:f64,
) -> GiTransitOutput {
    evaluate_traced(input, is_male, GastricDrive::Fixed(semaglutide_dose_scale), ibs_d_active,
        age_liquid_rate_scale, origin_hour, None)
}

// Normal adult stomach model in data/routes/metabolism/l1_glucose.json
// (Dalla Man et al., PMID 17926672). The dimensionless independent
// variable is retained dose, not minutes since ingestion. Include the
// oesophageal stock to avoid falsely starting in the empty-stomach limit.
const LEGACY_K_GRIND: f64 = 0.0558;
fn nutrient_emptying(retained: f64) -> f64 {
    const K_MAX: f64 = 0.0558;
    const K_MIN: f64 = 0.008;
    const B: f64 = 0.82;
    const D: f64 = 0.01;
    let early = ((retained - B) * (2.5 / (1. - B))).tanh();
    let tail = ((retained - D) * (2.5 / D)).tanh();
    K_MIN + (K_MAX - K_MIN) * 0.5 * (early - tail + 2.)
}

// Shared unmeasured-solvent nutrient brake. Intrinsic moisture is a
// conserved nutrient, not the solvent volume of a measured glucose drink.
pub(super) fn daily_liquid(kcal:f64,liquid:f64,minute:f64,motor:f64)->f64 {
    let load=(1./(1.+0.42*(kcal/500.))).clamp(0.35,1.);
    let unbraked = 0.0289 * motor * load;
    let remaining = (liquid * kcal).max(1e-12);
    // Nonnegative calories make 2.13 a lower bound on the brake.
    // If even that bound cannot bind, the exponential cannot affect min.
    if unbraked <= 2.13 / remaining {
        return unbraked;
    }
    let brake = 2.13 + 0.02 * kcal * (-minute / 8.).exp();
    unbraked.min(brake / remaining)
}

pub(crate) fn evaluate_traced(
    input: &GiTransitInput,
    is_male: bool,
    gastric: GastricDrive<'_>,
    ibs_d_active: bool,
    age_liquid_rate_scale: f64,
    origin_hour:f64,
    meal: Option<&mut MealTrace>,
) -> GiTransitOutput {
    integrate::<false>(input, is_male, gastric, ibs_d_active, age_liquid_rate_scale, origin_hour, meal)
        .expect("full GI observation")
}

// Daily nutrition requests only exogenous transfer. Its water course is
// separate and the shared bus already integrates the circulating response.
// No second bolus, clamp or IV source can contribute to this trace.
pub(crate) fn trace_daily(
    input: &GiTransitInput, male: bool, gastric: GastricDrive<'_>, trace: &mut MealTrace,
) {
    debug_assert!(input.is_engaged() && input.meal_water_ml == 0. && input.second_meal_carb_g == 0.
        && input.clamp_target_mg_dl.is_none() && input.insulin_iv_pmol_kg_min == 0.);
    integrate::<true>(input, male, gastric, false, 1., 0., Some(trace));
}

fn integrate<const TRANSFER_ONLY: bool>(
    input: &GiTransitInput,
    is_male: bool,
    gastric: GastricDrive<'_>,
    ibs_d_active: bool,
    age_liquid_rate_scale: f64,
    origin_hour:f64,
    mut meal: Option<&mut MealTrace>,
) -> Option<GiTransitOutput> {
    if !input.is_engaged() {
        let mut out = GiTransitOutput::inactive();
        out.json["exchange"] = Exchange::new(input, is_male, origin_hour).report(1.0, false);
        return Some(out);
    }

    let elapsed_min = input.elapsed_minutes.unwrap_or(120.0).clamp(0.0, 4320.0);
    let meal_kcal = input.meal_kcal.clamp(0.0, 3000.0);
    let fed_frac = (meal_kcal / 600.0).clamp(0.0, 1.8); // 600 kcal standard mixed meal = 1.0
    let solids = |kcal: f64| input.meal_solid_fraction.clamp(0., 1.) * (kcal / 50.).clamp(0., 1.);
    let solid_frac = solids(meal_kcal);
    // The second input specifies carbohydrate alone. Reuse meal texture,
    // without silently giving another dose of water, fibre or oral medication.
    let second_kcal = 4. * input.second_meal_carb_g;
    let second_solid = solids(second_kcal);
    let fiber_g = input.meal_fiber_g.clamp(0.0, 120.0);

    // Combine explicit GI motility inputs with live co-medications / IBS-D microbiome state
    let load_at = |t| (input.glp1_agonist_load + gastric.at(t, elapsed_min).max(0.)).clamp(0., 3.);
    let eff_glp1 = load_at(elapsed_min);
    let eff_opioid = input.opioid_motility_load.clamp(0.0, 3.0);
    let eff_diarrhoea = (input.diarrhoea_motility_load + if ibs_d_active { 0.85 } else { 0.0 }).clamp(0.0, 3.0);

    // Sex-specific baseline gastric emptying (Wang 2015 PMID 26223837: modestly slower in females ~10%)
    let sex_ge_factor = if is_male { 1.0 } else { 0.91 };

    // Motility rate multipliers (strictly 1.0 at load = 0, continuous as load -> 0)
    // GLP-1 slows gastric emptying ~2.45x at load=1.0 (Hjerpsted 2018 PMID 28941314)
    let motility = |t| (1.0 / (1.0 + 1.45 * load_at(t))).clamp(0.18, 1.0);
    // Opioids delay gastric slightly and strongly slow small bowel & colon (Camilleri 2021 PMID 34295186)
    let opioid_ge_mult = (1.0 / (1.0 + 0.35 * eff_opioid)).clamp(0.35, 1.0);
    let opioid_sb_mult = (1.0 / (1.0 + 1.15 * eff_opioid)).clamp(0.20, 1.0);
    let opioid_col_mult = (1.0 / (1.0 + 1.65 * eff_opioid)).clamp(0.15, 1.0);
    // IBS-D / diarrhoea accelerates small bowel & colon transit
    let diar_sb_mult = (1.0 + 1.35 * eff_diarrhoea).clamp(1.0, 4.0);
    let diar_col_mult = (1.0 + 2.10 * eff_diarrhoea).clamp(1.0, 6.0);
    let sb_rate_mult = opioid_sb_mult * diar_sb_mult;
    let col_rate_mult = opioid_col_mult * diar_col_mult;

    // Characteristic human transit rates [1/min] calibrated to published scintigraphy & SmartPill
    // (Tougas 2000 PMID 10894578; Wang 2015 PMID 26223837; Meyer 1988 PMID 3360258)
    //   - Oesophagus: 3.0 cm/s over ~25 cm -> ~8.3 s (~0.14 min) -> k_oes = 6.5 / min
    //   - Gastric liquid t50 ~ 24 min fasted (ln2 / 24 = 0.0289 / min)
    //   - Gastric solid trituration + pyloric sieving (<1-2 mm): effective solid t50 ~ 82-95 min
    //   - Small bowel total mean transit ~ 210 min (3.5 h): duodenum 18m + jejunum 96m + ileum 96m
    //   - Colon total mean transit ~ 1920 min (32 h): proximal 840m (14 h) + distal 1080m (18 h)
    let k_oes = 6.5_f64;
    // Mechanical trituration belongs to the solid donor regardless of
    // glucose uptake. Only prior v3/v4 controllers used the rapid rate.
    let nutrient = meal.as_ref().is_some_and(|s| s.proximal);
    let sieved = meal.as_ref().is_some_and(|s| s.sieved);
    let k_trit = |mult: f64| {
        let grinding = if nutrient && !sieved { LEGACY_K_GRIND } else { 0.0105 };
        grinding * sex_ge_factor * mult * opioid_ge_mult
    };
    let k_duo = (1.0 / 18.0) * sb_rate_mult;
    let k_jej = (1.0 / 96.0) * sb_rate_mult;
    let k_ile = (1.0 / 96.0) * sb_rate_mult;
    let k_pcol = (1.0 / 840.0) * col_rate_mult;
    let k_dcol = (1.0 / 1080.0) * col_rate_mult;

    // Exact gastric t50 computed directly from the coupled oesophagus+stomach transfer recurrence
    // (`m_oes(t) + m_st_sol(t) + m_st_liq(t) == 0.5`) at the exact integration substep `dt = 0.125 min`,
    // eliminating the heuristic 0.58 proxy and flagging extreme loads exceeding 4320 min cleanly.
    let dt_base = 0.125_f64; // 7.5 s substeps -> k_oes * dt = 0.81 < 1.0, exact exponential transfer
    // A known liquid volume supplies a distension and caloric constraint.
    // Without volume, use the tracer rate subject to the liquid nutrient brake.
    let age_rate = age_liquid_rate_scale.clamp(0.50, 1.0);
    let legacy = meal.as_ref().is_some_and(|s| s.legacy_gastric_law);
    let common_brake = meal.as_ref().is_some_and(|s| s.common_brake);
    // Prior solution-v1/v2 saves. Schirra et al. JCI 1996 (PMC507066): glucose drinks have decaying
    // delivery. Do not impose a second constant kcal/min ceiling on top
    // of the load-dependent fractional law for dissolved carbohydrate.
    // The mobile energy fraction is an approximation. Mixed/solid calories
    // retain the nutrient brake. Daily emulsions use their separate matrix.
    let solution = meal.as_ref().is_some_and(|s| s.dissolved);
    let primary_share = if meal_kcal > 0. {
        let carb = input.digestible_carb_g.unwrap_or(meal_kcal * 0.125);
        (4. * carb / meal_kcal).clamp(0., 1.)
    } else { 0. };
    let brake = |kcal: f64, minute: f64| (2.13 + 0.02 * kcal * (-minute / 8.).exp()) * age_rate;
    let unbraked = |kcal: f64, glp1_ge_mult: f64| {
        let load = (1.0 / (1.0 + 0.42 * (kcal / 500.0))).clamp(0.35, 1.0);
        0.0289 * (sex_ge_factor * glp1_ge_mult * opioid_ge_mult * load) * age_rate
    };
    let liquid_rate = |upper: [f64; 3], ground: f64, solid: f64, minute: f64, kcal: f64, water: f64, glp1_ge_mult: f64, dissolved: f64| {
        let liquid = upper[2];
        let k = unbraked(kcal, glp1_ge_mult);
        if nutrient {
            // Rapid escape before nutrient feedback and in the dilute
            // tail. During braking retain the existing flow-limited
            // 2.13 kcal/min fed throughput (PMID 3197981). These describe
            // competing rates of the SAME outlet, never additive fluxes.
            let distension = (liquid * water / 600.).min(1.);
            let measured = (water / FULL_DRINK_ML).min(1.);
            let stretch = 1. + measured * (1. - solid) * dissolved * (0.3 / 0.7) * distension.powi(3);
            let motor = sex_ge_factor * glp1_ge_mult * opioid_ge_mult * age_rate;
            let rapid = nutrient_emptying(upper.iter().sum()) * motor * stretch;
            if sieved {
                // Reuse the transient caloric brake of this bolus rather
                // than imposing its late asymptote immediately. The rapid
                // liquid phase can coexist with slower ground particles.
                // Weight their hazards by the *current* mobile composition
                // and withdraw once from the shared, well-mixed outlet.
                let fed = (k * stretch).min(brake(kcal, minute) / (liquid * kcal).max(1e-12));
                let original = if liquid > 0. { ((liquid - ground) / liquid).clamp(0., 1.) } else { 0. };
                return k + original * (rapid.max(fed) - k);
            }
            let fed = (k * stretch).min(2.13 * age_rate / (liquid * kcal).max(1e-12));
            return rapid.max(fed);
        }
        // Only the ingested liquid bypasses grinding. A trace of solid
        // cannot release the entire liquid load from the caloric limit.
        let liquid_kcal = (liquid - ground) * kcal;
        // The transient is nonnegative. If even the minimum brake
        // exceeds k, the min selects k at every age for this stock.
        if water == 0. && k <= 2.13 * age_rate / liquid_kcal.max(1e-12) {
            return k;
        }
        let capped = k.min(brake(kcal, minute) / liquid_kcal.max(1e-12));
        let unmeasured = if solution {
            capped + (1. - solid) * dissolved * (k - capped)
        } else { capped };
        if water == 0. {
            return if legacy && solid > 0. { k } else { unmeasured };
        }
        let distension = (liquid * water / 600.0).min(1.0);
        let drink = (0.06323733282952937 * (0.7 + 0.3 * distension.powi(3)))
            .min(1.9 / (liquid * kcal).max(1e-12))
            * sex_ge_factor * glp1_ge_mult * opioid_ge_mult * age_rate;
        // Experimental B: interpolate *rates* by carbohydrate energy share,
        // before applying the same measured-volume and liquid weights.
        let drink = if common_brake && kcal > 0. {
            let common = if solution {
                // Relative distension as in the solvent law, now applied to
                // the nutrient rate, not the water-only flow.
                k * (0.7 + 0.3 * distension.powi(3)) / 0.7
            } else {
                let flow = 0.06323733282952937 * (0.7 + 0.3 * distension.powi(3))
                    * sex_ge_factor * glp1_ge_mult * opioid_ge_mult * age_rate;
                flow.min(brake(kcal, minute) / liquid_kcal.max(1e-12))
            };
            drink + dissolved * (common - drink)
        } else { drink };
        // Preserve the measured-volume law. Its existing volume weight
        // must start at the actual zero-volume rate, including the brake.
        let measured = (water / FULL_DRINK_ML).min(1.0);
        let measured_rate = k + (1.0 - solid) * measured * (drink - k);
        if legacy { measured_rate } else { measured_rate + (1. - measured) * (unmeasured - k) }
    };
    // Both labelled boluses use the same pre-step oesophageal, trituration
    // and pyloric transfers. Keep fractions separate for the pill tracer.
    let transfer = |dt: f64, upper: [f64; 3], rate: f64, mult: f64| {
        let [oes, solid, liquid] = upper;
        [oes * (1. - (-k_oes * dt).exp()),
         solid * (1. - (-k_trit(mult) * dt).exp()),
         liquid * (1. - (-rate * dt).exp())]
    };
    let advance = |upper: &mut [f64; 3], ground: &mut f64, [o, s, l]: [f64; 3], solid: f64| {
        // A provenance label within upper[2], never extra mass. Remove
        // the same fraction of both origins after any shared outflow limit.
        let fraction = if upper[2] > 0. { l / upper[2] } else { 0. };
        *ground += s - *ground * fraction;
        upper[0] -= o;
        upper[1] += o * solid - s;
        upper[2] += o * (1. - solid) + s - l;
    };
    let solve_exact_t50 = |sol_frac: f64| -> (f64, bool) {
        let mut upper = [1., 0., 0.];
        let mut ground = 0.;
        let mut t = 0.0_f64;
        while t < 4320. {
            let prev_res = upper.iter().sum::<f64>();
            let grid = ((t / dt_base).floor() + 1.) * dt_base;
            let end = gastric.clip(t, grid, elapsed_min);
            let dt = end - t;
            let mult = motility(t);
            let k = liquid_rate(upper, ground, sol_frac, t, meal_kcal, input.meal_water_ml, mult, primary_share);
            let flux = transfer(dt, upper, k, mult);
            advance(&mut upper, &mut ground, flux, sol_frac);
            let cur_res = upper.iter().sum::<f64>();
            if cur_res <= 0.5 {
                let frac = if prev_res > cur_res + 1e-12 {
                    ((prev_res - 0.5) / (prev_res - cur_res)).clamp(0.0, 1.0)
                } else {
                    1.0
                };
                return (t + frac * dt, true);
            }
            t = end;
        }
        (4320.0, false)
    };
    // Mass-conserving forward integration (0.125-min substeps guarantee strict stability even for k_oes = 6.5)
    let mut first = [1., 0., 0.];
    let mut second = [0.; 3];
    let (mut first_ground, mut second_ground) = (0., 0.);
    let mut m_duo = 0.0_f64;
    let mut m_jej = 0.0_f64;
    let mut m_ile = 0.0_f64;
    let mut m_pcol = 0.0_f64;
    let mut m_dcol = 0.0_f64;
    let mut m_exc = 0.0_f64;

    let mut exchange = Exchange::new(input, is_male, origin_hour);
    exchange.proximal = nutrient;
    exchange.saturable = meal.as_ref().is_some_and(|s| s.saturable);
    let mut waiting = second_kcal > 0.;
    if TRANSFER_ONLY {
        if let Some(trace) = meal.as_deref_mut() {
            trace.reserve((elapsed_min / dt_base).ceil() as usize + 1);
        }
    }
    if let Some(trace) = meal.as_deref_mut() { trace.record(&exchange); }
    // For an undisturbed daily meal the full grid has constant transit
    // fractions whenever the calorie brake is inactive. Still test the brake
    // on each left stock. Dated motor changes and fractional tails follow the
    // general recurrence below.
    if TRANSFER_ONLY && matches!(gastric, GastricDrive::Meal { history, .. } if history.empty()) {
        let mult = motility(0.);
        let k = unbraked(meal_kcal, mult);
        let [oes, solid, liquid] = transfer(dt_base, [1.; 3], k, mult);
        let trace = meal.as_deref_mut().expect("daily transfer trace");
        let absorption = exchange.absorption_fraction(dt_base);
        while exchange.time + dt_base <= elapsed_min {
            let rate = liquid_rate(first, first_ground, solid_frac, exchange.time, meal_kcal, 0., mult, primary_share);
            let exit = if rate == k { liquid } else { 1. - (-rate * dt_base).exp() };
            let out = [first[0] * oes, first[1] * solid, first[2] * exit];
            advance(&mut first, &mut first_ground, out, solid_frac);
            exchange.absorb(dt_base, out[2], absorption);
            exchange.time += dt_base;
            trace.record(&exchange);
        }
    }
    while exchange.time < elapsed_min {
        // Keep the original grid after a fractional bolus. Stop precisely at
        // its boundary so that the pre-dose sample contains no future meal.
        let time = exchange.time;
        let grid = ((time / dt_base).floor() + 1.) * dt_base;
        let mut end = gastric.clip(time, grid.min(elapsed_min), elapsed_min);
        if waiting {
            end = end.min(input.second_meal_min);
        }
        let dt = end - time;
        let mult = motility(time);
        let rate = liquid_rate(first, first_ground, solid_frac, time, meal_kcal, input.meal_water_ml, mult, primary_share);
        let mut primary = transfer(dt, first, rate, mult);
        let mut second_out = 0.;
        if second_kcal > 0. && !waiting {
            let age = time - input.second_meal_min;
            // The second bolus has carbohydrate only (second_kcal = 4 * grams).
            let k = liquid_rate(second, second_ground, second_solid, age, second_kcal, 0., mult, 1.);
            let mut next = transfer(dt, second, k, mult);
            // One duodenum. Share overlapping demand proportionally. A
            // solid meal already has a trituration bottleneck, so sharing
            // must not impose a second liquid-only cap on an isolated bolus.
            let a = primary[2] * meal_kcal;
            let b = next[2] * second_kcal;
            let kcal = a + b;
            let shared = dt * (brake(meal_kcal, time) + brake(second_kcal, age) - 2.13 * age_rate);
            let capacity = shared.max(a).max(b);
            if kcal > capacity {
                primary[2] *= capacity / kcal;
                next[2] *= capacity / kcal;
            }
            advance(&mut second, &mut second_ground, next, second_solid);
            second_out = next[2];
        }
        advance(&mut first, &mut first_ground, primary, solid_frac);
        let f_g_out = primary[2];
        if TRANSFER_ONLY {
            exchange.absorb(dt, f_g_out, exchange.absorption_fraction(dt));
            exchange.time = end;
            if let Some(trace) = meal.as_deref_mut() { trace.record(&exchange); }
            continue;
        }
        let f_duo = m_duo * (1.0 - (-k_duo * dt).exp());
        let f_jej = m_jej * (1.0 - (-k_jej * dt).exp());
        let f_ile = m_ile * (1.0 - (-k_ile * dt).exp());
        let f_pcol = m_pcol * (1.0 - (-k_pcol * dt).exp());
        let f_dcol = m_dcol * (1.0 - (-k_dcol * dt).exp());

        m_duo += f_g_out - f_duo;
        m_jej += f_duo - f_jej;
        m_ile += f_jej - f_ile;
        m_pcol += f_ile - f_pcol;
        m_dcol += f_pcol - f_dcol;
        m_exc += f_dcol;
        exchange.step(dt, f_g_out, second_out, f_ile, input);
        exchange.time = end;
        if let Some(trace) = meal.as_deref_mut() { trace.record(&exchange); }
        if waiting && end == input.second_meal_min {
            waiting = false;
            second[0] = 1.;
            exchange.start_second(input.second_meal_carb_g);
        }
    }
    if TRANSFER_ONLY {
        return None;
    }
    let (gastric_liquid_t50_min, _) = solve_exact_t50(0.0);
    let (gastric_solid_t50_min, _) = solve_exact_t50(1.0);
    let (gastric_t50_min, gastric_t50_crossed) = solve_exact_t50(solid_frac);
    let small_bowel_transit_h = ((1.0 / k_duo) + (1.0 / k_jej) + (1.0 / k_ile)) / 60.0;
    let colonic_transit_h = ((1.0 / k_pcol) + (1.0 / k_dcol)) / 60.0;

    let [m_oes, m_st_sol, m_st_liq] = first;
    let m_stomach = m_st_sol + m_st_liq;
    let mass_sum = m_oes + m_stomach + m_duo + m_jej + m_ile + m_pcol + m_dcol + m_exc;

    // Visible gastric breakdown state (Meyer 1988 PMID 3360258; Fallingborg 1999 PMID 10421978)
    let fed_buffering = (fed_frac.min(1.0) * m_stomach).clamp(0.0, 1.0);
    let gastric_acid_ph = (1.8 + 2.7 * fed_buffering).clamp(1.6, 4.8);
    // Pepsin peaks at acidic pH ~1.8-2.5 and stays active during meal acid secretion
    let pepsin_activity_index = (0.25 + 0.75 * (1.0 - ((gastric_acid_ph - 2.0).abs() / 3.5)).clamp(0.0, 1.0)
        * (0.35 + 0.65 * (m_stomach + fed_frac.min(1.0) * 0.5).clamp(0.0, 1.0)))
    .clamp(0.10, 1.0);
    // Antral slow-wave frequency ~3 cpm (0.05 Hz), mildly attenuated by strong GLP-1
    let antral_contraction_hz = (0.050 * (1.0 - 0.25 * (eff_glp1 / (1.0 + eff_glp1)))).clamp(0.030, 0.055);
    // Human antral trituration & pyloric sieving (Meyer et al. 1988 PMID 3360258; Siegel 1988):
    // digestible solid boluses (~8 mm swallowed) are ground below the ~1-2 mm pyloric sieving
    // threshold within ~90-120 min under normal motility (and remain > 2 mm under GLP-1 delay).
    // Strictly 0.0 for zero-solid fasted water!
    let sol_share_in_stomach = if m_stomach > 1e-6 {
        (m_st_sol / m_stomach).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let stomach_presence = (m_stomach / 1e-3).clamp(0.0, 1.0);
    let solid_presence = (solid_frac / 0.02).clamp(0.0, 1.0);
    let particle_size_mm = ((1.1
        + 6.9
            * sol_share_in_stomach
            * (-2.35 * elapsed_min / gastric_solid_t50_min.max(15.0)).exp())
        .clamp(0.8, 8.0)
        * stomach_presence
        * solid_presence)
        .clamp(0.0, 8.0);

    // Weighted bolus progress [0, 1] along the 7-segment tract
    let bolus_progress_01 = (0.02 * m_oes
        + 0.14 * m_stomach
        + 0.28 * m_duo
        + 0.44 * m_jej
        + 0.62 * m_ile
        + 0.80 * m_pcol
        + 0.94 * m_dcol
        + 1.00 * m_exc)
        .clamp(0.0, 1.0);

    // Closed-loop couplings:
    // 1. Postprandial splanchnic hyperaemia (Qamar & Read 1988 PMID 2964080: +25-40% SMA/portal flow after meal)
    let sb_chyme = (m_duo + m_jej + 0.5 * m_ile).clamp(0.0, 1.0);
    let portal_flow_fold = (1.0 + 0.35 * fed_frac.min(1.2) * (0.25 * m_stomach + 0.95 * sb_chyme).clamp(0.0, 1.0))
        .clamp(1.0, 1.45);

    // 2. Do not credit gastric efflux directly to plasma.
    let postprandial_glucose_flux_mg_kg_min = exchange.appearance;

    // 3. Oral drug fraction absorbed (`fa`) & Tmax shift by regional absorption window
    //    - Rapid IBS-D/diarrhoea transit shortens small-bowel residence time -> lowers `fa`
    //    - Upper-SB window (e.g. metformin) is especially sensitive to rapid transit flushing
    //    - Ileocolonic delayed-release relies on intact distal SB + proximal colon residence
    let window = input.oral_absorption_window.trim().to_ascii_lowercase();
    let sb_res_ratio = (small_bowel_transit_h / 3.5).clamp(0.20, 4.0);
    let col_res_ratio = (colonic_transit_h / 32.0).clamp(0.15, 4.0);
    let oral_drug_fa_modifier = match window.as_str() {
        "upper_small_bowel" => {
            // Saturable upper-SB uptake: rapid flushing cuts Fa sharply; mild fed delay slightly increases contact
            let base_fa = (1.0 - (-1.9 * sb_res_ratio).exp()) / (1.0 - (-1.9_f64).exp());
            (base_fa * (1.0 + 0.04 * fed_frac.min(1.0))).clamp(0.35, 1.15)
        }
        "ileocolonic_delayed" => {
            let eff_res = 0.45 * sb_res_ratio + 0.55 * col_res_ratio;
            let base_fa = (1.0 - (-2.1 * eff_res).exp()) / (1.0 - (-2.1_f64).exp());
            base_fa.clamp(0.30, 1.10)
        }
        _ => {
            // broad_small_bowel: high-permeability drugs absorb well unless transit is severely accelerated
            let base_fa = (1.0 - (-2.6 * sb_res_ratio).exp()) / (1.0 - (-2.6_f64).exp());
            base_fa.clamp(0.45, 1.08)
        }
    };
    // Tmax shift vs fasted baseline (24 min liquid gastric t50): GLP-1 & fed meals delay Tmax; diarrhoea slightly hastens
    let baseline_t50 = 24.0 / sex_ge_factor;
    let oral_drug_tmax_shift_min = ((gastric_t50_min - baseline_t50) * 0.72 - 14.0 * (diar_sb_mult - 1.0))
        .clamp(-35.0, 240.0);

    // 4. Colon microbiome fibre -> SCFA coupling (Timm 2011 PMID 21138605):
    // Strictly 1.000 before current-meal fibre arrives in proximal_colon + distal_colon (zero premature t=0 signal!).
    let colon_mass = (m_pcol + m_dcol).clamp(0.0, 1.0);
    let colon_fiber_scfa_scale = (1.0 + 0.45 * exchange.scfa_signal())
        .clamp(1.0, 2.15);

    let wave_amp_gastric = (0.35 + 0.65 * m_stomach) * (1.0 - 0.25 * (eff_glp1 / (1.0 + eff_glp1)));
    let wave_amp_sb = (0.30 + 0.70 * sb_chyme) * sb_rate_mult.clamp(0.35, 1.6);
    let wave_amp_col = (0.25 + 0.75 * colon_mass) * col_rate_mult.clamp(0.30, 1.8);

    let segments = json!([
        {
            "id": "oesophagus",
            "mass_fraction": round4(m_oes),
            "ph": 6.8,
            "wave_speed_cm_s": 3.0,
            "wave_amplitude_01": round3((0.20 + 0.80 * m_oes).clamp(0.0, 1.0)),
            "mean_transit_min": round3(1.0 / k_oes),
        },
        {
            "id": "stomach",
            "mass_fraction": round4(m_stomach),
            "solid_fraction": round4(m_st_sol),
            "liquid_fraction": round4(m_st_liq),
            "ph": round3(gastric_acid_ph),
            "wave_speed_cm_s": 0.45,
            "wave_amplitude_01": round3(wave_amp_gastric.clamp(0.0, 1.0)),
            "mean_transit_min": round3(gastric_t50_min),
        },
        {
            "id": "duodenum",
            "mass_fraction": round4(m_duo),
            "ph": 6.0,
            "wave_speed_cm_s": round4((1.8 / 60.0) * sb_rate_mult),
            "wave_amplitude_01": round3(wave_amp_sb.clamp(0.0, 1.0)),
            "mean_transit_min": round3(1.0 / k_duo),
        },
        {
            "id": "jejunum",
            "mass_fraction": round4(m_jej),
            "ph": 6.6,
            "wave_speed_cm_s": round4((1.5 / 60.0) * sb_rate_mult),
            "wave_amplitude_01": round3(wave_amp_sb.clamp(0.0, 1.0)),
            "mean_transit_min": round3(1.0 / k_jej),
        },
        {
            "id": "ileum",
            "mass_fraction": round4(m_ile),
            "ph": 7.3,
            "wave_speed_cm_s": round4((1.2 / 60.0) * sb_rate_mult),
            "wave_amplitude_01": round3(wave_amp_sb.clamp(0.0, 1.0)),
            "mean_transit_min": round3(1.0 / k_ile),
        },
        {
            "id": "proximal_colon",
            "mass_fraction": round4(m_pcol),
            "ph": 6.4,
            "wave_speed_cm_s": round4((0.12 / 60.0) * col_rate_mult),
            "wave_amplitude_01": round3(wave_amp_col.clamp(0.0, 1.0)),
            "mean_transit_min": round3(1.0 / k_pcol),
        },
        {
            "id": "distal_colon",
            "mass_fraction": round4(m_dcol),
            "ph": 6.8,
            "wave_speed_cm_s": round4((0.08 / 60.0) * col_rate_mult),
            "wave_amplitude_01": round3(wave_amp_col.clamp(0.0, 1.0)),
            "mean_transit_min": round3(1.0 / k_dcol),
        },
    ]);

    let json = json!({
        "active": true,
        "elapsed_minutes": round3(elapsed_min),
        "meal_kcal": round3(meal_kcal),
        "meal_solid_fraction": round3(solid_frac),
        "meal_fiber_g": round3(fiber_g),
        "exchange": exchange.report(m_oes + m_stomach, true),
        "oral_pill_attached": input.oral_pill_attached,
        "oral_absorption_window": window,
        "glp1_agonist_load_effective": round3(eff_glp1),
        "opioid_motility_load_effective": round3(eff_opioid),
        "diarrhoea_motility_load_effective": round3(eff_diarrhoea),
        "bolus_progress_01": round4(bolus_progress_01),
        "excreted_fraction": round4(m_exc),
        "mass_conservation_sum": round4(mass_sum),
        "small_bowel_transit_h": round3(small_bowel_transit_h),
        "colonic_transit_h": round3(colonic_transit_h),
        "portal_flow_fold": round4(portal_flow_fold),
        "colon_fiber_scfa_scale": round4(colon_fiber_scfa_scale),
        "oral_drug_fa_modifier": round4(oral_drug_fa_modifier),
        "oral_drug_tmax_shift_min": round3(oral_drug_tmax_shift_min),
        "postprandial_glucose_flux_mg_kg_min": round3(postprandial_glucose_flux_mg_kg_min),
        "stomach_breakdown": {
            "solid_bolus_fraction": round4(m_st_sol),
            "liquid_chyme_fraction": round4(m_st_liq),
            "particle_size_mm": round3(particle_size_mm),
            "gastric_acid_ph": round3(gastric_acid_ph),
            "pepsin_activity_index": round4(pepsin_activity_index),
            "antral_contraction_hz": round4(antral_contraction_hz),
            "gastric_t50_min": round3(gastric_t50_min),
            "gastric_t50_crossed": gastric_t50_crossed,
            "gastric_liquid_t50_min": round3(gastric_liquid_t50_min),
            "gastric_solid_t50_min": round3(gastric_solid_t50_min),
        },
        "segments": segments,
        "pmids": GI_TRANSIT_PMIDS,
        "role": "illustrative_mechanistic_gi_transit_model",
        "scope": "Illustrative 7-segment ACAT-style GI peristalsis and oral absorption-window coupling model (gastric_t50_min solved directly from coupled oesophagus+stomach residual crossing 0.5; gastric pH, pepsin index, and particle_size_mm are descriptive post-transfer proxies rather than enzyme-gated mass-flux kinetics; NOT clinical motility diagnosis or dosing guidance).",
    });

    Some(GiTransitOutput {
        active: true,
        json,
        portal_flow_fold,
        oral_drug_fa_modifier,
        oral_drug_tmax_shift_min,
        colon_fiber_scfa_scale,
        postprandial_glucose_flux_mg_kg_min,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_gi_transit_is_strictly_inactive_neutral() {
        let inp = GiTransitInput::default();
        assert!(!inp.is_engaged());
        inp.validate().unwrap();
        let out = evaluate_gi_transit(&inp, true, 0.0, false);
        assert!(!out.active);
        assert_eq!(out.portal_flow_fold, 1.0);
        assert_eq!(out.oral_drug_fa_modifier, 1.0);
        assert_eq!(out.oral_drug_tmax_shift_min, 0.0);
        assert_eq!(out.colon_fiber_scfa_scale, 1.0);
        assert_eq!(out.postprandial_glucose_flux_mg_kg_min, 0.0);
    }

    #[test]
    fn scintigraphy_smartpill_benchmarks_mass_conservation_and_gastric_breakdown() {
        // Fasted liquid: t50 ~20-30 min; fed solid meal (600 kcal, 0.8 solid): t50 ~60-120 min, SB ~3-4 h, colon ~24-40 h
        let fasted = evaluate_gi_transit(
            &GiTransitInput {
                active: true,
                meal_kcal: 0.0,
                elapsed_minutes: Some(30.0),
                ..Default::default()
            },
            true,
            0.0,
            false,
        );
        let liq_t50 = fasted.json["stomach_breakdown"]["gastric_liquid_t50_min"].as_f64().unwrap();
        assert!((20.0..=30.0).contains(&liq_t50), "fasted liquid t50={liq_t50}");
        assert!((fasted.json["small_bowel_transit_h"].as_f64().unwrap() - 3.5).abs() < 0.2);
        let col_h = fasted.json["colonic_transit_h"].as_f64().unwrap();
        assert!((24.0..=40.0).contains(&col_h), "colonic transit={col_h} h");

        let fed_15 = evaluate_gi_transit(
            &GiTransitInput {
                active: true,
                meal_kcal: 600.0,
                meal_solid_fraction: 0.80,
                meal_fiber_g: 25.0,
                elapsed_minutes: Some(15.0),
                ..Default::default()
            },
            true,
            0.0,
            false,
        );
        let fed_120 = evaluate_gi_transit(
            &GiTransitInput {
                active: true,
                meal_kcal: 600.0,
                meal_solid_fraction: 0.80,
                meal_fiber_g: 25.0,
                elapsed_minutes: Some(120.0),
                ..Default::default()
            },
            true,
            0.0,
            false,
        );
        let fed_t50 = fed_15.json["stomach_breakdown"]["gastric_t50_min"].as_f64().unwrap();
        assert!((60.0..=120.0).contains(&fed_t50), "fed solid t50={fed_t50}");
        // Visible gastric breakdown: solid fraction drops & particle size shrinks from 15 -> 120 min
        assert!(
            fed_120.json["stomach_breakdown"]["solid_bolus_fraction"].as_f64().unwrap()
                < fed_15.json["stomach_breakdown"]["solid_bolus_fraction"].as_f64().unwrap()
        );
        assert!(
            fed_120.json["stomach_breakdown"]["particle_size_mm"].as_f64().unwrap()
                < fed_15.json["stomach_breakdown"]["particle_size_mm"].as_f64().unwrap()
        );
        // Fed buffering raises gastric pH above fasted 1.8 and drives postprandial portal hyperaemia
        assert!(fed_15.json["stomach_breakdown"]["gastric_acid_ph"].as_f64().unwrap() > 3.5);
        assert!(fed_120.portal_flow_fold > 1.15);

        // Strict mass conservation across 0..=4320 min
        for &m in &[0.0, 1.0, 15.0, 90.0, 360.0, 1440.0, 4320.0] {
            let out = evaluate_gi_transit(
                &GiTransitInput {
                    active: true,
                    meal_kcal: 600.0,
                    meal_solid_fraction: 0.75,
                    elapsed_minutes: Some(m),
                    ..Default::default()
                },
                false,
                0.0,
                false,
            );
            let sum = out.json["mass_conservation_sum"].as_f64().unwrap();
            assert!((sum - 1.0).abs() < 1e-4, "mass conservation violated at {m} min: {sum}");
        }
    }

    #[test]
    fn glp1_opioid_diarrhoea_modulators_continuity_and_validation() {
        let base = evaluate_gi_transit(
            &GiTransitInput {
                active: true,
                meal_kcal: 500.0,
                oral_pill_attached: true,
                oral_absorption_window: "upper_small_bowel".into(),
                elapsed_minutes: Some(90.0),
                ..Default::default()
            },
            true,
            0.0,
            false,
        );
        let glp1 = evaluate_gi_transit(
            &GiTransitInput {
                active: true,
                meal_kcal: 500.0,
                oral_pill_attached: true,
                oral_absorption_window: "upper_small_bowel".into(),
                glp1_agonist_load: 1.0,
                elapsed_minutes: Some(90.0),
                ..Default::default()
            },
            true,
            0.0,
            false,
        );
        let glp1_eps = evaluate_gi_transit(
            &GiTransitInput {
                active: true,
                meal_kcal: 500.0,
                oral_pill_attached: true,
                oral_absorption_window: "upper_small_bowel".into(),
                glp1_agonist_load: 1e-9,
                elapsed_minutes: Some(90.0),
                ..Default::default()
            },
            true,
            0.0,
            false,
        );
        let opioid = evaluate_gi_transit(
            &GiTransitInput {
                active: true,
                meal_kcal: 500.0,
                opioid_motility_load: 1.0,
                elapsed_minutes: Some(90.0),
                ..Default::default()
            },
            true,
            0.0,
            false,
        );
        let diar = evaluate_gi_transit(
            &GiTransitInput {
                active: true,
                meal_kcal: 500.0,
                oral_pill_attached: true,
                oral_absorption_window: "upper_small_bowel".into(),
                diarrhoea_motility_load: 1.2,
                elapsed_minutes: Some(90.0),
                ..Default::default()
            },
            true,
            0.0,
            false,
        );

        // GLP-1 slows gastric t50 >= 2x & delays oral Tmax; 1e-9 is continuous!
        let t50_base = base.json["stomach_breakdown"]["gastric_t50_min"].as_f64().unwrap();
        let t50_glp1 = glp1.json["stomach_breakdown"]["gastric_t50_min"].as_f64().unwrap();
        let t50_eps = glp1_eps.json["stomach_breakdown"]["gastric_t50_min"].as_f64().unwrap();
        assert!(t50_glp1 > t50_base * 2.0, "GLP-1 must slow t50 >=2x: base={t50_base} vs glp1={t50_glp1}");
        assert!(glp1.oral_drug_tmax_shift_min > base.oral_drug_tmax_shift_min + 40.0);
        assert!((t50_eps - t50_base).abs() < 1e-3, "1e-9 GLP-1 continuity violated: {t50_base} vs {t50_eps}");

        // Opioid slows colonic transit >= 2x
        assert!(
            opioid.json["colonic_transit_h"].as_f64().unwrap()
                > base.json["colonic_transit_h"].as_f64().unwrap() * 2.0
        );

        // Diarrhoea accelerates SB/colon transit & reduces upper-SB oral drug Fa
        assert!(diar.json["small_bowel_transit_h"].as_f64().unwrap() < base.json["small_bowel_transit_h"].as_f64().unwrap() * 0.5);
        assert!(diar.oral_drug_fa_modifier < base.oral_drug_fa_modifier - 0.25);

        // Fail-closed validation
        assert!(GiTransitInput { meal_kcal: -1.0, ..Default::default() }.validate().is_err());
        assert!(GiTransitInput { glp1_agonist_load: f64::NAN, ..Default::default() }.validate().is_err());
        assert!(GiTransitInput { oral_absorption_window: "bogus".into(), ..Default::default() }.validate().is_err());
    }
}
