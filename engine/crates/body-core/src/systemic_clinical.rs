//! Pure-Rust, first-principles Systemic Clinical Depth Engine (Section D, Batch 2).
//!
//! Implements five coupled systemic clinical physiology & pathology modules on the continuous
//! living-body clock (zero RNG, zero external runtime APIs, zero curve-fitting):
//!   1. Pancreas & Acid-Base — Type 1 Diabetes / DKA (ketogenesis, Henderson-Hasselbalch pH, Winter's
//!      Kussmaul PaCO2 compensation, osmotic dehydration; IV insulin + fluids vs fluids-alone negative control)
//!   2. Eye — Diabetic Retinopathy (multi-year hyperglycaemic irreversible pericyte dropout & capillary
//!      non-perfusion -> retinal VEGFA neovascularization & macular oedema; anti-VEGF bevacizumab rescue
//!      without reversing established pericyte loss)
//!   3. Skin — Thermal Burn (% TBSA) -> systemic capillary leak, hypoalbuminaemia, haemoconcentration,
//!      hypovolaemic shock/oliguria & Parkland crystalloid resuscitation
//!   4. Skeletal Muscle -> Kidney — Rhabdomyolysis (CK/myoglobin release, hyperkalaemia, tubular cast
//!      obstruction -> acute eGFR crash) & early aggressive isotonic hydration rescue
//!   5. Gut-Wall First-Pass CYP3A4/P-gp + Microbiome Drug Metabolism (`F_g`) & Female Menstrual Cycle
//!      Hormone-Thermo-Fluid Coupling (`female_ref` ONLY — strict anatomical negative control on `male_ref`)
//!
//! Live NCBI PubMed XML-verified, ZERO-retraction references (explicit evidence types):
//! - Kitabchi et al. 2009 Diabetes Care (PMID 19564476; review): DKA hyperglycaemic crises & acid-base.
//! - Cheung et al. 2010 Lancet (PMID 20580421; review): Diabetic retinopathy pericyte loss & VEGF.
//! - Jeschke et al. 2020 Nat Rev Dis Primers (PMID 32054846; review): Thermal burn capillary leak & resuscitation.
//! - Bosch et al. 2009 NEJM (PMID 19571284; review): Rhabdomyolysis, myoglobinuric AKI & hydration.
//! - Paine et al. 2004 Drug Metab Dispos (PMID 15269184; experimental — grapefruit constituents in intestinal systems): Intestinal CYP3A4 inhibition.
//! - Zimmermann et al. 2019 Nature (PMID 31158845; experimental — bacterial isolates & mouse models): Gut microbiome drug metabolism.
//! - Greenfield et al. 2022 Temperature (PMID 35655670; review — ovarian hormones & thermoregulatory/cold-response physiology; -4.5% luteal PV shift is an illustrative model assumption).
//!
//! Scope: Illustrative mechanistic systemic physiology models — kinetic constants are illustrative
//! assumptions, NOT clinical ICU diagnosis, dosing, or patient-specific prognosis.

use serde::Deserialize;
use serde_json::{json, Value};
use std::f64::consts::PI;

pub const SYSTEMIC_CLINICAL_PMIDS: [&str; 7] = [
    "19564476", // Kitabchi 2009 Diabetes Care (review — DKA)
    "20580421", // Cheung 2010 Lancet (review — diabetic retinopathy)
    "32054846", // Jeschke 2020 Nat Rev Dis Primers (review — burn injury)
    "19571284", // Bosch 2009 NEJM (review — rhabdomyolysis & AKI)
    "15269184", // Paine 2004 Drug Metab Dispos (experimental — grapefruit constituents in intestinal systems)
    "31158845", // Zimmermann 2019 Nature (experimental — bacterial isolates & mouse microbiome drug metabolism)
    "35655670", // Greenfield et al. 2022 Temperature (review — ovarian hormones & thermoregulatory/cold-response physiology)
];

fn default_one() -> f64 {
    1.0
}
fn round3(x: f64) -> f64 {
    (x * 1000.0).round() / 1000.0
}
fn round4(x: f64) -> f64 {
    (x * 10000.0).round() / 10000.0
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SystemicClinicalInput {
    #[serde(default)]
    pub t1d_insulin_deficiency: f64,
    #[serde(default)]
    pub dka_fluids_given: bool,
    #[serde(default)]
    pub retinopathy_enabled: bool,
    #[serde(default)]
    pub thermal_burn_tbsa_pct: f64,
    #[serde(default)]
    pub parkland_fluids_given: bool,
    #[serde(default)]
    pub rhabdomyolysis_severity: f64,
    #[serde(default)]
    pub rhabdo_hydration_given: bool,
    #[serde(default)]
    pub rhabdo_alkalinization_given: bool,
    /// Age of this injury for the early systemic/PK pass without a host clock.
    #[serde(default)]
    pub injury_elapsed_hours: Option<f64>,
    #[serde(default = "default_one")]
    pub gut_cyp3a4_scale: f64,
    #[serde(default = "default_one")]
    pub gut_pgp_scale: f64,
    #[serde(default = "default_one")]
    pub microbiome_drug_metab_scale: f64,
    #[serde(default)]
    pub menstrual_cycle_day: Option<f64>,
}

impl Default for SystemicClinicalInput {
    fn default() -> Self {
        Self {
            t1d_insulin_deficiency: 0.0,
            dka_fluids_given: false,
            retinopathy_enabled: false,
            thermal_burn_tbsa_pct: 0.0,
            parkland_fluids_given: false,
            rhabdomyolysis_severity: 0.0,
            rhabdo_hydration_given: false,
            rhabdo_alkalinization_given: false,
            injury_elapsed_hours: None,
            gut_cyp3a4_scale: 1.0,
            gut_pgp_scale: 1.0,
            microbiome_drug_metab_scale: 1.0,
            menstrual_cycle_day: None,
        }
    }
}

impl SystemicClinicalInput {
    pub fn validate(&self) -> Result<(), String> {
        if !self.t1d_insulin_deficiency.is_finite()
            || !(0.0..=1.0).contains(&self.t1d_insulin_deficiency)
        {
            return Err("systemic_clinical.t1d_insulin_deficiency must be within 0..=1".into());
        }
        if self.injury_elapsed_hours.is_some_and(|h| !(0.0..=87600.).contains(&h)) {
            return Err("systemic_clinical.injury_elapsed_hours must be within 0..=87600".into());
        }
        if !self.thermal_burn_tbsa_pct.is_finite()
            || !(0.0..=80.0).contains(&self.thermal_burn_tbsa_pct)
        {
            return Err("systemic_clinical.thermal_burn_tbsa_pct must be within 0..=80".into());
        }
        if !self.rhabdomyolysis_severity.is_finite()
            || !(0.0..=1.0).contains(&self.rhabdomyolysis_severity)
        {
            return Err("systemic_clinical.rhabdomyolysis_severity must be within 0..=1".into());
        }
        if !self.gut_cyp3a4_scale.is_finite() || !(0.05..=2.5).contains(&self.gut_cyp3a4_scale) {
            return Err("systemic_clinical.gut_cyp3a4_scale must be within 0.05..=2.5".into());
        }
        if !self.gut_pgp_scale.is_finite() || !(0.10..=2.5).contains(&self.gut_pgp_scale) {
            return Err("systemic_clinical.gut_pgp_scale must be within 0.10..=2.5".into());
        }
        if !self.microbiome_drug_metab_scale.is_finite()
            || !(0.10..=2.5).contains(&self.microbiome_drug_metab_scale)
        {
            return Err("systemic_clinical.microbiome_drug_metab_scale must be within 0.10..=2.5".into());
        }
        if let Some(d) = self.menstrual_cycle_day {
            if !d.is_finite() || !(1.0..=28.0).contains(&d) {
                return Err("systemic_clinical.menstrual_cycle_day must be within 1..=28".into());
            }
        }
        Ok(())
    }
}

/// Physiological deltas fed from acute thermal burn & rhabdomyolysis into live `ClosedLoopClinicalState`
/// (strictly zero at default/healthy inputs so zero existing tests change!).
#[derive(Debug, Clone, Copy, Default)]
pub struct SystemicPhysioDeltas {
    pub albumin_drop_g_dl: f64,
    pub hct_delta: f64,
    pub egfr_drop_ml_min: f64,
}

// Time since an isolated insult, in hours. Analytic convolutions give the
// same trajectory at any sampling grid. Pool sizes, washout gains, and
// recovery times are adult modelling assumptions, not clinical thresholds.
#[derive(Clone, Copy, Default)]
struct Crush {
    ck_excess: f64,
    pigment: f64,
    casts: f64,
    potassium: f64,
}

// A finite releasable depot X empties into a cleared plasma compartment.
// Integral of exp(-a*s) exp(-b*(t-s)) ds, arranged to avoid cancellation.
fn transit(t: f64, a: f64, b: f64) -> f64 {
    let gap = (a - b).abs();
    if gap == 0. {
        return t * (-a * t).exp();
    }
    (-a.min(b) * t).exp() * -(-gap * t).exp_m1() / gap
}

fn crush(input: &SystemicClinicalInput, h: f64) -> Crush {
    use std::f64::consts::LN_2;
    let severity = input.rhabdomyolysis_severity;
    if severity == 0. || h == 0. {
        return Crush::default();
    }
    let release = |depot_h: f64, clearance_h: f64| {
        let rate = LN_2 / depot_h;
        rate * transit(h, rate, LN_2 / clearance_h)
    };
    // CK outlasts circulating myoglobin (Bosch et al., PMID 19571284).
    // Early disruption and continuing myonecrosis feed the same pigment
    // compartment. Its half-life is distinct from the duration of release.
    let ck_excess = 130_000. * severity.powf(1.35) * release(11., 36.);
    let burden = 740. * severity.powf(1.25);
    let pigment = burden * (0.4 * release(3., 5.5) + 0.6 * release(20., 5.5));
    // dI/dt = myoglobin - repair*I. Integrate the two release components
    // exactly before mapping pigment exposure (mg h/L) to occupied tubules.
    let exposure = |depot_h: f64| {
        let (r, c, repair) = (LN_2 / depot_h, LN_2 / 5.5, LN_2 / 168.);
        r / (r - c) * (transit(h, c, repair) - transit(h, r, repair))
    };
    let pigment_hours = burden * (0.4 * exposure(3.) + 0.6 * exposure(20.)).max(0.);
    let stasis = if input.rhabdo_hydration_given {
        0.14
    } else {
        1.
    };
    // Urinary alkalinity modifies precipitation only. This sensitivity
    // experiment does not assume an established treatment benefit.
    let precipitation = if input.rhabdo_alkalinization_given {
        0.8
    } else {
        1.
    };
    let casts = -(-pigment_hours * stasis * precipitation / 2000.).exp_m1();
    // Cytosolic K release followed by impaired tubular excretion.
    let potassium = 1.5 * severity * release(3.5, 8.) + 3.5 * casts.powi(2);
    Crush {
        ck_excess,
        pigment,
        casts,
        potassium,
    }
}

#[derive(Clone, Copy, Default)]
struct Burn {
    leak: f64,
    plasma_loss: f64,
    albumin_drop: f64,
    infused_ml_kg: f64,
}

fn burn(input: &SystemicClinicalInput, h: f64) -> Burn {
    let tbsa = input.thermal_burn_tbsa_pct;
    if tbsa == 0. || h == 0. {
        return Burn::default();
    }
    // Two serial mediator compartments give a gamma pulse peaking at
    // ten hours. Return is slower for extravasated protein than water.
    let size = tbsa / 50.;
    let x = h / 10.;
    let leak = -(-1.5 * size * x * (1. - x).exp()).exp_m1();
    let accumulated = |half_h: f64| {
        let k = std::f64::consts::LN_2 / half_h;
        let u = h * (0.1 - k);
        let integral = -(-u).exp_m1() - u * (-u).exp();
        (-k * h).exp() * integral.max(0.) * (0.1 / (0.1 - k)).powi(2)
    };
    let unfilled = -(-0.95 * size * accumulated(28.)).exp_m1();
    // Parkland reference schedule (mL/kg): half by hour 8 and the rest
    // over 16 h. The retained support decays after that course ends.
    let infused_ml_kg = if input.parkland_fluids_given {
        2. * tbsa * ((h / 8.).min(1.) + ((h - 8.) / 16.).clamp(0., 1.))
    } else {
        0.
    };
    let support = 0.5 * infused_ml_kg / 43. * (-(h - 24.).max(0.) / 48.).exp();
    Burn {
        leak,
        plasma_loss: unfilled / (1. + support),
        albumin_drop: 2.7 * size * accumulated(48.),
        infused_ml_kg,
    }
}

fn effects(b: Burn, r: Crush) -> SystemicPhysioDeltas {
    // Fixed red-cell volume, reference Hct 0.42 in the sex-neutral adapter.
    let hct_delta = 0.42 / (1. - 0.58 * b.plasma_loss) - 0.42;
    SystemicPhysioDeltas {
        albumin_drop_g_dl: b.albumin_drop,
        hct_delta,
        egfr_drop_ml_min: 115. * b.plasma_loss + 82. * r.casts,
    }
}

/// For the host integrator when the early PK projection has a clock.
pub fn compute_systemic_physio_deltas_at(
    input: &SystemicClinicalInput,
    hours: f64,
) -> SystemicPhysioDeltas {
    effects(burn(input, hours), crush(input, hours))
}

pub fn compute_systemic_physio_deltas(input: &SystemicClinicalInput) -> SystemicPhysioDeltas {
    // Round 1 calls this before supplying the horizon. Preserve an acute
    // reference projection for legacy calls. An explicit injury age keeps
    // both the early PK inputs and the organ reports on the same clock.
    match input.injury_elapsed_hours {
        Some(h) => compute_systemic_physio_deltas_at(input, h),
        None => effects(burn(input, 24.), crush(input, 48.)),
    }
}

/// Luteal core temperature delta (°C) and plasma-volume shift (%) for `female_ref`; exact `(0.0, 0.0)` on `male_ref`.
pub fn compute_menstrual_coupling(input: &SystemicClinicalInput, is_male: bool) -> (f64, f64) {
    if is_male {
        return (0.0, 0.0);
    }
    let Some(day) = input.menstrual_cycle_day else {
        return (0.0, 0.0);
    };
    let d = day.clamp(1.0, 28.0);
    let prog_wave = if d > 14.0 {
        15.5 * (PI * ((d - 14.0) / 14.0)).sin().max(0.0).powf(1.35)
    } else {
        0.0
    };
    let temp_delta_c = (0.42 * (prog_wave / 15.5)).clamp(0.0, 0.45);
    let pv_shift_pct = (-4.5 * (prog_wave / 15.5)).clamp(-5.5, 0.0);
    (temp_delta_c, pv_shift_pct)
}

#[derive(Debug, Clone)]
pub struct SystemicClinicalOutput {
    pub json: Value,
    pub hyperkalemia_delta_meq_l: f64,
    pub dka_arterial_ph: f64,
}

/// Evaluate all five Section D Batch-2 systemic clinical modules.
#[allow(clippy::too_many_arguments)]
pub fn evaluate_systemic_clinical(
    input: &SystemicClinicalInput,
    is_male: bool,
    horizon_days: f64,
    chronic_hyperglycemia_mmol_l: f64,
    live_albumin_g_dl: f64,
    live_hct_fraction: f64,
    live_egfr_ml_min: f64,
    all_drug_ids: &[&str],
) -> SystemicClinicalOutput {
    evaluate_with_retinal_history(
        input, is_male, horizon_days, chronic_hyperglycemia_mmol_l,
        live_albumin_g_dl, live_hct_fraction, live_egfr_ml_min, all_drug_ids, 0.0, None,
    ).0
}

// Re-evaluate the same analytical exponential from its opening stock. Applying
// the transition to each intermediate result would accumulate round-off.
#[derive(Debug, Clone, Copy, serde::Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub(crate) struct RetinalWindow {
    start_us: u64,
    through_us: u64,
    initial_loss: f64,
    drive: f64,
}

fn advance_retina(loss: f64, drive: f64, days: f64) -> f64 {
    let years = (days / 365.0).clamp(0.0, 10.0);
    (loss + (0.75 - loss) * (1.0 - (-0.22 * drive * years).exp())).clamp(0.0, 0.75)
}

impl RetinalWindow {
    const MAX_US: u64 = 3650 * crate::life_clock::DAY_US;

    fn loss(self) -> f64 {
        let days = (self.through_us - self.start_us) as f64 / crate::life_clock::DAY_US as f64;
        advance_retina(self.initial_loss, self.drive, days)
    }

    pub(crate) fn valid(self, now: u64, stored: Option<f64>) -> bool {
        self.through_us == now && self.start_us < now && now - self.start_us <= Self::MAX_US
            && self.drive > 0.0 && self.drive <= 1.6
            && (0.0..=0.75).contains(&self.initial_loss)
            && stored == Some(self.loss())
    }

    fn step(clock: crate::life_clock::Interval, prior: Option<Self>, loss: f64, drive: f64)
        -> (f64, Option<Self>)
    {
        if clock.duration_us == 0 { return (loss, prior); }
        if drive == 0.0 { return (loss, None); }
        let mut w = prior.filter(|w| w.drive == drive).unwrap_or(Self {
            start_us: clock.start_us, through_us: clock.start_us, initial_loss: loss, drive,
        });
        // The existing law covers at most ten years per application. A longer
        // history closes the window there regardless of the caller's cuts.
        let end = clock.end_us();
        if end - w.start_us > Self::MAX_US {
            w.through_us = w.start_us + Self::MAX_US;
            w.initial_loss = w.loss();
            w.start_us = w.through_us;
        }
        w.through_us = end;
        let current = w.loss();
        (current, (current > 0.).then_some(w))
    }
}

/// Return the unrounded retinal stock separately from the presentation values.
#[allow(clippy::too_many_arguments)]
pub(crate) fn evaluate_with_retinal_history(
    input: &SystemicClinicalInput,
    is_male: bool,
    horizon_days: f64,
    chronic_hyperglycemia_mmol_l: f64,
    live_albumin_g_dl: f64,
    live_hct_fraction: f64,
    live_egfr_ml_min: f64,
    all_drug_ids: &[&str],
    prior_loss: f64,
    history: Option<(crate::life_clock::Interval, Option<RetinalWindow>)>,
) -> (SystemicClinicalOutput, f64, Option<RetinalWindow>) {
    let has_insulin = all_drug_ids.contains(&"insulin");
    let has_bevacizumab = all_drug_ids.contains(&"bevacizumab");

    // ========================================================================
    // 1. PANCREAS & ACID-BASE — TYPE 1 DIABETES / DKA (Kitabchi 2009 PMID 19564476)
    // ========================================================================
    let t1d_def = input.t1d_insulin_deficiency.clamp(0.0, 1.0);
    let dka_active = t1d_def > 0.05;
    let (
        dka_glucose_mm,
        bhb_mm,
        hco3_meq_l,
        paco2_mmhg,
        arterial_ph,
        anion_gap_meq_l,
        dka_pv_loss,
        dka_status,
    ) = if !dka_active {
        (chronic_hyperglycemia_mmol_l, 0.2, 24.0, 40.0, 7.401, 12.0, 0.0, "normal")
    } else {
        // Negative control: isotonic fluids alone restore intravascular volume WITHOUT stopping
        // hepatic ketogenesis or resolving high-anion-gap metabolic acidosis unless IV insulin is given!
        let eff_def = if has_insulin { t1d_def * 0.08 } else { t1d_def };
        let glu = (5.0 + 24.0 * eff_def).clamp(4.5, 40.0);
        let bhb = (0.2 + 8.6 * eff_def.powf(1.25)).clamp(0.2, 14.0);
        let hco3 = (24.0 - 16.5 * eff_def.powf(1.15)).clamp(5.0, 24.0);
        // Winter's formula Kussmaul respiratory compensation: PaCO2 = 1.5 * HCO3 + 8
        let paco2 = (1.5 * hco3 + 8.0).clamp(14.0, 40.0);
        // Henderson-Hasselbalch: pH = 6.1 + log10(HCO3 / (0.03 * PaCO2))
        let ph = (6.1 + (hco3 / (0.03 * paco2)).log10()).clamp(6.80, 7.45);
        let ag = (12.0 + 2.4 * (bhb - 0.2).max(0.0)).clamp(10.0, 38.0);
        let pv_loss = (0.20 * t1d_def * if input.dka_fluids_given { 0.22 } else { 1.0 }).clamp(0.0, 0.28);
        let status = if has_insulin && input.dka_fluids_given {
            "insulin_and_fluids_resolved"
        } else if has_insulin {
            "insulin_ketogenesis_suppressed"
        } else if input.dka_fluids_given {
            "fluids_only_persistent_ketoacidosis"
        } else {
            "untreated_dka"
        };
        (glu, bhb, hco3, paco2, ph, ag, pv_loss, status)
    };

    // ========================================================================
    // 2. EYE — DIABETIC RETINOPATHY (Cheung 2010 Lancet PMID 20580421)
    // ========================================================================
    let excess_glu = (chronic_hyperglycemia_mmol_l - 6.5).max(0.0);
    let progressing = excess_glu > 0.05 || input.retinopathy_enabled;
    let retino_active = progressing || prior_loss > 0.0;
    let drive = if progressing {
        (excess_glu / 8.0).max(if input.retinopathy_enabled { 0.75 } else { 0.0 }).clamp(0.0, 1.6)
    } else { 0.0 };
    let (p_loss, window) = match history {
        Some((clock, prior)) => RetinalWindow::step(clock, prior, prior_loss, drive),
        None => (advance_retina(prior_loss, drive, horizon_days), None),
    };
    let (pericyte_loss, cap_nonperf, retinal_vegfa_fold, neovasc_idx, macular_oedema, retino_stage) =
        if !retino_active {
            (0.0, 0.0, 1.0, 0.0, 0.0, "none")
        } else {
            let nonperf = (0.85 * p_loss.powf(1.15)).clamp(0.0, 0.70);
            // Anti-VEGF (bevacizumab) suppresses retinal VEGFA, neovascularization & macular oedema
            // WITHOUT reversing established pericyte dropout / capillary non-perfusion!
            let anti_vegf_mult = if has_bevacizumab { 0.22 } else { 1.0 };
            let vegf_fold = (1.0 + 4.8 * nonperf * anti_vegf_mult).clamp(1.0, 6.0);
            let neovasc = ((vegf_fold - 1.35).max(0.0) / 3.2).clamp(0.0, 1.0);
            let oedema = (0.78 * ((vegf_fold - 1.0) / 4.2)).clamp(0.0, 1.0);
            let stage = if neovasc >= 0.30 {
                "proliferative_dr"
            } else if p_loss >= 0.25 {
                "moderate_severe_npdr"
            } else if p_loss >= 0.05 {
                "mild_npdr"
            } else {
                "preclinical"
            };
            (p_loss, nonperf, vegf_fold, neovasc, oedema, stage)
        };

    // ========================================================================
    // 3. SKIN — THERMAL BURN (% TBSA) -> HYPOVOLAEMIC SHOCK (Jeschke 2020 PMID 32054846)
    // ========================================================================
    let hours = input.injury_elapsed_hours.unwrap_or(horizon_days * 24.);
    let b = burn(input, hours);
    let r = crush(input, hours);
    let current = effects(b, r);
    // In the legacy, clockless adapter replace the already-applied acute
    // reference effect locally. Never apply both losses. At a host floor
    // the original upstream reserve cannot be reconstructed exactly.
    let applied = if input.injury_elapsed_hours.is_some() {
        current
    } else {
        compute_systemic_physio_deltas(input)
    };
    let observed_gfr =
        (live_egfr_ml_min + applied.egfr_drop_ml_min - current.egfr_drop_ml_min).clamp(6., 130.);
    let observed_hct =
        (live_hct_fraction - applied.hct_delta + current.hct_delta).clamp(0.22, 0.62);
    let observed_albumin =
        (live_albumin_g_dl + applied.albumin_drop_g_dl - current.albumin_drop_g_dl).clamp(1.6, 4.5);
    let tbsa = input.thermal_burn_tbsa_pct;
    let burn_active = tbsa > 0.;
    let bw_kg = if is_male { 73.0 } else { 60.0 };
    let parkland_24h_l = 4. * bw_kg * tbsa / 1000.;
    let cap_leak = b.leak;
    let burn_pv_loss = b.plasma_loss;
    let burn_map_mmhg = 90. * (1. - burn_pv_loss).powf(1.15);
    let burn_uo_ml_kg_h = 0.8 * (1. - burn_pv_loss).powi(2);
    let burn_status = if !burn_active {
        "none"
    } else if b.infused_ml_kg > 0. {
        "parkland_resuscitated"
    } else if burn_map_mmhg < 65. {
        "burn_hypovolaemic_shock"
    } else {
        "localized_burn"
    };

    // 4. SKELETAL MUSCLE -> KIDNEY: RHABDOMYOLYSIS & MYOGLOBINURIC AKI
    let rhabdo = input.rhabdomyolysis_severity;
    let rhabdo_active = rhabdo > 0.;
    let ck_u_l = 120. + r.ck_excess;
    let myoglobin_mg_l = 0.05 + r.pigment;
    let k_delta = r.potassium;
    let cast_obstruction = r.casts;
    let rhabdo_status = if !rhabdo_active {
        "none"
    } else if input.rhabdo_hydration_given {
        "hydration_cast_washout"
    } else if cast_obstruction >= 0.45 {
        "myoglobinuric_aki"
    } else {
        "mild_rhabdomyolysis"
    };

    // ========================================================================
    // 5. FEMALE MENSTRUAL CYCLE HORMONE-THERMO-FLUID COUPLING (Greenfield et al. 2022 PMID 35655670)
    //    STRICT ANATOMICAL NEGATIVE CONTROL: ALWAYS inactive / neutral on male_ref!
    // ========================================================================
    let menstrual_json = if is_male {
        json!({
            "active": false,
            "subject_eligible": false,
            "phase": "not_applicable_male_ref",
            "cycle_day": Value::Null,
            "oestradiol_pg_ml": 25.0,
            "progesterone_ng_ml": 0.3,
            "luteal_core_temp_delta_c": 0.0,
            "plasma_volume_shift_pct": 0.0,
            "plasma_volume_shift_role": "assumed_illustrative_parameter",
            "pmids": ["35655670"],
        })
    } else if let Some(day) = input.menstrual_cycle_day {
        let d = day.clamp(1.0, 28.0);
        // Illustrative 28-day follicular/ovulatory/luteal profiles (background review: Greenfield et al. 2022 PMID 35655670)
        let e2_ovul = 260.0 * (-((d - 13.5) / 2.2).powi(2)).exp();
        let e2_lut = 115.0 * (-((d - 21.5) / 3.8).powi(2)).exp();
        let oestradiol = (42.0 + e2_ovul + e2_lut).clamp(30.0, 340.0);
        let prog_wave = if d > 14.0 {
            15.5 * (PI * ((d - 14.0) / 14.0)).sin().max(0.0).powf(1.35)
        } else {
            0.0
        };
        let progesterone = (0.45 + prog_wave).clamp(0.3, 20.0);
        let temp_delta_c = (0.42 * (prog_wave / 15.5)).clamp(0.0, 0.45);
        // Assumed illustrative luteal plasma-volume contraction parameter (-4.5% peak)
        let pv_shift_pct = (-4.5 * (prog_wave / 15.5)).clamp(-5.5, 0.0);
        let phase = if d <= 5.0 {
            "menstrual"
        } else if d <= 12.0 {
            "follicular"
        } else if d <= 15.0 {
            "ovulatory"
        } else {
            "luteal"
        };
        json!({
            "active": true,
            "subject_eligible": true,
            "phase": phase,
            "cycle_day": round3(d),
            "oestradiol_pg_ml": round3(oestradiol),
            "progesterone_ng_ml": round3(progesterone),
            "luteal_core_temp_delta_c": round3(temp_delta_c),
            "plasma_volume_shift_pct": round3(pv_shift_pct),
            "plasma_volume_shift_role": "assumed_illustrative_parameter",
            "pmids": ["35655670"],
        })
    } else {
        json!({
            "active": false,
            "subject_eligible": true,
            "phase": "unspecified",
            "cycle_day": Value::Null,
            "oestradiol_pg_ml": 65.0,
            "progesterone_ng_ml": 0.5,
            "luteal_core_temp_delta_c": 0.0,
            "plasma_volume_shift_pct": 0.0,
            "pmids": ["35655670"],
        })
    };

    let json = json!({
        "dka_acid_base": {
            "active": dka_active,
            "t1d_insulin_deficiency": round4(t1d_def),
            "insulin_given": has_insulin,
            "fluids_given": input.dka_fluids_given,
            "status": dka_status,
            "glucose_mmol_l": round3(dka_glucose_mm),
            "beta_hydroxybutyrate_mmol_l": round3(bhb_mm),
            "hco3_meq_l": round3(hco3_meq_l),
            "paco2_mmhg": round3(paco2_mmhg),
            "arterial_ph": round3(arterial_ph),
            "anion_gap_meq_l": round3(anion_gap_meq_l),
            "plasma_volume_loss_fraction": round4(dka_pv_loss),
            "pmids": ["19564476"],
        },
        "diabetic_retinopathy": {
            "active": retino_active,
            "pericyte_loss_fraction": round4(pericyte_loss),
            "capillary_nonperfusion_fraction": round4(cap_nonperf),
            "retinal_vegfa_fold": round3(retinal_vegfa_fold),
            "neovascularization_index": round4(neovasc_idx),
            "macular_oedema_index": round4(macular_oedema),
            "bevacizumab_active": has_bevacizumab,
            "stage": retino_stage,
            "pmids": ["20580421"],
        },
        "thermal_burn": {
            "active": burn_active,
            "tbsa_pct": round3(tbsa),
            "parkland_fluids_given": input.parkland_fluids_given,
            "parkland_24h_volume_l": round3(parkland_24h_l),
            "parkland_infused_l": b.infused_ml_kg * bw_kg / 1000.,
            "elapsed_hours": hours,
            "permeability_fraction": cap_leak,
            "capillary_leak_index": round4(cap_leak),
            "plasma_volume_loss_fraction": round4(burn_pv_loss),
            "live_albumin_g_dl": round3(observed_albumin),
            "live_hct_fraction": round4(observed_hct),
            "burn_map_mmhg": round3(burn_map_mmhg),
            "urine_output_ml_kg_h": round3(burn_uo_ml_kg_h),
            "live_egfr_ml_min": round3(observed_gfr),
            "status": burn_status,
            "pmids": ["32054846"],
        },
        "rhabdomyolysis": {
            "active": rhabdo_active,
            "severity": round4(rhabdo),
            "hydration_given": input.rhabdo_hydration_given,
            "alkalinization_given": input.rhabdo_alkalinization_given,
            "elapsed_hours": hours,
            "ck_u_l": round3(ck_u_l),
            "myoglobin_mg_l": round3(myoglobin_mg_l),
            "hyperkalemia_delta_meq_l": round3(k_delta),
            "serum_potassium_estimated_meq_l": round3(4.2 + k_delta),
            "tubular_cast_obstruction_index": round4(cast_obstruction),
            "live_egfr_ml_min": round3(observed_gfr),
            "status": rhabdo_status,
            "pmids": ["19571284"],
        },
        "gut_first_pass_scales": {
            "gut_cyp3a4_scale": round3(input.gut_cyp3a4_scale),
            "gut_pgp_scale": round3(input.gut_pgp_scale),
            "microbiome_drug_metab_scale": round3(input.microbiome_drug_metab_scale),
            "pmids": ["15269184", "31158845"],
        },
        "menstrual_cycle": menstrual_json,
        "pmids": SYSTEMIC_CLINICAL_PMIDS,
        "role": "illustrative_mechanistic_systemic_clinical_model",
    });

    (SystemicClinicalOutput {
        json,
        hyperkalemia_delta_meq_l: k_delta,
        dka_arterial_ph: arterial_ph,
    }, pericyte_loss, window)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn retinal_observation_is_exact_without_resetting_the_exposure() {
        use crate::life_clock::{Interval, DAY_US};
        let run = |start_us, duration_us, prior, loss, drive| {
            RetinalWindow::step(Interval { start_us, duration_us }, prior, loss, drive)
        };
        let year = 365 * DAY_US;
        let (full, whole) = run(0, year, None, 0., 1.6);
        let (loss, half) = run(0, year / 2, None, 0., 1.6);
        assert!(half.unwrap().valid(year / 2, Some(loss)));
        assert!(!half.unwrap().valid(year, Some(loss)));
        assert!(!half.unwrap().valid(year / 2, Some(full)));
        assert_eq!(run(year / 2, 0, half, loss, 0.), (loss, half));
        assert_eq!(run(year / 2, year / 2, half, loss, 1.6), (full, whole));
        assert_eq!(run(year / 2, year / 2, half, loss, 0.), (loss, None));
        let changed = run(year / 2, year / 2, half, loss, 0.8);
        assert_eq!(changed.0, advance_retina(loss, 0.8, 182.5));
        assert!(changed.0 > loss && changed.0 < full);
        let (at_limit, prior) = run(0, year * 10, None, 0., 1.6);
        let later = run(10 * year, year, prior, at_limit, 1.6);
        assert_eq!(later, run(year, 10 * year, whole, full, 1.6));
        assert!(later.0 > at_limit);
    }

    #[test]
    fn healthy_systemic_baseline_is_exact() {
        let out = evaluate_systemic_clinical(
            &SystemicClinicalInput::default(),
            false,
            365.0,
            5.0,
            4.3,
            0.40,
            105.0,
            &[],
        );
        assert_eq!(out.hyperkalemia_delta_meq_l, 0.0);
        assert_eq!(out.json["dka_acid_base"]["active"], false);
        assert_eq!(out.json["dka_acid_base"]["arterial_ph"], 7.401);
        assert_eq!(out.json["diabetic_retinopathy"]["active"], false);
        assert_eq!(out.json["thermal_burn"]["active"], false);
        assert_eq!(out.json["rhabdomyolysis"]["active"], false);
        assert_eq!(out.json["menstrual_cycle"]["active"], false);
    }

    #[test]
    fn dka_winters_kussmaul_and_fluids_only_negative_control_vs_insulin() {
        let unt = evaluate_systemic_clinical(
            &SystemicClinicalInput { t1d_insulin_deficiency: 1.0, ..SystemicClinicalInput::default() },
            true, 1.0, 5.0, 4.3, 0.44, 105.0, &[],
        );
        let fl_only = evaluate_systemic_clinical(
            &SystemicClinicalInput { t1d_insulin_deficiency: 1.0, dka_fluids_given: true, ..SystemicClinicalInput::default() },
            true, 1.0, 5.0, 4.3, 0.44, 105.0, &[],
        );
        let ins_fl = evaluate_systemic_clinical(
            &SystemicClinicalInput { t1d_insulin_deficiency: 1.0, dka_fluids_given: true, ..SystemicClinicalInput::default() },
            true, 1.0, 5.0, 4.3, 0.44, 105.0, &["insulin"],
        );
        assert!(unt.json["dka_acid_base"]["arterial_ph"].as_f64().unwrap() < 7.25);
        assert!(unt.json["dka_acid_base"]["paco2_mmhg"].as_f64().unwrap() < 22.0);
        // Fluids alone rescue plasma volume WITHOUT fixing ketoacidosis!
        assert!(fl_only.json["dka_acid_base"]["plasma_volume_loss_fraction"].as_f64().unwrap() < 0.06);
        assert_eq!(fl_only.json["dka_acid_base"]["arterial_ph"], unt.json["dka_acid_base"]["arterial_ph"]);
        // Insulin + fluids resolve ketogenesis & acidosis cleanly!
        assert!(ins_fl.json["dka_acid_base"]["arterial_ph"].as_f64().unwrap() > 7.36);
        assert!(ins_fl.json["dka_acid_base"]["beta_hydroxybutyrate_mmol_l"].as_f64().unwrap() < 1.0);
    }

    #[test]
    fn diabetic_retinopathy_anti_vegf_suppresses_neovasc_without_reversing_pericyte_dropout() {
        let unt = evaluate_systemic_clinical(
            &SystemicClinicalInput::default(),
            false, 2555.0, 14.0, 4.3, 0.40, 105.0, &[],
        );
        let bev = evaluate_systemic_clinical(
            &SystemicClinicalInput::default(),
            false, 2555.0, 14.0, 4.3, 0.40, 105.0, &["bevacizumab"],
        );
        assert_eq!(
            unt.json["diabetic_retinopathy"]["pericyte_loss_fraction"],
            bev.json["diabetic_retinopathy"]["pericyte_loss_fraction"]
        );
        assert!(unt.json["diabetic_retinopathy"]["pericyte_loss_fraction"].as_f64().unwrap() > 0.50);
        assert!(
            bev.json["diabetic_retinopathy"]["neovascularization_index"].as_f64().unwrap()
                < unt.json["diabetic_retinopathy"]["neovascularization_index"].as_f64().unwrap() * 0.25
        );
    }

    #[test]
    fn burn_parkland_rhabdo_hydration_and_menstrual_sex_negative_control() {
        let burn_d = compute_systemic_physio_deltas(&SystemicClinicalInput {
            thermal_burn_tbsa_pct: 45.0,
            parkland_fluids_given: false,
            ..SystemicClinicalInput::default()
        });
        let burn_p = compute_systemic_physio_deltas(&SystemicClinicalInput {
            thermal_burn_tbsa_pct: 45.0,
            parkland_fluids_given: true,
            ..SystemicClinicalInput::default()
        });
        assert!(burn_d.albumin_drop_g_dl > 1.2 && burn_d.hct_delta > 0.06 && burn_d.egfr_drop_ml_min > 30.0);
        assert!(burn_p.egfr_drop_ml_min < burn_d.egfr_drop_ml_min * 0.45);

        let rhab_u = compute_systemic_physio_deltas(&SystemicClinicalInput {
            rhabdomyolysis_severity: 0.90,
            rhabdo_hydration_given: false,
            ..SystemicClinicalInput::default()
        });
        let rhab_h = compute_systemic_physio_deltas(&SystemicClinicalInput {
            rhabdomyolysis_severity: 0.90,
            rhabdo_hydration_given: true,
            ..SystemicClinicalInput::default()
        });
        assert!(rhab_u.egfr_drop_ml_min > 55.0 && rhab_h.egfr_drop_ml_min < 25.0);

        // Female luteal phase (+0.35..0.45 C) vs male anatomical negative control
        let fem_lut = evaluate_systemic_clinical(
            &SystemicClinicalInput { menstrual_cycle_day: Some(21.0), ..SystemicClinicalInput::default() },
            false, 30.0, 5.0, 4.3, 0.40, 105.0, &[],
        );
        let mal_lut = evaluate_systemic_clinical(
            &SystemicClinicalInput { menstrual_cycle_day: Some(21.0), ..SystemicClinicalInput::default() },
            true, 30.0, 5.0, 4.3, 0.44, 105.0, &[],
        );
        assert_eq!(fem_lut.json["menstrual_cycle"]["phase"], "luteal");
        let dt_f = fem_lut.json["menstrual_cycle"]["luteal_core_temp_delta_c"].as_f64().unwrap();
        assert!((0.35..=0.45).contains(&dt_f), "expected luteal temp +0.35..0.45 C, got {dt_f}");
        assert_eq!(mal_lut.json["menstrual_cycle"]["active"], false);
        assert_eq!(mal_lut.json["menstrual_cycle"]["luteal_core_temp_delta_c"], 0.0);
    }
}

#[cfg(test)]
mod injury_tests {
    use super::*;

    #[test]
    fn marker_turnover_and_delayed_tubular_injury() {
        let input = SystemicClinicalInput {
            rhabdomyolysis_severity: 0.9,
            ..Default::default()
        };
        let profile = |h| crush(&input, h);
        let peak = (1..=96)
            .max_by(|a, b| {
                profile(*a as f64)
                    .ck_excess
                    .total_cmp(&profile(*b as f64).ck_excess)
            })
            .unwrap();
        assert!((24..=36).contains(&peak));
        assert!(profile(6.).pigment > profile(24.).pigment);
        assert!(
            profile(48.).casts > profile(12.).casts
                && profile(48.).potassium > profile(6.).potassium
        );
        assert!((profile(276.).ck_excess / profile(240.).ck_excess - 0.5).abs() < 1e-4);
        let saline = SystemicClinicalInput {
            rhabdo_hydration_given: true,
            ..input.clone()
        };
        assert!(crush(&saline, 24.).casts < profile(24.).casts);
        assert_eq!(crush(&saline, 24.).ck_excess, profile(24.).ck_excess);
        assert_eq!(profile(0.).potassium, 0.);
    }

    #[test]
    fn burn_kinetics_and_fluid_schedule() {
        let x = SystemicClinicalInput {
            thermal_burn_tbsa_pct: 45.,
            ..Default::default()
        };
        let fluid = SystemicClinicalInput {
            parkland_fluids_given: true,
            ..x.clone()
        };
        assert_eq!(burn(&fluid, 8.).infused_ml_kg, 90.);
        assert_eq!(burn(&fluid, 24.).infused_ml_kg, 180.);
        assert!(burn(&x, 10.).leak > burn(&x, 8.).leak && burn(&x, 10.).leak > burn(&x, 18.).leak);
        assert!((burn(&x, 48. - 1e-7).leak - burn(&x, 48. + 1e-7).leak).abs() < 1e-8);
        for h in [1., 6., 12., 24., 48., 72.] {
            assert!(burn(&x, h).plasma_loss > burn(&fluid, h).plasma_loss);
        }
        assert!(SystemicClinicalInput {
            injury_elapsed_hours: Some(-1.),
            ..x
        }
        .validate()
        .is_err());
    }
}
