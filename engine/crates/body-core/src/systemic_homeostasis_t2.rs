//! Tier 2.4–2.7 — Systemic Homeostasis Submodules (`systemic_homeostasis_t2.rs`):
//! - **T2.4 `heat_loss`**: Thermoregulatory sweating (secreted vs evaporated vs dripped water,
//!   electrolyte Na/K/Cl conservation independent of evaporation, plasma osmolarity vs tonicity,
//!   ADH collecting-duct conservation vs renal perfusion; Baker 2016 PMID 26070030; Baker 2019
//!   PMID 30523403 & PMID 31608304; Klous 2021 PMID 33355715; Hughes 2018 PMID 29344350;
//!   van den Heuvel 2020 PMID 32986164).
//! - **T2.5 `sleep_clock`**: Two-process sleep/circadian oscillator (Borbély 1982 PMID 7185792;
//!   Borbély 2016 PMID 26762182), A1 adenosine receptor binding proxy (Elmenhorst 2007 PMID 17329439),
//!   light-sensitive melatonin (Gooley 2011 PMID 21193540), endogenous cortisol awakening response
//!   separated from exogenous steroids (Stalder 2016 PMID 26563991), nocturnal BP dipping
//!   (Filippone 2023 PMID 36893831), compound-specific chronopharmacology (Lemmer 1999 PMID 10504025),
//!   and acute soluble CSF Aβ separated strictly from long-term plaque deposition (Lucey 2018 PMID 29220873).
//! - **T2.6 `airway_clearance`**: Four-region (extrathoracic, proximal, distal, alveolar) mucociliary
//!   escalator & cough clearance (Heyder 1982 PMID 7168445; Lippmann 1980 PMID 7004477; Hill 2022
//!   PMID 35001665; Morgan 2004 PMID 15083747; Rubin 2002 PMID 12088546; Borghardt 2018 PMID 30018677).
//! - **T2.7 `acid_base`**: Closed-system conservative Henderson-Hasselbalch + non-carbonate charge
//!   equilibrium (`pK'=6.10`, `alpha=0.030 mmol/L/mmHg`; Watanabe 2001 PMID 11846957; Lang 2002
//!   PMID 12059083; Figge 1998 PMID 9824071; Palmer 2019 PMID 31347344; González 2018 PMID 30197983;
//!   Garcia-Alvarez 2014 PMID 25394679; Lazarus 2018 PMID 29868840; DeFronzo 2016 PMID 26773926).
//!
//! All 28 cited PMIDs are live-verified retraction/erratum-free (`CITATION_AUDIT.tsv`).
//! Role: `illustrative_mechanism` (`synthetic_mechanism_v1`).

use serde::Deserialize;
use serde_json::{json, Value};

pub const SYSTEMIC_HOMEOSTASIS_T2_PMIDS: &[&str] = &[
    // T2.4 Heat loss & sweat electrolytes (6)
    "26070030", // Baker 2016 J Sports Sci (athlete sweat rates 1.21+-0.68 L/h)
    "30523403", // Baker 2019 Eur J Appl Physiol (whole-body sweat [Na] 32.6 vs 52.7 mmol/L)
    "31608304", // Baker 2019 Temperature (sweat gland physiology review)
    "33355715", // Klous 2021 Eur J Appl Physiol (sweat vs blood ion independence)
    "29344350", // Hughes 2018 Perioper Med (vasopressin threshold 284.3 mOsm/kg)
    "32986164", // van den Heuvel 2020 Eur J Appl Physiol (hyperthermia vs dehydration renal)
    // T2.5 Sleep, adenosine & circadian clock (8)
    "7185792",  // Borbély 1982 Hum Neurobiol (two-process model)
    "26762182", // Borbély 2016 J Sleep Res (two-process reappraisal)
    "17329439", // Elmenhorst 2007 J Neurosci (PET A1 adenosine receptor binding)
    "21193540", // Gooley 2011 J Clin Endocrinol Metab (evening room light melatonin suppression)
    "26563991", // Stalder 2016 Psychoneuroendocrinology (cortisol awakening response)
    "36893831", // Filippone 2023 Am J Med (nocturnal BP dipping 10-20%)
    "10504025", // Lemmer 1999 J Pharm Pharmacol (compound-specific chronopharmacology)
    "29220873", // Lucey 2018 Ann Neurol (sleep deprivation overnight soluble CSF Abeta)
    // T2.6 Airway mucociliary clearance & cough (6)
    "7168445",  // Heyder 1982 Am Ind Hyg Assoc J (alveolar particle deposition)
    "7004477",  // Lippmann 1980 Br J Ind Med (regional particle deposition/retention)
    "35001665", // Hill 2022 Physiol Rev (human airway mucus physiology & COPD)
    "15083747", // Morgan 2004 Eur Respir J (tracheal mucus velocity young/old/COPD)
    "12088546", // Rubin 2002 Respir Care (airway mucus & cough clearance)
    "30018677", // Borghardt 2018 Can Respir J (inhaled drug deposition/dissolution/absorption)
    // T2.7 Systemic acid-base buffering (8)
    "11846957", // Watanabe 2001 Jpn J Physiol (whole blood CO2 titration buffer values)
    "12059083", // Lang 2002 Clin Chem Lab Med (calculated base excess accuracy)
    "9824071",  // Figge 1998 Crit Care Med (albumin-adjusted anion gap convention)
    "31347344", // Palmer 2019 Minerva Endocrinol (hyperchloremic normal-gap acidosis / RTA)
    "30197983", // González 2018 Kidney Int Rep (chronic respiratory acidosis HCO3 slope 0.48)
    "25394679", // Garcia-Alvarez 2014 Crit Care (sepsis-associated hyperlactatemia)
    "29868840", // Lazarus 2018 JAMA Intern Med (metformin lactic acidosis at eGFR < 30)
    "26773926", // DeFronzo 2016 Metabolism (metformin lactic acidosis mechanisms)
];

// Keep the legacy global provenance list byte-stable. Emit the fever references
// only in the explicitly requested extension.
const PYROGENIC_PMIDS: &[&str] = &[
    // T2.4b Pyrogenic hypothalamic PGE2 fever & septic shock hypothermic decompensation (4)
    "22837039", // Saper et al. 2012 Nat Neurosci (neural circuitry engaged by prostaglandins during sickness)
    "25976513", // Evans et al. 2015 Nat Rev Immunol (fever and thermal regulation of immunity)
    "17676060", // Lazarus et al. 2007 Nat Neurosci (EP3 prostaglandin receptors in MnPO critical for fever)
    "28081244", // Rumbus et al. 2017 PLoS One (fever vs hypothermia mortality in septic patients)
];

/// Pyrogenic hypothalamic PGE2/EP3 fever set-point elevation (`0.0..=3.2 °C`).
///
/// Maps endogenous pyrogen signals (`il6_pg_ml`, `il1b_or_tnf_01`, `sepsis_severity_01`)
/// through a saturating Hill hypothalamic response (Saper 2012 PMID 22837039; Lazarus 2007
/// PMID 17676060; Evans 2015 PMID 25976513), attenuated by COX-1/COX-2 antipyretic blockade
/// (`antipyretic_block_01`, e.g., NSAID / acetaminophen). Returns exact `0.0 °C` at healthy
/// baseline (`il6_pg_ml <= 2.0`, `il1b_or_tnf_01 == 0.0`, `sepsis_severity_01 == 0.0`).
pub fn pyrogenic_fever_setpoint_offset_c(
    il6_pg_ml: f64,
    il1b_or_tnf_01: f64,
    sepsis_severity_01: f64,
    antipyretic_block_01: f64,
) -> f64 {
    let il6_excess = if il6_pg_ml.is_finite() {
        (il6_pg_ml - 2.0).max(0.0)
    } else {
        0.0
    };
    let il6_sig = if il6_excess > 0.0 {
        let excess = il6_excess * smoothstep(il6_excess);
        excess / (excess + 45.0)
    } else {
        0.0
    };
    let cyto_sig = if il1b_or_tnf_01.is_finite() {
        il1b_or_tnf_01.clamp(0.0, 1.0)
    } else {
        0.0
    };
    let sepsis_sig = if sepsis_severity_01.is_finite() {
        sepsis_severity_01.clamp(0.0, 1.0)
    } else {
        0.0
    };
    let drive = 1.65 * il6_sig + 1.15 * cyto_sig + 1.35 * sepsis_sig;
    // Smooth onset near zero, without changing the response above this transition.
    let raw_drive = drive * smoothstep(drive / 0.01);
    if raw_drive <= 0.0 {
        return 0.0;
    }
    let cox_block = if antipyretic_block_01.is_finite() {
        antipyretic_block_01.clamp(0.0, 1.0)
    } else {
        0.0
    };
    let shift = 3.2 * (raw_drive / (raw_drive + 0.65)) * (1.0 - 0.85 * cox_block);
    shift.clamp(0.0, 3.2)
}

const MOLAR_VOL_STPD_L_MMOL: f64 = 0.022414;
const PK_PRIME: f64 = 6.10;
const ALPHA_CO2: f64 = 0.030; // mmol / (L * mmHg)
const LATENT_HEAT_WATER_J_PER_G: f64 = 2426.72; // 0.580 kcal/g * 4184 J/kcal

fn hill(x: f64, k: f64) -> f64 {
    let xp = x.max(0.0);
    if xp <= 0.0 {
        0.0
    } else {
        xp / (k + xp)
    }
}

fn smoothstep(z: f64) -> f64 {
    let u = z.clamp(0.0, 1.0);
    u * u * (3.0 - 2.0 * u)
}

fn moved(amount: f64, rate: f64, dt: f64) -> f64 {
    if amount <= 0.0 || rate <= 0.0 || dt <= 0.0 {
        0.0
    } else {
        amount * (-(-rate * dt).exp_m1())
    }
}

fn round4(x: f64) -> f64 {
    let v = (x * 10000.0).round() / 10000.0;
    if v == 0.0 { 0.0 } else { v }
}

fn round6(x: f64) -> f64 {
    let v = (x * 1_000_000.0).round() / 1_000_000.0;
    if v == 0.0 { 0.0 } else { v }
}

fn default_true() -> bool {
    true
}

fn default_one() -> f64 {
    1.0
}

fn default_heat_elapsed() -> f64 {
    60.0
}

fn default_sweat_na() -> f64 {
    40.0
}

fn default_sweat_k() -> f64 {
    4.0
}

fn default_sweat_cl() -> f64 {
    36.0
}

fn default_evap_cap() -> f64 {
    15.0 // mL/min evaporative capacity under moderate humidity
}

fn default_sleep_elapsed() -> f64 {
    1440.0
}

fn default_sleep_window_start() -> Option<f64> {
    Some(900.0)
}

fn default_sleep_window_dur() -> f64 {
    480.0
}

fn default_airway_elapsed() -> f64 {
    240.0
}

fn default_ab_elapsed() -> f64 {
    120.0
}

fn default_ab_na() -> f64 {
    140.0
}

fn default_ab_k() -> f64 {
    4.0
}

fn default_ab_cl() -> f64 {
    104.0
}

fn default_ab_hco3() -> f64 {
    24.0
}

fn default_ab_paco2() -> f64 {
    40.0
}

fn default_ab_alb() -> f64 {
    4.0
}

fn default_ab_va() -> f64 {
    4.315 // 863 * 0.20 / 40
}

fn default_ab_vco2() -> f64 {
    0.20
}

fn default_mucus_solids() -> f64 {
    2.5 // % dry solids (~25 mg/mL healthy airway mucus)
}

// Distinguish omission (legacy JSON) from an explicit zero-valued challenge.
// A supplied null or non-numeric value is still invalid.
fn challenge_input<'de, D: serde::Deserializer<'de>>(d: D) -> Result<Option<f64>, D::Error> {
    f64::deserialize(d).map(Some)
}

mod exchange;
mod thermal;
pub(crate) mod drink;
use exchange::{Activity, Balance, Posture};
pub(crate) use exchange::{ExerciseHeat, HeatTrace};
pub(crate) use thermal::PostureSpan;
/// Observation at the accepted instant. A daily oxygen demand must never
/// turn into a second prescription for heat, workload, or intake.
#[derive(Clone, Copy, Debug)]
pub(crate) struct DailySample {
    pub posture: &'static str,
    pub activity: &'static str,
    pub extra_ml_kg_min: f64,
    pub peak_extra_ml_kg_min: f64,
    pub used_ml_kg: f64,
    pub elapsed_us: u64,
}
fn room_speed() -> f64 { 0.1 }
fn normal_glucose() -> f64 { 5.0 }

#[derive(Debug, Clone, Deserialize, serde::Serialize)]
#[serde(deny_unknown_fields)]
pub struct HeatLossInput {
    // Presence of a concentration matters, even when equal to the legacy default.
    #[serde(skip)]
    pub(crate) shared_sweat: Option<(Option<f64>, f64)>,
    #[serde(skip)]
    pub(crate) daily: Option<DailySample>,
    #[serde(skip)]
    pub(crate) renal_delta:crate::nephron_segments::Feedback,
    #[serde(default)]
    pub activity: Activity,
    #[serde(default)]
    pub mechanical_power_w: f64,
    /// Measured additional unloaded cycling O2 cost, not crank power.
    #[serde(default)]
    pub unloaded_vo2_ml_min: Option<f64>,
    #[serde(default)]
    pub work_duration_min: Option<f64>,
    #[serde(default)]
    pub posture: Option<Posture>,
    // Accepted intervals only. Never deserialize internal history from a new prescription.
    #[serde(skip)]
    pub(crate) posture_prefix: Vec<PostureSpan>,
    #[serde(default)]
    pub air_temp_c: Option<f64>,
    #[serde(default = "room_speed")]
    pub air_speed_m_s: f64,
    #[serde(default)]
    pub water_temp_c: Option<f64>,
    #[serde(default = "normal_glucose")]
    pub glucose_mmol_l: f64,
    /// Fractional duration of oral administration, in minutes. Omitted =
    /// legacy immediate systemic delivery spread across the full window.
    #[serde(default)]
    pub drink_duration_min: Option<f64>,
    /// A timed whole-blood withdrawal, distinct from an ECF-only loss.
    #[serde(default)]
    pub whole_blood_loss_ml: f64,
    #[serde(default)]
    pub bleed_duration_min: Option<f64>,
    /// Series resistance on immersed trunk and proximal limbs only.
    #[serde(default)]
    pub wet_clo: f64,
    #[serde(default,skip_serializing_if="Option::is_none")]
    pub garments: Option<thermal::Garments>,
    #[serde(default,skip_serializing_if="Vec::is_empty")]
    pub history: Vec<thermal::Period>,
    #[serde(default)]
    pub enabled: bool,
    #[serde(default = "default_heat_elapsed")]
    pub elapsed_min: f64,
    /// Excess metabolic heat load above resting (W, 0..=1500; 0 = rest, T1).
    #[serde(default)]
    pub excess_metabolic_w: f64,
    /// Fever hypothalamic set-point elevation (°C, 0..=4.0).
    #[serde(default)]
    pub fever_setpoint_offset_c: f64,
    /// Optional prescribed whole-body sweat secretion rate (mL/min, 0..=60; T2/T3 fixture).
    #[serde(default)]
    pub prescribed_sweat_rate_ml_min: Option<f64>,
    /// An explicit capacity (including 0 or 15) overrides psychrometrics.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub evaporative_capacity_ml_min: Option<f64>,
    /// Fractional relative humidity at the skin's air boundary. If the
    /// humidity or air temperature is unknown, keep the legacy ceiling.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ambient_rh_01: Option<f64>,
    /// Whole-body sweat [Na+] (mmol/L, 5..=120, default 40).
    #[serde(default = "default_sweat_na")]
    pub sweat_na_mmol_l: f64,
    /// Whole-body sweat [K+] (mmol/L, 1..=20, default 4).
    #[serde(default = "default_sweat_k")]
    pub sweat_k_mmol_l: f64,
    /// Whole-body sweat [Cl-] (mmol/L, 5..=120, default 36).
    #[serde(default = "default_sweat_cl")]
    pub sweat_cl_mmol_l: f64,
    /// Oral/IV fluid replacement volume over window (mL, 0..=10000; T3).
    #[serde(default)]
    pub fluid_replacement_ml: f64,
    /// Replacement fluid [Na+] (mmol/L, 0..=200; 0 = plain water T3).
    #[serde(default)]
    pub replacement_na_mmol_l: f64,
    /// Replacement fluid [K+] (mmol/L, 0..=60).
    #[serde(default)]
    pub replacement_k_mmol_l: f64,
    /// Optional isolated hypertonic NaCl load (mmol Na, 0..=400; T4 hypertonicity at fixed volume).
    #[serde(default)]
    pub hypertonic_na_load_mmol: f64,
    /// Optional isotonic ECF volume removal (mL, 0..=2000; T4 isotonic volume loss).
    #[serde(default)]
    pub isotonic_volume_loss_ml: f64,
    /// Enable ADH collecting-duct antidiuresis effector (false disables ADH urine conservation, T4).
    #[serde(default = "default_true")]
    pub adh_effector_enabled: bool,
    /// Optional direct renal perfusion pressure drop (mmHg, 0..=50; T4 pressure-vs-ADH test).
    #[serde(default)]
    pub renal_perfusion_drop_mmhg: f64,
    /// Optional endogenous pyrogen plasma IL-6 concentration (pg/mL, 0..=5000; default 0 = off).
    #[serde(default, deserialize_with = "challenge_input")]
    pub pyrogenic_il6_pg_ml: Option<f64>,
    /// Optional endogenous IL-1beta / TNF-alpha pyrogenic drive [0..=1] (default 0 = off).
    #[serde(default, deserialize_with = "challenge_input")]
    pub pyrogenic_il1b_tnf_01: Option<f64>,
    /// Optional systemic sepsis pyrogenic severity [0..=1] (default 0 = off).
    #[serde(default, deserialize_with = "challenge_input")]
    pub sepsis_severity_01: Option<f64>,
    /// Optional antipyretic COX inhibition fraction [0..=1] (NSAID / acetaminophen; default 0).
    #[serde(default, deserialize_with = "challenge_input")]
    pub antipyretic_block_01: Option<f64>,
    /// Optional late severe septic shock perfusion/thermogenesis collapse [0..=1] (drives hypothermia <36 C; Rumbus 2017 PMID 28081244).
    #[serde(default, deserialize_with = "challenge_input")]
    pub septic_shock_perfusion_collapse_01: Option<f64>,
}

impl Default for HeatLossInput {
    fn default() -> Self {
        Self {
            enabled: false,
            shared_sweat: None,
            elapsed_min: default_heat_elapsed(),
            daily: None,
            activity: Activity::Cycling,
            mechanical_power_w: 0.0,
            renal_delta:Default::default(),
            unloaded_vo2_ml_min: None,
            work_duration_min: None,
            posture: None,
            posture_prefix: Vec::new(),
            air_temp_c: None,
            air_speed_m_s: room_speed(),
            water_temp_c: None,
            glucose_mmol_l: normal_glucose(),
            drink_duration_min: None,
            whole_blood_loss_ml: 0.,
            bleed_duration_min: None,
            wet_clo: 0.,
            garments: None,
            history: vec![],
            excess_metabolic_w: 0.0,
            fever_setpoint_offset_c: 0.0,
            prescribed_sweat_rate_ml_min: None,
            evaporative_capacity_ml_min: None,
            ambient_rh_01: None,
            sweat_na_mmol_l: default_sweat_na(),
            sweat_k_mmol_l: default_sweat_k(),
            sweat_cl_mmol_l: default_sweat_cl(),
            fluid_replacement_ml: 0.0,
            replacement_na_mmol_l: 0.0,
            replacement_k_mmol_l: 0.0,
            hypertonic_na_load_mmol: 0.0,
            isotonic_volume_loss_ml: 0.0,
            adh_effector_enabled: true,
            renal_perfusion_drop_mmhg: 0.0,
            pyrogenic_il6_pg_ml: None,
            pyrogenic_il1b_tnf_01: None,
            sepsis_severity_01: None,
            antipyretic_block_01: None,
            septic_shock_perfusion_collapse_01: None,
        }
    }
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SleepClockInput {
    #[serde(default)]
    pub enabled: bool,
    #[serde(default = "default_sleep_elapsed")]
    pub elapsed_min: f64,
    /// Absolute starting time / phase offset in minutes (e.g. 0 vs 1440 for S1 24 h shift test).
    #[serde(default)]
    pub start_time_min: f64,
    /// Sleep opportunity start minute relative to start_time_min (None = no sleep window, S3 null dip).
    #[serde(default = "default_sleep_window_start")]
    pub sleep_window_start_min: Option<f64>,
    /// Sleep opportunity duration (min, 0..=720).
    #[serde(default = "default_sleep_window_dur")]
    pub sleep_window_duration_min: f64,
    /// Sleep restriction fraction [0..=1] (1.0 = total sleep deprivation, S4).
    #[serde(default)]
    pub sleep_restriction_fraction: f64,
    /// Evening/nocturnal light exposure intensity [0..=1] (S2).
    #[serde(default)]
    pub light_exposure: f64,
    /// Melatonin photic suppression sensitivity [0..=1] (0 = light-insensitive control, S2).
    #[serde(default = "default_one")]
    pub light_sensitivity: f64,
    /// Exogenous glucocorticoid plasma level (nmol/L equiv, 0..=1000; NEVER multiplied by clock, S2).
    #[serde(default)]
    pub exogenous_steroid_nmol_l: f64,
    /// Clamp autonomic BP dipping to zero (S3).
    #[serde(default)]
    pub autonomic_bp_clamp: bool,
    /// Compound-specific chronopharmacology clearance amplitude |a| < 1 (-0.5..=0.5; 0 = invariant S3).
    #[serde(default)]
    pub chrono_clearance_amplitude: f64,
    /// Drug dosing time relative to start_time_min (min, 0..=1440).
    #[serde(default)]
    pub chrono_dose_time_min: f64,
    /// Wake-excess soluble Aβ production gain g_wake [0..=2] (0 removes incremental Aβ effect, S4).
    #[serde(default = "default_one")]
    pub abeta_wake_production_gain: f64,
    /// Long-term amyloid deposition rate k_dep (/min, 0..=1e-3; default 0.0 -> zero plaque increment S4!).
    #[serde(default)]
    pub abeta_deposition_rate_per_min: f64,
}

impl Default for SleepClockInput {
    fn default() -> Self {
        Self {
            enabled: false,
            elapsed_min: default_sleep_elapsed(),
            start_time_min: 0.0,
            sleep_window_start_min: Some(900.0),
            sleep_window_duration_min: 480.0,
            sleep_restriction_fraction: 0.0,
            light_exposure: 0.0,
            light_sensitivity: 1.0,
            exogenous_steroid_nmol_l: 0.0,
            autonomic_bp_clamp: false,
            chrono_clearance_amplitude: 0.0,
            chrono_dose_time_min: 60.0,
            abeta_wake_production_gain: 1.0,
            abeta_deposition_rate_per_min: 0.0,
        }
    }
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AirwayClearanceInput {
    // One propulsive fraction for the whole outer dynein arm complex.
    #[serde(skip, default = "default_one")]
    oda_propulsion: f64,
    #[serde(default)]
    pub enabled: bool,
    #[serde(default = "default_airway_elapsed")]
    pub elapsed_min: f64,
    /// Ambient particulate concentration (ug/m3, 0..=5000).
    #[serde(default)]
    pub ambient_pm_ug_m3: f64,
    /// Emitted inhaled device drug dose (ug, 0..=10000; M4).
    #[serde(default)]
    pub device_emitted_dose_ug: f64,
    /// Direct pre-deposited proximal conducting tracer (ug, 0..=1000; M2/M3).
    #[serde(default)]
    pub initial_proximal_ug: f64,
    /// Direct pre-deposited distal conducting tracer (ug, 0..=1000).
    #[serde(default)]
    pub initial_distal_ug: f64,
    /// Direct pre-deposited alveolar tracer (ug, 0..=1000; isolated from cough/cilia, M3).
    #[serde(default)]
    pub initial_alveolar_ug: f64,
    /// Effective ciliary beating function [0..=1.5] (0 = stationary cilia, M2).
    #[serde(default = "default_one")]
    pub ciliary_function: f64,
    /// Mucus dry solids percentage [0.5..=15.0] (higher = viscous/dehydrated COPD mucus, M2).
    #[serde(default = "default_mucus_solids")]
    pub mucus_solids_pct: f64,
    /// Adhesive mucus plug fraction [0..=1].
    #[serde(default)]
    pub plug_fraction: f64,
    /// Cough clearance strength [0..=5] (0 = disabled cough, M2/M3).
    #[serde(default)]
    pub cough_strength: f64,
    /// Causal cough start time (min; >= elapsed_min means zero action, M3).
    #[serde(default)]
    pub cough_start_min: Option<f64>,
    /// Particle dissolution rate scale [0..=5] (0 = insoluble particle, prevents absorption M4).
    #[serde(default = "default_one")]
    pub dissolution_rate_scale: f64,
    /// Pulmonary epithelial absorption rate scale [0..=5] (0 = inert non-absorbed particle M2).
    #[serde(default)]
    pub pulmonary_absorption_scale: f64,
    /// Fraction of supraglottic clearance swallowed (vs expectorated) [0..=1] (default 0.85).
    #[serde(default = "default_swallow_frac")]
    pub swallowed_fraction: f64,
    /// Oral GI first-pass extraction fraction for swallowed drug [0..=0.95] (default 0.60, M4).
    #[serde(default = "default_first_pass")]
    pub gi_first_pass_extraction: f64,
}

fn default_swallow_frac() -> f64 {
    0.85
}

fn default_first_pass() -> f64 {
    0.60
}

impl AirwayClearanceInput {
    pub(crate) fn bind_immotile_oda(&mut self) {
        self.enabled = true;
        // Complete immotility limit only (PMIDs 38076675, 41561107).
        // Do not convert cohort detection rates or tracer percentages into speed.
        self.oda_propulsion = 0.0;
    }
}

impl Default for AirwayClearanceInput {
    fn default() -> Self {
        Self {
            enabled: false,
            elapsed_min: default_airway_elapsed(),
            oda_propulsion: 1.0,
            ambient_pm_ug_m3: 0.0,
            device_emitted_dose_ug: 0.0,
            initial_proximal_ug: 0.0,
            initial_distal_ug: 0.0,
            initial_alveolar_ug: 0.0,
            ciliary_function: 1.0,
            mucus_solids_pct: default_mucus_solids(),
            plug_fraction: 0.0,
            cough_strength: 0.0,
            cough_start_min: None,
            dissolution_rate_scale: 1.0,
            pulmonary_absorption_scale: 0.0,
            swallowed_fraction: default_swallow_frac(),
            gi_first_pass_extraction: default_first_pass(),
        }
    }
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AcidBaseInput {
    #[serde(default)]
    pub enabled: bool,
    #[serde(default = "default_ab_elapsed")]
    pub elapsed_min: f64,
    /// Initial arterial [Na+] (mmol/L, 100..=180, default 140).
    #[serde(default = "default_ab_na")]
    pub initial_na_mmol_l: f64,
    /// Initial arterial [K+] (mmol/L, 1.5..=9.0, default 4.0).
    #[serde(default = "default_ab_k")]
    pub initial_k_mmol_l: f64,
    /// Initial arterial [Cl-] (mmol/L, 70..=140, default 104).
    #[serde(default = "default_ab_cl")]
    pub initial_cl_mmol_l: f64,
    /// Initial arterial [HCO3-] (mmol/L, 2..=60, default 24).
    #[serde(default = "default_ab_hco3")]
    pub initial_hco3_mmol_l: f64,
    /// Initial arterial PaCO2 (mmHg, 10..=120, default 40).
    #[serde(default = "default_ab_paco2")]
    pub initial_paco2_mmhg: f64,
    /// Measured plasma albumin (g/dL, 0.5..=6.5, default 4.0).
    #[serde(default = "default_ab_alb")]
    pub albumin_g_dl: f64,
    /// Reporting reference albumin for Figge AG_adj ONLY (g/dL, 2.0..=5.5, default 4.0; never alters pH!).
    #[serde(default = "default_ab_alb")]
    pub albumin_ref_g_dl: f64,
    /// Alveolar ventilation VA (L/min BTPS, 0..=30; 0 = apnoea carbon accumulation P1!).
    #[serde(default = "default_ab_va")]
    pub va_l_min_btps: f64,
    /// Metabolic CO2 production VCO2 (L STPD/min, 0.05..=1.5, default 0.20).
    #[serde(default = "default_ab_vco2")]
    pub vco2_stpd_l_min: f64,
    /// Fixed COPD airway obstruction fraction [0..=0.9] (reduces effective VA, unaffected by naloxone P2).
    #[serde(default)]
    pub copd_obstruction_fraction: f64,
    /// Naloxone rescue flag (cannot undo fixed COPD obstruction, P2).
    #[serde(default)]
    pub naloxone_applied: bool,
    /// Enable slow renal metabolic compensation for chronic hypercapnia (P2).
    #[serde(default)]
    pub renal_adaptation_enabled: bool,
    /// Isolated hyperchloremic bicarbonate loss with equimolar Cl- replacement (mEq/L, 0..=20; RTA P3).
    #[serde(default)]
    pub rta_hco3_loss_cl_replace_meq_l: f64,
    /// Retained unmeasured organic anions at unchanged Cl- (mEq/L, 0..=30; CKD P3).
    #[serde(default)]
    pub retained_organic_anion_meq_l: f64,
    /// Lactic acid challenge (H+ + lactate-, lowers SID; mmol/L, 0..=25; P4).
    #[serde(default)]
    pub lactic_acid_challenge_mmol_l: f64,
    /// Sodium lactate infusion (Na+ + lactate-, net zero SID change; mmol/L, 0..=25; P4).
    #[serde(default)]
    pub sodium_lactate_infusion_mmol_l: f64,
    /// Ketoacid anion load (DKA; mmol/L, 0..=30; P4).
    #[serde(default)]
    pub dka_ketoacid_mmol_l: f64,
    /// Sepsis adrenergic hyperlactatemia drive [0..=1] (P4).
    #[serde(default)]
    pub sepsis_lactate_drive: f64,
    /// Metformin exposure level [0..=2] (P4; combined with low eGFR increases lactate).
    #[serde(default)]
    pub metformin_exposure: f64,
    /// Causal start time for metformin exposure (min; >= elapsed_min means zero effect, P4).
    #[serde(default)]
    pub metformin_start_min: Option<f64>,
    /// Optional indexed eGFR override (mL/min/1.73m2, 5..=140; Lazarus 2018 risk < 30, P4).
    #[serde(default)]
    pub egfr_override_ml_min_173m2: Option<f64>,
}

impl Default for AcidBaseInput {
    fn default() -> Self {
        Self {
            enabled: false,
            elapsed_min: default_ab_elapsed(),
            initial_na_mmol_l: default_ab_na(),
            initial_k_mmol_l: default_ab_k(),
            initial_cl_mmol_l: default_ab_cl(),
            initial_hco3_mmol_l: default_ab_hco3(),
            initial_paco2_mmhg: default_ab_paco2(),
            albumin_g_dl: default_ab_alb(),
            albumin_ref_g_dl: default_ab_alb(),
            va_l_min_btps: default_ab_va(),
            vco2_stpd_l_min: default_ab_vco2(),
            copd_obstruction_fraction: 0.0,
            naloxone_applied: false,
            renal_adaptation_enabled: false,
            rta_hco3_loss_cl_replace_meq_l: 0.0,
            retained_organic_anion_meq_l: 0.0,
            lactic_acid_challenge_mmol_l: 0.0,
            sodium_lactate_infusion_mmol_l: 0.0,
            dka_ketoacid_mmol_l: 0.0,
            sepsis_lactate_drive: 0.0,
            metformin_exposure: 0.0,
            metformin_start_min: None,
            egfr_override_ml_min_173m2: None,
        }
    }
}

#[derive(Debug, Clone, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SystemicHomeostasisT2Input {
    #[serde(default)]
    pub heat_loss: HeatLossInput,
    #[serde(default)]
    pub sleep_clock: SleepClockInput,
    #[serde(default)]
    pub airway_clearance: AirwayClearanceInput,
    #[serde(default)]
    pub acid_base: AcidBaseInput,
}

impl SystemicHomeostasisT2Input {
    pub fn is_engaged(&self) -> bool {
        self.heat_loss.physical_request()
            || self.sleep_clock.enabled
            || self.airway_clearance.enabled
            || self.acid_base.enabled
    }

    pub fn validate(&self) -> Result<(), String> {
        let check = |v: f64, lo: f64, hi: f64, name: &str| -> Result<(), String> {
            if !v.is_finite() || !(lo..=hi).contains(&v) {
                return Err(format!(
                    "systemic_homeostasis_t2.{name} must be finite and within {lo}..={hi}"
                ));
            }
            Ok(())
        };
        let check_opt = |opt: Option<f64>, lo: f64, hi: f64, name: &str| -> Result<(), String> {
            if let Some(v) = opt {
                check(v, lo, hi, name)?;
            }
            Ok(())
        };

        // Heat loss
        let h = &self.heat_loss;
        h.check_physics()?;
        check(h.elapsed_min, 0.0, if h.history.is_empty(){1440.0}else{10080.0}, "heat_loss.elapsed_min")?;
        check(h.excess_metabolic_w, 0.0, 1500.0, "heat_loss.excess_metabolic_w")?;
        check(
            h.fever_setpoint_offset_c,
            0.0,
            4.0,
            "heat_loss.fever_setpoint_offset_c",
        )?;
        check_opt(
            h.prescribed_sweat_rate_ml_min,
            0.0,
            60.0,
            "heat_loss.prescribed_sweat_rate_ml_min",
        )?;
        check_opt(h.ambient_rh_01, 0., 1., "heat_loss.ambient_rh_01")?;
        check_opt(
            h.evaporative_capacity_ml_min,
            0.0,
            60.0,
            "heat_loss.evaporative_capacity_ml_min",
        )?;
        check(h.sweat_na_mmol_l, 5.0, 120.0, "heat_loss.sweat_na_mmol_l")?;
        check(h.sweat_k_mmol_l, 1.0, 20.0, "heat_loss.sweat_k_mmol_l")?;
        check(h.sweat_cl_mmol_l, 5.0, 120.0, "heat_loss.sweat_cl_mmol_l")?;
        check(h.fluid_replacement_ml, 0.0, 10000.0, "heat_loss.fluid_replacement_ml")?;
        check(h.replacement_na_mmol_l, 0.0, 200.0, "heat_loss.replacement_na_mmol_l")?;
        check(h.replacement_k_mmol_l, 0.0, 60.0, "heat_loss.replacement_k_mmol_l")?;
        check(
            h.hypertonic_na_load_mmol,
            0.0,
            400.0,
            "heat_loss.hypertonic_na_load_mmol",
        )?;
        check(
            h.isotonic_volume_loss_ml,
            0.0,
            2000.0,
            "heat_loss.isotonic_volume_loss_ml",
        )?;
        check(
            h.renal_perfusion_drop_mmhg,
            0.0,
            50.0,
            "heat_loss.renal_perfusion_drop_mmhg",
        )?;
        check(
            h.pyrogenic_il6_pg_ml.unwrap_or_default(),
            0.0,
            5000.0,
            "heat_loss.pyrogenic_il6_pg_ml",
        )?;
        check(
            h.pyrogenic_il1b_tnf_01.unwrap_or_default(),
            0.0,
            1.0,
            "heat_loss.pyrogenic_il1b_tnf_01",
        )?;
        check(
            h.sepsis_severity_01.unwrap_or_default(),
            0.0,
            1.0,
            "heat_loss.sepsis_severity_01",
        )?;
        check(
            h.antipyretic_block_01.unwrap_or_default(),
            0.0,
            1.0,
            "heat_loss.antipyretic_block_01",
        )?;
        check(
            h.septic_shock_perfusion_collapse_01.unwrap_or_default(),
            0.0,
            1.0,
            "heat_loss.septic_shock_perfusion_collapse_01",
        )?;

        // Sleep clock
        let s = &self.sleep_clock;
        check(s.elapsed_min, 0.0, 10080.0, "sleep_clock.elapsed_min")?;
        check(s.start_time_min, 0.0, 100000.0, "sleep_clock.start_time_min")?;
        check_opt(
            s.sleep_window_start_min,
            0.0,
            10080.0,
            "sleep_clock.sleep_window_start_min",
        )?;
        check(
            s.sleep_window_duration_min,
            0.0,
            720.0,
            "sleep_clock.sleep_window_duration_min",
        )?;
        check(
            s.sleep_restriction_fraction,
            0.0,
            1.0,
            "sleep_clock.sleep_restriction_fraction",
        )?;
        check(s.light_exposure, 0.0, 1.0, "sleep_clock.light_exposure")?;
        check(s.light_sensitivity, 0.0, 1.0, "sleep_clock.light_sensitivity")?;
        check(
            s.exogenous_steroid_nmol_l,
            0.0,
            1000.0,
            "sleep_clock.exogenous_steroid_nmol_l",
        )?;
        check(
            s.chrono_clearance_amplitude,
            -0.5,
            0.5,
            "sleep_clock.chrono_clearance_amplitude",
        )?;
        check(
            s.chrono_dose_time_min,
            0.0,
            1440.0,
            "sleep_clock.chrono_dose_time_min",
        )?;
        check(
            s.abeta_wake_production_gain,
            0.0,
            2.0,
            "sleep_clock.abeta_wake_production_gain",
        )?;
        check(
            s.abeta_deposition_rate_per_min,
            0.0,
            1e-3,
            "sleep_clock.abeta_deposition_rate_per_min",
        )?;

        // Airway clearance
        let a = &self.airway_clearance;
        check(a.elapsed_min, 0.0, 4320.0, "airway_clearance.elapsed_min")?;
        check(a.ambient_pm_ug_m3, 0.0, 5000.0, "airway_clearance.ambient_pm_ug_m3")?;
        check(
            a.device_emitted_dose_ug,
            0.0,
            10000.0,
            "airway_clearance.device_emitted_dose_ug",
        )?;
        check(a.initial_proximal_ug, 0.0, 1000.0, "airway_clearance.initial_proximal_ug")?;
        check(a.initial_distal_ug, 0.0, 1000.0, "airway_clearance.initial_distal_ug")?;
        check(a.initial_alveolar_ug, 0.0, 1000.0, "airway_clearance.initial_alveolar_ug")?;
        check(a.ciliary_function, 0.0, 1.5, "airway_clearance.ciliary_function")?;
        check(a.mucus_solids_pct, 0.5, 15.0, "airway_clearance.mucus_solids_pct")?;
        check(a.plug_fraction, 0.0, 1.0, "airway_clearance.plug_fraction")?;
        check(a.cough_strength, 0.0, 5.0, "airway_clearance.cough_strength")?;
        check_opt(a.cough_start_min, 0.0, 4320.0, "airway_clearance.cough_start_min")?;
        check(
            a.dissolution_rate_scale,
            0.0,
            5.0,
            "airway_clearance.dissolution_rate_scale",
        )?;
        check(
            a.pulmonary_absorption_scale,
            0.0,
            5.0,
            "airway_clearance.pulmonary_absorption_scale",
        )?;
        check(a.swallowed_fraction, 0.0, 1.0, "airway_clearance.swallowed_fraction")?;
        check(
            a.gi_first_pass_extraction,
            0.0,
            0.95,
            "airway_clearance.gi_first_pass_extraction",
        )?;

        // Acid-base
        let p = &self.acid_base;
        check(p.elapsed_min, 0.0, 10080.0, "acid_base.elapsed_min")?;
        check(p.initial_na_mmol_l, 100.0, 180.0, "acid_base.initial_na_mmol_l")?;
        check(p.initial_k_mmol_l, 1.5, 9.0, "acid_base.initial_k_mmol_l")?;
        check(p.initial_cl_mmol_l, 70.0, 140.0, "acid_base.initial_cl_mmol_l")?;
        check(p.initial_hco3_mmol_l, 2.0, 60.0, "acid_base.initial_hco3_mmol_l")?;
        check(p.initial_paco2_mmhg, 10.0, 120.0, "acid_base.initial_paco2_mmhg")?;
        check(p.albumin_g_dl, 0.5, 6.5, "acid_base.albumin_g_dl")?;
        check(p.albumin_ref_g_dl, 2.0, 5.5, "acid_base.albumin_ref_g_dl")?;
        check(p.va_l_min_btps, 0.0, 30.0, "acid_base.va_l_min_btps")?;
        check(p.vco2_stpd_l_min, 0.05, 1.5, "acid_base.vco2_stpd_l_min")?;
        check(
            p.copd_obstruction_fraction,
            0.0,
            0.9,
            "acid_base.copd_obstruction_fraction",
        )?;
        check(
            p.rta_hco3_loss_cl_replace_meq_l,
            0.0,
            20.0,
            "acid_base.rta_hco3_loss_cl_replace_meq_l",
        )?;
        check(
            p.retained_organic_anion_meq_l,
            0.0,
            30.0,
            "acid_base.retained_organic_anion_meq_l",
        )?;
        check(
            p.lactic_acid_challenge_mmol_l,
            0.0,
            25.0,
            "acid_base.lactic_acid_challenge_mmol_l",
        )?;
        check(
            p.sodium_lactate_infusion_mmol_l,
            0.0,
            25.0,
            "acid_base.sodium_lactate_infusion_mmol_l",
        )?;
        check(p.dka_ketoacid_mmol_l, 0.0, 30.0, "acid_base.dka_ketoacid_mmol_l")?;
        check(p.sepsis_lactate_drive, 0.0, 1.0, "acid_base.sepsis_lactate_drive")?;
        check(p.metformin_exposure, 0.0, 2.0, "acid_base.metformin_exposure")?;
        check_opt(p.metformin_start_min, 0.0, 10080.0, "acid_base.metformin_start_min")?;
        check_opt(
            p.egfr_override_ml_min_173m2,
            5.0,
            140.0,
            "acid_base.egfr_override_ml_min_173m2",
        )?;
        Ok(())
    }
}

#[derive(Debug, Clone, Copy)]
pub struct SystemicHomeostasisT2Context {
    pub is_male: bool,
    pub gfr_ml_min: f64,
    pub albumin_g_dl: f64,
    /// Relative eccrine sweat recruitment ceiling (1.0 when ageing disabled; Section A1.5).
    pub sweat_capacity_rel: f64,
    /// Circadian oscillator phase advance in minutes (0.0 when ageing disabled; Section A6).
    pub sleep_phase_advance_min: f64,
    /// Relative nocturnal melatonin amplitude (1.0 when ageing disabled; Section A6).
    pub sleep_mel_amp_rel: f64,
    /// Relative proximal/distal mucociliary velocity scale (1.0 when ageing disabled; Section A3).
    pub airway_mucociliary_vel_scale: f64,
}

#[derive(Debug, Clone)]
pub struct SystemicHomeostasisT2Output {
    pub active: bool,
    pub max_conservation_error: f64,
    pub json: Value,
}

/// Solve `HCO3(pH) + W_ref + beta*(pH - pH_ref) - SID = 0` via exact bisection.
fn solve_acid_base_equilibrium(
    ct_mmol_l: f64,
    sid_meq_l: f64,
    w_ref_meq_l: f64,
    ph_ref: f64,
    beta_noncarb: f64,
) -> (f64, f64, f64, f64) {
    let mut lo = 4.0_f64;
    let mut hi = 9.5_f64;
    for _ in 0..90 {
        let mid = 0.5 * (lo + hi);
        let r = 10.0_f64.powf(mid - PK_PRIME);
        let hco3 = ct_mmol_l * r / (1.0 + r);
        let w = w_ref_meq_l + beta_noncarb * (mid - ph_ref);
        if hco3 + w > sid_meq_l {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    let ph = 0.5 * (lo + hi);
    let r = 10.0_f64.powf(ph - PK_PRIME);
    let hco3 = ct_mmol_l * r / (1.0 + r);
    let co2_diss = ct_mmol_l / (1.0 + r);
    let paco2 = co2_diss / ALPHA_CO2;
    let ph_check = PK_PRIME + (hco3 / (ALPHA_CO2 * paco2)).log10();
    let hh_residual = (ph - ph_check).abs();
    (ph, hco3, paco2, hh_residual)
}

fn eval_heat_loss(input: &HeatLossInput, ctx: SystemicHomeostasisT2Context) -> (Value, f64) {
    eval_heat_loss_traced(input, ctx, None, None, None)
}

fn eval_heat_loss_traced(input: &HeatLossInput, ctx: SystemicHomeostasisT2Context,
    mut samples: Option<&mut drink::Samples>, source: Option<&drink::Trace>,
    mut exercise: Option<&mut HeatTrace>) -> (Value, f64) {
    if !input.physical_request() {
        return (json!({"active":false, "exchange": Balance::resting(ctx,input)}), 0.0);
    }

    let body_kg = if ctx.is_male { 75.0 } else { 63.0 };
    let c_body_j_per_c = body_kg * 0.92 * 3470.0; // 8% in the skin node // specific heat of body ~3.47 kJ/(kg*C)
    let ecf0_l = if ctx.is_male { 14.0 } else { 11.2 };
    let icf0_l = if ctx.is_male { 28.0 } else { 20.8 };
    // The segment challenge sets opening stocks. This local clock
    // subsequently owns all sweat, bleeding and urine transitions.
    let delta=input.renal_delta;
    let ecf0_l=ecf0_l-delta.plasma_ml/200.;
    let icf0_l=icf0_l-delta.water_ml/1000.+delta.plasma_ml/200.;
    let mut ecf_l = ecf0_l;
    let mut icf_l = icf0_l;
    let mut na_ecf_mmol = 140.0 * (ecf0_l+delta.plasma_ml/200.)-delta.na_mmol;
    let mut k_ecf_mmol = (4.0+delta.delta_k) * ecf0_l;
    let mut cl_ecf_mmol = 104.0 * ecf0_l;
    let na_init = na_ecf_mmol;
    let k_init = k_ecf_mmol;
    let cl_init = cl_ecf_mmol;

    // Apply instantaneous hypertonic / isotonic test perturbations cleanly
    let mut na_added_total = input.hypertonic_na_load_mmol;
    let mut k_added_total = 0.0_f64;
    let mut cl_added_total = input.hypertonic_na_load_mmol;
    na_ecf_mmol += input.hypertonic_na_load_mmol;
    cl_ecf_mmol += input.hypertonic_na_load_mmol;

    let iso_loss_l = input.isotonic_volume_loss_ml / 1000.0;
    let na_iso_lost = 140.0 * iso_loss_l;
    let k_iso_lost = 4.0 * iso_loss_l;
    let cl_iso_lost = 104.0 * iso_loss_l;
    ecf_l = (ecf_l - iso_loss_l).max(4.0);
    na_ecf_mmol = (na_ecf_mmol - na_iso_lost).max(0.0);
    k_ecf_mmol = (k_ecf_mmol - k_iso_lost).max(0.0);
    cl_ecf_mmol = (cl_ecf_mmol - cl_iso_lost).max(0.0);

    let mut balance = Balance::new(ctx, input);
    let mut tc = 37.0_f64;
    let diagnostics = input.pyrogenic_il6_pg_ml.is_some() || input.pyrogenic_il1b_tnf_01.is_some()
        || input.sepsis_severity_01.is_some() || input.antipyretic_block_01.is_some()
        || input.septic_shock_perfusion_collapse_01.is_some();
    let pyro_offset_c = pyrogenic_fever_setpoint_offset_c(
        input.pyrogenic_il6_pg_ml.unwrap_or_default(),
        input.pyrogenic_il1b_tnf_01.unwrap_or_default(),
        input.sepsis_severity_01.unwrap_or_default(),
        input.antipyretic_block_01.unwrap_or_default(),
    );
    let shock = input.septic_shock_perfusion_collapse_01.unwrap_or_default();
    // Smoothstep has zero slope at both endpoints. Blend heat fluxes, not
    // just setpoints, to preserve the old solver even during forced sweating.
    let shock_collapse = smoothstep(shock);
    let defence = smoothstep((pyro_offset_c + if input.shared_sweat.is_some() {
        input.fever_setpoint_offset_c
    } else { 0. }) / 0.25);
    let t_set = 37.0 + input.fever_setpoint_offset_c
        + pyro_offset_c.min((4.0 - input.fever_setpoint_offset_c).max(0.0))
        - 2.6 * shock_collapse;
    let mut q_sec = 0.0_f64;
    let mut film_ml = 0.0_f64;
    let mut secreted_cum_ml = 0.0_f64;
    let mut evaporated_cum_ml = 0.0_f64;
    let mut dripped_cum_ml = 0.0_f64;
    let mut na_sweat_lost_mmol = 0.0_f64;
    let mut k_sweat_lost_mmol = 0.0_f64;
    let mut cl_sweat_lost_mmol = 0.0_f64;
    let mut water_replaced_cum_ml = 0.0_f64;
    let mut heat_evap_removed_j = 0.0_f64;

    let t_end = input.elapsed_min;
    let mut withdrawn_l = 0.;
    let mut bleed_na = 0.;
    let mut bleed_k = 0.;
    let mut bleed_cl = 0.;

    let scheduled = !input.history.is_empty();
    let mut current = (scheduled || !input.posture_prefix.is_empty()).then(|| input.clone());
    let mut parcel = (0., 1.);
    let trace_grid = samples.as_ref().is_some_and(|s| s.sweat_deliveries.is_some());
    let fixed = trace_grid || exercise.as_ref().is_some_and(|t| t.fixed_grid);
    for (tick, step) in input.thermal_ticks(fixed).enumerate() {
        let thermal::ThermalTick { minute, dt, elapsed, posture, parcel_start } = step;
        let left_core = tc;
        if let Some(trace) = samples.as_deref_mut() {
            trace.push(&balance,water_replaced_cum_ml,na_added_total-input.hypertonic_na_load_mmol,k_added_total);
        }
        let mut oral=0.;
        if let Some(state) = current.as_mut() {
            if scheduled {
                oral = balance.skin_bed.interval(input, state, minute, dt);
            } else {
                state.posture = posture;
            }
        }
        let input=current.as_ref().unwrap_or(input);
        // A clipped observation consumes a fraction of the canonical
        // secretion parcel. Temperature, film and work advance only by dt.
        let secretion_dt = if trace_grid || input.shared_sweat.is_some() { 0.5 } else { dt };
        let preview_salt = (parcel_start && dt < secretion_dt).then(|| {
            let mut cell = thermal::Skin::default();
            cell.adaptation = balance.skin_bed.adaptation;
            cell.warm(tc, balance.skin, secretion_dt);
            cell.salt_fraction()
        });
        let thermal_w = balance.heat(input, dt, minute, tc);
        // Sweat secretion rate (either prescribed or thermoregulatory smoothstep controller)
        let q_sec_now = if !parcel_start {
            parcel.0
        } else if let Some(q_p) = input.prescribed_sweat_rate_ml_min {
            q_p
        } else if input.excess_metabolic_w + balance.sweat_drive <= 0.0 && tc <= t_set {
            0.0
        } else {
            let err = (tc - t_set).max(0.0);
            let q_target = 30.0 * ctx.sweat_capacity_rel.clamp(0.20, 1.50) * smoothstep(err / 1.5);
            q_sec += -(-secretion_dt / 4.0).exp_m1() * (q_target - q_sec);
            q_sec
        };

        let d_sec_ml = q_sec_now * dt;
        let (d_evap_ml,d_drip_ml,remaining)=balance.skin_bed.surface(input,d_sec_ml,dt);
        film_ml=remaining;

        secreted_cum_ml += d_sec_ml;
        evaporated_cum_ml += d_evap_ml;
        dripped_cum_ml += d_drip_ml;

        // Heat balance (evaporated water removes 2426.72 J/g; dripped sweat removes ZERO latent heat!)
        let d_evap_j = d_evap_ml * LATENT_HEAT_WATER_J_PER_G;
        heat_evap_removed_j += d_evap_j;
        let shivering_w = defence * 210.0 * ((t_set - tc) / 1.2).clamp(0.0, 1.0)
            * (1.0 - shock_collapse);
        let shock_cooling_w = 135.0 * shock_collapse
            * (1.0 - 0.18 * (37.0 - tc).clamp(0.0, 3.0) / 3.0);
        let dry_ref = 37.0 + defence * (t_set - 37.0) * (1.0 - shock_collapse)
            - 2.0 * shock_collapse;
        // With measured air exposure the regional bed has already
        // debited dry exchange from core via the skin. The lumped
        // compensator belongs only to the unspecified-air assay.
        let dry_loss_w = if input.air_temp_c.is_some() {
            0.
        } else {
            55.0 * (tc - dry_ref).max(0.0)
        };
        let net_j = 60.0 * (input.excess_metabolic_w + thermal_w + shivering_w - shock_cooling_w - dry_loss_w)
            * dt - d_evap_j;
        let unconstrained = tc + net_j / c_body_j_per_c;
        tc = unconstrained.clamp(30.0, 42.5);
        if tc != unconstrained { balance.bound(); }
        if input.daily.is_none() {
            let strain = balance.sample_strain(tc, input);
            if let Some(trace) = exercise.as_deref_mut() {
                trace.record(elapsed, strain);
            }
        }

        // Systemic water & electrolyte debit strictly from secreted sweat (salt stays on skin when water evaporates!)
        if parcel_start {
            parcel = (q_sec_now, preview_salt.unwrap_or_else(|| balance.skin_bed.salt_fraction()));
        }
        let salt = parcel.1;
        let (d_na, d_k, d_cl) = if let Some((prescribed, k)) = input.shared_sweat {
            let na = d_sec_ml * thermal::sweat_na_at_rate(q_sec_now, salt, prescribed) / 1000.;
            let k = d_sec_ml * k / 1000.;
            (na, k, na + k)
        } else {
            (d_sec_ml * input.sweat_na_mmol_l * salt / 1000.,
             d_sec_ml * input.sweat_k_mmol_l / 1000.,
             d_sec_ml * input.sweat_cl_mmol_l * salt / 1000.)
        };
        if let Some(skin) = samples.as_deref_mut().and_then(|s| s.sweat_deliveries.as_mut()) {
            // Exactly one receipt per canonical cell, including a cell
            // with several geometry changes. Hold its left-edge core.
            if let Some(cell) = skin.last_mut().filter(|_| !parcel_start) {
                cell.0 += d_sec_ml;
                cell.1 += d_na;
                cell.2 += d_k;
            } else {
                skin.push((d_sec_ml, d_na, d_k, (left_core - 37.).max(0.)));
            }
        }
        na_sweat_lost_mmol += d_na;
        k_sweat_lost_mmol += d_k;
        cl_sweat_lost_mmol += d_cl;

        let (d_repl_ml,d_repl_na,d_repl_k)=if let Some(src) = source {
            src.deliver(tick, &mut balance)
        }else if scheduled{
            let amount = balance.drink(oral,dt);
            if let Some(trace) = samples.as_deref_mut() {
                trace.deliveries.push(amount);
            }
            amount
        }else{
            let ml=balance.ingest(input,minute,dt);
            (ml,ml*input.replacement_na_mmol_l/1000.,ml*input.replacement_k_mmol_l/1000.)
        };
        let plasma_ml = balance.bleed(input, minute, dt);
        let fraction = plasma_ml / (1000. * ecf_l);
        withdrawn_l += plasma_ml / 1000.;
        bleed_na += fraction * na_ecf_mmol;
        bleed_k += fraction * k_ecf_mmol;
        bleed_cl += fraction * cl_ecf_mmol;
        let d_repl_cl = d_repl_na;
        water_replaced_cum_ml += d_repl_ml;
        na_added_total += d_repl_na;
        k_added_total += d_repl_k;
        cl_added_total += d_repl_cl;

        // Fast skin bed: capillaries replace the sweat secreted by
        // eccrine glands. This is a partition of the ECF debit above,
        // not a second whole-body water loss.
        balance.renal(input, dt, ecf_l, ecf0_l, na_ecf_mmol / ecf_l, d_repl_ml - d_sec_ml);
        // Reconstruct from cumulative boundaries to avoid integration drift.
        let tbw = ecf0_l + icf0_l - iso_loss_l - withdrawn_l +
            (water_replaced_cum_ml - secreted_cum_ml + Balance::W_BASE * elapsed - balance.skin_bed.restricted - balance.urine_ml) / 1000.0;
        ecf_l = (tbw - icf_l).max(4.0);
        na_ecf_mmol = (na_init + na_added_total - na_iso_lost - bleed_na - na_sweat_lost_mmol
            + Balance::NA_BASE * elapsed - balance.urine_na).max(0.0);
        if ecf_l == 4.0 || na_ecf_mmol == 0.0 { balance.bound(); }
        // Reconstruct K and Cl from the same boundary ledger as Na.
        // Avoid subtracting each small sweat parcel from a large stock.
        k_ecf_mmol = (k_init + k_added_total - k_iso_lost - bleed_k - k_sweat_lost_mmol).max(0.);
        cl_ecf_mmol = (cl_init + cl_added_total - cl_iso_lost - bleed_cl - cl_sweat_lost_mmol).max(0.);

        // A glucose clamp fixes concentration, not the extracellular
        // glucose amount. Solve the positive root at conserved water.
        // Fast glucose equilibration in a fifth of cell water.
        // Incremental osmotic K loss comes from the much larger cell
        // pool with counterions. ECF potassium is buffered by release.
        let glucose=5.+0.8*(input.glucose_mmol_l+balance.stress_glucose-5.)/0.93;
        let cell_osm=285.*icf0_l-2.*0.93*balance.urine_k;
        if cell_osm<=0. {balance.bound();break;}
        let goal=exchange::equilibrium_ecf(ecf_l+icf_l,na_ecf_mmol,cell_osm,glucose);
        // Preserve the existing 0.15 L/min effective water permeability.
        // Linearising the tonicity difference at equilibrium gives the
        // relaxation rate below. A fixed 5-minute cell time would silently
        // change permeability between body sizes and fluid states.
        let ic_goal = ecf_l + icf_l - goal;
        let rate = 0.15 / 285. * (2.*na_ecf_mmol / goal.powi(2)
            + cell_osm / ic_goal.powi(2));
        let shift = (goal - ecf_l) * -(-dt * rate).exp_m1();
        ecf_l += shift;
        icf_l -= shift;
        if scheduled && elapsed % 1440. == 0. {
            let snapshot=json!({"minute":elapsed,"plasma_ml":balance.plasma(),"tbw_l":ecf_l+icf_l,
                "na_mmol":na_ecf_mmol,"k_mmol":k_ecf_mmol,"sweat_na_factor":balance.skin_bed.salt_fraction(),
                "urine_ml":balance.urine_ml,"sweat_ml":secreted_cum_ml,"heat_hours":balance.skin_bed.adaptation});
            balance.skin_bed.snapshots.push(snapshot);
        }
    }

    let na_final_mmol_l = na_ecf_mmol / ecf_l;
    let k_final_mmol_l = k_ecf_mmol / ecf_l;
    let glucose_mmol_l = input.glucose_mmol_l;
    let urea_mmol_l = 5.0_f64;
    let eff_tonicity_mosm_l = 2.0 * na_final_mmol_l + glucose_mmol_l;
    let plasma_osmolarity_mosm_l = eff_tonicity_mosm_l + urea_mmol_l;
    let osm_excess = (plasma_osmolarity_mosm_l - 284.3).max(0.0); // Hughes 2018 PMID 29344350
    let vol_deficit_frac = ((ecf0_l - ecf_l) / ecf0_l).max(0.0);

    let adh_drive = (hill(osm_excess, 8.0) + hill(vol_deficit_frac, 0.10)).clamp(0.0, 1.0);
    let adh_eff = if input.adh_effector_enabled {
        adh_drive
    } else {
        0.0
    };
    let p_renal0 = 90.0_f64;
    let p_renal = (p_renal0 - input.renal_perfusion_drop_mmhg).max(30.0);
    let p_floor = 45.0_f64;
    let gfr_eff = ctx.gfr_ml_min
        * (hill((p_renal - p_floor).max(0.0), 18.0) / hill(p_renal0 - p_floor, 18.0));
    let base_urine_ml_min = 1.15 * (gfr_eff / ctx.gfr_ml_min.max(1.0));
    let urine_rate_ml_min = if t_end > 0.0 { balance.urine_ml / t_end }
        else { base_urine_ml_min * (1.0 - 0.72 * adh_eff) };

    if let Some(trace) = samples {
        trace.push(&balance,water_replaced_cum_ml,na_added_total-input.hypertonic_na_load_mmol,k_added_total);
    }
    // Exact conservation residuals
    let surface_water_res = (evaporated_cum_ml + dripped_cum_ml + film_ml - secreted_cum_ml).abs();
    let tbw_res = ((ecf_l + icf_l) * 1000.0 + secreted_cum_ml + input.isotonic_volume_loss_ml + withdrawn_l * 1000.
        - ((ecf0_l + icf0_l) * 1000.0 + water_replaced_cum_ml + (Balance::W_BASE * t_end - balance.skin_bed.restricted - balance.urine_ml)))
        .abs();
    let na_res = (na_ecf_mmol + na_sweat_lost_mmol + na_iso_lost + bleed_na - (na_init + na_added_total + (Balance::NA_BASE * t_end - balance.urine_na))).abs();
    let k_res = (k_ecf_mmol + k_sweat_lost_mmol + k_iso_lost + bleed_k - (k_init + k_added_total)).abs();
    let cl_res = (cl_ecf_mmol + cl_sweat_lost_mmol + cl_iso_lost + bleed_cl - (cl_init + cl_added_total)).abs();
    let fraction = |duration: Option<f64>| duration.map_or(1., |d| (t_end/d).min(1.));
    let bed=&balance.skin_bed;
    let oral_expected=if scheduled{bed.oral[0]}else{input.fluid_replacement_ml*fraction(input.drink_duration_min)};
    let oral_na=if scheduled{(bed.oral[1]-bed.gut_na-(na_added_total-input.hypertonic_na_load_mmol)).abs()}else{0.};
    let oral_k=if scheduled{(bed.oral[2]-bed.gut_k-k_added_total).abs()}else{0.};
    let oral_res = (oral_expected
        - water_replaced_cum_ml - balance.gut_ml).abs();
    let blood_res = (input.whole_blood_loss_ml * fraction(input.bleed_duration_min) - withdrawn_l * 1000. - balance.rbc_lost).abs();
    let max_err = surface_water_res.max(oral_res).max(blood_res).max(oral_na).max(oral_k)
        .max(tbw_res)
        .max(na_res)
        .max(k_res)
        .max(cl_res);

    let thermo_state = if shock_collapse > 0.0 && tc < 36.0 {
        "hypothermic_septic_shock"
    } else if tc < 36.0 {
        "hypothermia"
    } else if tc >= 38.0 {
        "febrile"
    } else {
        "normothermia"
    };

    let mut json = json!({
        "active": true,
        "exchange": balance.output(input),
        "core_temp_c": round4(tc),
        "secreted_sweat_ml": round4(secreted_cum_ml),
        "evaporated_sweat_ml": round4(evaporated_cum_ml),
        "dripped_sweat_ml": round4(dripped_cum_ml),
        "retained_surface_film_ml": round4(film_ml),
        "evaporative_heat_removed_j": round4(heat_evap_removed_j),
        "sweat_na_lost_mmol": round6(na_sweat_lost_mmol),
        "sweat_k_lost_mmol": round6(k_sweat_lost_mmol),
        "sweat_cl_lost_mmol": round6(cl_sweat_lost_mmol),
        "ecf_volume_l": round4(ecf_l),
        "icf_volume_l": round4(icf_l),
        "plasma_na_mmol_l": round4(na_final_mmol_l),
        "plasma_k_mmol_l": round4(k_final_mmol_l),
        "plasma_osmolarity_est_mosm_l": round4(plasma_osmolarity_mosm_l),
        "effective_tonicity_mosm_l": round4(eff_tonicity_mosm_l),
        "adh_drive": round6(adh_drive),
        "adh_effector_applied": round6(adh_eff),
        "gfr_screening_ml_min": round4(gfr_eff),
        "urine_rate_ml_min": round4(urine_rate_ml_min),
        "conservation": {
            "surface_water_residual_ml": surface_water_res,
            "tbw_residual_ml": tbw_res,
            "na_residual_mmol": na_res,
            "k_residual_mmol": k_res,
            "cl_residual_mmol": cl_res,
        }
    });
    let vi=1000.*ecf_l - balance.plasma();
    json["exchange"]["interstitial_ml"]=json!(vi);
    if vi <= 0. || balance.plasma() <= 0. || !vi.is_finite() || balance.invalid_stocks {
        json["conservation"]["invalid_compartment"] = Value::Null;
    }
    if input.drink_duration_min.is_some() || input.bleed_duration_min.is_some() {
        json["exchange"]["absorbed_water_ml"] = json!(water_replaced_cum_ml);
        json["exchange"]["plasma_withdrawn_ml"] = json!(withdrawn_l * 1000.);
        json["exchange"]["na_withdrawn_mmol"] = json!(bleed_na);
        json["conservation"]["oral_residual_ml"] = json!(oral_res);
        json["conservation"]["withdrawal_residual_ml"] = json!(blood_res);
        json["conservation"]["whole_water_residual_ml"] =
            json!(tbw_res + oral_res + blood_res);
        json["conservation"]["whole_na_residual_mmol"] =
            json!(na_res + oral_res * input.replacement_na_mmol_l / 1000.);
    }
    if scheduled {
        json["exchange"]["absorbed_water_ml"]=json!(water_replaced_cum_ml);
        json["conservation"]["oral_residual_ml"]=json!(oral_res);
        json["conservation"]["oral_na_residual_mmol"]=json!(oral_na);
        json["conservation"]["oral_k_residual_mmol"]=json!(oral_k);
    }
    if diagnostics {
        json["effective_setpoint_c"] = json!(round4(t_set));
        json["pyrogenic_fever_setpoint_offset_c"] = json!(round4(pyro_offset_c));
        json["thermoregulatory_state"] = json!(thermo_state);
        json["pyrogenic_pmids"] = json!(PYROGENIC_PMIDS);
    }
    (json, max_err)
}

fn eval_sleep_clock(input: &SleepClockInput, ctx: SystemicHomeostasisT2Context) -> (Value, f64) {
    if !input.enabled {
        return (json!({ "active": false }), 0.0);
    }

    let tau_wake = 16.0 * 60.0; // Borbély 1982 (~16 h)
    let tau_sleep = 5.0 * 60.0; // (~5 h)
    let tau_a1 = 180.0; // min A1 receptor binding proxy lag
    let tau_car = 35.0; // min cortisol awakening response peak (Stalder 2016: 30-45 min)

    let mut hs = 0.25_f64;
    let mut a1 = 0.25_f64;
    let mut abeta_sol = 1.0_f64; // relative soluble CSF Aβ units (1.0 = rested reference)
    let mut abeta_dep = 0.0_f64;
    let p0_abeta = 0.002_f64;
    let k_clear_abeta = 0.002_f64;

    let mut awake_sbp_sum = 0.0_f64;
    let mut awake_min = 0.0_f64;
    let mut sleep_sbp_sum = 0.0_f64;
    let mut sleep_min = 0.0_f64;
    let mut mel_auc = 0.0_f64;
    let mut car_auc = 0.0_f64;
    let mut endog_cort_auc = 0.0_f64;
    let mut exog_steroid_auc = 0.0_f64;
    let mut chrono_drug = 0.0_f64;
    let mut chrono_drug_auc = 0.0_f64;
    let mut chrono_dosed = false;

    let sbp_awake_base = if ctx.is_male { 122.0 } else { 116.0 };
    let t_end = input.elapsed_min;
    // Exact event breakpoints: split chronopharmacology dose boundary & sleep window edges cleanly
    // so fractional dose times (e.g. 60.25 min) integrate strictly over post-dose time with zero
    // step-quantisation error and monotone non-decreasing AUC!
    let mut bps = vec![0.0_f64, t_end];
    if input.chrono_dose_time_min > 0.0 && input.chrono_dose_time_min < t_end {
        bps.push(input.chrono_dose_time_min);
    }
    if let Some(sw_s) = input.sleep_window_start_min {
        if input.sleep_window_duration_min > 0.0 {
            let sw_e = sw_s + input.sleep_window_duration_min;
            if sw_s > 0.0 && sw_s < t_end {
                bps.push(sw_s);
            }
            if sw_e > 0.0 && sw_e < t_end {
                bps.push(sw_e);
            }
        }
    }
    bps.sort_by(|a, b| a.total_cmp(b));
    bps.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);

    let mut hs_end_wake = hs;
    let mut peak_hs = hs;
    let mut peak_a1 = a1;
    let mut peak_mel = 0.0_f64;
    let mut peak_car = 0.0_f64;
    let mut end_phi_rad = 0.0_f64;

    const DT_SLEEP: f64 = 1.0;
    for seg_win in bps.windows(2) {
        let seg_start = seg_win[0];
        let seg_end = seg_win[1];
        let seg_len = seg_end - seg_start;
        if seg_len <= 0.0 {
            continue;
        }
        // Apply chronopharmacology dose strictly at the exact dose boundary when positive post-dose time exists
        if !chrono_dosed && seg_start + 1e-12 >= input.chrono_dose_time_min {
            chrono_drug += 100.0;
            chrono_dosed = true;
        }
        let full_steps = (seg_len / DT_SLEEP).floor() as usize;
        let rem_dt = seg_len - (full_steps as f64) * DT_SLEEP;
        let total_steps = full_steps + usize::from(rem_dt > 1e-12);

        for step_idx in 0..total_steps {
            let t0 = seg_start + (step_idx as f64) * DT_SLEEP;
            let dt = if step_idx < full_steps {
                DT_SLEEP
            } else {
                rem_dt
            };
            if dt <= 0.0 {
                continue;
            }
            let t_rel = t0 + 0.5 * dt;
        let t_abs = input.start_time_min + t_rel;
        // Strict 24 h periodic circadian phase (midnight NEVER resets Hs!)
        let phi = 2.0 * std::f64::consts::PI * ((t_abs + ctx.sleep_phase_advance_min) / 1440.0);
        end_phi_rad = phi.rem_euclid(2.0 * std::f64::consts::PI);

        // Sleep opportunity window (relative to start_time_min)
        let (in_sleep_opp, woke_elapsed) = if let Some(sw_s) = input.sleep_window_start_min {
            let sw_e = sw_s + input.sleep_window_duration_min;
            let in_win = input.sleep_window_duration_min > 0.0 && t_rel >= sw_s && t_rel < sw_e;
            let woke = if input.sleep_window_duration_min > 0.0
                && input.sleep_restriction_fraction < 1.0
                && t_rel >= sw_e
            {
                Some(t_rel - sw_e)
            } else {
                None
            };
            (in_win, woke)
        } else {
            (false, None)
        };

        let d_sleep = if in_sleep_opp {
            (1.0 - input.sleep_restriction_fraction).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let d_ref_sleep = if in_sleep_opp { 1.0 } else { 0.0 };
        let wake_excess = (d_ref_sleep - d_sleep).max(0.0);

        // Homeostatic pressure Hs & A1 adenosine receptor proxy (continuous, never resets at midnight)
        let d_hs = (1.0 - d_sleep) * (1.0 - hs) / tau_wake - d_sleep * hs / tau_sleep;
        hs = (hs + d_hs * dt).clamp(0.0, 1.0);
        a1 += -(-dt / tau_a1).exp_m1() * (hs - a1);
        peak_hs = peak_hs.max(hs);
        peak_a1 = peak_a1.max(a1);
        if !in_sleep_opp {
            hs_end_wake = hs;
        }

        // Melatonin (nocturnal peak around phi=0.5*pi -> ~03:00 when start=23:00; smooth positive lobe)
        let noct_lobe = (0.5 * (1.0 + (phi - 0.5).cos())).powi(3);
        let light_supp = (input.light_exposure * input.light_sensitivity).clamp(0.0, 0.95);
        let mel_pg_ml = 65.0 * ctx.sleep_mel_amp_rel.clamp(0.20, 1.50) * noct_lobe * (1.0 - light_supp);
        peak_mel = peak_mel.max(mel_pg_ml);
        mel_auc += mel_pg_ml * dt;

        // Endogenous cortisol (unit-mean circadian multiplier) + bona fide awakening CAR pulse
        // Exogenous steroid is NEVER multiplied by circadian amplitude!
        let circ_mult = 1.0 + 0.45 * (phi - 2.0).cos();
        let endog_cort = 240.0 * circ_mult;
        let car_pulse = if let Some(tw) = woke_elapsed {
            let x = tw / tau_car;
            160.0 * x * (1.0 - x).exp() * (1.0 - input.sleep_restriction_fraction)
        } else {
            0.0
        };
        peak_car = peak_car.max(car_pulse);
        car_auc += car_pulse * dt;
        endog_cort_auc += (endog_cort + car_pulse) * dt;
        exog_steroid_auc += input.exogenous_steroid_nmol_l * dt;

        // Nocturnal BP dipping (15% nominal when unclamped & sleeping; 0% when clamped)
        let dip_factor = if input.autonomic_bp_clamp {
            0.0
        } else {
            0.15 * d_sleep
        };
        let sbp_now = sbp_awake_base * (1.0 - dip_factor);
        if d_sleep > 0.5 {
            sleep_sbp_sum += sbp_now * dt;
            sleep_min += dt;
        } else {
            awake_sbp_sum += sbp_now * dt;
            awake_min += dt;
        }

        // Compound-specific chronopharmacology tracer (100 unit dose applied strictly at exact
        // chrono_dose_time_min boundary above; integrated with exact analytical exponential integral)
        if chrono_drug > 0.0 {
            let k_cl_chrono = (0.005 * (1.0 + input.chrono_clearance_amplitude * phi.cos())).max(1e-12);
            let exp_term = -(-k_cl_chrono * dt).exp_m1();
            let auc_step = if k_cl_chrono * dt > 1e-9 {
                chrono_drug * exp_term / k_cl_chrono
            } else {
                chrono_drug * dt * (1.0 - 0.5 * k_cl_chrono * dt)
            };
            chrono_drug -= chrono_drug * exp_term;
            chrono_drug_auc += auc_step;
        }

        // Soluble CSF Aβ vs separate long-term deposition (Lucey 2018 guardrail!)
        let prod_ab = p0_abeta * (1.0 + input.abeta_wake_production_gain * wake_excess);
        let k_tot_ab = k_clear_abeta + input.abeta_deposition_rate_per_min;
        let ab_out = moved(abeta_sol, k_tot_ab, dt);
        let ab_to_dep = if k_tot_ab > 0.0 {
            ab_out * (input.abeta_deposition_rate_per_min / k_tot_ab)
        } else {
            0.0
        };
        abeta_sol = (abeta_sol + prod_ab * dt - ab_out).max(0.0);
        abeta_dep += ab_to_dep;
        }
    }

    let nocturnal_dip_pct: Option<f64> = if sleep_min > 0.0 && awake_min > 0.0 {
        let m_sl = sleep_sbp_sum / sleep_min;
        let m_aw = awake_sbp_sum / awake_min;
        Some(100.0 * (1.0 - m_sl / m_aw))
    } else {
        None
    };

    let json = json!({
        "active": true,
        "circadian_phase_end_rad": round6(end_phi_rad),
        "homeostatic_pressure_hs": round6(hs),
        "peak_homeostatic_pressure_hs": round6(peak_hs),
        "end_wake_pressure_hs": round6(hs_end_wake),
        "adenosine_a1_binding_proxy": round6(a1),
        "peak_adenosine_a1_binding_proxy": round6(peak_a1),
        "melatonin_peak_pg_ml": round4(peak_mel),
        "melatonin_auc_pg_min_ml": round4(mel_auc),
        "cortisol_awakening_pulse_peak_nmol_l": round4(peak_car),
        "cortisol_awakening_pulse_auc": round4(car_auc),
        "endogenous_cortisol_auc": round4(endog_cort_auc),
        "exogenous_steroid_auc": round4(exog_steroid_auc),
        "nocturnal_sbp_dip_pct": nocturnal_dip_pct.map(round4),
        "sleep_window_observed_min": round4(sleep_min),
        "awake_window_observed_min": round4(awake_min),
        "chronopharmacology_tracer_auc": round4(chrono_drug_auc),
        "abeta_soluble_relative_units": round6(abeta_sol),
        "abeta_deposited_increment_units": round6(abeta_dep),
        "alzheimer_diagnosis": Value::Null,
        "amyloid_guardrail_note": "Acute soluble CSF Abeta production changes (Lucey 2018 PMID 29220873) are strictly separated from long-term plaque deposition (k_dep=0 by default) and never infer cognitive decline or Alzheimer diagnosis."
    });
    (json, 0.0)
}

fn eval_airway_clearance(input: &AirwayClearanceInput, ctx: SystemicHomeostasisT2Context) -> (Value, f64) {
    if !input.enabled {
        return (json!({ "active": false }), 0.0);
    }

    let ve_l_min = if ctx.is_male { 6.5 } else { 5.4 };
    // Regional deposition fractions (illustrative aerosol/device vector summing <= 1)
    let f_extra = 0.22_f64;
    let f_prox = 0.24_f64;
    let f_dist = 0.18_f64;
    let f_alv = 0.16_f64;
    let f_exh = 1.0 - (f_extra + f_prox + f_dist + f_alv);

    let mut m_extra_u = input.device_emitted_dose_ug * f_extra;
    let mut m_prox_u = input.initial_proximal_ug + input.device_emitted_dose_ug * f_prox;
    let mut m_dist_u = input.initial_distal_ug + input.device_emitted_dose_ug * f_dist;
    let mut m_alv_u = input.initial_alveolar_ug + input.device_emitted_dose_ug * f_alv;

    let mut m_prox_d = 0.0_f64;
    let mut m_dist_d = 0.0_f64;
    let mut m_alv_d = 0.0_f64;

    let mut m_exhaled = input.device_emitted_dose_ug * f_exh;
    let mut m_swallowed = 0.0_f64;
    let mut m_expectorated = 0.0_f64;
    let mut m_absorbed_pulm = 0.0_f64;
    let mut m_alv_macro = 0.0_f64;

    let init_total_ug = input.device_emitted_dose_ug
        + input.initial_proximal_ug
        + input.initial_distal_ug
        + input.initial_alveolar_ug;
    let mut ambient_inhaled_cum_ug = 0.0_f64;

    // Mucus velocity (Morgan 2004 PMID 15083747 ~10.7 mm/min tracheal young, declining with solids/COPD)
    let hydration_gate = (1.0 / (1.0 + ((input.mucus_solids_pct - 2.5).max(0.0) / 3.0).powi(2)))
        .clamp(0.05, 1.0);
    let muco_age = ctx.airway_mucociliary_vel_scale.clamp(0.20, 1.50);
    let ciliary_function = input.ciliary_function * input.oda_propulsion;
    let v_prox_mm_min =
        9.0 * muco_age * ciliary_function * hydration_gate * (1.0 - input.plug_fraction);
    let v_dist_mm_min =
        3.0 * muco_age * ciliary_function * hydration_gate * (1.0 - input.plug_fraction);
    let l_prox_mm = 150.0_f64;
    let l_dist_mm = 120.0_f64;
    let k_move_prox = v_prox_mm_min / l_prox_mm; // /min
    let k_move_dist = v_dist_mm_min / l_dist_mm; // /min
    let k_dis = 0.04 * input.dissolution_rate_scale;
    let k_abs = 0.06 * input.pulmonary_absorption_scale;
    let k_extra_swallow = 0.12_f64;

    let t_end = input.elapsed_min;
    let t_cough_s = input.cough_start_min.unwrap_or(0.0);
    let t_cough_e = t_cough_s + 5.0; // finite 5-min cough bout

    let mut bps = vec![0.0_f64, t_end];
    if t_cough_s > 0.0 && t_cough_s < t_end {
        bps.push(t_cough_s);
    }
    if t_cough_e > 0.0 && t_cough_e < t_end {
        bps.push(t_cough_e);
    }
    bps.sort_by(|a, b| a.total_cmp(b));
    bps.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);

    let initial_deposited_resp = m_prox_u + m_dist_u + m_alv_u;
    let mut t50_min: Option<f64> = None;

    let mut cur_t = 0.0_f64;
    for &next_t in bps.iter().skip(1) {
        let seg = next_t - cur_t;
        if seg <= 0.0 {
            continue;
        }
        let in_cough =
            input.cough_strength > 0.0 && cur_t + 1e-12 >= t_cough_s && next_t - 1e-12 <= t_cough_e;
        let k_cough_prox = if in_cough {
            0.22 * input.cough_strength
        } else {
            0.0
        };
        let k_cough_dist = if in_cough {
            0.04 * input.cough_strength
        } else {
            0.0
        };

        let steps = ((seg / 0.25).ceil() as usize).max(1);
        let dt = seg / (steps as f64);
        for _ in 0..steps {
            // Ambient inhalation stream
            if input.ambient_pm_ug_m3 > 0.0 {
                let dm_in = input.ambient_pm_ug_m3 * (ve_l_min / 1000.0) * dt;
                ambient_inhaled_cum_ug += dm_in;
                m_extra_u += dm_in * f_extra;
                m_prox_u += dm_in * f_prox;
                m_dist_u += dm_in * f_dist;
                m_alv_u += dm_in * f_alv;
                m_exhaled += dm_in * f_exh;
            }

            // Extrathoracic swallowed
            let ex_sw = moved(m_extra_u, k_extra_swallow, dt);
            m_extra_u -= ex_sw;
            m_swallowed += ex_sw;

            // Distal conducting: competing hazards (mucociliary + cough to proximal vs dissolution)
            let k_du = k_move_dist + k_cough_dist + k_dis;
            let du_out = moved(m_dist_u, k_du, dt);
            let (du_to_prox, du_to_dis) = if k_du > 0.0 {
                (
                    du_out * ((k_move_dist + k_cough_dist) / k_du),
                    du_out * (k_dis / k_du),
                )
            } else {
                (0.0, 0.0)
            };
            let k_dd = k_move_dist + k_cough_dist + k_abs;
            let dd_out = moved(m_dist_d, k_dd, dt);
            let (dd_to_prox, dd_abs) = if k_dd > 0.0 {
                (
                    dd_out * ((k_move_dist + k_cough_dist) / k_dd),
                    dd_out * (k_abs / k_dd),
                )
            } else {
                (0.0, 0.0)
            };

            // Proximal conducting: competing hazards (mucociliary + cough to pharynx vs dissolution/absorption)
            let k_pu = k_move_prox + k_cough_prox + k_dis;
            let pu_out = moved(m_prox_u, k_pu, dt);
            let (pu_clear, pu_to_dis) = if k_pu > 0.0 {
                (
                    pu_out * ((k_move_prox + k_cough_prox) / k_pu),
                    pu_out * (k_dis / k_pu),
                )
            } else {
                (0.0, 0.0)
            };
            let k_pd = k_move_prox + k_cough_prox + k_abs;
            let pd_out = moved(m_prox_d, k_pd, dt);
            let (pd_clear, pd_abs) = if k_pd > 0.0 {
                (
                    pd_out * ((k_move_prox + k_cough_prox) / k_pd),
                    pd_out * (k_abs / k_pd),
                )
            } else {
                (0.0, 0.0)
            };

            // Alveolar: STRICTLY ZERO ciliary or cough flux! Only dissolution/absorption (when enabled) or slow macrophage
            let au_dis = moved(m_alv_u, k_dis, dt);
            let ad_abs = moved(m_alv_d, k_abs, dt);

            // Commit conservatively
            m_dist_u = (m_dist_u - du_out).max(0.0);
            m_dist_d = (m_dist_d + du_to_dis - dd_out).max(0.0);
            m_prox_u = (m_prox_u + du_to_prox - pu_out).max(0.0);
            m_prox_d = (m_prox_d + dd_to_prox + pu_to_dis - pd_out).max(0.0);
            m_alv_u = (m_alv_u - au_dis).max(0.0);
            m_alv_d = (m_alv_d + au_dis - ad_abs).max(0.0);

            let supraglottic = pu_clear + pd_clear;
            m_swallowed += supraglottic * input.swallowed_fraction;
            m_expectorated += supraglottic * (1.0 - input.swallowed_fraction);
            m_absorbed_pulm += dd_abs + pd_abs + ad_abs;
            let _ = &mut m_alv_macro;

            cur_t += dt;
            if t50_min.is_none() && initial_deposited_resp > 0.0 {
                let retained_resp = m_prox_u + m_prox_d + m_dist_u + m_dist_d + m_alv_u + m_alv_d;
                if retained_resp <= 0.5 * initial_deposited_resp {
                    t50_min = Some(cur_t);
                }
            }
        }
    }

    let retained_conducting = m_prox_u + m_prox_d + m_dist_u + m_dist_d;
    let retained_alveolar = m_alv_u + m_alv_d;
    let total_accounted = m_extra_u
        + retained_conducting
        + retained_alveolar
        + m_exhaled
        + m_swallowed
        + m_expectorated
        + m_absorbed_pulm
        + m_alv_macro;
    let mass_res = (total_accounted - (init_total_ug + ambient_inhaled_cum_ug)).abs();

    // Systemic bioavailable mass: pulmonary uptake bypasses GI first pass (1.0x), swallowed undergoes first-pass!
    let systemic_from_pulmonary_ug = m_absorbed_pulm;
    let systemic_from_swallowed_ug = m_swallowed * (1.0 - input.gi_first_pass_extraction);
    let total_systemic_bioavailable_ug = systemic_from_pulmonary_ug + systemic_from_swallowed_ug;

    let json = json!({
        "active": true,
        "proximal_mucus_velocity_mm_min": round4(v_prox_mm_min),
        "distal_mucus_velocity_mm_min": round4(v_dist_mm_min),
        "retained_extrathoracic_ug": round6(m_extra_u),
        "retained_conducting_ug": round6(retained_conducting),
        "retained_alveolar_ug": round6(retained_alveolar),
        "exhaled_ug": round6(m_exhaled),
        "swallowed_ug": round6(m_swallowed),
        "expectorated_ug": round6(m_expectorated),
        "absorbed_pulmonary_ug": round6(m_absorbed_pulm),
        "systemic_from_pulmonary_ug": round6(systemic_from_pulmonary_ug),
        "systemic_from_swallowed_ug": round6(systemic_from_swallowed_ug),
        "total_systemic_bioavailable_ug": round6(total_systemic_bioavailable_ug),
        "respiratory_t50_min": t50_min.map(round4),
        "respiratory_t50_censored": t50_min.is_none() && initial_deposited_resp > 0.0,
        "conservation": {
            "total_input_ug": round6(init_total_ug + ambient_inhaled_cum_ug),
            "mass_residual_ug": mass_res,
        }
    });
    (json, mass_res)
}

fn eval_acid_base(input: &AcidBaseInput, ctx: SystemicHomeostasisT2Context) -> (Value, f64) {
    if !input.enabled {
        return (json!({ "active": false }), 0.0);
    }

    let v_eff_l = if ctx.is_male { 15.0 } else { 12.5 };
    let beta_noncarb = 15.0_f64; // mEq/(L*pH) lumped non-carbonate blood + exchangeable buffer

    // Initial measured chemistry anchor (NEVER re-zeroed during integration!)
    let ph0 = PK_PRIME
        + (input.initial_hco3_mmol_l / (ALPHA_CO2 * input.initial_paco2_mmhg)).log10();
    let ct0 = input.initial_hco3_mmol_l + ALPHA_CO2 * input.initial_paco2_mmhg;
    let sid0 = input.initial_na_mmol_l + input.initial_k_mmol_l - input.initial_cl_mmol_l;
    let w_ref = sid0 - input.initial_hco3_mmol_l;

    let egfr_idx = input
        .egfr_override_ml_min_173m2
        .unwrap_or(ctx.gfr_ml_min);
    let t_end = input.elapsed_min;
    let t_met = input.metformin_start_min.unwrap_or(0.0);

    // Effective VA (COPD fixed obstruction is NEVER removed by naloxone!)
    let va_eff = input.va_l_min_btps * (1.0 - input.copd_obstruction_fraction);
    let _naloxone = input.naloxone_applied;

    // Strong ion state (mmol/L)
    let mut na = input.initial_na_mmol_l + input.sodium_lactate_infusion_mmol_l;
    let k = input.initial_k_mmol_l;
    let mut cl = input.initial_cl_mmol_l + input.rta_hco3_loss_cl_replace_meq_l;
    let mut lactate =
        input.lactic_acid_challenge_mmol_l + input.sodium_lactate_infusion_mmol_l;
    let ketoanions = input.dka_ketoacid_mmol_l;
    let other_strong_anions = input.retained_organic_anion_meq_l;

    // Exchangeable inorganic carbon pool N_C (mmol); RTA bicarbonate loss removes inorganic carbon too!
    let mut n_c = ((ct0 - input.rta_hco3_loss_cl_replace_meq_l).max(2.0)) * v_eff_l;
    let mut renal_hco3_ret_meq_l = 0.0_f64;

    let mut bps = vec![0.0_f64, t_end];
    if t_met > 0.0 && t_met < t_end {
        bps.push(t_met);
    }
    bps.sort_by(|a, b| a.total_cmp(b));
    bps.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);

    let mut cur_t = 0.0_f64;

    // Initial solve at t=0 so instant zero-duration fixtures (P1, P3, P4) compute exact equilibrium!
    let sid_init = na + k - cl - lactate - ketoanions - other_strong_anions;
    let (mut ph, mut hco3, mut paco2, mut hh_res) =
        solve_acid_base_equilibrium(n_c / v_eff_l, sid_init, w_ref, ph0, beta_noncarb);

    for &next_t in bps.iter().skip(1) {
        let seg = next_t - cur_t;
        if seg <= 0.0 {
            continue;
        }
        let met_active = cur_t + 1e-12 >= t_met;
        let steps = ((seg / 0.5).ceil() as usize).max(1);
        let dt = seg / (steps as f64);
        for _ in 0..steps {
            // Sepsis hyperlactatemia + metformin*low-eGFR accumulation (strictly causal after t_met!)
            let sepsis_lac_rate = 0.025 * input.sepsis_lactate_drive;
            let ckd_met_factor = hill((35.0 - egfr_idx).max(0.0), 12.0);
            let met_lac_rate = if met_active && input.metformin_exposure > 0.0 {
                0.002 * input.metformin_exposure + 0.045 * input.metformin_exposure * ckd_met_factor
            } else {
                0.0
            };
            let lac_clear = moved(
                (lactate - input.lactic_acid_challenge_mmol_l - input.sodium_lactate_infusion_mmol_l)
                    .max(0.0),
                0.004 * (1.0 - 0.5 * input.sepsis_lactate_drive),
                dt,
            );
            lactate = (lactate + (sepsis_lac_rate + met_lac_rate) * dt - lac_clear).max(0.0);

            // Chronic renal compensation for respiratory acidosis (slow ~36 h time constant, lowers Cl- / raises SID)
            if input.renal_adaptation_enabled && paco2 > 42.0 {
                let target_comp = 0.48 * (paco2 - 40.0).min(35.0) * (egfr_idx / 90.0).clamp(0.1, 1.0);
                let d_comp = -(-dt / 1440.0).exp_m1() * (target_comp - renal_hco3_ret_meq_l);
                renal_hco3_ret_meq_l = (renal_hco3_ret_meq_l + d_comp).max(0.0);
                cl = (cl - d_comp).max(60.0);
            }

            // Inorganic carbon mass balance (NEVER divides by VA at apnoea!)
            let co2_prod_mmol_min = input.vco2_stpd_l_min / MOLAR_VOL_STPD_L_MMOL;
            let co2_elim_mmol_min = va_eff * paco2 / (863.0 * MOLAR_VOL_STPD_L_MMOL);
            n_c = (n_c + (co2_prod_mmol_min - co2_elim_mmol_min) * dt).max(1.0);

            let sid_now = na + k - cl - lactate - ketoanions - other_strong_anions;
            let (ph_n, hco3_n, paco2_n, hh_n) =
                solve_acid_base_equilibrium(n_c / v_eff_l, sid_now, w_ref, ph0, beta_noncarb);
            ph = ph_n;
            hco3 = hco3_n;
            paco2 = paco2_n;
            hh_res = hh_n;
            let _ = &mut na;
        }
        cur_t = next_t;
    }

    let ct_final = n_c / v_eff_l;
    let carbon_closure_res = (ct_final - (hco3 + ALPHA_CO2 * paco2)).abs();
    let sid_final = na + k - cl - lactate - ketoanions - other_strong_anions;
    let ag_no_k = na - (cl + hco3);
    let ag_with_k = ag_no_k + k;
    // Figge 1998 PMID 9824071 reporting convention ONLY (never alters physical pH!)
    let ag_adj = ag_no_k + 2.5 * (input.albumin_ref_g_dl - input.albumin_g_dl);
    let winter_expected_paco2 = 1.5 * hco3 + 8.0;
    let max_err = hh_res.max(carbon_closure_res);

    let json = json!({
        "active": true,
        "ph": round6(ph),
        "paco2_mmhg": round4(paco2),
        "hco3_mmol_l": round4(hco3),
        "total_co2_ct_mmol_l": round4(ct_final),
        "inorganic_carbon_pool_mmol": round4(n_c),
        "sid_meq_l": round4(sid_final),
        "na_mmol_l": round4(na),
        "k_mmol_l": round4(k),
        "cl_mmol_l": round4(cl),
        "lactate_mmol_l": round4(lactate),
        "ketoanions_mmol_l": round4(ketoanions),
        "other_strong_anions_meq_l": round4(other_strong_anions),
        "ag_no_k_meq_l": round4(ag_no_k),
        "ag_with_k_meq_l": round4(ag_with_k),
        "ag_albumin_adjusted_meq_l": round4(ag_adj),
        "albumin_g_dl": round4(input.albumin_g_dl),
        "albumin_ref_g_dl": round4(input.albumin_ref_g_dl),
        "effective_va_l_min_btps": round4(va_eff),
        "winter_expected_paco2_mmhg": round4(winter_expected_paco2),
        "paco2_minus_winter_mmhg": round4(paco2 - winter_expected_paco2),
        "renal_hco3_compensation_meq_l": round4(renal_hco3_ret_meq_l),
        "constants": { "pk_prime": PK_PRIME, "alpha_mmol_l_mmhg": ALPHA_CO2 },
        "conservation": {
            "henderson_hasselbalch_residual_ph": hh_res,
            "carbon_identity_residual_mmol_l": carbon_closure_res,
        }
    });
    (json, max_err)
}

// Field order is the canonical JSON map order. Keep the mutable panels
// owned through the host projections, without serializing them twice.
#[derive(serde::Serialize)]
pub(crate) struct HostReport {
    #[serde(skip)]
    pub work_heat: HeatTrace,
    #[serde(skip_serializing_if = "Value::is_null")]
    pub acid_base: Value,
    pub active: bool,
    #[serde(skip_serializing_if = "Value::is_null")]
    pub airway_clearance: Value,
    #[serde(skip_serializing_if = "Value::is_null")]
    pub heat_loss: Value,
    #[serde(skip_serializing_if = "Option::is_none")]
    max_conservation_error: Option<f64>,
    parameter_revision: &'static str,
    pmids: &'static [&'static str],
    role: &'static str,
    #[serde(skip_serializing_if = "Value::is_null")]
    sleep_clock: Value,
    #[serde(skip_serializing_if = "Option::is_none")]
    subject_sex: Option<&'static str>,
}

pub fn evaluate_systemic_homeostasis_t2(
    input: &SystemicHomeostasisT2Input,
    ctx: SystemicHomeostasisT2Context,
) -> SystemicHomeostasisT2Output {
    let report = evaluate_observation(input, ctx, None);
    SystemicHomeostasisT2Output {
        active: report.active,
        max_conservation_error: report.max_conservation_error.unwrap_or(0.),
        json: serde_json::to_value(report).expect("systemic report"),
    }
}

pub(crate) fn evaluate_host(
    input: &SystemicHomeostasisT2Input,
    ctx: SystemicHomeostasisT2Context,
    source: Option<&drink::Trace>,
) -> Result<HostReport, String> {
    if let Some(trace) = source {
        trace.check_window(&input.heat_loss, ctx.is_male)?;
    }
    Ok(evaluate_observation(input, ctx, source))
}

fn evaluate_observation(
    input: &SystemicHomeostasisT2Input,
    ctx: SystemicHomeostasisT2Context,
    source: Option<&drink::Trace>,
) -> HostReport {
    let mut report = HostReport {
        work_heat: HeatTrace::default(),
        acid_base: Value::Null,
        active: input.is_engaged(),
        airway_clearance: Value::Null,
        heat_loss: Value::Null,
        max_conservation_error: None,
        parameter_revision: "synthetic_mechanism_v1",
        pmids: SYSTEMIC_HOMEOSTASIS_T2_PMIDS,
        role: "illustrative_mechanism",
        sleep_clock: Value::Null,
        subject_sex: None,
    };
    if !report.active {
        report.heat_loss = json!({"active": false, "exchange": Balance::resting(ctx, &input.heat_loss)});
        return report;
    }
    let (heat, e_heat, work_heat) = HeatTrace::evaluate(&input.heat_loss, ctx, source);
    report.work_heat = work_heat;
    let (sleep, e_sleep) = eval_sleep_clock(&input.sleep_clock, ctx);
    let (airway, e_airway) = eval_airway_clearance(&input.airway_clearance, ctx);
    let (acid, e_ab) = eval_acid_base(&input.acid_base, ctx);
    report.heat_loss = heat;
    report.sleep_clock = sleep;
    report.airway_clearance = airway;
    report.acid_base = acid;
    report.subject_sex = Some(if ctx.is_male { "male_ref" } else { "female_ref" });
    report.max_conservation_error = Some(e_heat.max(e_sleep).max(e_airway).max(e_ab));
    report
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ctx(is_male: bool) -> SystemicHomeostasisT2Context {
        SystemicHomeostasisT2Context {
            is_male,
            gfr_ml_min: 100.0,
            albumin_g_dl: 4.0,
            sweat_capacity_rel: 1.0,
            sleep_phase_advance_min: 0.0,
            sleep_mel_amp_rel: 1.0,
            airway_mucociliary_vel_scale: 1.0,
        }
    }

    #[test]
    fn t1_t2_t3_t4_heat_loss_and_sweat_electrolytes() {
        // T1: Rest -> exact 0 additional sweat & salt loss
        let rest = evaluate_systemic_homeostasis_t2(
            &SystemicHomeostasisT2Input {
                heat_loss: HeatLossInput {
                    enabled: true,
                    ..Default::default()
                },
                ..Default::default()
            },
            ctx(false),
        );
        assert_eq!(rest.json["heat_loss"]["secreted_sweat_ml"], 0.0);
        assert_eq!(rest.json["heat_loss"]["sweat_na_lost_mmol"], 0.0);

        // T2 & T3: 600 mL at 40 mM Na, 4 mM K -> exact 24 mmol Na, 2.4 mmol K regardless of evaporation!
        let evap_hi = evaluate_systemic_homeostasis_t2(
            &SystemicHomeostasisT2Input {
                heat_loss: HeatLossInput {
                    enabled: true,
                    elapsed_min: 60.0,
                    prescribed_sweat_rate_ml_min: Some(10.0),
                    evaporative_capacity_ml_min: Some(20.0),
                    ..Default::default()
                },
                ..Default::default()
            },
            ctx(true),
        );
        let evap_zero = evaluate_systemic_homeostasis_t2(
            &SystemicHomeostasisT2Input {
                heat_loss: HeatLossInput {
                    enabled: true,
                    elapsed_min: 60.0,
                    prescribed_sweat_rate_ml_min: Some(10.0),
                    evaporative_capacity_ml_min: Some(0.0),
                    ..Default::default()
                },
                ..Default::default()
            },
            ctx(true),
        );
        assert!((evap_hi.json["heat_loss"]["sweat_na_lost_mmol"].as_f64().unwrap() - 24.0).abs() < 1e-6);
        assert!((evap_hi.json["heat_loss"]["sweat_k_lost_mmol"].as_f64().unwrap() - 2.4).abs() < 1e-6);
        assert_eq!(
            evap_hi.json["heat_loss"]["sweat_na_lost_mmol"],
            evap_zero.json["heat_loss"]["sweat_na_lost_mmol"]
        );
        assert_eq!(evap_zero.json["heat_loss"]["evaporated_sweat_ml"], 0.0);
        assert!(evap_hi.max_conservation_error < 1e-9);
    }

    #[test]
    fn s1_s2_s3_s4_sleep_circadian_and_amyloid_guardrail() {
        // S1: 24 h shift reproduces identical traces
        let d0 = evaluate_systemic_homeostasis_t2(
            &SystemicHomeostasisT2Input {
                sleep_clock: SleepClockInput {
                    enabled: true,
                    start_time_min: 0.0,
                    ..Default::default()
                },
                ..Default::default()
            },
            ctx(false),
        );
        let d1 = evaluate_systemic_homeostasis_t2(
            &SystemicHomeostasisT2Input {
                sleep_clock: SleepClockInput {
                    enabled: true,
                    start_time_min: 1440.0,
                    ..Default::default()
                },
                ..Default::default()
            },
            ctx(false),
        );
        assert_eq!(d0.json["sleep_clock"]["homeostatic_pressure_hs"], d1.json["sleep_clock"]["homeostatic_pressure_hs"]);
        assert_eq!(d0.json["sleep_clock"]["melatonin_auc_pg_min_ml"], d1.json["sleep_clock"]["melatonin_auc_pg_min_ml"]);

        // S4: Sleep restriction raises soluble Abeta; k_dep=0 -> exact 0 deposition!
        let dep = evaluate_systemic_homeostasis_t2(
            &SystemicHomeostasisT2Input {
                sleep_clock: SleepClockInput {
                    enabled: true,
                    sleep_restriction_fraction: 1.0,
                    abeta_deposition_rate_per_min: 0.0,
                    ..Default::default()
                },
                ..Default::default()
            },
            ctx(false),
        );
        assert!(dep.json["sleep_clock"]["abeta_soluble_relative_units"].as_f64().unwrap()
            > d0.json["sleep_clock"]["abeta_soluble_relative_units"].as_f64().unwrap() * 1.15);
        assert_eq!(dep.json["sleep_clock"]["abeta_deposited_increment_units"], 0.0);
        assert!(dep.json["sleep_clock"]["alzheimer_diagnosis"].is_null());
    }

    #[test]
    fn oda_propulsion_is_neutral_on_decode_and_immotility_is_idempotent() {
        let airway: AirwayClearanceInput =
            serde_json::from_str(r#"{"enabled":true}"#).unwrap();
        assert_eq!(airway.oda_propulsion, 1.0);
        assert_eq!(airway.oda_propulsion, AirwayClearanceInput::default().oda_propulsion);
        for male in [false, true] {
            let mut a = airway.clone();
            let normal = eval_airway_clearance(&a, ctx(male)).0;
            assert!(normal["proximal_mucus_velocity_mm_min"].as_f64().unwrap() > 0.0);
            a.bind_immotile_oda();
            let stopped = eval_airway_clearance(&a, ctx(male)).0;
            assert_eq!(stopped["proximal_mucus_velocity_mm_min"], 0.0);
            a.bind_immotile_oda();
            assert_eq!(eval_airway_clearance(&a, ctx(male)).0, stopped);
        }
    }

    #[test]
    fn m1_m2_m3_m4_airway_mucociliary_and_cough_controls() {
        // M2: Stationary cilia + no cough + inert particles -> zero mechanical loss
        let stalled = evaluate_systemic_homeostasis_t2(
            &SystemicHomeostasisT2Input {
                airway_clearance: AirwayClearanceInput {
                    enabled: true,
                    initial_proximal_ug: 70.0,
                    initial_alveolar_ug: 30.0,
                    ciliary_function: 0.0,
                    cough_strength: 0.0,
                    dissolution_rate_scale: 0.0,
                    pulmonary_absorption_scale: 0.0,
                    ..Default::default()
                },
                ..Default::default()
            },
            ctx(false),
        );
        assert_eq!(stalled.json["airway_clearance"]["retained_conducting_ug"], 70.0);
        assert_eq!(stalled.json["airway_clearance"]["retained_alveolar_ug"], 30.0);

        // M3: Cough clears proximal conducting, spares isolated alveolar 30 ug exactly
        let coughed = evaluate_systemic_homeostasis_t2(
            &SystemicHomeostasisT2Input {
                airway_clearance: AirwayClearanceInput {
                    enabled: true,
                    initial_proximal_ug: 70.0,
                    initial_alveolar_ug: 30.0,
                    ciliary_function: 0.0,
                    cough_strength: 2.0,
                    cough_start_min: Some(60.0),
                    dissolution_rate_scale: 0.0,
                    pulmonary_absorption_scale: 0.0,
                    ..Default::default()
                },
                ..Default::default()
            },
            ctx(false),
        );
        assert!(coughed.json["airway_clearance"]["retained_conducting_ug"].as_f64().unwrap() < 40.0);
        assert_eq!(coughed.json["airway_clearance"]["retained_alveolar_ug"], 30.0);
        assert!(coughed.max_conservation_error < 1e-10);
    }

    #[test]
    fn p1_p2_p3_p4_acid_base_equilibrium_and_controls() {
        // P1: Exact fixture HCO3=24, PaCO2=40 -> pH 7.40103, AG_noK=12, Alb=2/Ref=4 -> AG_adj=17
        let p1 = evaluate_systemic_homeostasis_t2(
            &SystemicHomeostasisT2Input {
                acid_base: AcidBaseInput {
                    enabled: true,
                    elapsed_min: 0.0,
                    albumin_g_dl: 2.0,
                    albumin_ref_g_dl: 4.0,
                    ..Default::default()
                },
                ..Default::default()
            },
            ctx(false),
        );
        assert!((p1.json["acid_base"]["ph"].as_f64().unwrap() - 7.40103).abs() < 1e-4);
        assert!((p1.json["acid_base"]["ag_no_k_meq_l"].as_f64().unwrap() - 12.0).abs() < 1e-4);
        assert!((p1.json["acid_base"]["ag_albumin_adjusted_meq_l"].as_f64().unwrap() - 17.0).abs() < 1e-4);
        assert!(p1.max_conservation_error < 1e-10);

        // Changing reporting albumin_ref_g_dl ONLY must not alter physical pH!
        let p1_ref = evaluate_systemic_homeostasis_t2(
            &SystemicHomeostasisT2Input {
                acid_base: AcidBaseInput {
                    enabled: true,
                    elapsed_min: 0.0,
                    albumin_g_dl: 2.0,
                    albumin_ref_g_dl: 4.5,
                    ..Default::default()
                },
                ..Default::default()
            },
            ctx(false),
        );
        assert_eq!(p1.json["acid_base"]["ph"], p1_ref.json["acid_base"]["ph"]);

        // P3: RTA 6 mEq/L HCO3 loss + Cl replace keeps AG_noK ~ 12 vs retained organic anion raises AG
        let rta = evaluate_systemic_homeostasis_t2(
            &SystemicHomeostasisT2Input {
                acid_base: AcidBaseInput {
                    enabled: true,
                    elapsed_min: 60.0,
                    rta_hco3_loss_cl_replace_meq_l: 6.0,
                    ..Default::default()
                },
                ..Default::default()
            },
            ctx(true),
        );
        let ckd = evaluate_systemic_homeostasis_t2(
            &SystemicHomeostasisT2Input {
                acid_base: AcidBaseInput {
                    enabled: true,
                    elapsed_min: 60.0,
                    retained_organic_anion_meq_l: 6.0,
                    ..Default::default()
                },
                ..Default::default()
            },
            ctx(true),
        );
        assert!(rta.json["acid_base"]["ag_no_k_meq_l"].as_f64().unwrap() < 14.5);
        assert!(ckd.json["acid_base"]["ag_no_k_meq_l"].as_f64().unwrap()
            > rta.json["acid_base"]["ag_no_k_meq_l"].as_f64().unwrap() + 5.0);

        // P4: Lactic acid lowers pH while sodium lactate preserves SID & pH!
        let la = evaluate_systemic_homeostasis_t2(
            &SystemicHomeostasisT2Input {
                acid_base: AcidBaseInput {
                    enabled: true,
                    elapsed_min: 0.0,
                    lactic_acid_challenge_mmol_l: 8.0,
                    ..Default::default()
                },
                ..Default::default()
            },
            ctx(false),
        );
        let nala = evaluate_systemic_homeostasis_t2(
            &SystemicHomeostasisT2Input {
                acid_base: AcidBaseInput {
                    enabled: true,
                    elapsed_min: 0.0,
                    sodium_lactate_infusion_mmol_l: 8.0,
                    ..Default::default()
                },
                ..Default::default()
            },
            ctx(false),
        );
        assert!(la.json["acid_base"]["ph"].as_f64().unwrap() < 7.30);
        assert!((nala.json["acid_base"]["ph"].as_f64().unwrap() - 7.40103).abs() < 1e-4);
    }

    #[test]
    fn pyrogenic_septic_fever_antipyretic_and_hypothermic_shock() {
        // Healthy baseline -> exact 0.0 C offset
        assert_eq!(pyrogenic_fever_setpoint_offset_c(0.0, 0.0, 0.0, 0.0), 0.0);
        assert_eq!(pyrogenic_fever_setpoint_offset_c(1.8, 0.0, 0.0, 0.0), 0.0);

        // Infection/sepsis drives core temp into 38.5..=40.0 C range
        let offset_sepsis = pyrogenic_fever_setpoint_offset_c(300.0, 0.85, 0.85, 0.0);
        assert!((2.4..=3.2).contains(&offset_sepsis), "offset={offset_sepsis}");
        let offset_anti = pyrogenic_fever_setpoint_offset_c(300.0, 0.85, 0.85, 1.0);
        assert!(offset_anti < 0.60, "antipyretic should suppress PGE2 shift: {offset_anti}");

        let febrile = evaluate_systemic_homeostasis_t2(
            &SystemicHomeostasisT2Input {
                heat_loss: HeatLossInput {
                    enabled: true,
                    elapsed_min: 180.0,
                    pyrogenic_il6_pg_ml: Some(300.0),
                    pyrogenic_il1b_tnf_01: Some(0.85),
                    sepsis_severity_01: Some(0.85),
                    ..Default::default()
                },
                ..Default::default()
            },
            ctx(false),
        );
        let tc_feb = febrile.json["heat_loss"]["core_temp_c"].as_f64().unwrap();
        assert!((38.5..=40.2).contains(&tc_feb), "expected septic fever 38.5..40.2 C, got {tc_feb}");
        assert_eq!(febrile.json["heat_loss"]["thermoregulatory_state"], "febrile");

        // Antipyretic COX inhibition lowers fever cleanly
        let treated = evaluate_systemic_homeostasis_t2(
            &SystemicHomeostasisT2Input {
                heat_loss: HeatLossInput {
                    enabled: true,
                    elapsed_min: 180.0,
                    pyrogenic_il6_pg_ml: Some(300.0),
                    pyrogenic_il1b_tnf_01: Some(0.85),
                    sepsis_severity_01: Some(0.85),
                    antipyretic_block_01: Some(1.0),
                    ..Default::default()
                },
                ..Default::default()
            },
            ctx(false),
        );
        let tc_anti = treated.json["heat_loss"]["core_temp_c"].as_f64().unwrap();
        assert!(tc_anti < tc_feb - 1.5, "antipyretic failed to lower fever: {tc_anti} vs {tc_feb}");

        // Late severe septic shock perfusion collapse -> hypothermic decompensation < 36.0 C
        let hypo = evaluate_systemic_homeostasis_t2(
            &SystemicHomeostasisT2Input {
                heat_loss: HeatLossInput {
                    enabled: true,
                    elapsed_min: 180.0,
                    pyrogenic_il6_pg_ml: Some(500.0),
                    sepsis_severity_01: Some(1.0),
                    septic_shock_perfusion_collapse_01: Some(0.90),
                    ..Default::default()
                },
                ..Default::default()
            },
            ctx(true),
        );
        let tc_hypo = hypo.json["heat_loss"]["core_temp_c"].as_f64().unwrap();
        assert!(tc_hypo < 36.0, "expected hypothermic decompensation <36 C, got {tc_hypo}");
        assert_eq!(hypo.json["heat_loss"]["thermoregulatory_state"], "hypothermic_septic_shock");
    }

    #[test]
    fn matched125_psychrometric_controls() {
        for is_male in [false, true] {
            let test = |air: Option<f64>, rh: Option<f64>, cap: Option<f64>, speed| {
                let h = HeatLossInput {
                    enabled: true, elapsed_min: 30., air_temp_c: air, air_speed_m_s: speed,
                    ambient_rh_01: rh, evaporative_capacity_ml_min: cap,
                    prescribed_sweat_rate_ml_min: Some(20.), ..Default::default()
                };
                let (out, _) = eval_heat_loss(&h, ctx(is_male));
                let evap = out["evaporated_sweat_ml"].as_f64().unwrap();
                let drip = out["dripped_sweat_ml"].as_f64().unwrap();
                let held = out["retained_surface_film_ml"].as_f64().unwrap();
                assert_eq!(out["secreted_sweat_ml"], 600.);
                assert!(out["conservation"]["surface_water_residual_ml"].as_f64().unwrap() < 1e-12);
                println!("SURFACE125 {is_male} {air:?} {rh:?} {cap:?} {speed} {evap} {drip} {held}");
                evap
            };
            let t = Some(32.);
            assert!(test(t,Some(0.2),None,0.1)>test(t,Some(0.8),None,0.1));
            assert!(test(t,Some(0.8),None,2.)>test(t,Some(0.8),None,0.1));
            assert_eq!(test(t,Some(1.),Some(0.),0.1), 0.);
            for cap in [8.,15.] {
                assert_eq!(test(t,Some(0.),Some(cap),0.1),test(t,Some(1.),Some(cap),0.1));
            }
            assert_eq!(test(None,None,None,0.1),test(None,Some(0.8),None,0.1));
            assert_eq!(test(t,None,None,0.1),test(t,Some(0.8),Some(15.),0.1));
        }
    }
}

#[cfg(test)]
mod posture_carry;
#[cfg(test)]
mod exercise_heat_tests;
