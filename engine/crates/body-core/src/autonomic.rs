//! Tier 1.7 — Closed-Loop Autonomic Reflexes: Arterial Baroreflex, Beat-Phase HRV,
//! Brainstem Chemoreflex, Opioid Respiratory Depression & Vagal GI Tone (`autonomic.rs`).
//!
//! Pure-Rust, deterministic, volume- and carbon-conserving reflex controller implementing Section 2
//! of `TIER1_T2_FINAL_BATCH_SPEC.md`:
//! - **Postural & Baroreflex Loop**: hydrostatic carotid pressure `Pcar = MAP - rho*g*h*sin(tilt)/133.322`,
//!   conservative central-to-pooled venous blood transfer (`V_central + V_pool == V_venous_total`),
//!   preload/contractility SV curve, beta-1 blockade (Vandongen 1981 PMID 6271155), skeletal muscle
//!   pump (Quinn 2022 PMID 35440341), and angiotensin-dependent SVR support separated from neural
//!   chronotropic gain (Guasti 2001 PMID 11712824; Galván 2002 PMID 12423570).
//! - **Beat-Phase HRV**: continuous phase integration `phi' = HR` (cycles/min) with linear
//!   crossing interpolation for exact NN intervals (ms), sample SDNN, and RMSSD per ESC/NASPE Task
//!   Force 1996 (PMID 8598068), yielding zero SDNN/RMSSD at constant HR.
//! - **Brainstem Chemoreflex & Opioid/Antagonist Competition**: distinct central CO2 and peripheral
//!   hypoxic O2 pathways (Fatemian 2003 PMID 12717011; Keir 2019 PMID 31087324), competitive
//!   mu-opioid / naloxone occupancy `u_mu = (Cu_op/Kop)/(1 + Cu_op/Kop + Cu_ant/Kant)` with causal
//!   start times and decay (Ellison 2024 PMID 38436495), and carbon-store PaCO2 dynamics recovering
//!   `PaCO2 = 863 * VCO2 / VA` without dividing by zero at apnoea.
//! - **Vagal GI Control**: distinct enteric vagal state `G` modulating antral wave amplitude
//!   (Steidel 2021 PMID 34187756) with an optional, independently gated gastric emptying multiplier.
//!
//! All 9 cited PMIDs are live-verified retraction/erratum-free (`CITATION_AUDIT.tsv`).
//! Role: `illustrative_mechanism` (`synthetic_mechanism_v1`); never clinical dosing or emergency triage.

use serde::Deserialize;
use serde_json::{json, Value};

pub const AUTONOMIC_PMIDS: &[&str] = &[
    "35440341", // Quinn 2022 Curr Aging Sci (active standing HR/BP & skeletal muscle pump)
    "6271155",  // Vandongen 1981 Br J Clin Pharmacol (propranolol tilt pulse blunting)
    "11712824", // Guasti 2001 Acta Cardiol (ACEi/ARB baroreflex sensitivity)
    "12423570", // Galván 2002 Rev Esp Cardiol (angiotensin blockade orthostatic response)
    "8598068",  // ESC/NASPE Task Force 1996 Circulation (HRV SDNN/RMSSD 5-min standard)
    "12717011", // Fatemian 2003 J Physiol (human carotid body resection CO2/O2 chemoreflex)
    "31087324", // Keir 2019 J Physiol (central vs peripheral chemoreflex MSNA vs ventilation)
    "38436495", // Ellison 2024 J Clin Pharmacol (naloxone/nalmefene reversal of OIRD)
    "34187756", // Steidel 2021 Brain Stimul (taVNS gastric antral motility)
];

const NON_EXERCISE_PMIDS: &[&str] = &[
    "16760914", // Guyenet 2006 Nat Rev Neurosci (sympathetic control of blood pressure)
    "10430714", // Annane 1999 Am J Respir Crit Care Med (sympathetic activation at onset of septic shock)
    "1671735",  // Schadt & Ludbrook 1991 Am J Physiol (hemodynamic/neurohumoral responses to acute hypovolemia)
];

const BLOOD_DENSITY_KG_M3: f64 = 1060.0;
const MMHG_PA: f64 = 133.322;
const MOLAR_VOL_STPD_L_MMOL: f64 = 0.022414;

fn hill(x: f64, k: f64) -> f64 {
    let xp = x.max(0.0);
    if xp <= 0.0 {
        0.0
    } else {
        xp / (k + xp)
    }
}

fn logistic(x: f64) -> f64 {
    1.0 / (1.0 + (-x).exp())
}

fn round4(x: f64) -> f64 {
    let v = (x * 10000.0).round() / 10000.0;
    if v == 0.0 { 0.0 } else { v }
}

fn round6(x: f64) -> f64 {
    let v = (x * 1_000_000.0).round() / 1_000_000.0;
    if v == 0.0 { 0.0 } else { v }
}

fn default_elapsed_min() -> f64 {
    10.0
}

fn default_gravity() -> f64 {
    9.80665
}

fn default_pool_fraction() -> f64 {
    0.34
}

fn default_one() -> f64 {
    1.0
}

fn default_ang_gain() -> f64 {
    0.15
}

fn default_fio2() -> f64 {
    0.2095
}

fn default_vco2() -> f64 {
    0.20 // L STPD/min -> at PaCO2=40 mmHg gives VA = 863*0.20/40 = 4.315 L BTPS/min
}

fn default_opioid_hl() -> f64 {
    60.0
}

fn default_antag_hl() -> f64 {
    30.0
}

#[derive(Debug, Clone, PartialEq, Deserialize, serde::Serialize)]
#[serde(deny_unknown_fields)]
pub struct AutonomicInput {
    #[serde(skip)]
    pub(crate) hcn4_sinus_lof: bool,
    /// Internal sample at this beat, never a user-specified perturbation.
    #[serde(skip)]
    pub(crate) exercise_heat: crate::systemic_homeostasis_t2::ExerciseHeat,
    /// Phase 3B circadian/sleep-debt SVR log shift (`0.0` at rested wake baseline).
    #[serde(skip)]
    pub(crate) circadian_svr_log_delta: f64,
    /// Phase 3B circadian/sleep-debt HR shift in bpm (`0.0` at rested wake baseline).
    #[serde(skip)]
    pub(crate) circadian_hr_delta_bpm: f64,
    #[serde(skip)]
    pub(crate) intracranial_mmhg: f64,
    #[serde(skip)]
    pub(crate) scheduled_tilt: bool,
    /// Additional A-a gradient from regional airway ventilation mismatch.
    #[serde(skip)]
    pub(crate) airway_aa_mmhg: f64,
    #[serde(default)]
    pub enabled: bool,
    /// Acute reflex window in minutes (0..=1440, default 10 min).
    #[serde(default = "default_elapsed_min")]
    pub elapsed_min: f64,

    // --- Posture & Baroreflex ---
    /// Initial posture angle (deg, 0 = supine, 90 = upright).
    #[serde(default)]
    pub initial_posture_deg: f64,
    /// Target posture tilt angle (deg, 0..=90).
    #[serde(default)]
    pub tilt_angle_deg: f64,
    /// Causal start time for posture tilt (min; >= elapsed_min means zero tilt action).
    #[serde(default)]
    pub tilt_start_min: Option<f64>,
    /// Gravitational acceleration (m/s^2, 0..=20; 0 eliminates hydrostatic & pooling response for A1).
    #[serde(default = "default_gravity")]
    pub gravity_m_s2: f64,
    /// Venous pooling fraction at 90 deg upright [0..=0.6] (0 eliminates pooling).
    #[serde(default = "default_pool_fraction")]
    pub venous_pooling_fraction: f64,
    /// Skeletal muscle pump fraction [0..=1] (reduces orthostatic venous pooling).
    #[serde(default)]
    pub muscle_pump_fraction: f64,
    /// Freeze autonomic S/V controller at baseline (A1 open-loop comparator).
    #[serde(default)]
    pub freeze_baroreflex: bool,
    /// Exercise sympathetic command [0..=2.0].
    #[serde(default)]
    pub exercise_drive: f64,
    /// Non-exercise central sympathetic drive [0..=2.0] (sepsis, hemorrhage, pain, fever;
    /// drives tachycardia and alpha-adrenergic vasoconstriction without touching `exercise_drive`).
    #[serde(default)]
    pub non_exercise_sympathetic_drive: f64,
    /// Beta-1 adrenergic receptor occupancy [0..=1] (blunts sympathetic HR/inotropy).
    #[serde(default)]
    pub beta1_blockade_occ: f64,
    /// ACE inhibition / ARB angiotensin-II suppression fraction [0..=1].
    #[serde(default)]
    pub ace_inhibition_fraction: f64,
    /// Angiotensin-II vascular support gain g_RA [0..=1] (0 for A2 zero-support control).
    #[serde(default = "default_ang_gain")]
    pub angiotensin_support_gain: f64,

    // --- HRV ---
    /// Optional explicit resting HR override (bpm, 35..=140; e.g. 60.0 for A2 NN=1000ms check).
    #[serde(default)]
    pub baseline_hr_bpm: Option<f64>,
    /// Respiratory sinus arrhythmia peak amplitude (bpm, 0..=25; 0 = constant HR control).
    #[serde(default)]
    pub rsa_amplitude_bpm: f64,

    // --- Chemoreflex & Opioid/Naloxone Competition ---
    /// Inspired O2 fraction [0.08..=1.0] (default 0.2095).
    #[serde(default = "default_fio2")]
    pub fio2: f64,
    /// Metabolic CO2 production VCO2 in L STPD/min (0.05..=2.0, default 0.20).
    #[serde(default = "default_vco2")]
    pub vco2_stpd_l_min: f64,
    /// Central hypercapnic chemoreflex gain scale [0..=3] (default 1.0).
    #[serde(default = "default_one")]
    pub central_co2_gain_scale: f64,
    /// Peripheral hypoxic O2 chemoreflex gain scale [0..=3] (0 disables O2 loop for A4).
    #[serde(default = "default_one")]
    pub peripheral_o2_gain_scale: f64,
    /// A live gas sample is held over the causal reflex window. Arterial
    /// pH stimulates carotid bodies independently of the slower CSF response.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub arterial_ph: Option<f64>,
    /// Available exposure, in hours. Never simulate a reflex past this time.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub horizon_hours: Option<f64>,
    /// Optional arterial PaCO2 clamp (mmHg, 10..=250) for isocapnic hypoxia fixtures (A4).
    #[serde(default)]
    pub isocapnic_paco2_mmhg: Option<f64>,
    /// Optional arterial PaO2 clamp (mmHg, 10..=600) for controlled hypoxia fixtures (A4).
    #[serde(default)]
    pub prescribed_pao2_mmhg: Option<f64>,
    /// Normalised mu-opioid effect-site concentration Cu_op / K_op (0..=100).
    #[serde(default)]
    pub opioid_effect_ratio: f64,
    /// Causal start time for opioid administration (min).
    #[serde(default)]
    pub opioid_start_min: Option<f64>,
    /// Opioid effect-site decay half-life (min, 1..=1440, default 60; use large value for constant infusion).
    #[serde(default = "default_opioid_hl")]
    pub opioid_half_life_min: f64,
    /// Normalised competitive mu-antagonist (naloxone) concentration Cu_ant / K_ant (0..=500).
    #[serde(default)]
    pub antagonist_effect_ratio: f64,
    /// Causal start time for competitive antagonist (min).
    #[serde(default)]
    pub antagonist_start_min: Option<f64>,
    /// Antagonist effect-site decay half-life (min, 1..=1440, default 30).
    #[serde(default = "default_antag_hl")]
    pub antagonist_half_life_min: f64,
    /// Fixed mechanical airway obstruction fraction [0..=0.95] (unaffected by naloxone, A3).
    #[serde(default)]
    pub airway_obstruction_fraction: f64,

    // --- Vagal GI Tone ---
    /// Enteric vagal command offset (-1.0..=1.0; 0 = baseline).
    #[serde(default)]
    pub vagal_gi_command: f64,
    /// Declared gastric emptying sensitivity g_GI [0..=1.0] (0 leaves GI emptying unchanged, A4).
    #[serde(default)]
    pub gi_emptying_sensitivity: f64,

    /// When true, couples host catalog beta-blocker/ACEi/PaO2 into autonomic baseline.
    #[serde(default)]
    pub couple_host_context: bool,
}

impl Default for AutonomicInput {
    fn default() -> Self {
        Self {
            enabled: false,
            hcn4_sinus_lof: false,
            exercise_heat: Default::default(),
            circadian_svr_log_delta: 0.0,
            circadian_hr_delta_bpm: 0.0,
            intracranial_mmhg: 0.,
            scheduled_tilt: false,
            airway_aa_mmhg: 0.,
            elapsed_min: default_elapsed_min(),
            initial_posture_deg: 0.0,
            tilt_angle_deg: 0.0,
            tilt_start_min: None,
            gravity_m_s2: default_gravity(),
            venous_pooling_fraction: default_pool_fraction(),
            muscle_pump_fraction: 0.0,
            freeze_baroreflex: false,
            exercise_drive: 0.0,
            non_exercise_sympathetic_drive: 0.0,
            beta1_blockade_occ: 0.0,
            ace_inhibition_fraction: 0.0,
            angiotensin_support_gain: default_ang_gain(),
            baseline_hr_bpm: None,
            rsa_amplitude_bpm: 0.0,
            fio2: default_fio2(),
            vco2_stpd_l_min: default_vco2(),
            central_co2_gain_scale: 1.0,
            peripheral_o2_gain_scale: 1.0,
            arterial_ph: None,
            horizon_hours: None,
            isocapnic_paco2_mmhg: None,
            prescribed_pao2_mmhg: None,
            opioid_effect_ratio: 0.0,
            opioid_start_min: None,
            opioid_half_life_min: default_opioid_hl(),
            antagonist_effect_ratio: 0.0,
            antagonist_start_min: None,
            antagonist_half_life_min: default_antag_hl(),
            airway_obstruction_fraction: 0.0,
            vagal_gi_command: 0.0,
            gi_emptying_sensitivity: 0.0,
            couple_host_context: false,
        }
    }
}

impl AutonomicInput {
    // The daily clock has already filtered the posture. Do not ramp this
    // sampled angle a second time in the independent manual tilt protocol.
    pub(crate) fn daily_posture(&mut self, (angle, pump): (f64, f64)) {
        self.scheduled_tilt = true;
        self.initial_posture_deg = angle;
        self.tilt_angle_deg = angle;
        self.muscle_pump_fraction = pump;
    }
    pub(crate) fn tilt_at(&self, t: f64) -> f64 {
        let ramp = ((t - self.tilt_start_min.unwrap_or(0.)) / 0.05).clamp(0., 1.);
        self.initial_posture_deg + ramp * (self.tilt_angle_deg - self.initial_posture_deg)
    }

    /// Host integration adapter for the independent acid challenge.
    /// Explicit experimental samples take precedence over the host gases.
    pub fn at_host(
        &self, hours: f64, acid: &crate::systemic_homeostasis_t2::AcidBaseInput,
        male: bool, gfr: f64, albumin: f64, po2: f64,
    ) -> Self {
        use crate::systemic_homeostasis_t2::{
            evaluate_systemic_homeostasis_t2, SystemicHomeostasisT2Context, SystemicHomeostasisT2Input,
        };
        let mut out = self.clone();
        if acid.enabled && (self.isocapnic_paco2_mmhg.is_none() || self.arterial_ph.is_none()) {
            let mut ab = acid.clone();
            ab.elapsed_min = ab.elapsed_min.min(hours * 60.);
            let gas = evaluate_systemic_homeostasis_t2(
                &SystemicHomeostasisT2Input { acid_base: ab, ..Default::default() },
                SystemicHomeostasisT2Context {
                    is_male: male, gfr_ml_min: gfr, albumin_g_dl: albumin,
                    sweat_capacity_rel: 1., sleep_phase_advance_min: 0.,
                    sleep_mel_amp_rel: 1., airway_mucociliary_vel_scale: 1.,
                },
            );
            let ab = &gas.json["acid_base"];
            out.isocapnic_paco2_mmhg = self.isocapnic_paco2_mmhg.or(ab["paco2_mmhg"].as_f64());
            out.arterial_ph = self.arterial_ph.or(ab["ph"].as_f64());
            // The arterial gas pair is sensed, not inferred a second time
            // from an alveolar equation already driven by measured PaCO2.
            out.prescribed_pao2_mmhg.get_or_insert(po2);
        }
        if acid.enabled || po2 < 60. || self.arterial_ph.is_some()
            || self.prescribed_pao2_mmhg.is_some() || self.isocapnic_paco2_mmhg.is_some()
        {
            out.horizon_hours = Some(self.horizon_hours.unwrap_or(hours).min(hours));
        }
        out
    }

    pub fn is_engaged(&self) -> bool {
        self.enabled
            || self.initial_posture_deg > 0.0
            || self.tilt_angle_deg > 0.0
            || self.exercise_drive > 0.0
            || self.non_exercise_sympathetic_drive > 0.0
            || self.beta1_blockade_occ > 0.0
            || self.ace_inhibition_fraction > 0.0
            || self.rsa_amplitude_bpm > 0.0
            || self.opioid_effect_ratio > 0.0
            || self.antagonist_effect_ratio > 0.0
            || self.airway_obstruction_fraction > 0.0
            || self.vagal_gi_command != 0.0
            || self.arterial_ph.is_some()
            || self.isocapnic_paco2_mmhg.is_some()
            || self.prescribed_pao2_mmhg.is_some()
            || self.couple_host_context
    }

    pub fn validate(&self) -> Result<(), String> {
        let check = |v: f64, lo: f64, hi: f64, name: &str| -> Result<(), String> {
            if !v.is_finite() || !(lo..=hi).contains(&v) {
                return Err(format!(
                    "autonomic.{name} must be finite and within {lo}..={hi}"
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
        check_opt(self.arterial_ph, 6., 8.5, "arterial_ph")?;
        check_opt(self.horizon_hours, 0., 87600., "horizon_hours")?;
        check(self.elapsed_min, 0.0, 1440.0, "elapsed_min")?;
        check(self.initial_posture_deg, 0.0, 90.0, "initial_posture_deg")?;
        check(self.tilt_angle_deg, 0.0, 90.0, "tilt_angle_deg")?;
        check_opt(self.tilt_start_min, 0.0, 1440.0, "tilt_start_min")?;
        check(self.gravity_m_s2, 0.0, 20.0, "gravity_m_s2")?;
        check(
            self.venous_pooling_fraction,
            0.0,
            0.6,
            "venous_pooling_fraction",
        )?;
        check(self.muscle_pump_fraction, 0.0, 1.0, "muscle_pump_fraction")?;
        check(self.exercise_drive, 0.0, 2.0, "exercise_drive")?;
        check(
            self.non_exercise_sympathetic_drive,
            0.0,
            2.0,
            "non_exercise_sympathetic_drive",
        )?;
        check(self.beta1_blockade_occ, 0.0, 1.0, "beta1_blockade_occ")?;
        check(
            self.ace_inhibition_fraction,
            0.0,
            1.0,
            "ace_inhibition_fraction",
        )?;
        check(
            self.angiotensin_support_gain,
            0.0,
            1.0,
            "angiotensin_support_gain",
        )?;
        check_opt(self.baseline_hr_bpm, 35.0, 140.0, "baseline_hr_bpm")?;
        check(self.rsa_amplitude_bpm, 0.0, 25.0, "rsa_amplitude_bpm")?;
        check(self.fio2, 0.08, 1.0, "fio2")?;
        check(self.vco2_stpd_l_min, 0.05, 2.0, "vco2_stpd_l_min")?;
        check(
            self.central_co2_gain_scale,
            0.0,
            3.0,
            "central_co2_gain_scale",
        )?;
        check(
            self.peripheral_o2_gain_scale,
            0.0,
            3.0,
            "peripheral_o2_gain_scale",
        )?;
        check_opt(
            self.isocapnic_paco2_mmhg,
            10.0,
            250.0,
            "isocapnic_paco2_mmhg",
        )?;
        check_opt(
            self.prescribed_pao2_mmhg,
            10.0,
            600.0,
            "prescribed_pao2_mmhg",
        )?;
        check(self.opioid_effect_ratio, 0.0, 100.0, "opioid_effect_ratio")?;
        check_opt(self.opioid_start_min, 0.0, 1440.0, "opioid_start_min")?;
        check(self.opioid_half_life_min, 1.0, 1440.0, "opioid_half_life_min")?;
        check(
            self.antagonist_effect_ratio,
            0.0,
            500.0,
            "antagonist_effect_ratio",
        )?;
        check_opt(
            self.antagonist_start_min,
            0.0,
            1440.0,
            "antagonist_start_min",
        )?;
        check(
            self.antagonist_half_life_min,
            1.0,
            1440.0,
            "antagonist_half_life_min",
        )?;
        check(
            self.airway_obstruction_fraction,
            0.0,
            0.95,
            "airway_obstruction_fraction",
        )?;
        check(self.vagal_gi_command, -1.0, 1.0, "vagal_gi_command")?;
        check(
            self.gi_emptying_sensitivity,
            0.0,
            1.0,
            "gi_emptying_sensitivity",
        )?;
        Ok(())
    }
}

#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize)]
pub struct AutonomicContext {
    pub is_male: bool,
    pub host_beta_blocker_occ: f64,
    pub host_acei_occ: f64,
    pub host_pao2_mmhg: f64,
    /// Relative baroreflex sensitivity scaling `BRS(a)/BRS(35)` (1.0 when ageing disabled).
    pub age_brs_scale: f64,
    /// Optional Tanaka exercise HR ceiling `208 - 0.7a` bpm (None when ageing disabled).
    pub age_hr_max_bpm: Option<f64>,
}

#[derive(Debug, Clone)]
#[cfg_attr(test, derive(PartialEq))]
pub struct AutonomicOutput {
    // Typed pump inputs. The rounded baroreflex JSON is observational.
    pub(crate) pump_svr_mmhg_min_l: f64,
    pub(crate) exercise_drive: f64,
    pub(crate) pooled_venous_ml: f64,
    // Portion of that same pool due to gravity, excluding skin recruitment.
    pub(crate) tilt_pool_ml: f64,
    pub active: bool,
    pub map_mmhg: f64,
    pub hr_bpm: f64,
    pub va_l_min: f64,
    pub paco2_mmhg: f64,
    pub pao2_mmhg: Option<f64>,
    pub sdnn_ms: f64,
    pub rmssd_ms: f64,
    pub gi_emptying_rate_mult: f64,
    pub venous_volume_residual_ml: f64,
    pub json: Value,
}

pub(crate) fn venous_reservoir_ml(male: bool) -> f64 {
    if male {
        1450.
    } else {
        1200.
    }
}

// The manual tilt assay retains its original 120 mL/mmHg. In the
// coupled clock, apply this reference compliance per unit volume of
// the mean pool so both adults have the same fractional distensibility.
fn venous_compliance(male: bool, scheduled: bool) -> f64 {
    if !scheduled {
        return 120.;
    }
    let reference = (venous_reservoir_ml(false) + venous_reservoir_ml(true)) / 2.;
    120. * venous_reservoir_ml(male) / reference
}

// For manual tilt the imposed volume displacement loads two compliant
// beds. Equilibrate dV = (C_dependent + C_systemic) dP. Only C_systemic
// times dP is unavailable to the pump. Use that same volume for the
// withdrawal reserve. There is no net removal of circulating blood.
pub(crate) fn manual_displacement_ml(
    cv: crate::cardiovascular::Input,
    a: &AutonomicOutput,
    male: bool,
) -> f64 {
    let scale = cv.adult_scale * if male { 1. } else { 0.794 };
    let work = work_recruitment(cv.thermal.vo2_reserve_frac.max(a.exercise_drive));
    let systemic = 72. * scale / (1. + 0.25 * work);
    systemic * (a.tilt_pool_ml / (venous_compliance(male, false) + systemic)).min(6.)
}

// Match the pressure displacement of the reflex's venous
// capacitance to cardiovascular::periodic_map's systemic vein.
// Its legacy host already applies 1/4 of the pool, so replace just
// that redistribution, never debit central blood or change total BV.
pub(crate) fn postural_preload(
    mut cv: crate::cardiovascular::Input,
    a: &AutonomicOutput,
    daily: bool,
    male: bool,
) -> crate::cardiovascular::Input {
    if daily && a.pooled_venous_ml > 0. {
        let scale = cv.adult_scale * if male { 1. } else { 0.794 };
        let work = work_recruitment(cv.thermal.vo2_reserve_frac.max(a.exercise_drive));
        let compliance = 72. * scale / (1. + 0.25 * work);
        let drop = (a.pooled_venous_ml / venous_compliance(male, true)).min(6.); // CVP 4 down to -2
        let old = 0.25 * a.pooled_venous_ml.min(800.);
        cv.venous_recruitment_ml += old - drop * compliance;
    } else if a.tilt_pool_ml > 0. {
        let skin = a.pooled_venous_ml - a.tilt_pool_ml;
        let old = 0.25 * (a.pooled_venous_ml.min(800.) - skin.min(800.));
        cv.venous_recruitment_ml += old - manual_displacement_ml(cv, a, male);
    }
    cv
}

fn push_unique_bp(bps: &mut Vec<f64>, t: f64, end: f64) {
    if t > 0.0 && t < end {
        bps.push(t);
    }
}

pub fn evaluate_autonomic(input: &AutonomicInput, ctx: AutonomicContext) -> AutonomicOutput {
    // The brief local reflex window is independent of the lifetime clock.
    // Include the derived HCN4 flag, which is deliberately not a wire field.
    // Host airway obstruction extends the same local window up to 15 min.
    // Re-evaluating an unchanged window at every pump/iron observation
    // otherwise repeats up to 9,000 reflex steps. Only reuse exact inputs;
    // time-varying sedation still uses its separate uncached drive.
    let airway_window = input.airway_aa_mmhg > 0. && input.elapsed_min <= 15.;
    if input.enabled && (input.elapsed_min <= 1. || airway_window) {
        thread_local! {
            static WINDOWS: std::cell::RefCell<std::collections::VecDeque<(Vec<u8>, AutonomicOutput)>> =
                const { std::cell::RefCell::new(std::collections::VecDeque::new()) };
        }
        let key = serde_json::to_vec(&(
            input,
            input.hcn4_sinus_lof,
            input.exercise_heat.key(),
            input.airway_aa_mmhg,
            input.circadian_svr_log_delta.to_bits(),
            input.circadian_hr_delta_bpm.to_bits(),
            input.intracranial_mmhg, input.scheduled_tilt, ctx,
        ))
        .expect("reflex inputs");
        return WINDOWS.with(|cache| {
            let mut windows = cache.borrow_mut();
            if let Some((_, old)) = windows.iter().find(|(k, _)| k == &key) {
                return old.clone();
            }
            let result = integrate_window(input, ctx,None);
            if windows.len() == 8 { windows.pop_front(); }
            windows.push_back((key, result.clone()));
            result
        });
    }
    integrate_window(input, ctx,None)
}

pub(crate) fn with_sedation(input:&AutonomicInput,ctx:AutonomicContext,
    drive:&crate::pk_barrier::dynamic::CardiacDrive,end:u64)->AutonomicOutput{
    // Replay the trailing causal reflex window. Never cache using only host state.
    let mut q=input.clone();
    q.enabled=true;
    q.elapsed_min=q.elapsed_min.min(end as f64/60e6);
    if q.elapsed_min==0. {return evaluate_autonomic(input,ctx);}
    let mut out=integrate_window(&q,ctx,Some(drive));
    let (modifier,hypnosis)=drive.surface(0,0.);
    out.json["sedation_surface"]=json!({"role":"illustrative_response_surface",
        "endpoint_ventilatory_drive_fraction_before_antagonist":modifier,
        "hypnosis_proxy":hypnosis,"bis_proxy":100.-85.*hypnosis,
        "low_alveolar_ventilation":out.va_l_min<0.05,
        "window_min":q.elapsed_min,"scope":"Simulated gas exchange and effect-site sensitivity only."});
    out
}

// The CSF stimulus is proportional to the log change in CO2 at fixed
// bicarbonate (Henderson-Hasselbalch). Separate fast carotid acid sensing
// from that delayed central signal. Illustrative gains, not clinical
// thresholds for loss of consciousness. See PMCID PMC8894312.
#[derive(Clone, Copy)]
struct GasDrive {
    central: f64,
    rapid: f64,
    acid: f64,
}

fn gas_drive(co2: f64, ph: f64) -> GasDrive {
    let excess = (co2 - 42.).clamp(0., 48.);
    let deficit = (co2 - 38.).min(0.);
    GasDrive {
        central: 42. * (excess / 42.).ln_1p() + deficit,
        rapid: excess + deficit,
        acid: hill((7.38 - ph).max(0.), 0.12),
    }
}

fn integrate_window(input: &AutonomicInput, ctx: AutonomicContext,
    exposure:Option<&crate::pk_barrier::dynamic::CardiacDrive>) -> AutonomicOutput {
    integrate_gas_window(input,ctx,exposure,0.,0.,GAS_RATIO,None,true)
}

// Same assumptions as sim/circulation/couple_lungs.py and l1_lungs.json.
// Rest and the illustrative MET schedule retain the mixed-diet ratio.
// Crank and imposed energy use their heat solver's caloric equivalent.
pub(crate) const GAS_RATIO: f64 = 0.82;
const WORK_VE_PER_VCO2: f64 = 21.5;
const REFERENCE_PACO2: f64 = 40.;
// Dry room air is the lower edge of the legacy normoxic calibration
// (the default air fraction is 0.2095). The independent reflex has no
// sampled Hb, so use standard blood for both sides of the content ratio.
const AIR_O2: f64 = 0.2093;
const AIR_AA: f64 = 10.;

fn oxygen_ph(paco2: f64, sampled: Option<f64>) -> f64 {
    // Acute respiratory buffer slope near 40 mmHg. Do not superimpose
    // respiratory compensation on a measured or host acid-base sample.
    sampled.unwrap_or_else(|| (7.4 + 0.008 * (REFERENCE_PACO2 - paco2)).clamp(6., 8.5))
}

fn saturation(po2: f64, affinity: f64) -> f64 {
    // Standard Severinghaus curve at the pH-equivalent tension (37 C).
    let p = po2 * affinity;
    let y = p * (p * p + 150.);
    y / (23400. + y)
}

fn blood_content(po2: f64, affinity: f64) -> f64 {
    // mL O2/dL. Dissolved oxygen depends on physical tension, not P50.
    1.34 * 15. * saturation(po2, affinity) + 0.0031 * po2
}

fn affinity_at(ph: f64) -> f64 {
    // Bohr coefficient d log10(P50) / d pH = -0.48.
    10_f64.powf(0.48 * (ph - 7.4))
}

fn exchanged_po2(fio2: f64, paco2: f64, rq: f64, sampled_ph: Option<f64>) -> f64 {
    let alveolar = |f: f64| f * (760. - 47.) - paco2 * (f + (1. - f) / rq);
    let cap = alveolar(fio2);
    if fio2 >= AIR_O2 || cap <= 0. {
        return cap - AIR_AA;
    }
    // Riley admixture, using the same resting fractional extraction E as
    // bus_lung_circulation. Cv=(1-E)Ca, so Ca/Cc=(1-q)/(1-q+qE).
    // Infer that ratio from the room-air A-a reference at matched CO2,
    // pH and RQ, then hold it fixed across inspired oxygen. This lumps
    // normal V/Q scatter with venous admixture. Host injury stays separate.
    let affinity = affinity_at(oxygen_ph(paco2, sampled_ph));
    let air = alveolar(AIR_O2);
    let ratio = blood_content((air - AIR_AA).max(0.), affinity) / blood_content(air, affinity);
    let target = blood_content(cap, affinity) * ratio;
    let (mut lo, mut hi) = (0., cap);
    for _ in 0..44 {
        let mid = (lo + hi) * 0.5;
        if blood_content(mid, affinity) < target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) * 0.5
}

const REST_FREQUENCY: f64 = 12.;

fn reference_ventilation(vco2: f64, male: bool) -> (f64, f64) {
    let alveolar = 863. * vco2 / REFERENCE_PACO2;
    let dead_space = if male { 0.15 } else { 0.13 };
    (alveolar + REST_FREQUENCY * dead_space, dead_space)
}

const THERMAL_VE_PER_C: f64 = 9.;

fn breathing_frequency(ve: f64, ve0: f64) -> f64 {
    if ve <= 1e-9 { return 0.; }
    let ratio = (ve / ve0).clamp(0., 8.);
    (REST_FREQUENCY * ratio.powf(0.45)).clamp(2., 48.)
}

// The original 21.5 L/L drive approximates the *alveolar* increment.
// The resting drive already includes 12 breaths/min of dead space. Solve
// only for additional breaths, before suppression or airway resistance.
// For VE >= VE0 the fixed-point slope is at most 0.45 * f0 * VD / VE0
// (strictly below 0.45). 48 steps give <1e-15 L/min truncation error
// in exact arithmetic, with earlier exit on floating-point equality.
fn work_dead_space(ve0: f64, vd: f64, alveolar: f64) -> f64 {
    let mut extra = 0.;
    for _ in 0..48 {
        let f = breathing_frequency(ve0 + alveolar + extra, ve0);
        let next = vd * (f - REST_FREQUENCY);
        if next == extra { break; }
        extra = next;
    }
    extra
}

/// A local, held-demand gas observation. Never feed a terminal oxygen
/// rate into prior cardiac beats, the ECG, or committed acid-base stocks.
pub(crate) fn observe_work_gases(
    out: &mut Value, input: &AutonomicInput, ctx: AutonomicContext,
    exposure: Option<&crate::pk_barrier::dynamic::CardiacDrive>, end_us: u64,
    extra_vo2_ml_min: f64, source: &str, host_ph: Option<f64>,
    receipt: Option<crate::bus_metabolism_acidbase::WorkGas>,
) {
    // Preserve independent arterial assays and the airway controller.
    let receipt = receipt.filter(|w| w.end_us == end_us && w.start_us < w.end_us
        && input.isocapnic_paco2_mmhg.is_none() && input.arterial_ph.is_none()
        && input.prescribed_pao2_mmhg.is_none() && input.airway_obstruction_fraction == 0.
        && input.airway_aa_mmhg == 0.);
    if extra_vo2_ml_min <= 0. && receipt.is_none() { return; }
    let mut q = input.clone();
    if exposure.is_some() {
        q.enabled = true;
        q.elapsed_min = q.elapsed_min.min(end_us as f64 / 60e6);
    }
    let minutes = q.horizon_hours.map_or(q.elapsed_min, |h| (h*60.).min(q.elapsed_min));
    if minutes <= 0. { return; }
    let work_rq = if source == "daily_life" { GAS_RATIO } else {
        crate::systemic_homeostasis_t2::HeatLossInput::WORK_RQ
    };
    // Incremental substrate oxidation replaces the estimated work term.
    // B is signed, including replenishment between bouts. Keep it out
    // of substrate RQ and out of the circulating acid inventory here.
    let (oxygen, oxidative, buffer) = if let Some(w) = receipt {
        let scale = MOLAR_VOL_STPD_L_MMOL * 60e6 / (w.end_us - w.start_us) as f64;
        (w.oxygen() * scale, w.oxidative_co2() * scale, w.buffer_co2() * scale)
    } else {
        let oxygen = extra_vo2_ml_min / 1000.;
        (oxygen, oxygen * work_rq, 0.)
    };
    let increment = oxidative + buffer;
    let rq = (q.vco2_stpd_l_min + oxidative) / (q.vco2_stpd_l_min / GAS_RATIO + oxygen);
    // A sample of the shared pH supplies the peripheral acid response
    // only. It is not a prescribed gas assay and must not switch the
    // pressure controller or the free-running CO2 response at normal pH.
    let acid_sample = host_ph.filter(|_| q.isocapnic_paco2_mmhg.is_none() && q.arterial_ph.is_none());
    let (ve0, vd) = reference_ventilation(q.vco2_stpd_l_min, ctx.is_male);
    let alveolar = WORK_VE_PER_VCO2 * increment;
    let dead_space = work_dead_space(ve0, vd, alveolar);
    // Hyperthermic hyperpnoea is a neural drive, not a fictitious CO2
    // source. Approximate exercise gain (PMID 21957164); the model uses
    // a warm-core excess, not the paper's oesophageal temperature.
    let thermal = THERMAL_VE_PER_C * q.exercise_heat.rise_c;
    let feedforward = alveolar + dead_space + thermal;
    let mut response = integrate_gas_window(&q, ctx, exposure, increment, feedforward, rq, acid_sample, true);
    let mut gas = response.json["chemoreflex_and_ventilation"].take();
    gas["activity_metabolism"] = json!({
        "source":source, "window_min":minutes, "extra_vo2_ml_min":extra_vo2_ml_min,
        "assumed_rq":work_rq, "additional_vco2_stpd_l_min":increment,
        "mixed_rq":rq, "sensed_arterial_ph":q.arterial_ph.or(acid_sample),
        "baseline_vco2_stpd_l_min":q.vco2_stpd_l_min,
        "total_vco2_stpd_l_min":q.vco2_stpd_l_min + increment,
        "feedforward_ve_l_min":alveolar,
        "dead_space_increment_l_min":dead_space,
        "total_feedforward_ve_l_min":feedforward,
        "scope":"Experimental local breathing response at current demand. Incremental oxidative CO2 excludes buffer release. Shared pH can drive the sensor. Ventilation here does not overwrite committed blood gases or earlier beats."
    });
    if thermal > 0. {
        gas["activity_metabolism"]["thermal_ve_l_min"] = json!(thermal);
    }
    if let Some(w) = receipt {
        let m = &mut gas["activity_metabolism"];
        m["assumed_rq"] = Value::Null;
        m["scope"] = json!("Accepted cycling cell, incremental oxidative and signed buffer input to a local gas store. Heat uses a fixed energy equivalent. Mouth elimination and shared arterial pressure are separate observations.");
        // Signed inflow to the controller's finite store and instantaneous
        // elimination are different during transients. Use the local gas
        // pressure, never the independently displayed host PaCO2.
        let mouth = response.va_l_min * response.paco2_mmhg / 863.;
        m["local_mouth_vco2_stpd_l_min"] = json!(mouth);
        m["local_store_net_stpd_l_min"] = json!(q.vco2_stpd_l_min + increment - mouth);
        m["accepted_cell"] = json!({
            "start_us":w.start_us, "end_us":w.end_us,
            "oxidized_lactate_mmol":w.lactate_oxidized_mmol,
            "oxidized_c6_mmol":w.c6_mmol, "oxidized_c16_mmol":w.c16_mmol,
            "plasma_c6_mmol":w.plasma_c6_mmol, "muscle_glycogen_mmol":w.glycogen_mmol,
            "lactate_produced_mmol":w.produced_mmol, "lactate_cleared_mmol":w.cleared_mmol,
            "exercise_lactate_mmol":w.tagged_mmol, "buffer_co2_mmol":w.buffer_co2(),
            "vo2_stpd_l_min":oxygen, "oxidative_vco2_stpd_l_min":oxidative,
            "buffer_vco2_stpd_l_min":buffer, "oxidative_rq":(oxygen > 0.).then(|| oxidative / oxygen),
        });
    }
    out["chemoreflex_and_ventilation"] = gas;
    if out["sedation_surface"].is_object() {
        out["sedation_surface"]["low_alveolar_ventilation"] = json!(response.va_l_min < 0.05);
    }
}

/// Experimental shared exercise response. Use the imposed fraction of
/// oxygen reserve once for both systemic conductance and pump recruitment.
/// Forward flow still comes from the beat solver, independent of demand.
pub(crate) fn work_recruitment(drive: f64) -> f64 {
    drive.min(1.25)
}

// Only the typed pump inputs are consumed inside a daily schedule.
// The host also enables the one-minute window for ordinary schedules.
// Keep full JSON for obstruction (the pump reads that rounded field)
// and standalone enabled assays. The public reflex still reports HRV.
pub(crate) fn for_pump(input: &AutonomicInput, ctx: AutonomicContext) -> AutonomicOutput {
    if (input.enabled && !input.scheduled_tilt) || input.airway_obstruction_fraction != 0. {
        evaluate_autonomic(input, ctx)
    } else {
        integrate_gas_window(input, ctx, None, 0., 0., GAS_RATIO, None, false)
    }
}

// The ordinary automatic daily window is one minute. It is a finite
// transient even for a constant angle. Only long, stationary schedule
// samples may substitute the pressure root for the timed response.
pub(crate) fn for_daily_pump(input: &AutonomicInput, ctx: AutonomicContext) -> AutonomicOutput {
    if input.scheduled_tilt && input.elapsed_min >= 10. && input.airway_obstruction_fraction == 0. {
        integrate_reflex::<true>(input, ctx, None, 0., 0., GAS_RATIO, None, false)
    } else {
        for_pump(input, ctx)
    }
}

fn integrate_gas_window(input: &AutonomicInput, ctx: AutonomicContext,
    exposure:Option<&crate::pk_barrier::dynamic::CardiacDrive>, extra_co2: f64,
    work_ve: f64, rq: f64, acid_sample: Option<f64>, report: bool) -> AutonomicOutput {
    integrate_reflex::<false>(input, ctx, exposure, extra_co2, work_ve, rq, acid_sample, report)
}

fn integrate_reflex<const STEADY: bool>(input: &AutonomicInput, ctx: AutonomicContext,
    exposure:Option<&crate::pk_barrier::dynamic::CardiacDrive>, extra_co2: f64,
    work_ve: f64, rq: f64, acid_sample: Option<f64>, report: bool) -> AutonomicOutput {
    if !input.is_engaged() {
        let json = if report { json!({
            "active": false,
            "role": "illustrative_mechanism",
            "parameter_revision": "synthetic_mechanism_v1",
            "as_of_min": 0.0,
            "pmids": AUTONOMIC_PMIDS,
        }) } else { Value::Null };
        let circ = input.circadian_svr_log_delta != 0.0 || input.circadian_hr_delta_bpm != 0.0;
        let base_hr = if circ {
            let r = if ctx.is_male { 66.0 } else { 72.0 };
            (r + input.circadian_hr_delta_bpm).clamp(35.0, 180.0)
        } else {
            68.0
        };
        let svr_scale = if circ { input.circadian_svr_log_delta.exp() } else { 1.0 };
        return AutonomicOutput {
            pump_svr_mmhg_min_l: 18. * svr_scale,
            exercise_drive: 0.,
            pooled_venous_ml: 0.,
            tilt_pool_ml: 0.,
            active: false,
            map_mmhg: 90.0 * svr_scale,
            hr_bpm: base_hr,
            va_l_min: 4.315,
            paco2_mmhg: 40.0,
            pao2_mmhg: Some(95.0),
            sdnn_ms: 0.0,
            rmssd_ms: 0.0,
            gi_emptying_rate_mult: 1.0,
            venous_volume_residual_ml: 0.0,
            json,
        };
    }

    // Sex-specific resting anthropometric/hemodynamic baselines
    let resting_hr = if ctx.is_male { 66.0 } else { 72.0 };
    let reference_hr = input.baseline_hr_bpm.unwrap_or(resting_hr);
    // Demonstration contrast at matched intrinsic baseline. The baseline
    // must not be the affected ECG under evaluation. Keep feedback intact.
    let base_hr0 = if input.hcn4_sinus_lof {
        (reference_hr - 14.0).max(30.0)
    } else {
        reference_hr
    };
    let circ_active = input.circadian_svr_log_delta != 0.0 || input.circadian_hr_delta_bpm != 0.0;
    let hr0 = if circ_active {
        (base_hr0 + input.circadian_hr_delta_bpm).clamp(35.0, 180.0)
    } else {
        base_hr0
    };
    let sv0 = if ctx.is_male { 76.0 } else { 64.0 }; // mL/beat
    let base_co0 = base_hr0 * sv0 / 1000.0; // L/min
    let co0 = hr0 * sv0 / 1000.0; // L/min
    let base_map0 = if ctx.is_male { 92.0 } else { 88.0 }; // mmHg
    let cvp0 = 4.0_f64; // mmHg
    // NREM sleep centrally resets the baroreflex operating point downward
    // (Silvani & Dampney 2013 Physiol Rev); zero change when circadian delta == 0.
    let svr0 = if circ_active {
        ((base_map0 - cvp0) / base_co0) * input.circadian_svr_log_delta.exp()
    } else {
        (base_map0 - cvp0) / base_co0
    };
    let map0 = if circ_active {
        (cvp0 + co0 * svr0).clamp(45.0, 160.0)
    } else {
        base_map0
    };
    let vertical_head_m = if ctx.is_male { 0.30 } else { 0.27 }; // heart-to-carotid vertical separation
    let v_venous_total = venous_reservoir_ml(ctx.is_male); // mL stressed + poolable venous
    let kv_preload = 0.55 * v_venous_total;
    let c_venous = venous_compliance(ctx.is_male, input.scheduled_tilt); // mL/mmHg
    let c_arterial = 1.8_f64; // mL/mmHg

    let beta1_occ = if input.couple_host_context {
        input.beta1_blockade_occ.max(ctx.host_beta_blocker_occ)
    } else {
        input.beta1_blockade_occ
    };
    let acei_occ = if input.couple_host_context {
        input.ace_inhibition_fraction.max(ctx.host_acei_occ)
    } else {
        input.ace_inhibition_fraction
    };
    let beta_eff = (1.0 - beta1_occ).clamp(0.0, 1.0);
    let effort = work_recruitment(input.exercise_drive);
    // Thermal acceleration of the intrinsic and recruited pacemaker.
    // Illustrative Q10. Keep beta inhibition on adrenergic recruitment
    // and the existing age ceiling. The pressure reflex still sees both
    // reduced venous return and the added parallel skin conductance.
    let heat = input.exercise_heat;
    let thermal_rate = (hr0 + (71. * beta_eff + 18.) * effort)
        * (heat.rise_c * std::f64::consts::LN_2 / 10.).exp_m1();

    // Sympathetic & parasympathetic equilibrium at S0=0.4, V0=0.6
    let s0 = 0.4_f64;
    let v0 = 0.6_f64;
    let logit_s0 = (s0 / (1.0 - s0)).ln();
    let logit_v0 = (v0 / (1.0 - v0)).ln();
    let brs_scale = ctx.age_brs_scale.clamp(0.15, 1.5);
    let g_s = 1.6_f64 * brs_scale;
    let g_v = 1.5_f64 * brs_scale;
    let p_width = 22.0_f64; // mmHg (stable human baroreflex open-loop gain ~2.5)
    let g_beta_hr = 42.0_f64; // bpm per unit S
    let g_vh_hr = 22.0_f64; // bpm per unit V
    let g_ino = 0.25_f64;
    let g_alpha_svr = 0.65_f64;
    let ang2_0 = 1.0_f64;
    let ang2_eff = ang2_0 * (1.0 - acei_occ);
    let tau_p = 0.18_f64; // min venous pooling time constant
    let tau_b = 0.05_f64; // min carotid baroreceptor lag
    let tau_s = 0.10_f64; // min sympathetic effector lag
    let tau_v = 0.03_f64; // min fast vagal effector lag
    let tau_hr = 0.04_f64; // min SA-node lag

    // Ventilatory & gas baselines
    let paco2_0 = REFERENCE_PACO2;
    let f0 = REST_FREQUENCY;
    let (ve0, vd_l) = reference_ventilation(input.vco2_stpd_l_min, ctx.is_male);
    let tau_c = 1.5_f64; // min central CO2 lag
    let tau_o = 0.12_f64; // min fast carotid O2 lag
    let p_crit_o2 = 65.0_f64; // mmHg hypoxic inflection
    let k_o_half = 18.0_f64;
    let k_c_gain = 0.55 * input.central_co2_gain_scale; // L/min/mmHg
    let k_p_gain = 0.18 * input.central_co2_gain_scale; // fast peripheral CO2 component
    let k_o_gain = 10.0 * input.peripheral_o2_gain_scale; // hypoxic drive L/min
    let emax_opioid = 1.0_f64; // No fixed positive ventilation floor (Spec §2)
    let pb_mmhg = 760.0_f64;
    let ph2o_mmhg = 47.0_f64;
    let oxygen_sample = input.arterial_ph.or(acid_sample);

    // Carbon store: effective distribution volume so steady state matches 863*VCO2/VA
    // Using linearised CO2 dissociation slope around PaCO2=40 (0.045 mmol/L/mmHg * 18 L = 0.81 mmol/mmHg)
    let co2_cap_mmol_per_mmhg = if ctx.is_male { 0.90 } else { 0.78 };
    let mut paco2 = input.isocapnic_paco2_mmhg.unwrap_or(paco2_0);
    let mut n_c_store = paco2 * co2_cap_mmol_per_mmhg;

    let mut v_pool = 0.0_f64;
    let mut skin_pool = 0.0_f64;
    let mut v_central = v_venous_total;
    let mut b_baro = 0.0_f64;
    let mut symp = s0;
    let mut vagal = v0;
    let mut hr = hr0;
    let mut map = map0;
    let mut sv = sv0;
    let mut co = co0;
    let mut svr = svr0;
    let mut pcar = map0;

    let mut c_cent = 0.0_f64;
    let mut o_periph = 0.0_f64;
    let mut ve = ve0 * (1.0 - input.airway_obstruction_fraction);
    let mut va = (ve - f0 * vd_l).max(0.0);
    let mut resp_f = f0;
    let mut resp_vt = if f0 > 0.0 { ve / f0 } else { 0.0 };
    let mut g_vagal_gi = 0.0_f64;

    let mut phi_beats = 0.0_f64;
    let mut resp_phase = 0.0_f64;
    let mut beat_times_min: Vec<f64> = Vec::new();

    let t_end = input.horizon_hours.map_or(input.elapsed_min, |h| (60. * h).min(input.elapsed_min));
    let sensed = input.airway_aa_mmhg > 0. || input.isocapnic_paco2_mmhg.is_some() || input.prescribed_pao2_mmhg.is_some()
        || input.arterial_ph.is_some() || ctx.host_pao2_mmhg < 60.
        || (input.couple_host_context && ctx.host_pao2_mmhg < 65.);
    let ph = input.arterial_ph.or(acid_sample).unwrap_or(7.4);
    let fixed = input.isocapnic_paco2_mmhg.map(|p| gas_drive(p, ph));
    let work_acid = acid_sample.map_or(0., |p| gas_drive(paco2_0, p).acid);
    let mut acid_periph = 0.;
    let t_tilt = input.tilt_start_min.unwrap_or(0.0);
    let t_op = input.opioid_start_min.unwrap_or(0.0);
    let t_ant = input.antagonist_start_min.unwrap_or(0.0);

    let mut bps = vec![0.0_f64, t_end];
    push_unique_bp(&mut bps, t_tilt, t_end);
    push_unique_bp(&mut bps, t_op, t_end);
    push_unique_bp(&mut bps, t_ant, t_end);
    bps.sort_by(|a, b| a.total_cmp(b));
    bps.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);

    let k_op_decay = std::f64::consts::LN_2 / input.opioid_half_life_min;
    let k_ant_decay = std::f64::consts::LN_2 / input.antagonist_half_life_min;

    // Resting normoxic room-air alveolar-gas baseline (~92.4325 mmHg at FiO2=0.2095, PaCO2=40, RQ=0.82).
    // When `couple_host_context` is true and host `ctx.host_pao2_mmhg` shows a gas-exchange deficit
    // (e.g., viral ARDS shunt dropping PaO2 to 15 mmHg), preserve that A-a deficit continuously
    // across the entire integration rather than overwriting PaO2 back to 92.43 mmHg!
    let pao2_model_base = exchanged_po2(input.fio2, paco2_0, GAS_RATIO, oxygen_sample)
        .clamp(15.0, 650.0);
    let host_aa_deficit = if (input.couple_host_context || ctx.host_pao2_mmhg < 60.) && input.prescribed_pao2_mmhg.is_none() {
        (pao2_model_base - ctx.host_pao2_mmhg.clamp(15.0, 650.0)).max(0.0)
    } else {
        0.0
    };

    // In an obstructive challenge use the host's pre-obstruction arterial
    // operating point. Otherwise infinitesimal narrowing would jump from
    // the host 95 mmHg to the local solver's 92.43 mmHg reference.
    let host_aa_deficit = if input.airway_aa_mmhg > 0. {
        let room_air = default_fio2() * (pb_mmhg - ph2o_mmhg)
            - paco2_0 * (default_fio2() + (1. - default_fio2()) / rq) - AIR_AA;
        room_air - ctx.host_pao2_mmhg + input.airway_aa_mmhg
    } else {
        host_aa_deficit
    };
    let mut min_map = map0;
    let mut max_hr = hr0;
    let mut min_va = va;
    let mut max_paco2 = paco2;
    let mut last_u_mu = 0.0_f64;
    let mut last_pao2: Option<f64> = Some(
        input
            .prescribed_pao2_mmhg
            .unwrap_or_else(|| (pao2_model_base - host_aa_deficit).clamp(15.0, 650.0)),
    );
    let mut unavailable_reason: Option<&'static str> = None;

    let mut cur_t = 0.0_f64;
    for &next_t in bps.iter().skip(1) {
        let seg_len = next_t - cur_t;
        if seg_len <= 0.0 {
            continue;
        }
        // Fine step <= 0.1 s (1/600 min) for fast postural/HRV transients; cap steps cleanly for long windows
        let target_dt = if t_end <= 30.0 {
            1.0 / 600.0
        } else if t_end <= 180.0 {
            1.0 / 120.0
        } else {
            0.05
        };
        let steps = ((seg_len / target_dt).ceil() as usize).max(1);
        let dt = seg_len / (steps as f64);
        // These time constants are invariant within one event-bounded interval.
        let alpha_p = -(-dt / tau_p).exp_m1();
        let alpha_b = -(-dt / tau_b).exp_m1();
        let alpha_s = -(-dt / tau_s).exp_m1();
        let alpha_v = -(-dt / tau_v).exp_m1();
        let alpha_hr = -(-dt / tau_hr).exp_m1();
        let alpha_c = -(-dt / tau_c).exp_m1();
        let alpha_o = -(-dt / tau_o).exp_m1();
        let alpha_vent = -(-dt / 0.12).exp_m1();
        let alpha_gut = -(-dt / 0.5).exp_m1();

        // The scheduled, pump-only observation has constant forcing. HRV
        // and respiratory phase are not consumed there (no RSA). Prove a
        // fixed point on all feedback coordinates before ending the loop.
        let held = !report && input.scheduled_tilt && exposure.is_none()
            && input.initial_posture_deg == input.tilt_angle_deg
            && input.rsa_amplitude_bpm == 0. && input.opioid_effect_ratio == 0.
            && next_t == t_end;
        let held_sine = held.then(|| input.tilt_at(cur_t + 0.5 * dt).to_radians().sin().max(0.));
        let pool_target = |symp: f64, sin_tilt: f64| {
            let g_scale = input.gravity_m_s2 / 9.80665;
            let ven_constr = (0.25 * (symp - s0)).clamp(-0.1, 0.35);
            let v_pool_target = (v_venous_total
                * input.venous_pooling_fraction
                * sin_tilt
                * g_scale.min(2.0)
                * (1.0 - input.muscle_pump_fraction)
                * (1.0 - ven_constr))
                .clamp(0.0, 0.65 * v_venous_total);
            v_pool_target + heat.pool_ml
        };
        let tone = |b_baro: f64, chemo: f64, chemo_symp: f64| {
            let s_target = logistic(
                logit_s0 - g_s * b_baro
                    + 0.9 * input.exercise_drive
                    + 1.35 * input.non_exercise_sympathetic_drive
                    + chemo_symp,
            );
            let v_target = logistic(
                logit_v0 + g_v * b_baro
                    - 0.8 * input.exercise_drive
                    - 1.25 * input.non_exercise_sympathetic_drive - 1.15 * chemo,
            );
            (s_target, v_target)
        };
        let rate = |symp: f64, vagal: f64, rsa: f64| {
            let hr_ceiling = if input.exercise_drive > 0.0 {
                ctx.age_hr_max_bpm
                    .map(|cap| cap.max(hr0).clamp(90.0, 210.0))
                    .unwrap_or(210.0)
            } else {
                210.0
            };
            let hr_target = (hr0 + g_beta_hr * (beta_eff * symp - s0) - g_vh_hr * (vagal - v0) + rsa
                + 71. * beta_eff * effort + 18. * effort + thermal_rate)
                .clamp(30.0, hr_ceiling);
            hr_target
        };
        let circulation = |symp: f64, v_central: f64, hr: f64, map: f64, tilt_deg: f64| {
            let preload_ratio =
                hill(v_central, kv_preload) / hill(v_venous_total, kv_preload);
            let ino_factor = (1.0 + g_ino * (beta_eff * symp - s0)).clamp(0.5, 1.6);
            let sv = (sv0 * preload_ratio * ino_factor * (1. + 0.48 * beta_eff * effort)).clamp(15.0, 160.0);
            let co = hr * sv / 1000.0;
            let mut svr = svr0
                * (g_alpha_svr * (symp - s0)
                    + input.angiotensin_support_gain * (ang2_eff - ang2_0))
                    .exp();
            if effort > 0. {
                // Parallel muscle conductance with local sympatholysis.
                svr = svr0 / (svr0 / svr + 3.0 * effort);
                if heat.skin_l_min > 0. {
                    svr = 1. / (1. / svr + heat.skin_l_min / (map0 - cvp0));
                }
            }
            // A pressure shortfall due to cranial compression recruits
            // vascular tone. Any bradycardia comes from the same carotid
            // feedback loop, never an independent HR subtraction.
            if input.intracranial_mmhg > 10. && !input.freeze_baroreflex {
                let drop = crate::cerebral_autoreg::head_drop(tilt_deg, input.gravity_m_s2);
                svr += crate::cerebral_autoreg::pressor(map, input.intracranial_mmhg, drop) / co;
            }
            let cvp = (cvp0 + (v_central - v_venous_total) / c_venous).clamp(-2.0, 20.0);
            (sv, co, svr, cvp)
        };
        let mut gas_fixed = false;
        for j in 0..steps {
            let probe = held && j % 32 == 31;
            let before = probe.then(|| [v_pool, b_baro, symp, vagal, hr, map, c_cent,
                acid_periph, o_periph, ve, va, n_c_store, paco2, g_vagal_gi].map(f64::to_bits));
            let t_mid = cur_t + 0.5 * dt;
            // Posture angle (smooth ramp over 0.05 min when tilt starts)
            let tilt_deg = input.tilt_at(t_mid);
            let sin_tilt = held_sine.unwrap_or_else(|| tilt_deg.to_radians().sin().max(0.));

            // Conservative venous pooling transfer (V_central + V_pool == V_venous_total)
            let v_pool_target = pool_target(symp, sin_tilt);
            let d_pool = alpha_p * (v_pool_target - v_pool);
            v_pool = (v_pool + d_pool).clamp(0.0, 0.70 * v_venous_total);
            v_central = v_venous_total - v_pool;
            // Same time constant as the total. This is a decomposition,
            // not a second transfer. The scheduled clock already supplies
            // its own postural pressure and exercise recruitment.
            if !input.scheduled_tilt && heat.pool_ml != 0. {
                skin_pool += alpha_p * (heat.pool_ml - skin_pool);
            }

            // Hydrostatic carotid pressure
            let hydro_drop =
                BLOOD_DENSITY_KG_M3 * input.gravity_m_s2 * vertical_head_m * sin_tilt / MMHG_PA;
            pcar = map - hydro_drop;

            // Baroreceptor & autonomic S/V update (non-exercise central stress/sepsis/pain/fever
            // resets the baroreflex operating point upward per Guyenet 2006 PMID 16760914;
            // exact map0 when non_exercise_sympathetic_drive == 0.0).
            // The respiratory stress signal resets the sympathetic operating
            // point. Otherwise a rising MAP nearly cancels the carotid drive.
            let chemo = if sensed {
                let oxygen = input.peripheral_o2_gain_scale * o_periph;
                let carbon = input.central_co2_gain_scale * c_cent.max(0.) / 24.;
                (oxygen + carbon + acid_periph).min(1.5)
            } else { 0. };
            let map_setpoint = map0 + 32.0 * input.non_exercise_sympathetic_drive + 30. * chemo + 22. * effort;
            // Manual passive tilt reduces pulsatile stretch as filling
            // falls. Linear Windkessel approximation: PP = SV/Ca, with
            // half of the pulse above the mean. Sense only the increment
            // lost to gravity at fixed inotropy, never the thermal pool
            // or the absolute resting pulse. Preserve the MAP readout.
            let unloading = if !input.scheduled_tilt && v_pool > skin_pool {
                let fill = hill(v_venous_total - skin_pool, kv_preload);
                let lost = fill - hill(v_central, kv_preload);
                sv0 * lost / (hill(v_venous_total, kv_preload) * 2. * c_arterial)
            } else {
                0.
            };
            let b_target = (pcar - map_setpoint - unloading) / p_width;
            b_baro += alpha_b * (b_target - b_baro);

            let chemo_symp = if sensed { 1.35 * chemo } else {
                0.4 * o_periph + 0.015 * (paco2 - paco2_0).max(0.0)
            };
            if !input.freeze_baroreflex {
                let (s_target, v_target) = tone(b_baro, chemo, chemo_symp);
                symp += alpha_s * (s_target - symp);
                vagal += alpha_v * (v_target - vagal);
            }

            // Heart rate, RSA, SV, SVR, MAP
            let rsa = if input.rsa_amplitude_bpm > 0.0 {
                let vagal_mod = (vagal / v0).clamp(0.0, 1.8);
                input.rsa_amplitude_bpm * vagal_mod * resp_phase.sin()
            } else {
                0.0
            };
            let hr_target = rate(symp, vagal, rsa);
            hr += alpha_hr * (hr_target - hr);

            let cvp;
            (sv, co, svr, cvp) = circulation(symp, v_central, hr, map, tilt_deg);
            // Stable exact exponential relaxation toward instantaneous Windkessel balance MAP_eq = CVP + CO*SVR
            let tau_art = (c_arterial * svr / 1000.0).max(0.01);
            let map_eq = (cvp + co * svr).clamp(20.0, 240.0);
            map += -(-dt / tau_art).exp_m1() * (map_eq - map);

            // Beat phase integration for HRV (linear crossing interpolation)
            if !held {
                let phi_next = phi_beats + hr * dt;
                let k_prev = phi_beats.floor() as i64;
                let k_next = phi_next.floor() as i64;
                if k_next > k_prev && hr > 0.0 {
                    for k in (k_prev + 1)..=k_next {
                        let frac = ((k as f64) - phi_beats) / (phi_next - phi_beats);
                        let t_cross = cur_t + frac.clamp(0.0, 1.0) * dt;
                        beat_times_min.push(t_cross);
                    }
                }
                phi_beats = phi_next;

            }

            // During a held pump-only sample these equations are autonomous:
            // no posture/pressure input to the gas store, no changing opioid
            // occupancy, and no RSA consumer of respiratory phase. Keep the
            // cardiovascular loop running even if the gas subsystem settles.
            if !gas_fixed {
                // --- Chemoreflex & Competitive Opioid/Antagonist ---
                let cu_op = if cur_t + 1e-12 >= t_op && input.opioid_effect_ratio > 0.0 {
                    input.opioid_effect_ratio * (-(t_mid - t_op).max(0.0) * k_op_decay).exp()
                } else {
                    0.0
                };
                let cu_ant = if cur_t + 1e-12 >= t_ant && input.antagonist_effect_ratio > 0.0 {
                    input.antagonist_effect_ratio * (-(t_mid - t_ant).max(0.0) * k_ant_decay).exp()
                } else {
                    0.0
                };
                // Competitive occupancy: zero when cu_op == 0 regardless of cu_ant!
                let u_mu = if cu_op <= 0.0 {
                    0.0
                } else {
                    cu_op / (1.0 + cu_op + cu_ant)
                };
                last_u_mu = u_mu;

                // Alveolar & arterial O2 (preserves live host gas-exchange A-a deficit when coupled)
                let pao2_now: Option<f64> = if let Some(po2) = input.prescribed_pao2_mmhg {
                    unavailable_reason = None;
                    Some(po2)
                } else if va < 0.05 {
                    unavailable_reason = Some("apnoea_beyond_steady_alveolar_gas_domain");
                    None
                } else {
                    unavailable_reason = None;
                    let arterial = exchanged_po2(input.fio2, paco2, rq, oxygen_sample);
                    Some((arterial - host_aa_deficit).clamp(15.0, 650.0))
                };
                last_pao2 = pao2_now;

                let pao2_for_sensor = pao2_now.unwrap_or(30.0);
                let drive = if sensed {
                    let gas = fixed.unwrap_or_else(|| gas_drive(paco2, ph));
                    c_cent += alpha_c * (gas.central - c_cent);
                    acid_periph += alpha_o * (gas.acid - acid_periph);
                    o_periph += alpha_o * (hill((60. - pao2_for_sensor).max(0.), k_o_half) - o_periph);
                    // Saturated central response above 90 mmHg. Keep the true
                    // measured gas for readout and never bypass receptor blockade.
                    ve0 + input.central_co2_gain_scale * (0.70 * c_cent + 0.19 * gas.rapid)
                        + k_o_gain * o_periph + 8. * acid_periph
                } else {
                    // The free-running CO2 store drives the original respiratory
                    // drug assay when no external arterial sample is prescribed.
                    c_cent += alpha_c * ((paco2 - paco2_0) - c_cent);
                    let o_target = hill((p_crit_o2 - pao2_for_sensor).max(0.0), k_o_half);
                    o_periph += alpha_o * (o_target - o_periph);
                    acid_periph += alpha_o * (work_acid - acid_periph);
                    ve0 + k_c_gain * c_cent + k_p_gain * (paco2 - paco2_0) + k_o_gain * o_periph
                        + 8. * acid_periph
                };
                let sedative=exposure.map_or(1.,|v|v.surface(((t_end-t_mid)*60e6).round() as u64,cu_ant).0);
                // Extra metabolic drive is upstream of airway and drug effects.
                // Keep resting VE and breathing frequency as the reference.
                let drive = drive + work_ve;
                let ve_target =
                    sedative * drive.max(0.0) * (1.0 - emax_opioid * u_mu) * (1.0 - input.airway_obstruction_fraction);
                ve += alpha_vent * (ve_target - ve);

                // Split VE between frequency and tidal volume smoothly, constrained by f * VT = VE
                resp_f = breathing_frequency(ve, ve0);
                if work_ve > 0. && heat.rise_c > 0. {
                    // The ordinary frequency response plateaus at high work.
                    // Assign the thermal share to faster breaths at unchanged
                    // tidal volume, using achieved VE after receptor inhibition.
                    let frac = (THERMAL_VE_PER_C * heat.rise_c / (ve0 + work_ve)).min(1.);
                    if ve > ve0 {
                        let nonthermal = (ve * (1. - frac)).max(ve0);
                        resp_f = (breathing_frequency(nonthermal, ve0) * ve / nonthermal).min(48.);
                    }
                }
                resp_vt = if resp_f > 0.0 { ve / resp_f } else { 0.0 };
                va = resp_f * (resp_vt - vd_l).max(0.0);
                resp_phase += 2.0 * std::f64::consts::PI * (resp_f.max(12.0) / 1.0) * dt;

                // Carbon store ledger (never divides by VA at apnoea!)
                if let Some(p_clamp) = input.isocapnic_paco2_mmhg {
                    paco2 = p_clamp;
                    n_c_store = paco2 * co2_cap_mmol_per_mmhg;
                } else {
                    let prod_mmol_min = (input.vco2_stpd_l_min + extra_co2) / MOLAR_VOL_STPD_L_MMOL;
                    let k_elim = va / (863.0 * MOLAR_VOL_STPD_L_MMOL * co2_cap_mmol_per_mmhg);
                    if k_elim > 0.0 {
                        let eq_nc = prod_mmol_min / k_elim;
                        n_c_store += -(-k_elim * dt).exp_m1() * (eq_nc - n_c_store);
                    } else {
                        n_c_store += prod_mmol_min * dt;
                    }
                    paco2 = (n_c_store / co2_cap_mmol_per_mmhg).clamp(12.0, 140.0);
                }
            }

            // Vagal GI enteric state
            g_vagal_gi += alpha_gut * (input.vagal_gi_command - g_vagal_gi);

            // Track extrema
            min_map = min_map.min(map);
            max_hr = max_hr.max(hr);
            min_va = min_va.min(va);
            max_paco2 = max_paco2.max(paco2);

            cur_t += dt;
            if let Some(state) = before {
                let after = [v_pool, b_baro, symp, vagal, hr, map, c_cent,
                    acid_periph, o_periph, ve, va, n_c_store, paco2, g_vagal_gi].map(f64::to_bits);
                if state == after {
                    break;
                }
                // Same one-step bit test as the full fixed point, restricted
                // to all seven respiratory feedback coordinates.
                gas_fixed = state[6..13] == after[6..13];
                // With a stationary gas store, the other five equations
                // are algebraic in MAP. Solve their joint residual using
                // safeguarded secants within the same Windkessel bounds.
                // No failed trial mutates ODE state.
                if STEADY && j == 31 && gas_fixed && !sensed && seg_len >= 10.
                    && !input.freeze_baroreflex && input.intracranial_mmhg <= 10.
                    && input.vagal_gi_command == 0. && beta_eff == 1. && acei_occ == 0.
                    && input.non_exercise_sympathetic_drive == 0. && input.gravity_m_s2 == 9.80665
                    && input.circadian_svr_log_delta == 0. && input.circadian_hr_delta_bpm == 0.
                    && brs_scale == 1. && input.venous_pooling_fraction == default_pool_fraction()
                {
                    let at = |p: f64| {
                        let (s, v) = tone((p - hydro_drop - map_setpoint) / p_width, chemo, chemo_symp);
                        let pool = pool_target(s, sin_tilt);
                        let rate = rate(s, v, 0.);
                        let (_, flow, resistance, cvp) = circulation(s, v_venous_total - pool, rate, p, tilt_deg);
                        ((cvp + flow * resistance).clamp(20., 240.) - p, pool, rate, resistance)
                    };
                    let (mut lo, mut hi) = (20., 240.);
                    let mut p = map;
                    let mut previous = (lo, at(lo).0);
                    let mut converged = false;
                    for _ in 0..32 {
                        let (r, pool, rate, resistance) = at(p);
                        if r.abs() <= 1e-13 {
                            converged = true;
                            map = p;
                            v_pool = pool;
                            v_central = v_venous_total - pool;
                            hr = rate;
                            svr = resistance;
                            break;
                        }
                        if r > 0. { lo = p; } else { hi = p; }
                        let next = p - r * (p - previous.0) / (r - previous.1);
                        previous = (p, r);
                        p = if lo < next && next < hi { next } else { (lo + hi) * 0.5 };
                    }
                    if converged { break; }
                }
            }
        }
    }

    // The sensor used the opening CO2 of each ODE substep. Report the
    // hypoxic gas pair at the closing sample, including a zero-time clamp.
    if input.fio2 < AIR_O2 && input.prescribed_pao2_mmhg.is_none() && last_pao2.is_some() {
        let arterial = exchanged_po2(input.fio2, paco2, rq, oxygen_sample);
        last_pao2 = Some((arterial - host_aa_deficit).clamp(15., 650.));
    }

    // Compute HRV metrics from exact beat-crossing NN intervals (ms)
    let mut nns_ms: Vec<f64> = Vec::new();
    for w in beat_times_min.windows(2) {
        nns_ms.push((w[1] - w[0]) * 60000.0);
    }
    let nn_count = nns_ms.len();
    let (mean_nn_ms, sdnn_ms, rmssd_ms) = if nn_count >= 2 {
        let mean = nns_ms.iter().sum::<f64>() / (nn_count as f64);
        let var = nns_ms.iter().map(|&x| (x - mean) * (x - mean)).sum::<f64>()
            / ((nn_count - 1) as f64);
        let sq_diff = nns_ms
            .windows(2)
            .map(|w| (w[1] - w[0]) * (w[1] - w[0]))
            .sum::<f64>()
            / ((nn_count - 1) as f64);
        (mean, var.max(0.0).sqrt(), sq_diff.max(0.0).sqrt())
    } else {
        (60000.0 / hr.max(1.0), 0.0, 0.0)
    };

    let antral_amplitude_ratio = (0.35 * g_vagal_gi).exp();
    let gi_emptying_rate_mult = if input.gi_emptying_sensitivity == 0.0 {
        1.0
    } else {
        (input.gi_emptying_sensitivity * g_vagal_gi).exp()
    };
    let venous_res = (v_central + v_pool - v_venous_total).abs();

    let report_json = || {
        let mut json = json!({
            "active": true,
            "role": "illustrative_mechanism",
            "parameter_revision": "synthetic_mechanism_v1",
            "as_of_min": round4(t_end),
            "subject_sex": if ctx.is_male { "male_ref" } else { "female_ref" },
            "baroreflex": {
                "map_mmhg": round4(map),
                "min_map_mmhg": round4(min_map),
                "carotid_pressure_mmhg": round4(pcar),
                "hr_bpm": round4(hr),
                "max_hr_bpm": round4(max_hr),
                "sv_ml": round4(sv),
                "cardiac_output_l_min": round4(co),
                "svr_mmhg_min_l": round4(svr),
                "sympathetic_drive": round6(symp),
                "exercise_drive": round4(input.exercise_drive),
                "parasympathetic_drive": round6(vagal),
                "pooled_venous_ml": round4(v_pool),
                "central_venous_ml": round4(v_central),
                "venous_volume_residual_ml": venous_res,
                "baroreflex_frozen": input.freeze_baroreflex,
            },
            "hrv": {
                "window_min": round4(t_end),
                "stationary_5min_standard_met": t_end >= 5.0,
                "beat_count": beat_times_min.len(),
                "nn_interval_count": nn_count,
                "excluded_ectopy_count": 0,
                "mean_nn_ms": round4(mean_nn_ms),
                "sdnn_ms": round6(sdnn_ms),
                "rmssd_ms": round6(rmssd_ms),
            },
            "chemoreflex_and_ventilation": {
                "ve_l_min_btps": round4(ve),
                "va_l_min_btps": round4(va),
                "min_va_l_min_btps": round4(min_va),
                "respiratory_rate_bpm": round4(resp_f),
                "tidal_volume_l": round4(resp_vt),
                "dead_space_l": round4(vd_l),
                "paco2_mmhg": round4(paco2),
                "max_paco2_mmhg": round4(max_paco2),
                "pao2_mmhg": last_pao2.map(round4),
                "opioid_mu_occupancy": round6(last_u_mu),
                "airway_obstruction_fraction": round4(input.airway_obstruction_fraction),
                "unavailable_reason": unavailable_reason,
            },
            "vagal_gi": {
                "enteric_vagal_state": round6(g_vagal_gi),
                "antral_amplitude_ratio": round6(antral_amplitude_ratio),
                "gi_emptying_rate_mult": round6(gi_emptying_rate_mult),
            },
            "pmids": AUTONOMIC_PMIDS,
        });

        if input.fio2 < AIR_O2 {
            // Saturation proxy of this controller sample only. No pulse
            // oximeter measurement error or chronic acclimatisation model.
            if let Some(po2) = last_pao2 {
                let affinity = affinity_at(oxygen_ph(paco2, oxygen_sample));
                json["chemoreflex_and_ventilation"]["spo2_pct"] =
                    json!(round4(100. * saturation(po2, affinity)));
            }
        }
        if sensed {
            json["chemoreflex_and_ventilation"]["sensors"] = json!({
                "arterial_ph": input.arterial_ph,
                "central_co2_drive_mmhg_equiv": round6(c_cent),
                "carotid_hypoxia": round6(o_periph),
                "carotid_acidaemia": round6(acid_periph),
                "co2_drive_saturated": paco2 >= 90.,
                "gas_sample_held": fixed.is_some(),
            });
        }
        if input.non_exercise_sympathetic_drive > 0.0 {
            json["baroreflex"]["non_exercise_sympathetic_drive"] =
                json!(round4(input.non_exercise_sympathetic_drive));
            json["baroreflex"]["non_exercise_pmids"] = json!(NON_EXERCISE_PMIDS);
        }
        if input.hcn4_sinus_lof {
            json["experimental_g3"] = json!({
                "HCN4": "heterozygous_sinus_lof",
                "intrinsic_hr_bpm": hr0,
                "scope": "Illustrative sinus offset only. No LVNC, Brugada or G811E inference."
            });
        }
        json
    };
    let json = if report { report_json() } else { Value::Null };
    // The stressed-volume roots use the four-decimal resting afterload.
    // Anchor only that fixed reference. Carry the full relative resistance
    // including intrinsic rate changes, tone and parallel muscle conductance.
    let resting_svr = (map0 - cvp0) / (resting_hr * sv0 / 1000.);
    AutonomicOutput {
        pump_svr_mmhg_min_l: round4(resting_svr) * (svr / resting_svr),
        exercise_drive: input.exercise_drive,
        pooled_venous_ml: v_pool,
        tilt_pool_ml: if input.scheduled_tilt { 0. } else { (v_pool - skin_pool).max(0.) },
        active: true,
        map_mmhg: map,
        hr_bpm: hr,
        va_l_min: va,
        paco2_mmhg: paco2,
        pao2_mmhg: last_pao2,
        sdnn_ms,
        rmssd_ms,
        gi_emptying_rate_mult,
        venous_volume_residual_ml: venous_res,
        json,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ctx(is_male: bool) -> AutonomicContext {
        AutonomicContext {
            is_male,
            host_beta_blocker_occ: 0.0,
            host_acei_occ: 0.0,
            host_pao2_mmhg: 95.0,
            age_brs_scale: 1.0,
            age_hr_max_bpm: None,
        }
    }

    #[test]
    fn oxygen_mixing_conserves_content_across_inspired_tensions() {
        for co2 in [28., 35., 40., 50.] {
            let alveolar = |f: f64| f * 713. - co2 * (f + (1. - f) / GAS_RATIO);
            let air = alveolar(AIR_O2);
            let affinity = affinity_at(oxygen_ph(co2, None));
            let c = |p| blood_content(p, affinity);
            let ca = c(air - 10.);
            let q = (c(air) - ca) / (c(air) - 0.75 * ca);
            let mut last = 0.;
            for f in [0.10, 0.12, 0.14, 0.17, AIR_O2 - 1e-10, AIR_O2] {
                let cap = alveolar(f);
                let p = exchanged_po2(f, co2, GAS_RATIO, None);
                assert!(p > last && p < cap);
                assert!((c(p) - ((1. - q) * c(cap) + q * 0.75 * c(p))).abs() < 1e-12);
                last = p;
            }
            for f in [AIR_O2, default_fio2(), 0.21, 1.] {
                assert_eq!(exchanged_po2(f, co2, GAS_RATIO, None), alveolar(f) - 10.);
            }
        }
    }

    #[test]
    fn acute_affinity_respects_sample_and_left_shifts_only_bound_oxygen() {
        let standard = saturation(50., 1.);
        assert_eq!(affinity_at(oxygen_ph(40., None)), 1.);
        assert!(saturation(50., affinity_at(oxygen_ph(32., None))) > standard);
        assert_eq!(oxygen_ph(32., Some(7.3)), 7.3);
        for male in [false, true] {
            let clamped = |ph| evaluate_autonomic(&AutonomicInput {
                enabled: true, fio2: 0.14, elapsed_min: 0., arterial_ph: ph,
                isocapnic_paco2_mmhg: Some(32.), prescribed_pao2_mmhg: Some(50.),
                ..Default::default()
            }, ctx(male));
            let read = |ph| {
                let x = clamped(ph);
                assert_eq!(x.pao2_mmhg, Some(50.));
                x.json["chemoreflex_and_ventilation"]["spo2_pct"].as_f64().unwrap()
            };
            assert_eq!(read(Some(7.4)), round4(100. * standard));
            assert!(read(None) > read(Some(7.4)) && read(Some(7.3)) < read(Some(7.4)));
            let mut prior = 0.;
            for f in [0.10, 0.13, 0.16, 0.20] {
                let out = evaluate_autonomic(&AutonomicInput {
                    enabled: true, fio2: f, elapsed_min: 5., ..Default::default()
                }, ctx(male));
                let p = out.pao2_mmhg.unwrap();
                assert_eq!(p, exchanged_po2(f, out.paco2_mmhg, GAS_RATIO, None));
                let pct = out.json["chemoreflex_and_ventilation"]["spo2_pct"].as_f64().unwrap();
                assert!(pct > prior && pct <= 100.);
                prior = pct;
            }
        }
    }

    #[test]
    fn repeated_host_airway_windows_match_direct_reflex_integration() {
        let airway = AutonomicInput {
            enabled: true,
            elapsed_min: 15.,
            airway_obstruction_fraction: 0.4,
            airway_aa_mmhg: 20.,
            ..Default::default()
        };
        for male in [false, true] {
            let c = ctx(male);
            let check = |input: &AutonomicInput| {
                let direct = integrate_window(input, c, None);
                assert_eq!(evaluate_autonomic(input, c), direct);
                assert_eq!(evaluate_autonomic(input, c), direct);
            };
            check(&airway);
            // Neither derived value is in the serialized input itself.
            check(&AutonomicInput { airway_aa_mmhg: 30., ..airway.clone() });
            check(&AutonomicInput { hcn4_sinus_lof: true, ..airway.clone() });
            check(&AutonomicInput { elapsed_min: 7.5, ..airway.clone() });
            check(&airway);
        }
    }

    #[test]
    fn gas_plateau_hypercapnia_acid_and_severe_hypoxia() {
        for male in [false, true] {
            let at = |p, o, ph| evaluate_autonomic(&AutonomicInput {
                enabled: true, elapsed_min: 5., arterial_ph: Some(ph),
                isocapnic_paco2_mmhg: Some(p), prescribed_pao2_mmhg: Some(o),
                ..Default::default()
            }, ctx(male));
            let rest = at(40., 95., 7.4);
            for p in [38., 40., 42.] {
                for o in [75., 85., 95.] {
                    for ph in [7.38, 7.40, 7.42] {
                        let x = at(p, o, ph);
                        assert_eq!(x.hr_bpm, rest.hr_bpm);
                        assert_eq!(x.va_l_min, rest.va_l_min);
                        assert_eq!(x.map_mmhg, rest.map_mmhg);
                    }
                }
            }
            let co2 = [40., 55., 75., 120., 158.].map(|p| at(p, 95., 7.4));
            let o2 = [95., 50., 30.].map(|o| at(40., o, 7.4));
            for pair in co2[..4].windows(2).chain(o2.windows(2)) {
                assert!(pair[1].va_l_min > pair[0].va_l_min);
                assert!(pair[1].hr_bpm > pair[0].hr_bpm);
            }
            assert_eq!(co2[3].va_l_min, co2[4].va_l_min);
            assert!(at(40., 95., 7.1).hr_bpm > rest.hr_bpm);
            let mut acid = crate::systemic_homeostasis_t2::AcidBaseInput::default();
            acid.enabled = true;
            acid.elapsed_min = 240.;
            acid.copd_obstruction_fraction = 0.75;
            let host = AutonomicInput { enabled: true, ..Default::default() }
                .at_host(4., &acid, male, 100., 4., 75.);
            let result = evaluate_autonomic(&host, ctx(male));
            assert!(result.paco2_mmhg > 145. && host.arterial_ph.unwrap() < 7.);
            assert!(result.hr_bpm > rest.hr_bpm + 5.);
            assert!(result.va_l_min > rest.va_l_min && result.va_l_min < 60.);
        }
    }

    #[test]
    fn external_sensor_lag_refines_and_respects_zero_duration() {
        for male in [false, true] {
            let input = AutonomicInput {
                enabled: true, elapsed_min: 5., prescribed_pao2_mmhg: Some(30.),
                isocapnic_paco2_mmhg: Some(75.), arterial_ph: Some(7.15),
                ..Default::default()
            };
            let at = |minutes: f64| evaluate_autonomic(&AutonomicInput {
                horizon_hours: Some(minutes / 60.), ..input.clone()
            }, ctx(male));
            assert_eq!(at(0.).hr_bpm, if male {66.} else {72.});
            assert!(at(0.02).va_l_min < at(1.).va_l_min);
            for t in [0.5, 1., 2., 4.] {
                let result = at(t);
                let exact = gas_drive(75., 7.15).central * -(-t / 1.5).exp_m1();
                let got = result.json["chemoreflex_and_ventilation"]["sensors"]
                    ["central_co2_drive_mmhg_equiv"].as_f64().unwrap();
                assert!((got - exact).abs() < 1e-6);
            }
        }
    }

    #[test]
    fn speed124c_scheduled_equilibrium_and_finite_window() {
        for male in [false, true] {
            let mut peak = [0_f64; 3];
            let mut transient = 0_f64;
            for initial in [0., 27., 90.] {
                for (angle, pump, met) in [(0., 0., 1.), (27., 0.15, 1.),
                    (90., 0.05, 1.3), (90., 0.45, 2.), (90., 0.45, 3.)] {
                    for blend in [0., -(-2_f64).exp_m1() / 2., (-2_f64).exp() * -(-4_f64).exp_m1() / 4.] {
                        let mut a = AutonomicInput { enabled: true, elapsed_min: 10.,
                            exercise_drive: (met - 1.) * 3.5 / 46.5, ..Default::default() };
                        a.daily_posture((angle + (initial - angle) * blend, pump));
                        let fast = for_daily_pump(&a, ctx(male));
                        let slow = integrate_gas_window(&a, ctx(male), None, 0., 0., GAS_RATIO, None, true);
                        for (p, delta) in peak.iter_mut().zip([fast.map_mmhg - slow.map_mmhg,
                            fast.hr_bpm - slow.hr_bpm, fast.pump_svr_mmhg_min_l - slow.pump_svr_mmhg_min_l]) {
                            *p = p.max(delta.abs());
                        }
                        assert!((fast.pooled_venous_ml - slow.pooled_venous_ml).abs() < 1e-10);
                        a.elapsed_min = 1.;
                        let timed = for_daily_pump(&a, ctx(male));
                        assert_eq!(timed, for_pump(&a, ctx(male)));
                        transient = transient.max((timed.pooled_venous_ml - fast.pooled_venous_ml).abs());
                    }
                }
            }
            println!("held male={male} MAP/HR/SVR error={peak:?}, one-minute pool gap={transient} mL");
            assert!(peak.into_iter().all(|v| v < 1e-10));
            assert!(transient > 0.);
        }
    }

    #[test]
    fn speed124b_held_pump_matches_full_gas_window() {
        for male in [false, true] {
            for (angle, effort, o2, opioid, enabled) in [
                (60., 0., 95., 0., false), (90., 0.2, 95., 0., false),
                (38.7, 0.1, 50., 0., false), (88., 0., 95., 1., false),
                (60., 0., 95., 0., true), (90., 0.2, 95., 0., true),
            ] {
                let mut a = AutonomicInput {
                    enabled, elapsed_min: if enabled { 1. } else { 10. },
                    exercise_drive: effort, opioid_effect_ratio: opioid, ..Default::default()
                };
                a.daily_posture((angle, 0.05));
                let mut c = ctx(male);
                c.host_pao2_mmhg = o2;
                let fast = for_pump(&a, c);
                let mut full = integrate_gas_window(&a, c, None, 0., 0., GAS_RATIO, None, true);
                // Only the fixed-point pump stops counting diagnostic beats.
                full.json = Value::Null;
                full.sdnn_ms = fast.sdnn_ms;
                full.rmssd_ms = fast.rmssd_ms;
                assert_eq!(fast, full);
            }
        }
    }

    #[test]
    fn tilt_pressure_divider_and_causal_unloading() {
        for male in [false, true] {
            let cv = crate::cardiovascular::Input::default();
            let run = |angle, start, pump| evaluate_autonomic(&AutonomicInput {
                enabled: true, elapsed_min: 5., tilt_angle_deg: angle,
                tilt_start_min: Some(start), muscle_pump_fraction: pump, ..Default::default()
            }, ctx(male));
            let supine = run(0., 0., 0.);
            let future = run(70., 5., 0.);
            assert_eq!(future.hr_bpm, supine.hr_bpm);
            assert_eq!(postural_preload(cv, &future, false, male), cv);
            let tilt = run(70., 0., 0.);
            let pumped = run(70., 0., 1.);
            assert_eq!(pumped.tilt_pool_ml, 0.);
            assert!(tilt.hr_bpm > pumped.hr_bpm);
            let volume = manual_displacement_ml(cv, &tilt, male);
            let systemic = 72. * if male { 1. } else { 0.794 };
            let remaining = tilt.tilt_pool_ml - volume;
            assert!((volume / systemic - remaining / venous_compliance(male, false)).abs() < 1e-12);
            let offset = postural_preload(cv, &tilt, false, male).venous_recruitment_ml;
            assert!((offset - tilt.pooled_venous_ml * 0.25 + volume).abs() < 1e-12);
            assert!(tilt.venous_volume_residual_ml < 1e-12);
        }
    }

    #[test]
    fn a1_supine_zero_pooling_tilt_reflex_vs_frozen_and_zero_gravity() {
        let sup = evaluate_autonomic(
            &AutonomicInput {
                enabled: true,
                elapsed_min: 5.0,
                ..Default::default()
            },
            ctx(false),
        );
        assert_eq!(sup.json["baroreflex"]["pooled_venous_ml"], 0.0);
        assert!(sup.venous_volume_residual_ml < 1e-10);

        let intact = evaluate_autonomic(
            &AutonomicInput {
                enabled: true,
                elapsed_min: 5.0,
                tilt_angle_deg: 60.0,
                tilt_start_min: Some(1.0),
                ..Default::default()
            },
            ctx(false),
        );
        let frozen = evaluate_autonomic(
            &AutonomicInput {
                enabled: true,
                elapsed_min: 5.0,
                tilt_angle_deg: 60.0,
                tilt_start_min: Some(1.0),
                freeze_baroreflex: true,
                ..Default::default()
            },
            ctx(false),
        );
        assert!(intact.map_mmhg > frozen.map_mmhg + 5.0);
        assert!(intact.hr_bpm > frozen.hr_bpm + 5.0);
        assert!(intact.venous_volume_residual_ml < 1e-10);

        let zero_g = evaluate_autonomic(
            &AutonomicInput {
                enabled: true,
                elapsed_min: 5.0,
                tilt_angle_deg: 60.0,
                tilt_start_min: Some(1.0),
                gravity_m_s2: 0.0,
                ..Default::default()
            },
            ctx(false),
        );
        assert_eq!(zero_g.json["baroreflex"]["pooled_venous_ml"], 0.0);
        assert!((zero_g.map_mmhg - sup.map_mmhg).abs() < 1e-6);
    }

    #[test]
    fn a2_beta_blockade_ace_zero_support_and_hrv_60bpm() {
        let tilt = evaluate_autonomic(
            &AutonomicInput {
                enabled: true,
                elapsed_min: 5.0,
                tilt_angle_deg: 60.0,
                tilt_start_min: Some(0.5),
                ..Default::default()
            },
            ctx(true),
        );
        let bb = evaluate_autonomic(
            &AutonomicInput {
                enabled: true,
                elapsed_min: 5.0,
                tilt_angle_deg: 60.0,
                tilt_start_min: Some(0.5),
                beta1_blockade_occ: 0.85,
                ..Default::default()
            },
            ctx(true),
        );
        assert!(bb.hr_bpm < tilt.hr_bpm - 4.0);

        // ACEi at zero angiotensin support has zero chronotropic/MAP delta
        let ace0 = evaluate_autonomic(
            &AutonomicInput {
                enabled: true,
                elapsed_min: 5.0,
                angiotensin_support_gain: 0.0,
                ..Default::default()
            },
            ctx(true),
        );
        let ace1 = evaluate_autonomic(
            &AutonomicInput {
                enabled: true,
                elapsed_min: 5.0,
                angiotensin_support_gain: 0.0,
                ace_inhibition_fraction: 0.9,
                ..Default::default()
            },
            ctx(true),
        );
        assert_eq!(ace0.hr_bpm, ace1.hr_bpm);
        assert_eq!(ace0.map_mmhg, ace1.map_mmhg);

        // Constant HR 60 -> NN = 1000 ms, SDNN & RMSSD ~ 0
        let hrv60 = evaluate_autonomic(
            &AutonomicInput {
                enabled: true,
                elapsed_min: 5.0,
                baseline_hr_bpm: Some(60.0),
                rsa_amplitude_bpm: 0.0,
                ..Default::default()
            },
            ctx(false),
        );
        assert!((hrv60.json["hrv"]["mean_nn_ms"].as_f64().unwrap() - 1000.0).abs() < 1e-3);
        assert!(hrv60.sdnn_ms < 1e-5);
        assert!(hrv60.rmssd_ms < 1e-5);
    }

    #[test]
    fn a3_opioid_naloxone_competition_causality_and_obstruction() {
        let base = evaluate_autonomic(
            &AutonomicInput {
                enabled: true,
                elapsed_min: 20.0,
                ..Default::default()
            },
            ctx(false),
        );
        let ant_only = evaluate_autonomic(
            &AutonomicInput {
                enabled: true,
                elapsed_min: 20.0,
                antagonist_effect_ratio: 40.0,
                ..Default::default()
            },
            ctx(false),
        );
        assert_eq!(base.va_l_min, ant_only.va_l_min);
        assert_eq!(base.paco2_mmhg, ant_only.paco2_mmhg);

        let op = evaluate_autonomic(
            &AutonomicInput {
                enabled: true,
                elapsed_min: 20.0,
                opioid_effect_ratio: 10.0,
                opioid_start_min: Some(2.0),
                ..Default::default()
            },
            ctx(false),
        );
        let rescue = evaluate_autonomic(
            &AutonomicInput {
                enabled: true,
                elapsed_min: 20.0,
                opioid_effect_ratio: 10.0,
                opioid_start_min: Some(2.0),
                antagonist_effect_ratio: 120.0,
                antagonist_start_min: Some(10.0),
                ..Default::default()
            },
            ctx(false),
        );
        assert!(op.va_l_min < base.va_l_min * 0.6);
        assert!(op.paco2_mmhg > base.paco2_mmhg + 8.0);
        assert!(rescue.va_l_min > op.va_l_min * 1.4);

        // Pre-rescue causality: at elapsed_min == 10.0, rescue at 10.0 has exact 0 effect
        let op10 = evaluate_autonomic(
            &AutonomicInput {
                enabled: true,
                elapsed_min: 10.0,
                opioid_effect_ratio: 6.0,
                opioid_start_min: Some(2.0),
                ..Default::default()
            },
            ctx(false),
        );
        let resc10 = evaluate_autonomic(
            &AutonomicInput {
                enabled: true,
                elapsed_min: 10.0,
                opioid_effect_ratio: 6.0,
                opioid_start_min: Some(2.0),
                antagonist_effect_ratio: 60.0,
                antagonist_start_min: Some(10.0),
                ..Default::default()
            },
            ctx(false),
        );
        assert_eq!(op10.va_l_min, resc10.va_l_min);
        assert_eq!(op10.paco2_mmhg, resc10.paco2_mmhg);

        // Naloxone cannot fix mechanical airway obstruction
        let ob = evaluate_autonomic(
            &AutonomicInput {
                enabled: true,
                elapsed_min: 15.0,
                airway_obstruction_fraction: 0.5,
                ..Default::default()
            },
            ctx(true),
        );
        let ob_nal = evaluate_autonomic(
            &AutonomicInput {
                enabled: true,
                elapsed_min: 15.0,
                airway_obstruction_fraction: 0.5,
                antagonist_effect_ratio: 80.0,
                ..Default::default()
            },
            ctx(true),
        );
        assert_eq!(ob.va_l_min, ob_nal.va_l_min);
    }

    #[test]
    fn a4_peripheral_o2_zero_and_gi_sensitivity_zero() {
        let hypox = evaluate_autonomic(
            &AutonomicInput {
                enabled: true,
                elapsed_min: 5.0,
                isocapnic_paco2_mmhg: Some(40.0),
                prescribed_pao2_mmhg: Some(45.0),
                ..Default::default()
            },
            ctx(false),
        );
        let no_o2 = evaluate_autonomic(
            &AutonomicInput {
                enabled: true,
                elapsed_min: 5.0,
                isocapnic_paco2_mmhg: Some(40.0),
                prescribed_pao2_mmhg: Some(45.0),
                peripheral_o2_gain_scale: 0.0,
                ..Default::default()
            },
            ctx(false),
        );
        assert!(hypox.va_l_min > no_o2.va_l_min + 3.0);

        // Central CO2 still works when peripheral O2 gain = 0
        let hypercap = evaluate_autonomic(
            &AutonomicInput {
                enabled: true,
                elapsed_min: 5.0,
                isocapnic_paco2_mmhg: Some(55.0),
                prescribed_pao2_mmhg: Some(95.0),
                peripheral_o2_gain_scale: 0.0,
                ..Default::default()
            },
            ctx(false),
        );
        assert!(hypercap.va_l_min > no_o2.va_l_min + 8.0);

        // GI emptying sensitivity = 0 leaves multiplier exact 1.0
        let gi0 = evaluate_autonomic(
            &AutonomicInput {
                enabled: true,
                elapsed_min: 5.0,
                vagal_gi_command: 0.8,
                gi_emptying_sensitivity: 0.0,
                ..Default::default()
            },
            ctx(true),
        );
        assert_eq!(gi0.gi_emptying_rate_mult, 1.0);
    }

    #[test]
    fn peer_r1_host_hypoxaemia_persists_across_zero_eps_and_ten_min() {
        for is_male in [false, true] {
            let mut injured_ctx = ctx(is_male);
            injured_ctx.host_pao2_mmhg = 15.0;
            let healthy = evaluate_autonomic(
                &AutonomicInput {
                    enabled: true,
                    elapsed_min: 10.0,
                    couple_host_context: true,
                    isocapnic_paco2_mmhg: Some(40.0),
                    ..Default::default()
                },
                ctx(is_male),
            );
            assert!((healthy.va_l_min - 4.315).abs() < 0.05);

            for t in [0.0, 1e-9, 1.0, 10.0] {
                let out = evaluate_autonomic(
                    &AutonomicInput {
                        enabled: true,
                        elapsed_min: t,
                        couple_host_context: true,
                        ..Default::default()
                    },
                    injured_ctx,
                );
                let pao2 = out.json["chemoreflex_and_ventilation"]["pao2_mmhg"]
                    .as_f64()
                    .unwrap();
                assert!(
                    pao2 <= 28.0,
                    "is_male={is_male} t={t}: host hypoxaemia overwritten to {pao2}"
                );
                if t == 0.0 || t == 1e-9 {
                    assert!((pao2 - 15.0).abs() < 1e-3, "expected 15.0, got {pao2}");
                }
                if t == 10.0 {
                    assert!(out.va_l_min > 5.0, "expected hypoxic Va > 5.0, got {}", out.va_l_min);
                }
            }

            let iso_injured = evaluate_autonomic(
                &AutonomicInput {
                    enabled: true,
                    elapsed_min: 10.0,
                    couple_host_context: true,
                    isocapnic_paco2_mmhg: Some(40.0),
                    ..Default::default()
                },
                injured_ctx,
            );
            assert!(iso_injured.va_l_min > healthy.va_l_min + 5.0);
        }
    }

    #[test]
    fn non_exercise_sympathetic_drive_tachycardia_and_vasoconstriction_without_exercise() {
        for is_male in [false, true] {
            let rest = evaluate_autonomic(
                &AutonomicInput {
                    enabled: true,
                    elapsed_min: 5.0,
                    ..Default::default()
                },
                ctx(is_male),
            );
            let stress = evaluate_autonomic(
                &AutonomicInput {
                    enabled: false, // auto-engaged by non_exercise_sympathetic_drive > 0!
                    elapsed_min: 5.0,
                    non_exercise_sympathetic_drive: 1.2,
                    ..Default::default()
                },
                ctx(is_male),
            );
            assert!(stress.active);
            assert_eq!(stress.json["baroreflex"]["exercise_drive"], 0.0);
            assert_eq!(stress.json["baroreflex"]["non_exercise_sympathetic_drive"], 1.2);
            assert!(
                stress.hr_bpm > rest.hr_bpm + 12.0,
                "expected non-exercise tachycardia, got {} vs {}",
                stress.hr_bpm,
                rest.hr_bpm
            );
            assert!(
                stress.json["baroreflex"]["svr_mmhg_min_l"].as_f64().unwrap()
                    > rest.json["baroreflex"]["svr_mmhg_min_l"].as_f64().unwrap(),
                "expected alpha-adrenergic vasoconstriction"
            );
        }
    }
}

// Diagnostic of the boundary between committed chemistry and the isolated
// gas observation. Test code only. No observed outcomes enter the model.
#[cfg(test)]
mod work_gas_audit {
    use super::{gas_drive, REFERENCE_PACO2};
    use crate::{living_body::step_json, research::ResearchEngine};
    use serde_json::{json, Value};
    use std::collections::BTreeSet;

    fn engine() -> ResearchEngine {
        ResearchEngine::from_json_with_odes(
            include_str!("../../../../data/routes/research/research_graph.json"),
            include_str!("../../../../data/routes/research/signatures_and_drugs.json"),
            Some(include_str!("../../../../data/routes/research/ode_bridges.json")),
        ).unwrap()
    }

    #[test]
    fn hypoxic_replay_keeps_controller_saturation_with_its_own_gases() {
        let e = engine();
        for subject in ["male_ref", "female_ref"] {
            let run = |secs: f64| {
                let q = json!({
                    "subject":subject, "emit_checkpoint":true, "elapsed_seconds":secs,
                    "autonomic":{"enabled":true, "fio2":0.14, "elapsed_min":15.},
                    "conservation_bus":{"maintenance_intake":"adaptive"},
                    "trauma":{"haemorrhage":{"whole_blood_loss_ml":450., "bleed_duration_min":10.}}
                });
                step_json(&e, &q.to_string()).unwrap()
            };
            let resume = |r: &Value, secs: f64| {
                let q = json!({"subject":subject, "emit_checkpoint":true, "elapsed_seconds":secs,
                               "checkpoint":r["life_checkpoint"]});
                step_json(&e, &q.to_string()).unwrap()
            };
            let direct = run(900.);
            let gas = &direct["autonomic"]["chemoreflex_and_ventilation"];
            assert!(gas.get("spo2_pct").is_none());
            let local = &gas["isolated_controller"];
            assert!(local["spo2_pct"].is_number() && local["pao2_mmhg"] != gas["pao2_mmhg"]);
            let cut = run(321.123456);
            let zero = resume(&cut, 0.);
            for start in [&cut, &zero] {
                let end = resume(start, 578.876544);
                assert_eq!(direct["autonomic"], end["autonomic"]);
                assert_eq!(direct["physical_exchange"], end["physical_exchange"]);
                let state = &direct["life_checkpoint"]["stage1"]["current"];
                assert!(state.is_object());
                assert_eq!(state, &end["life_checkpoint"]["stage1"]["current"]);
            }
        }
    }

    fn sample(r: &Value) -> Value {
        let bus = &r["conservation_bus"];
        let s = &bus["snapshot"]["stocks"];
        let d = &bus["snapshot"]["derived"];
        let g = &r["autonomic"]["chemoreflex_and_ventilation"];
        let m = &g["activity_metabolism"];
        let ph = d["arterial_ph"].as_f64().unwrap();
        let n = |key: &str| s[key].as_f64().unwrap();
        let ecf = n("plasma_volume_l") + n("interstitial_volume_l")
            + n("extravascular_lung_water_l");
        let hco3 = n("hco3_ecf_mmol");
        let lac = n("lactate_ecf_mmol");
        assert!((lac / ecf - d["lactate_mmol_l"].as_f64().unwrap()).abs() < 1e-10);
        let acid = m["sensed_arterial_ph"].as_f64().map(|p| {
            assert_eq!(p, ph);
            gas_drive(REFERENCE_PACO2, p).acid
        });
        let gas = json!({
            "vo2":r["physical_exchange"]["vo2_ml_min"],"ve":g["ve_l_min_btps"],
            "va":g["va_l_min_btps"],"breaths":g["respiratory_rate_bpm"],
            "tidal":g["tidal_volume_l"],"vd":g["dead_space_l"],
            "controller_co2":g["isolated_controller"]["paco2_mmhg"],
            "display_co2":g["paco2_mmhg"],"activity":m,"work_acid":acid,
        });
        json!({
            "ecf_l":ecf,"lac_mmol":lac,"hco3_mmol":hco3,
            "lactate_mmol_l":lac/ecf,"hco3_mmol_l":hco3/ecf,"ph":ph,
            "paco2":s["paco2_mmhg"],"pao2":s["pao2_mmhg"],
            "muscle":s["muscle_glycogen_mmol"],"liver":s["liver_glycogen_mmol"],
            "ketone":s["ketone_ecf_mmol"],"nefa":s["nefa_ecf_mmol"],
            "glu":s["glucose_ecf_mmol"],"insulin":s["insulin_plasma_pmol"],
            "plasma":s["plasma_volume_l"],"glucagon":s["glucagon_plasma_pmol"],
            "gas":gas,"boundary":bus["audit"]["boundary"],"renal":r["renal_interval"],
            "work_gas":bus["work_gas_active"],
        })
    }

    #[test]
    fn committed_cycle_windows() {
        let eng = engine();
        let mut studies: Vec<Value> = serde_json::from_str(
            include_str!("../../../../tools/live_scorecard/studies.json")
        ).unwrap();
        studies.retain(|s| matches!(s["id"].as_str(),
            Some("taboni" | "elliott" | "zamparo" | "hilsted")));
        assert_eq!(studies.len(), 4);
        // Lador et al. 2006, Table 1 and the public ride-study timeline.
        let times = [0,420,720,840,960,1020,1080,1320,1620,1920,2040,2160,2220,2280,2520];
        studies.push(json!({"id":"lador","protocol":{"sessions":{"A":[
            [0,2,0],[2,10,50],[12,10,0],[22,10,100],[32,10,0]
        ]}},"windows":times.map(|t| json!({"t":t}))}));
        for subject in ["female_ref","male_ref"] {
            for study in &studies {
                let p = &study["protocol"];
                for (session, stages) in p["sessions"].as_object().unwrap() {
                    let history: Vec<_> = stages.as_array().unwrap().iter().map(|s| {
                        json!({"start_min":s[0],"duration_min":s[1],"mechanical_power_w":s[2]})
                    }).collect();
                    let mut heat = json!({"enabled":true,"posture":"sitting","history":history});
                    if let Some(temp) = p.get("temp") { heat["air_temp_c"] = temp.clone(); }
                    // Milliseconds allow half-step public observation midpoints.
                    let mut times = BTreeSet::from([0_u64]);
                    for stage in stages.as_array().unwrap() {
                        let end = stage[0].as_f64().unwrap() + stage[1].as_f64().unwrap();
                        times.insert((end * 60000.).round() as u64);
                    }
                    for row in study["windows"].as_array().unwrap() {
                        if row["session"].as_str().unwrap_or("A") != session { continue; }
                        if let Some(t) = row["t"].as_u64() {
                            times.insert(t*1000);
                            times.insert(t.saturating_sub(60)*1000);
                            times.insert(t.saturating_sub(30)*1000);
                        } else {
                            let lo = row["window"][0].as_u64().unwrap()*1000;
                            let hi = row["window"][1].as_u64().unwrap()*1000;
                            let step = row["step"].as_u64().unwrap()*1000;
                            times.extend((lo..=hi).step_by(30_000));
                            times.extend((lo+step/2..hi).step_by(step as usize));
                        }
                    }
                    if study["id"] == "zamparo" {
                        // Also capture each committed mechanical half-minute for flux checks.
                        times.extend((0..=*times.last().unwrap()).step_by(30_000));
                    }
                    for ms in times {
                        let request = json!({"subject":subject,"elapsed_seconds":ms as f64/1000.,
                            "conservation_bus":{"maintenance_intake":"adaptive"},
                            "systemic_homeostasis_t2":{"heat_loss":heat},"report_renal_interval":true});
                        let r = step_json(&eng, &request.to_string()).unwrap();
                        println!("VENT121 {}", json!({"subject":subject,"id":study["id"],
                            "session":session,"ms":ms,"sample":sample(&r)}));
                    }
                }
            }
        }
    }


    // Native equivalents of the four sex × ownership dead-space checks.
    #[test]
    fn held_carbon_controls() {
        let eng = engine();
        for subject in ["female_ref", "male_ref"] {
            for shared in [false, true] {
                let run = |power: u32, occlusion: f64, prescribed: bool| {
                    let mut q = json!({"subject":subject, "elapsed_seconds":600,
                        "autonomic":{"enabled":true,"elapsed_min":10,
                            "isocapnic_paco2_mmhg":40,"airway_obstruction_fraction":occlusion},
                        "systemic_homeostasis_t2":{"heat_loss":{"enabled":true,
                            "mechanical_power_w":power}}});
                    if shared {
                        q["conservation_bus"] = json!({"maintenance_intake":"adaptive"});
                    }
                    if prescribed {
                        q["autonomic"]["vco2_stpd_l_min"] = json!(0.2);
                    }
                    step_json(&eng, &q.to_string()).unwrap()["autonomic"]
                        ["chemoreflex_and_ventilation"].take()
                };
                let rest = run(0, 0., false);
                let f = |r: &Value, k: &str| r[k].as_f64().unwrap();
                let near = |a:f64,b:f64,t:f64| assert!((a-b).abs() <= t, "{a} vs {b}");
                assert!(rest.get("activity_metabolism").is_none());
                assert_eq!(f(&rest, "va_l_min_btps"), 4.315);
                for w in [50,100,150,200,250] {
                    let g = run(w, 0., false);
                    let m = &g["activity_metabolism"];
                    let va = f(&g,"va_l_min_btps");
                    let ve = f(&g,"ve_l_min_btps");
                    let vd = f(&g,"dead_space_l");
                    let freq = f(&g,"respiratory_rate_bpm");
                    assert_eq!(f(g.get("isolated_controller").unwrap_or(&g),"paco2_mmhg"),40.);
                    near(va - f(&rest,"va_l_min_btps"),21.5*f(m,"additional_vco2_stpd_l_min"),0.0001);
                    near(ve - f(&rest,"ve_l_min_btps"),f(m,"total_feedforward_ve_l_min"),0.0001);
                    near(f(m,"dead_space_increment_l_min"),vd*(freq-12.),0.00001);
                    near(f(m,"total_feedforward_ve_l_min"),
                        f(m,"feedforward_ve_l_min")+f(m,"dead_space_increment_l_min"),1e-11);
                    near(va,ve-freq*vd,0.00012);
                }
                let clear = run(100, 0., false);
                let blocked = run(100, 0.5, false);
                assert!(f(&blocked,"va_l_min_btps") < f(&clear,"va_l_min_btps"));
                assert_eq!(blocked["activity_metabolism"]["additional_vco2_stpd_l_min"],
                    clear["activity_metabolism"]["additional_vco2_stpd_l_min"]);
                near(f(&blocked,"ve_l_min_btps"),0.5*f(&clear,"ve_l_min_btps"),0.0001);
                assert!(run(100,0.,true).get("activity_metabolism").is_none());
                println!("VENT_CONTROL {subject} shared={shared} ok");
            }
        }
    }

    #[test]
    fn signed_recovery_and_short_contraction() {
        let eng = engine();
        for subject in ["female_ref","male_ref"] {
            let run = |sec:f64, power:u32, duration:f64, cp:&Value| {
                let q = json!({"subject":subject,"elapsed_seconds":sec,
                    "emit_checkpoint":true,"checkpoint":cp,
                    "conservation_bus":{"maintenance_intake":"adaptive"},
                    "systemic_homeostasis_t2":{"heat_loss":{"enabled":true,
                        "mechanical_power_w":power,"work_duration_min":duration}}});
                step_json(&eng, &q.to_string()).unwrap()
            };
            let n = |r:&Value,k:&str| r["conservation_bus"]["snapshot"]["stocks"][k].as_f64().unwrap();
            let rest = run(7.5,0,0.125,&Value::Null);
            let short = run(7.5,150,0.125,&Value::Null);
            let coast = run(90.,150,0.125,&Value::Null);
            let fuel = "muscle_glycogen_mmol";
            assert!(n(&short,fuel) < n(&rest,fuel));
            assert!((n(&short,fuel)-n(&coast,fuel)).abs() < 1e-6);
            assert!(rest["autonomic"]["chemoreflex_and_ventilation"].get("activity_metabolism").is_none());
            let peak = run(600.,150,10.,&Value::Null);
            let partial = run(171.125,150,10.,&peak["life_checkpoint"]);
            let read = run(0.,150,10.,&partial["life_checkpoint"]);
            let whole = run(1800.,150,10.,&Value::Null);
            let tail = run(1028.875,150,10.,&read["life_checkpoint"]);
            for (a,b) in [(&read,&partial),(&whole,&tail)] {
                assert_eq!(a["conservation_bus"]["snapshot"], b["conservation_bus"]["snapshot"]);
                assert_eq!(a["autonomic"]["chemoreflex_and_ventilation"],
                    b["autonomic"]["chemoreflex_and_ventilation"]);
                let gas = &a["autonomic"]["chemoreflex_and_ventilation"]["activity_metabolism"]["accepted_cell"];
                assert!(gas["buffer_co2_mmol"].as_f64().unwrap() < 0.);
                assert_eq!(gas["lactate_produced_mmol"],0.);
                assert_eq!(gas["muscle_glycogen_mmol"],0.);
            }
            assert!(n(&whole,"lactate_ecf_mmol") < n(&peak,"lactate_ecf_mmol"));
            assert!(n(&whole,"hco3_ecf_mmol") > n(&peak,"hco3_ecf_mmol"));
            for (sec,w) in [(1200.,250),(600.,400)] {
                let hard = run(sec,w,sec/60.,&Value::Null);
                assert!(n(&hard,fuel)>0. && n(&hard,"hco3_ecf_mmol")>0.);
                println!("VENT_LIMIT {subject} {sec} s {w} W pH {}",hard["conservation_bus"]["snapshot"]["derived"]["arterial_ph"]);
            }
        }
    }

    #[test]
    fn no_cycling_no_receipt_including_pulmonary_and_acid_challenges() {
        let eng = engine();
        for subject in ["female_ref","male_ref"] {
            for (name, extra) in [
                ("rest",json!({})),
                ("asthma",json!({"acute_clinical":{"asthma_exacerbation_severity":0.7}})),
                ("copd",json!({"reserve_v2":{"active":true,"airway":{"copd_remodeling":0.9}}})),
                ("ards",json!({"conservation_bus":{"lung_circulation":{"ards":0.8}}})),
                ("sepsis",json!({"conservation_bus":{"lung_circulation":{"sepsis":0.8}}})),
                ("dka",json!({"conservation_bus":{"metabolism":{"insulin_deficiency":1.}}})),
            ] {
                let mut q = json!({"subject":subject,"elapsed_seconds":600,"emit_checkpoint":true,
                    "conservation_bus":{"maintenance_intake":"adaptive"}});
                q.as_object_mut().unwrap().extend(extra.as_object().unwrap().clone());
                let a = step_json(&eng,&q.to_string()).unwrap();
                q["systemic_homeostasis_t2"] = json!({"heat_loss":{"enabled":true,"mechanical_power_w":0}});
                let b = step_json(&eng,&q.to_string()).unwrap();
                for x in [&a,&b] {
                    assert!(x["autonomic"]["chemoreflex_and_ventilation"].get("activity_metabolism").is_none());
                    assert!(!x["life_checkpoint"].to_string().contains("work_cell"));
                }
                let gas = "/autonomic/chemoreflex_and_ventilation";
                assert_eq!(a.pointer(gas).unwrap(),b.pointer(gas).unwrap(),"{subject} {name}");
                assert_eq!(a["conservation_bus"]["snapshot"],b["conservation_bus"]["snapshot"]);
                println!("VENT_NOOP {subject} {name} {}",a.pointer(gas).unwrap());
            }
        }
    }

    #[test]
    fn committed_work_read_and_split() {
        let eng = engine();
        for subject in ["female_ref","male_ref"] {
            let run = |sec:f64, cp:&Value| {
                let q = json!({"subject":subject,"elapsed_seconds":sec,
                    "emit_checkpoint":true,"checkpoint":cp,
                    "conservation_bus":{"maintenance_intake":"adaptive"},
                    "systemic_homeostasis_t2":{"heat_loss":{"enabled":true,
                        "posture":"sitting","history":[
                          {"start_min":0,"duration_min":6,"mechanical_power_w":200},
                          {"start_min":6,"duration_min":6,"mechanical_power_w":250}
                        ]}}});
                step_json(&eng, &q.to_string()).unwrap()
            };
            let a = run(375.125, &Value::Null);
            let read = run(0., &a["life_checkpoint"]);
            let tail = run(344.875, &read["life_checkpoint"]);
            let whole = run(720., &Value::Null);
            for (l,r) in [(&a,&read),(&whole,&tail)] {
                for path in ["/conservation_bus/snapshot/stocks","/autonomic/chemoreflex_and_ventilation"] {
                    assert_eq!(l.pointer(path).unwrap(), r.pointer(path).unwrap());
                }
            }
        }
    }
}
