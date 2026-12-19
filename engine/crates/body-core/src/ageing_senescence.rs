//! Whole-Body 9-System Adult Human Ageing Atlas, Senescent Cell Turnover & Optical Surface
//! Ageing Payload (pure Rust, deterministic, zero external RNG or runtime APIs).
//!
//! Implements Part A (Sections A0-A9) of `WHOLE_BODY_AGEING_AND_WRINKLING_SPEC.md`:
//! - **A0 Clock & Zero-Effect Contract:** Age 18..=100, neutral appearance & PK pivot at age 25,
//!   matched healthy shadow `X_ref` + no-smoking shadow `X_no_smoke` to eliminate chronological
//!   and tobacco double-counting, exact v2 checkpoint continuity with partial-day anchor.
//! - **A1 Skin & Appendages:** Collagen I/III fractional loss, MMP1/3/9 proxies, elastosis,
//!   dermal thinning, regional wrinkle & lentigines indices, hair greying & density scale,
//!   sebum, sweat recruitment capacity, fingernail/toenail growth, wound closure factor, and
//!   exact 9-key `appearance_v1` payload for `W.set_body_ageing`.
//! - **A2 Cardiovascular:** Tanaka `HRmax = 208 - 0.7a`, cfPWV & arterial stiffness `K`,
//!   widening pulse pressure (`PP`, `SBP`, `DBP`), mitral E/A, LV relaxation time scale, and
//!   baroreflex sensitivity (`BRS`) neural gain scaling.
//! - **A3 Respiratory Reserve:** Framingham 6-year piecewise FEV1 & DLCO longitudinal integration,
//!   FEV1/FVC, FVC, RV/TLC, TLC, RV, room-air `PaO2` healthy anchor, and mucociliary velocity.
//! - **A4 Kidney & Renal Exposure:** Fenton 2018 Table 1 measured indexed GFR (`F 99->63`,
//!   `M 100->70` across 35->80, extrapolated `-0.77/-0.66` >80), `R = Gindexed / Gindexed35`
//!   applied upstream to host GFR & PK clearance, nephron endowment, and `Uosm_max`.
//! - **A5 Musculoskeletal, Energy & Stature:** Lean mass, Type II fibre area, grip strength,
//!   BMR sensitivity, SWAN FMP-centred female FN/LS BMD, MrOS male FN BMD, standing stature loss,
//!   and lumbar disc scenario.
//! - **A6 Neural, Sleep & Sensory:** Brain & hippocampal volume reserve (distinct from AD
//!   atrophy), median/ulnar sensory nerve conduction deltas, N3 fraction, circadian phase advance
//!   & melatonin amplitude scaling, objective accommodation dioptres, and 4/8 kHz hearing priors.
//! - **A7 Sex-Gated Endocrine Clocks:** Female menopause (`M`, `E2`, `FSH`, hot-flush propensity;
//!   strictly `0` on `male_ref`), male testosterone & prostate growth/volume (strictly `0` on
//!   `female_ref`), IGF-I, DHEA-S, insulin sensitivity, and fasting glucose prior.
//! - **A8 Immunosenescence & Haematology:** Thymic export (20-yr half-time), naive repertoire
//!   richness, myeloid bias, CD8 efficacy, assay-specific CHIP prevalence prior, systemic IL-6/CRP.
//! - **A9 Hepatic, GI & PK Integration:** Liver volume (`1 - 0.22U`) & hepatic blood flow
//!   (`Qrel = 1 - 0.27U`) applied upstream to portal/arterial flow & intrinsic clearance, plus
//!   GI liquid emptying factor (`1 - 0.10 S(50,85,a)`).
//!
//! All 84 PMIDs below were live-verified via NCBI PubMed EFetch XML (`citations.tsv` /
//! `verified_1.xml`) with 0 retractions, 0 Published Erratum records, 0 linked errata, and 0 EoC.
//!
//! Scope: Illustrative mechanistic biological-ageing atlas grounded in mixed human cross-sectional,
//! longitudinal, and experimental references. Never clinical diagnosis, individual biological-age
//! certification, or dosing guidance.

use crate::life_checkpoint::{AgeingCheckpointV2, PartialDayAnchor};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};

/// Foundation senescence/telomere/intervention PMIDs (preserved for legacy consumers).
pub const AGEING_SENESCENCE_PMIDS: [&str; 9] = [
    "31792199", // Karin et al. 2019 Nat Commun (SR senescent cell turnover & Gompertz law)
    "23746838", // Lopez-Otin et al. 2013 Cell (Hallmarks of aging)
    "36599349", // Lopez-Otin et al. 2023 Cell (Hallmarks of aging: expanding universe)
    "20078217", // Coppe et al. 2010 Annu Rev Pathol (SASP)
    "23511462", // Daniali et al. 2013 Nat Commun (Somatic telomere attrition ~30-45 bp/yr)
    "25754370", // Zhu et al. 2015 Aging Cell (D+Q senolytics)
    "29988130", // Xu et al. 2018 Nat Med (Senolytic clearance in vivo)
    "25540326", // Mannick et al. 2014 Sci Transl Med (mTOR inhibition in elderly)
    "19587680", // Harrison et al. 2009 Nature (Rapamycin lifespan)
];

/// Complete 84-PMID verified bibliography for the 9-system whole-body ageing atlas (`citations.tsv`).
pub const AGEING_ATLAS_PMIDS: [&str; 84] = [
    // Foundation (9)
    "31792199", "23511462", "23746838", "36599349", "20078217", "25754370", "29988130", "25540326",
    "19587680",
    // A1 Skin & appendages (19)
    "1220811", "9892947", "10656502", "16723701", "19116368", "9358139", "11499540", "15140067",
    "36331142", "35366353", "22716034", "22524482", "15618488", "448169", "8891503", "27184009",
    "14961191", "19744178", "7352807",
    // A2 Cardiovascular (5)
    "11153730", "20530030", "9236450", "25896355", "9475868",
    // A3 Respiratory (6)
    "22743675", "33707167", "39421758", "31248928", "7663806", "15083747",
    // A4 Renal (5)
    "30466393", "3989190", "27401688", "951013", "8626883",
    // A5 Musculoskeletal, energy & stature (9)
    "17077199", "3379447", "25474696", "34385400", "20191259", "21976317", "19419308", "10547143",
    "24262855",
    // A6 Neuro, sleep & sensory (9)
    "21915942", "25800208", "15116376", "22190308", "15586779", "11788360", "18041478", "18326693",
    "37870931",
    // A7 Sex-gated endocrine clocks (10)
    "21159842", "22659249", "8641487", "11836290", "10081864", "27167056", "15588238", "1400863",
    "6345584", "17042062",
    // A8 Immunosenescence & haematology (6)
    "10525041", "20646007", "25157137", "25426837", "33592278", "20081092",
    // A9 Hepatic, GI & PK (6)
    "2643548", "15903286", "4764426", "8039312", "8612992", "28593350",
];

// Karin-Alon Saturating-Removal (SR) parameters in years^-1 (illustrative model proxy)
const SR_ETA: f64 = 0.145;
const SR_BETA: f64 = 12.0;
const SR_KAPPA: f64 = 6.0;
const TELOMERE_AGE18_KB: f64 = 8.80;
const TELOMERE_HAYFLICK_FLOOR_KB: f64 = 4.00;
const TELOMERE_BASE_LOSS_KB_YR: f64 = 0.038;

fn default_baseline_age() -> f64 {
    35.0
}

fn default_true() -> bool {
    true
}

#[inline]
fn pos(x: f64) -> f64 {
    x.max(0.0)
}

#[inline]
fn clamp01(x: f64) -> f64 {
    x.clamp(0.0, 1.0)
}

#[inline]
fn smooth(l: f64, h: f64, x: f64) -> f64 {
    let u = clamp01((x - l) / (h - l));
    u * u * (3.0 - 2.0 * u)
}

#[inline]
fn interp(x: f64, knots: &[f64], vals: &[f64]) -> f64 {
    if x <= knots[0] {
        return vals[0];
    }
    for i in 0..knots.len() - 1 {
        let a = knots[i];
        let b = knots[i + 1];
        if x <= b {
            let t = (x - a) / (b - a);
            return vals[i] + (vals[i + 1] - vals[i]) * t;
        }
    }
    *vals.last().unwrap_or(&0.0)
}

/// Exact trapezoidal integral of a piecewise-linear rate function with endpoint hold on `[start, end]`.
fn integrate_piecewise_linear(start: f64, end: f64, knots: &[f64], rates: &[f64]) -> f64 {
    if end <= start {
        return 0.0;
    }
    let mut pts: Vec<f64> = Vec::with_capacity(knots.len() + 2);
    pts.push(start);
    for &k in knots {
        if k > start && k < end {
            pts.push(k);
        }
    }
    pts.push(end);
    let mut acc = 0.0_f64;
    for w in pts.windows(2) {
        let a = w[0];
        let b = w[1];
        let fa = interp(a, knots, rates);
        let fb = interp(b, knots, rates);
        acc += 0.5 * (fa + fb) * (b - a);
    }
    acc
}

#[inline]
fn round3(x: f64) -> f64 {
    (x * 1000.0).round() / 1000.0
}

#[inline]
fn round4(x: f64) -> f64 {
    (x * 10000.0).round() / 10000.0
}

#[inline]
fn round6(x: f64) -> f64 {
    (x * 1_000_000.0).round() / 1_000_000.0
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AgeingSenescenceInput {
    #[serde(default)]
    pub enabled: bool,
    /// Baseline chronological age at simulation start (years, 18..=100, default 35.0).
    #[serde(default = "default_baseline_age")]
    pub baseline_age_years: f64,
    /// Dasatinib + Quercetin senolytic intensity [0..=1] (clears senescent cells X AND SASP).
    #[serde(default)]
    pub senolytic_dq: f64,
    /// Strictly causal start day for senolytic intervention (days, 0..=36500).
    #[serde(default)]
    pub senolytic_start_day: f64,
    /// Rapamycin / mTORC1 senomorphic intensity [0..=1] (suppresses SASP WITHOUT lysing X).
    #[serde(default)]
    pub rapamycin_scale: f64,
    /// Cumulative ionizing radiation exposure dose (Gy, 0..=20) accelerating senescence.
    #[serde(default)]
    pub radiation_dose_gy: f64,
    /// Couple host smoking, chemotherapy, TERT expression, and organ scar burdens.
    #[serde(default = "default_true")]
    pub couple_host_context: bool,
    /// Cumulative UV photoaging exposure index [0..=1] (default 0.0, skin-only optical/dermal).
    #[serde(default)]
    pub uv_photoaging_index: f64,
    /// Optional female Final Menstrual Period age (years, 40..=60; illustrative default 51.0 on F).
    #[serde(default)]
    pub final_menstrual_period_age_years: Option<f64>,
    /// Optional measured adult standing height override (cm, 120..=230).
    #[serde(default)]
    pub adult_height_cm: Option<f64>,
    /// Optional measured body surface area override (m^2, 1.0..=3.2).
    #[serde(default)]
    pub bsa_m2: Option<f64>,
}

impl Default for AgeingSenescenceInput {
    fn default() -> Self {
        Self {
            enabled: false,
            baseline_age_years: default_baseline_age(),
            senolytic_dq: 0.0,
            senolytic_start_day: 0.0,
            rapamycin_scale: 0.0,
            radiation_dose_gy: 0.0,
            couple_host_context: true,
            uv_photoaging_index: 0.0,
            final_menstrual_period_age_years: None,
            adult_height_cm: None,
            bsa_m2: None,
        }
    }
}

impl AgeingSenescenceInput {
    pub fn validate(&self) -> Result<(), String> {
        if !self.baseline_age_years.is_finite() || !(18.0..=100.0).contains(&self.baseline_age_years)
        {
            return Err("ageing_senescence.baseline_age_years must be within 18..=100".into());
        }
        if !self.senolytic_dq.is_finite() || !(0.0..=1.0).contains(&self.senolytic_dq) {
            return Err("ageing_senescence.senolytic_dq must be within 0..=1".into());
        }
        if !self.senolytic_start_day.is_finite()
            || !(0.0..=36500.0).contains(&self.senolytic_start_day)
        {
            return Err("ageing_senescence.senolytic_start_day must be within 0..=36500".into());
        }
        if !self.rapamycin_scale.is_finite() || !(0.0..=1.0).contains(&self.rapamycin_scale) {
            return Err("ageing_senescence.rapamycin_scale must be within 0..=1".into());
        }
        if !self.radiation_dose_gy.is_finite() || !(0.0..=20.0).contains(&self.radiation_dose_gy) {
            return Err("ageing_senescence.radiation_dose_gy must be within 0..=20".into());
        }
        if !self.uv_photoaging_index.is_finite() || !(0.0..=1.0).contains(&self.uv_photoaging_index)
        {
            return Err("ageing_senescence.uv_photoaging_index must be within 0..=1".into());
        }
        if let Some(fmp) = self.final_menstrual_period_age_years {
            if !fmp.is_finite() || !(40.0..=60.0).contains(&fmp) {
                return Err(
                    "ageing_senescence.final_menstrual_period_age_years must be within 40..=60"
                        .into(),
                );
            }
        }
        if let Some(h) = self.adult_height_cm {
            if !h.is_finite() || !(120.0..=230.0).contains(&h) {
                return Err("ageing_senescence.adult_height_cm must be within 120..=230".into());
            }
        }
        if let Some(bsa) = self.bsa_m2 {
            if !bsa.is_finite() || !(1.0..=3.2).contains(&bsa) {
                return Err("ageing_senescence.bsa_m2 must be within 1.0..=3.2".into());
            }
        }
        Ok(())
    }

    /// Fail-closed validation including enabled age-100 horizon boundary enforcement.
    pub fn validate_with_horizon(
        &self,
        horizon_days: f64,
        initial_age_override: Option<f64>,
    ) -> Result<(), String> {
        self.validate()?;
        if self.enabled {
            let start_age = initial_age_override.unwrap_or(self.baseline_age_years);
            if !start_age.is_finite() || !(18.0..=100.0).contains(&start_age) {
                return Err("enabled ageing_senescence start age must be within 18..=100".into());
            }
            let end_age = start_age + horizon_days.max(0.0) / 365.25;
            if end_age > 100.0 + 1e-9 {
                return Err(format!(
                    "enabled ageing_senescence run crosses maximum supported age 100.0 (start={start_age:.3}, end={end_age:.3})"
                ));
            }
        }
        Ok(())
    }
}

/// Measured indexed GFR reference table (Fenton 2018 BMC Nephrol PMID 30466393 Table 1),
/// mL/min/1.73 m^2. Holds 35-year mean for younger adults; extrapolates linearly beyond 80.
pub fn measured_indexed_gfr(age_y: f64, is_male: bool) -> f64 {
    let a = age_y.clamp(18.0, 100.0);
    const KNOTS: [f64; 10] = [35.0, 40.0, 45.0, 50.0, 55.0, 60.0, 65.0, 70.0, 75.0, 80.0];
    const VALS_F: [f64; 10] = [99.0, 95.0, 91.0, 87.0, 83.0, 79.0, 75.0, 71.0, 67.0, 63.0];
    const VALS_M: [f64; 10] = [100.0, 96.0, 93.0, 90.0, 86.0, 83.0, 80.0, 77.0, 73.0, 70.0];
    let base = interp(a, &KNOTS, if is_male { &VALS_M } else { &VALS_F });
    let extrap = pos(a - 80.0) * if is_male { 0.66 } else { 0.77 };
    (base - extrap).max(10.0)
}

/// Relative GFR ratio `R = G_indexed(a) / G_indexed(35)` (exact 1.0 for `a <= 35`).
pub fn gfr_rel_ratio(age_y: f64, is_male: bool) -> f64 {
    let ref35 = if is_male { 100.0 } else { 99.0 };
    measured_indexed_gfr(age_y, is_male) / ref35
}

/// Framingham 6-year longitudinal DLCO relative survival `D_rel` integrated from age 30
/// (Sangani 2024 CHEST Pulm PMID 39421758).
pub fn framingham_dlco_rel(age_y: f64, is_male: bool) -> f64 {
    let a = age_y.clamp(18.0, 100.0);
    if a <= 30.0 {
        return 1.0;
    }
    const KNOTS: [f64; 5] = [35.0, 45.0, 55.0, 65.0, 75.0];
    const PCT_F: [f64; 5] = [0.5, 2.9, 5.3, 7.7, 10.1];
    const PCT_M: [f64; 5] = [5.6, 7.7, 9.7, 11.8, 13.8];
    let pcts = if is_male { &PCT_M } else { &PCT_F };
    let mut rates = [0.0_f64; 5];
    for i in 0..5 {
        rates[i] = -(1.0 - pcts[i] / 100.0).ln() / 6.0;
    }
    let integral = integrate_piecewise_linear(30.0, a, &KNOTS, &rates);
    (-integral).exp().clamp(0.25, 1.0)
}

/// Framingham 6-year longitudinal FEV1 (L) integrated from age 30 (default pivots 3.20 / 4.50 L).
pub fn framingham_fev1_l(age_y: f64, is_male: bool) -> f64 {
    let a = age_y.clamp(18.0, 100.0);
    let fev1_30 = if is_male { 4.50 } else { 3.20 };
    if a <= 30.0 {
        return fev1_30;
    }
    const KNOTS: [f64; 5] = [35.0, 45.0, 55.0, 65.0, 75.0];
    const LOSS_F: [f64; 5] = [132.8 / 6.0, 148.2 / 6.0, 163.6 / 6.0, 179.0 / 6.0, 194.4 / 6.0];
    const LOSS_M: [f64; 5] = [180.7 / 6.0, 200.7 / 6.0, 220.8 / 6.0, 240.9 / 6.0, 261.0 / 6.0];
    let loss_ml = integrate_piecewise_linear(30.0, a, &KNOTS, if is_male { &LOSS_M } else { &LOSS_F });
    (fev1_30 - loss_ml / 1000.0).max(0.50)
}

/// Cheap immutable age-only clinical modifiers computed UPSTREAM before organ physiology,
/// `ClosedLoopClinicalState`, PK, autonomic, T2 homeostasis, GI, and bone coupling.
#[derive(Debug, Clone, Copy)]
pub struct AgeingClinicalModifiers {
    pub age_y: f64,
    pub dlco_rel: f64,
    pub pao2_healthy_mmhg: f64,
    pub gfr_rel_r: f64,
    pub hepatic_flow_q_rel: f64,
    pub hepatic_intrinsic_capacity_rel: f64,
    pub sweat_capacity_rel: f64,
    pub mucociliary_vel_scale: f64,
    pub brs_rel_to_35: f64,
    pub hr_max_bpm: f64,
    pub sleep_phase_advance_min: f64,
    pub sleep_mel_amp_rel: f64,
    pub gi_liquid_emptying_scale: f64,
    pub menopause_drive: f64,
    pub hot_flush_propensity: f64,
}

impl AgeingClinicalModifiers {
    /// Neutral identity modifiers (exact 1.0 / 0.0 — zero effect when ageing is disabled).
    pub fn neutral() -> Self {
        Self {
            age_y: 25.0,
            dlco_rel: 1.0,
            pao2_healthy_mmhg: 95.0,
            gfr_rel_r: 1.0,
            hepatic_flow_q_rel: 1.0,
            hepatic_intrinsic_capacity_rel: 1.0,
            sweat_capacity_rel: 1.0,
            mucociliary_vel_scale: 1.0,
            brs_rel_to_35: 1.0,
            hr_max_bpm: 210.0,
            sleep_phase_advance_min: 0.0,
            sleep_mel_amp_rel: 1.0,
            gi_liquid_emptying_scale: 1.0,
            menopause_drive: 0.0,
            hot_flush_propensity: 0.0,
        }
    }
}

/// Pure, allocation-free evaluation of upstream age clinical modifiers at chronological age `age_y`.
pub fn age_clinical_modifiers_at(
    age_y: f64,
    is_male: bool,
    fmp_y: Option<f64>,
) -> AgeingClinicalModifiers {
    let a = age_y.clamp(18.0, 100.0);
    let y = pos(a - 25.0);
    let d = pos(a - 35.0);
    let u = clamp01(y / 60.0);
    let fmp = fmp_y.unwrap_or(51.0);
    let menopause_drive = if !is_male {
        smooth(-2.0, 2.0, a - fmp)
    } else {
        0.0
    };
    let hot_flush_propensity = 4.0 * menopause_drive * (1.0 - menopause_drive);
    AgeingClinicalModifiers {
        age_y: a,
        dlco_rel: framingham_dlco_rel(a, is_male),
        pao2_healthy_mmhg: 95.0 - 0.27 * (a - 30.0).clamp(0.0, 45.0),
        gfr_rel_r: gfr_rel_ratio(a, is_male),
        hepatic_flow_q_rel: 1.0 - 0.27 * u,
        hepatic_intrinsic_capacity_rel: 1.0 - 0.22 * u,
        sweat_capacity_rel: 1.0 - 0.25 * smooth(40.0, 90.0, a),
        mucociliary_vel_scale: 1.0 - 0.39 * smooth(35.0, 75.0, a),
        brs_rel_to_35: (-0.018 * d).exp(),
        hr_max_bpm: 208.0 - 0.7 * a,
        sleep_phase_advance_min: 55.0 * smooth(35.0, 80.0, a),
        sleep_mel_amp_rel: 1.0 - 0.25 * smooth(35.0, 80.0, a),
        gi_liquid_emptying_scale: 1.0 - 0.10 * smooth(50.0, 85.0, a),
        menopause_drive,
        hot_flush_propensity,
    }
}

/// Instantaneous age-atlas evaluation frame (Section A0).
#[derive(Debug, Clone)]
pub struct AgeFrame {
    pub age_y: f64,
    pub x: f64,
    pub tel_kb: f64,
    pub sasp: f64,
    /// Excess senescent fraction above matched healthy shadow `X_ref`: `C((f(X)-f(X_ref))/0.35)`.
    pub excess: f64,
    /// Excess senescent fraction from no-smoking shadow (avoids tobacco double-counting in skin!).
    pub excess_no_smoke: f64,
    /// Excess SASP signalling above matched healthy shadow (reflects senomorphic suppression).
    pub excess_sasp_signal: f64,
    pub pack_years: f64,
    pub uv: f64,
    pub fmp_y: Option<f64>,
    pub adult_height_cm: Option<f64>,
    pub bsa_m2: Option<f64>,
    /// Cumulative path hazard stocks for monotonic skin/hair exposure tracking (None = snapshot formula).
    pub h_wrinkle: Option<f64>,
    pub h_thin: Option<f64>,
    pub h_elast: Option<f64>,
    pub h_grey: Option<f64>,
    pub uv_effective: Option<f64>,
    pub lentigines_floor_01: f64,
}

/// Exact 9-key optical surface payload for Part B renderer `W.set_body_ageing(json)`.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct AppearanceV1 {
    pub enabled: bool,
    pub skin_wrinkle_01: f64,
    pub forehead_wrinkle_01: f64,
    pub periorbital_wrinkle_01: f64,
    pub nasolabial_fold_01: f64,
    pub dermal_thinning_01: f64,
    pub lentigines_01: f64,
    pub hair_grey_01: f64,
    pub hair_density_scale: f64,
}

impl AppearanceV1 {
    pub fn to_json(&self) -> Value {
        json!({
            "enabled": self.enabled,
            "skin_wrinkle_01": round6(self.skin_wrinkle_01),
            "forehead_wrinkle_01": round6(self.forehead_wrinkle_01),
            "periorbital_wrinkle_01": round6(self.periorbital_wrinkle_01),
            "nasolabial_fold_01": round6(self.nasolabial_fold_01),
            "dermal_thinning_01": round6(self.dermal_thinning_01),
            "lentigines_01": round6(self.lentigines_01),
            "hair_grey_01": round6(self.hair_grey_01),
            "hair_density_scale": round6(self.hair_density_scale),
        })
    }
}

#[derive(Debug, Clone)]
pub struct SkinAge {
    pub collagen_i_rel: f64,
    pub collagen_iii_rel: f64,
    pub mmp1_proxy: f64,
    pub mmp3_proxy: f64,
    pub mmp9_proxy: f64,
    pub elastosis_01: f64,
    pub dermal_thinning_01: f64,
    pub dermis_forehead_mm: f64,
    pub epidermis_forehead_mm: f64,
    pub dermis_cheek_mm: f64,
    pub epidermis_cheek_mm: f64,
    pub skin_wrinkle_01: f64,
    pub forehead_wrinkle_01: f64,
    pub periorbital_wrinkle_01: f64,
    pub nasolabial_fold_01: f64,
    pub lentigines_01: f64,
    pub hair_grey_01: f64,
    pub hair_density_scale: f64,
    pub sebum_rel: f64,
    pub sweat_capacity_rel: f64,
    pub fingernail_mm_mo: f64,
    pub toenail_mm_mo: f64,
    pub wound_rate_factor: f64,
}

#[derive(Debug, Clone)]
pub struct CvAge {
    pub hr_max_bpm: f64,
    pub cf_pwv_m_s: f64,
    pub cf_pwv_extrapolated: bool,
    pub arterial_stiffness_k: f64,
    pub pp_mmhg: f64,
    pub map_mmhg: f64,
    pub sbp_mmhg: f64,
    pub dbp_mmhg: f64,
    pub mitral_e_over_a: f64,
    pub lv_relaxation_time_scale: f64,
    pub brs_ms_mmhg: f64,
    pub brs_rel_to_35: f64,
}

#[derive(Debug, Clone)]
pub struct LungAge {
    pub fev1_l: f64,
    pub fev1_fvc_ratio: f64,
    pub fvc_l: f64,
    pub rv_tlc_ratio: f64,
    pub tlc_l: f64,
    pub rv_l: f64,
    pub dlco_rel: f64,
    pub dlco_extrapolated: bool,
    pub pao2_healthy_mmhg: f64,
    pub mucociliary_vel_scale: f64,
}

#[derive(Debug, Clone)]
pub struct RenalAge {
    pub gfr_indexed_ml_min_173m2: f64,
    pub gfr_extrapolated: bool,
    pub gfr_rel_r: f64,
    pub host_gfr_reference_ml_min: f64,
    pub nephron_endowment_rel: f64,
    pub uosm_max_mosm_kg: f64,
}

#[derive(Debug, Clone)]
pub struct MskAge {
    pub lean_rel: f64,
    pub type_ii_area_rel: f64,
    pub grip_kgf: f64,
    pub bmr_rel: f64,
    pub bmd_fn_rel: f64,
    pub bmd_ls_rel: f64,
    pub male_delta_bmd_fn_g_cm2: Option<f64>,
    pub dxa_t_score: Option<f64>,
    pub standing_stature_loss_cm: f64,
    pub lumbar_disc_loss_upper_mm: f64,
    pub lumbar_disc_loss_lower_mm: f64,
}

#[derive(Debug, Clone)]
pub struct NeuroAge {
    pub brain_volume_reserve: f64,
    pub hippocampal_volume_reserve: f64,
    pub median_sensory_delta_m_s: f64,
    pub ulnar_sensory_delta_m_s: f64,
    pub n3_fraction: f64,
    pub phase_advance_min: f64,
    pub mel_amp_rel: f64,
    pub accommodation_dioptres: f64,
    pub hearing_4khz_shift_db: f64,
    pub hearing_8khz_shift_db: f64,
}

#[derive(Debug, Clone)]
pub struct HormoneAge {
    pub menopause_drive: f64,
    pub fmp_age_years: Option<f64>,
    pub e2_rel: Option<f64>,
    pub fsh_rel: Option<f64>,
    pub hot_flush_propensity: f64,
    pub menstrual_cycle_taper: f64,
    pub total_t_rel: Option<f64>,
    pub bioavailable_t_rel: Option<f64>,
    pub free_t_proxy_rel: Option<f64>,
    pub prostate_growth_rel: f64,
    pub prostate_volume_ml: f64,
    pub igf1_rel: f64,
    pub dheas_rel: f64,
    pub insulin_sensitivity_rel: f64,
    pub fasting_glucose_prior_mmol_l: f64,
}

#[derive(Debug, Clone)]
pub struct ImmuneAge {
    pub thymic_export_rel: f64,
    pub naive_repertoire_richness: f64,
    pub myeloid_bias_index: f64,
    pub cd8_efficacy_rel: f64,
    pub chip_prevalence_prior: f64,
    pub il6_rel: f64,
    pub crp_rel: f64,
}

#[derive(Debug, Clone)]
pub struct LiverAge {
    pub liver_volume_rel: f64,
    pub hepatic_flow_q_rel: f64,
    pub hepatic_flow_reference_ml_min: f64,
    pub intrinsic_capacity_rel: f64,
    pub gi_liquid_emptying_scale: f64,
    pub bifidobacterium_sensitivity_scale: f64,
}

/// Complete 9-system whole-body ageing atlas snapshot (Section A0).
#[derive(Debug, Clone)]
pub struct AgeAtlas {
    pub age_y: f64,
    pub is_male: bool,
    pub skin: SkinAge,
    pub cv: CvAge,
    pub lung: LungAge,
    pub renal: RenalAge,
    pub msk: MskAge,
    pub neuro: NeuroAge,
    pub hormones: HormoneAge,
    pub immune: ImmuneAge,
    pub liver: LiverAge,
}

impl AgeAtlas {
    pub fn appearance_v1(&self) -> AppearanceV1 {
        AppearanceV1 {
            enabled: true,
            skin_wrinkle_01: self.skin.skin_wrinkle_01,
            forehead_wrinkle_01: self.skin.forehead_wrinkle_01,
            periorbital_wrinkle_01: self.skin.periorbital_wrinkle_01,
            nasolabial_fold_01: self.skin.nasolabial_fold_01,
            dermal_thinning_01: self.skin.dermal_thinning_01,
            lentigines_01: self.skin.lentigines_01,
            hair_grey_01: self.skin.hair_grey_01,
            hair_density_scale: self.skin.hair_density_scale,
        }
    }

    pub fn to_json(&self) -> Value {
        let subj = if self.is_male { "male_ref" } else { "female_ref" };
        json!({
            "schema_version": "atlas_v1",
            "subject": subj,
            "age_years": round6(self.age_y),
            "age_domain_years": [18.0, 100.0],
            "neutral_pivot_age_years": 25.0,
            "skin": {
                "collagen_I_rel": round6(self.skin.collagen_i_rel),
                "collagen_III_rel": round6(self.skin.collagen_iii_rel),
                "MMP1_proxy": round6(self.skin.mmp1_proxy),
                "MMP3_proxy": round6(self.skin.mmp3_proxy),
                "MMP9_proxy": round6(self.skin.mmp9_proxy),
                "elastosis_01": round6(self.skin.elastosis_01),
                "dermal_thinning_01": round6(self.skin.dermal_thinning_01),
                "dermis_forehead_mm": round6(self.skin.dermis_forehead_mm),
                "epidermis_forehead_mm": round6(self.skin.epidermis_forehead_mm),
                "dermis_cheek_mm": round6(self.skin.dermis_cheek_mm),
                "epidermis_cheek_mm": round6(self.skin.epidermis_cheek_mm),
                "skin_wrinkle_01": round6(self.skin.skin_wrinkle_01),
                "forehead_wrinkle_01": round6(self.skin.forehead_wrinkle_01),
                "periorbital_wrinkle_01": round6(self.skin.periorbital_wrinkle_01),
                "nasolabial_fold_01": round6(self.skin.nasolabial_fold_01),
                "lentigines_01": round6(self.skin.lentigines_01),
                "hair_grey_01": round6(self.skin.hair_grey_01),
                "hair_density_scale": round6(self.skin.hair_density_scale),
                "sebum_rel": round6(self.skin.sebum_rel),
                "sweat_capacity_rel": round6(self.skin.sweat_capacity_rel),
                "fingernail_mm_mo": round6(self.skin.fingernail_mm_mo),
                "toenail_mm_mo": round6(self.skin.toenail_mm_mo),
                "wound_rate_factor": round6(self.skin.wound_rate_factor),
                "evidence_role": "illustrative_with_measured_anchors",
                "pmids": ["1220811", "9892947", "10656502", "16723701", "19116368", "9358139", "11499540", "15140067", "36331142", "35366353", "22716034", "22524482", "15618488", "448169", "8891503", "27184009", "14961191", "19744178", "7352807"],
            },
            "cardiovascular": {
                "HRmax_bpm": round6(self.cv.hr_max_bpm),
                "cfPWV_m_s": round6(self.cv.cf_pwv_m_s),
                "cfPWV_extrapolated": self.cv.cf_pwv_extrapolated,
                "arterial_stiffness_K": round6(self.cv.arterial_stiffness_k),
                "PP_mmHg": round6(self.cv.pp_mmhg),
                "MAP_mmHg": round6(self.cv.map_mmhg),
                "SBP_mmHg": round6(self.cv.sbp_mmhg),
                "DBP_mmHg": round6(self.cv.dbp_mmhg),
                "mitral_E_over_A": round6(self.cv.mitral_e_over_a),
                "LV_relaxation_time_scale": round6(self.cv.lv_relaxation_time_scale),
                "BRS_ms_mmHg": round6(self.cv.brs_ms_mmhg),
                "BRS_rel_to_35": round6(self.cv.brs_rel_to_35),
                "evidence_role": "measured_regression_and_illustrative_hemodynamics",
                "pmids": ["11153730", "20530030", "9236450", "25896355", "9475868"],
            },
            "respiratory": {
                "FEV1_L": round6(self.lung.fev1_l),
                "FEV1_FVC_ratio": round6(self.lung.fev1_fvc_ratio),
                "FVC_L": round6(self.lung.fvc_l),
                "RV_TLC_ratio": round6(self.lung.rv_tlc_ratio),
                "TLC_L": round6(self.lung.tlc_l),
                "RV_L": round6(self.lung.rv_l),
                "DLCO_rel": round6(self.lung.dlco_rel),
                "DLCO_extrapolated": self.lung.dlco_extrapolated,
                "PaO2_healthy_mmHg": round6(self.lung.pao2_healthy_mmhg),
                "mucociliary_vel_scale": round6(self.lung.mucociliary_vel_scale),
                "evidence_role": "measured_longitudinal_change_with_illustrative_pivots",
                "pmids": ["22743675", "33707167", "39421758", "31248928", "7663806", "15083747"],
            },
            "renal": {
                "GFR_indexed_ml_min_173m2": round6(self.renal.gfr_indexed_ml_min_173m2),
                "GFR_extrapolated": self.renal.gfr_extrapolated,
                "GFR_rel_R": round6(self.renal.gfr_rel_r),
                "host_GFR_reference_ml_min": round6(self.renal.host_gfr_reference_ml_min),
                "nephron_endowment_rel": round6(self.renal.nephron_endowment_rel),
                "Uosm_max_mOsm_kg": round6(self.renal.uosm_max_mosm_kg),
                "evidence_role": "measured_table_and_derived_ratio",
                "pmids": ["30466393", "3989190", "27401688", "951013", "8626883"],
            },
            "musculoskeletal": {
                "lean_rel": round6(self.msk.lean_rel),
                "typeII_area_rel": round6(self.msk.type_ii_area_rel),
                "grip_kgf": round6(self.msk.grip_kgf),
                "BMR_rel": round6(self.msk.bmr_rel),
                "BMD_FN_rel": round6(self.msk.bmd_fn_rel),
                "BMD_LS_rel": round6(self.msk.bmd_ls_rel),
                "male_delta_BMD_FN_g_cm2": self.msk.male_delta_bmd_fn_g_cm2.map(round6),
                "dxa_t_score": self.msk.dxa_t_score,
                "standing_stature_loss_cm": round6(self.msk.standing_stature_loss_cm),
                "lumbar_disc_loss_upper_mm": round6(self.msk.lumbar_disc_loss_upper_mm),
                "lumbar_disc_loss_lower_mm": round6(self.msk.lumbar_disc_loss_lower_mm),
                "evidence_role": "measured_cohort_trajectories_and_assumed_male_ls",
                "pmids": ["17077199", "3379447", "25474696", "34385400", "20191259", "21976317", "19419308", "10547143", "24262855"],
            },
            "neuro_sensory_sleep": {
                "brain_volume_reserve": round6(self.neuro.brain_volume_reserve),
                "hippocampal_volume_reserve": round6(self.neuro.hippocampal_volume_reserve),
                "median_sensory_delta_m_s": round6(self.neuro.median_sensory_delta_m_s),
                "ulnar_sensory_delta_m_s": round6(self.neuro.ulnar_sensory_delta_m_s),
                "N3_fraction": round6(self.neuro.n3_fraction),
                "phase_advance_min": round6(self.neuro.phase_advance_min),
                "mel_amp_rel": round6(self.neuro.mel_amp_rel),
                "accommodation_dioptres": round6(self.neuro.accommodation_dioptres),
                "hearing_4khz_shift_db_prior": round6(self.neuro.hearing_4khz_shift_db),
                "hearing_8khz_shift_db_prior": round6(self.neuro.hearing_8khz_shift_db),
                "evidence_role": "measured_meta_analyses_and_illustrative_priors",
                "pmids": ["21915942", "25800208", "15116376", "22190308", "15586779", "11788360", "18041478", "18326693", "37870931"],
            },
            "endocrine_clocks": {
                "menopause_drive": round6(self.hormones.menopause_drive),
                "fmp_age_years": self.hormones.fmp_age_years.map(round3),
                "E2_rel": self.hormones.e2_rel.map(round6),
                "FSH_rel": self.hormones.fsh_rel.map(round6),
                "hot_flush_propensity": round6(self.hormones.hot_flush_propensity),
                "menstrual_cycle_taper": round6(self.hormones.menstrual_cycle_taper),
                "total_T_rel": self.hormones.total_t_rel.map(round6),
                "bioavailable_T_rel": self.hormones.bioavailable_t_rel.map(round6),
                "free_T_proxy_rel": self.hormones.free_t_proxy_rel.map(round6),
                "prostate_growth_rel": round6(self.hormones.prostate_growth_rel),
                "prostate_volume_ml": round6(self.hormones.prostate_volume_ml),
                "IGF1_rel": round6(self.hormones.igf1_rel),
                "DHEAS_rel": round6(self.hormones.dheas_rel),
                "insulin_sensitivity_rel": round6(self.hormones.insulin_sensitivity_rel),
                "fasting_glucose_prior_mmol_l": round6(self.hormones.fasting_glucose_prior_mmol_l),
                "evidence_role": "sex_gated_measured_trends_and_illustrative_amplitudes",
                "pmids": ["21159842", "22659249", "8641487", "11836290", "10081864", "27167056", "15588238", "1400863", "6345584", "17042062"],
            },
            "immunosenescence": {
                "thymic_export_rel": round6(self.immune.thymic_export_rel),
                "naive_repertoire_richness": round6(self.immune.naive_repertoire_richness),
                "myeloid_bias_index": round6(self.immune.myeloid_bias_index),
                "cd8_efficacy_rel": round6(self.immune.cd8_efficacy_rel),
                "CHIP_prevalence_prior": round6(self.immune.chip_prevalence_prior),
                "IL6_rel": round6(self.immune.il6_rel),
                "CRP_rel": round6(self.immune.crp_rel),
                "evidence_role": "assay_specific_priors_and_illustrative_indices",
                "pmids": ["10525041", "20646007", "25157137", "25426837", "33592278", "20081092"],
            },
            "hepatic_gi": {
                "liver_volume_rel": round6(self.liver.liver_volume_rel),
                "hepatic_flow_Q_rel": round6(self.liver.hepatic_flow_q_rel),
                "hepatic_flow_reference_ml_min": round6(self.liver.hepatic_flow_reference_ml_min),
                "intrinsic_capacity_rel": round6(self.liver.intrinsic_capacity_rel),
                "gi_liquid_emptying_scale": round6(self.liver.gi_liquid_emptying_scale),
                "bifidobacterium_sensitivity_scale": round6(self.liver.bifidobacterium_sensitivity_scale),
                "evidence_role": "illustrative_clearance_scenarios_with_human_anchors",
                "pmids": ["2643548", "15903286", "4764426", "8039312", "8612992", "28593350"],
            },
        })
    }
}

/// Pure function evaluating all 9 whole-body ageing systems at `frame` for `is_male` (Sections A1-A9).
pub fn age_at(frame: &AgeFrame, is_male: bool) -> AgeAtlas {
    let a = frame.age_y.clamp(18.0, 100.0);
    let y = pos(a - 25.0);
    let d = pos(a - 35.0);
    let l = pos(a - 40.0);
    let u = clamp01(y / 60.0);
    let p_smk = 1.0 - (-frame.pack_years.max(0.0) / 40.0).exp();
    let v_uv = clamp01(frame.uv);
    let e_all = clamp01(frame.excess);
    let e_skin = clamp01(frame.excess_no_smoke);
    let e_sig = clamp01(frame.excess_sasp_signal);

    // --- A7 Sex-gated endocrine clocks (computed first so M feeds A1 sebum, A2 BP, A5 BMD) ---
    let fmp_val = if !is_male {
        Some(frame.fmp_y.unwrap_or(51.0).clamp(40.0, 60.0))
    } else {
        None
    };
    let u_fmp = fmp_val.map(|fmp| a - fmp).unwrap_or(0.0);
    let menopause_drive = if !is_male {
        smooth(-2.0, 2.0, u_fmp)
    } else {
        0.0
    };
    let fsh_drive = if !is_male {
        0.15 * smooth(-6.1, -2.05, u_fmp) + 0.85 * smooth(-2.05, 2.0, u_fmp)
    } else {
        0.0
    };
    let e2_rel = (!is_male).then_some(1.0 - 0.82 * menopause_drive);
    let fsh_rel = (!is_male).then_some(1.0 + 5.0 * fsh_drive);
    let hot_flush_propensity = if !is_male {
        4.0 * menopause_drive * (1.0 - menopause_drive)
    } else {
        0.0
    };
    let menstrual_cycle_taper = if !is_male {
        (1.0 - menopause_drive).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let total_t_rel = is_male.then_some(0.984_f64.powf(d));
    let bioavailable_t_rel = is_male.then_some(0.975_f64.powf(d));
    let free_t_proxy_rel = is_male.then_some(0.975_f64.powf(d));
    let prostate_growth_rel = if is_male {
        1.016_f64.powf(l.min(40.0)) - 1.0
    } else {
        0.0
    };
    let prostate_volume_ml = if is_male {
        22.0 * (1.0 + prostate_growth_rel)
    } else {
        0.0
    };
    let igf1_rel = (-0.009 * pos(a - 30.0)).exp();
    let r_dhea: f64 = if is_male { 0.040 } else { 0.021 };
    let dheas_rel =
        (-0.012 * d.min(25.0)).exp() * (1.0_f64 - r_dhea).powf((a - 60.0).clamp(0.0, 17.0));
    let insulin_sensitivity_rel = (-0.0045 * l).exp();
    let fasting_glucose_prior_mmol_l = 4.9 + 0.015 * d.min(45.0);

    // --- A1 Skin & appendages ---
    let w_mod = 1.0 + 0.55 * v_uv + 0.32 * p_smk + 0.25 * e_skin;
    let h_wrinkle = frame.h_wrinkle.unwrap_or(0.018 * y * w_mod).max(0.0);
    let h_thin = frame
        .h_thin
        .unwrap_or(0.0045 * y * (1.0 + 0.35 * v_uv + 0.20 * p_smk + 0.25 * e_skin))
        .max(0.0);
    let h_elast = frame
        .h_elast
        .unwrap_or(y * (0.003 + 0.013 * v_uv + 0.004 * p_smk + 0.002 * e_skin))
        .max(0.0);
    let h_grey = frame
        .h_grey
        .unwrap_or(0.315 * (y / 30.0).powi(2) * (1.0 + 0.25 * p_smk + 0.15 * e_skin))
        .max(0.0);

    let collagen_i_rel = (-h_wrinkle * (0.010 / 0.018)).exp().clamp(0.0, 1.0);
    let collagen_iii_rel = (-h_wrinkle * (0.008 / 0.018)).exp().clamp(0.0, 1.0);
    let mmp1_proxy = 1.0 + 1.2 * v_uv + 0.30 * p_smk + 0.25 * e_skin;
    let mmp3_proxy = 1.0 + 0.85 * v_uv + 0.25 * p_smk + 0.20 * e_skin;
    let mmp9_proxy = 1.0 + 0.65 * v_uv + 0.20 * p_smk + 0.30 * e_skin;
    let elastosis_01 = clamp01(1.0 - (-h_elast).exp());
    let dermal_thinning_01 = clamp01(1.0 - (-h_thin).exp());
    let dermis_forehead_mm = (if is_male { 1.95 } else { 1.54 }) * (1.0 - dermal_thinning_01);
    let epidermis_forehead_mm = (if is_male { 0.118 } else { 0.114 }) * (-0.0018 * y).exp();
    let dermis_cheek_mm = (if is_male { 2.06 } else { 1.61 }) * (1.0 - dermal_thinning_01);
    let epidermis_cheek_mm = (if is_male { 0.119 } else { 0.115 }) * (-0.0018 * y).exp();
    let skin_wrinkle_01 = clamp01(1.0 - (-h_wrinkle).exp());
    let forehead_wrinkle_01 = clamp01(1.07 * skin_wrinkle_01);
    let periorbital_wrinkle_01 = clamp01(1.16 * skin_wrinkle_01);
    let nasolabial_fold_01 = clamp01(0.84 * skin_wrinkle_01);
    let v_eff_lent = frame.uv_effective.unwrap_or(v_uv).clamp(0.0, 1.0);
    let lentigines_raw = clamp01((1.0 - (-0.024 * y).exp()) * (0.10 + 0.90 * v_eff_lent));
    let lentigines_01 = lentigines_raw.max(frame.lentigines_floor_01.clamp(0.0, 1.0));
    let hair_grey_01 = clamp01(1.0 - (-h_grey).exp());
    let hair_density_scale = (-0.004 * y - 0.004 * pos(a - 55.0)).exp().max(0.40);
    let sebum_rel = if !is_male {
        1.0 - 0.30 * menopause_drive
    } else {
        1.0 - 0.12 * smooth(55.0, 90.0, a)
    };
    let sweat_capacity_rel = 1.0 - 0.25 * smooth(40.0, 90.0, a);
    let nail_scale = (1.0 - 0.0065 * (a - 30.0)).clamp(0.45, 1.15);
    let fingernail_mm_mo = 3.47 * nail_scale;
    let toenail_mm_mo = 1.62 * nail_scale;
    let wound_rate_factor = 1.0 / (1.0 + 0.008 * pos(a - 30.0));

    // --- A2 Cardiovascular ---
    let hr_max_bpm = 208.0 - 0.7 * a;
    const PWV_KNOTS: [f64; 6] = [25.0, 35.0, 45.0, 55.0, 65.0, 75.0];
    const PWV_VALS: [f64; 6] = [6.1, 6.4, 6.9, 8.1, 9.7, 10.6];
    let cf_pwv_m_s = interp(a, &PWV_KNOTS, &PWV_VALS);
    let arterial_stiffness_k = (cf_pwv_m_s / 6.1).powi(2);
    let map0 = if is_male { 92.0 } else { 88.0 };
    let pp_mmhg = 39.0 + 9.0 * (arterial_stiffness_k - 1.0) + 2.0 * menopause_drive;
    let map_mmhg = map0 + 8.0 * smooth(30.0, 60.0, a) + 1.5 * menopause_drive;
    let sbp_mmhg = map_mmhg + 2.0 * pp_mmhg / 3.0;
    let dbp_mmhg = map_mmhg - pp_mmhg / 3.0;
    let mitral_e_over_a = interp(a, &[25.0, 45.0, 65.0, 85.0], &[1.65, 1.32, 0.96, 0.78]);
    let lv_relaxation_time_scale = 1.0 + 0.36 * smooth(35.0, 85.0, a);
    let brs_rel_to_35 = (-0.018 * d).exp();
    let brs_ms_mmhg = (if is_male { 17.0 } else { 12.0 }) * brs_rel_to_35;

    // --- A3 Respiratory reserve ---
    let fev1_l = framingham_fev1_l(a, is_male);
    let fev1_fvc_ratio = ((if is_male { 0.820 } else { 0.835 }) - 0.0021 * pos(a - 30.0)).max(0.60);
    let fvc_l = fev1_l / fev1_fvc_ratio;
    let rv_tlc_ratio = 0.22 + 0.17 * smooth(25.0, 85.0, a);
    let tlc_l = fvc_l / (1.0 - rv_tlc_ratio);
    let rv_l = tlc_l - fvc_l;
    let dlco_rel = framingham_dlco_rel(a, is_male);
    let pao2_healthy_mmhg = 95.0 - 0.27 * (a - 30.0).clamp(0.0, 45.0);
    let mucociliary_vel_scale = 1.0 - 0.39 * smooth(35.0, 75.0, a);

    // --- A4 Kidney & renal exposure ---
    let gfr_indexed = measured_indexed_gfr(a, is_male);
    let gfr_rel_r = gfr_indexed / if is_male { 100.0 } else { 99.0 };
    let host_gfr_reference_ml_min = 105.0 * gfr_rel_r;
    let nephron_endowment_rel = 1.0 - 0.48 * clamp01((a - 24.0) / 48.5);
    let uosm_max_mosm_kg = 1100.0 * (1.0 - 0.25 * smooth(30.0, 80.0, a));

    // --- A5 Musculoskeletal, energy & stature ---
    let lean_rel = (-0.004 * l.min(25.0) - 0.010 * pos(a - 65.0)).exp();
    let type_ii_area_rel = (-0.006 * l.min(25.0) - 0.014 * pos(a - 65.0)).exp();
    let grip_kgf =
        (if is_male { 51.0 } else { 31.0 }) * (-0.006 * l.min(25.0) - 0.022 * pos(a - 65.0)).exp();
    let bmr_rel = (-0.0015 * l).exp();
    let (bmd_fn_rel, bmd_ls_rel, male_delta_bmd_fn_g_cm2) = if !is_male {
        let j = smooth(-1.0, 2.0, u_fmp);
        let k_fn = -(1.0 - 0.058_f64).ln() - 0.003;
        let r_fn = (-(1.0 - 0.091_f64).ln() - 0.010 - k_fn) / 3.0;
        let z_fn = 0.001 * d + k_fn * j + r_fn * pos(u_fmp - 2.0);

        let k_ls = -(1.0 - 0.0738_f64).ln() - 0.003;
        let r_ls = (-(1.0 - 0.106_f64).ln() - 0.010 - k_ls) / 3.0;
        let z_ls = 0.001 * d + k_ls * j + r_ls * pos(u_fmp - 2.0);
        ((-z_fn).exp().clamp(0.35, 1.0), (-z_ls).exp().clamp(0.35, 1.0), None)
    } else {
        const M_KNOTS: [f64; 3] = [40.0, 65.0, 85.0];
        const M_RATES: [f64; 3] = [0.0005, 0.008 / 4.6, 0.021 / 4.6];
        let delta_fn = integrate_piecewise_linear(40.0, a.max(40.0), &M_KNOTS, &M_RATES);
        let fn_rel = (1.0 - delta_fn / 0.95).clamp(0.40, 1.0);
        let ls_rel = (-0.0015 * l).exp().clamp(0.45, 1.0);
        (fn_rel, ls_rel, Some(delta_fn))
    };
    let standing_stature_loss_cm = interp(
        a,
        &[30.0, 70.0, 80.0],
        if is_male {
            &[0.0, 3.0, 5.0]
        } else {
            &[0.0, 5.0, 8.0]
        },
    );
    let disc_frac = clamp01(pos(a - 50.0) / 15.0);
    let lumbar_disc_loss_upper_mm = 1.0 * disc_frac;
    let lumbar_disc_loss_lower_mm = 1.3 * disc_frac;

    // --- A6 Neural, sleep & sensory ---
    let brain_vol_int = integrate_piecewise_linear(35.0, a.max(35.0), &[35.0, 60.0], &[0.002, 0.005]);
    let brain_volume_reserve = (-brain_vol_int).exp().clamp(0.50, 1.0);
    let hippo_log = {
        let seg1 = (a.min(55.0) - 35.0).max(0.0) * (1.0 - 0.0038_f64).ln();
        let seg2 = (a.min(69.0) - 55.0).max(0.0) * (1.0 - 0.0098_f64).ln();
        let seg3 = (a - 69.0).max(0.0) * (1.0 - 0.0112_f64).ln();
        seg1 + seg2 + seg3
    };
    let hippocampal_volume_reserve = hippo_log.exp().clamp(0.40, 1.0);
    let median_sensory_delta_m_s = -0.22 * d.min(45.0);
    let ulnar_sensory_delta_m_s = -0.142 * d.min(45.0);
    let n3_fraction = 0.21 - 0.13 * smooth(25.0, 75.0, a);
    let phase_advance_min = 55.0 * smooth(35.0, 80.0, a);
    let mel_amp_rel = 1.0 - 0.25 * smooth(35.0, 80.0, a);
    let accommodation_dioptres = 7.083 / (1.0 + (0.2031 * (a - 36.2) - 0.6109).exp());
    let hearing_4khz_shift_db =
        (if is_male { 30.0 } else { 20.0 }) * clamp01((a - 25.0) / 45.0).powi(2);
    let hearing_8khz_shift_db = 1.35 * hearing_4khz_shift_db;

    // --- A8 Immunosenescence ---
    let thymic_export_rel = (-std::f64::consts::LN_2 * pos(a - 20.0) / 20.0).exp();
    let naive_repertoire_richness = (-(3.0_f64.ln()) * clamp01((a - 25.0) / 50.0)).exp();
    let myeloid_bias_index = smooth(40.0, 90.0, a);
    let cd8_efficacy_rel =
        (1.0 - 0.23 * (1.0 - naive_repertoire_richness) - 0.10 * e_all).clamp(0.60, 1.0);
    let chip_prevalence_prior = interp(
        a,
        &[25.0, 50.0, 65.0, 75.0, 85.0, 95.0],
        &[0.0, 0.01, 0.045, 0.095, 0.117, 0.184],
    );
    let il6_rel = 1.0 + 0.65 * smooth(45.0, 85.0, a) + 0.25 * e_sig;
    let crp_rel = 1.0 + 0.6 * (il6_rel - 1.0);

    // --- A9 Hepatic & GI ---
    let liver_volume_rel = 1.0 - 0.22 * u;
    let hepatic_flow_q_rel = 1.0 - 0.27 * u;
    let hepatic_flow_reference_ml_min = 1450.0 * hepatic_flow_q_rel;
    let intrinsic_capacity_rel = liver_volume_rel;
    let gi_liquid_emptying_scale = 1.0 - 0.10 * smooth(50.0, 85.0, a);
    let bifidobacterium_sensitivity_scale = 1.0 - 0.15 * smooth(55.0, 90.0, a);

    AgeAtlas {
        age_y: a,
        is_male,
        skin: SkinAge {
            collagen_i_rel,
            collagen_iii_rel,
            mmp1_proxy,
            mmp3_proxy,
            mmp9_proxy,
            elastosis_01,
            dermal_thinning_01,
            dermis_forehead_mm,
            epidermis_forehead_mm,
            dermis_cheek_mm,
            epidermis_cheek_mm,
            skin_wrinkle_01,
            forehead_wrinkle_01,
            periorbital_wrinkle_01,
            nasolabial_fold_01,
            lentigines_01,
            hair_grey_01,
            hair_density_scale,
            sebum_rel,
            sweat_capacity_rel,
            fingernail_mm_mo,
            toenail_mm_mo,
            wound_rate_factor,
        },
        cv: CvAge {
            hr_max_bpm,
            cf_pwv_m_s,
            cf_pwv_extrapolated: a > 75.0,
            arterial_stiffness_k,
            pp_mmhg,
            map_mmhg,
            sbp_mmhg,
            dbp_mmhg,
            mitral_e_over_a,
            lv_relaxation_time_scale,
            brs_ms_mmhg,
            brs_rel_to_35,
        },
        lung: LungAge {
            fev1_l,
            fev1_fvc_ratio,
            fvc_l,
            rv_tlc_ratio,
            tlc_l,
            rv_l,
            dlco_rel,
            dlco_extrapolated: a > 75.0,
            pao2_healthy_mmhg,
            mucociliary_vel_scale,
        },
        renal: RenalAge {
            gfr_indexed_ml_min_173m2: gfr_indexed,
            gfr_extrapolated: a > 80.0,
            gfr_rel_r,
            host_gfr_reference_ml_min,
            nephron_endowment_rel,
            uosm_max_mosm_kg,
        },
        msk: MskAge {
            lean_rel,
            type_ii_area_rel,
            grip_kgf,
            bmr_rel,
            bmd_fn_rel,
            bmd_ls_rel,
            male_delta_bmd_fn_g_cm2,
            dxa_t_score: None,
            standing_stature_loss_cm,
            lumbar_disc_loss_upper_mm,
            lumbar_disc_loss_lower_mm,
        },
        neuro: NeuroAge {
            brain_volume_reserve,
            hippocampal_volume_reserve,
            median_sensory_delta_m_s,
            ulnar_sensory_delta_m_s,
            n3_fraction,
            phase_advance_min,
            mel_amp_rel,
            accommodation_dioptres,
            hearing_4khz_shift_db,
            hearing_8khz_shift_db,
        },
        hormones: HormoneAge {
            menopause_drive,
            fmp_age_years: fmp_val,
            e2_rel,
            fsh_rel,
            hot_flush_propensity,
            menstrual_cycle_taper,
            total_t_rel,
            bioavailable_t_rel,
            free_t_proxy_rel,
            prostate_growth_rel,
            prostate_volume_ml,
            igf1_rel,
            dheas_rel,
            insulin_sensitivity_rel,
            fasting_glucose_prior_mmol_l,
        },
        immune: ImmuneAge {
            thymic_export_rel,
            naive_repertoire_richness,
            myeloid_bias_index,
            cd8_efficacy_rel,
            chip_prevalence_prior,
            il6_rel,
            crp_rel,
        },
        liver: LiverAge {
            liver_volume_rel,
            hepatic_flow_q_rel,
            hepatic_flow_reference_ml_min,
            intrinsic_capacity_rel,
            gi_liquid_emptying_scale,
            bifidobacterium_sensitivity_scale,
        },
    }
}

/// Time-series path container for `age_context_at(path, t_day)` (Section A0).
#[derive(Debug, Clone)]
pub struct AgePath {
    pub frames: Vec<(f64, AgeFrame)>,
}

/// Interpolate or look up `AgeFrame` along an integrated `AgePath` at continuous `t_day`.
pub fn age_context_at(path: &AgePath, t_day: f64) -> AgeFrame {
    let first = &path.frames[0];
    if t_day <= first.0 || path.frames.len() == 1 {
        return first.1.clone();
    }
    for w in path.frames.windows(2) {
        let (t0, f0) = &w[0];
        let (t1, f1) = &w[1];
        if t_day <= *t1 {
            let frac = if (t1 - t0).abs() > 1e-12 {
                ((t_day - t0) / (t1 - t0)).clamp(0.0, 1.0)
            } else {
                1.0
            };
            let lerp = |a: f64, b: f64| a + (b - a) * frac;
            return AgeFrame {
                age_y: lerp(f0.age_y, f1.age_y),
                x: lerp(f0.x, f1.x),
                tel_kb: lerp(f0.tel_kb, f1.tel_kb),
                sasp: lerp(f0.sasp, f1.sasp),
                excess: lerp(f0.excess, f1.excess),
                excess_no_smoke: lerp(f0.excess_no_smoke, f1.excess_no_smoke),
                excess_sasp_signal: lerp(f0.excess_sasp_signal, f1.excess_sasp_signal),
                pack_years: lerp(f0.pack_years, f1.pack_years),
                uv: lerp(f0.uv, f1.uv),
                fmp_y: f1.fmp_y,
                adult_height_cm: f1.adult_height_cm,
                bsa_m2: f1.bsa_m2,
                h_wrinkle: f0.h_wrinkle.zip(f1.h_wrinkle).map(|(a, b)| lerp(a, b)),
                h_thin: f0.h_thin.zip(f1.h_thin).map(|(a, b)| lerp(a, b)),
                h_elast: f0.h_elast.zip(f1.h_elast).map(|(a, b)| lerp(a, b)),
                h_grey: f0.h_grey.zip(f1.h_grey).map(|(a, b)| lerp(a, b)),
                uv_effective: f0.uv_effective.zip(f1.uv_effective).map(|(a, b)| lerp(a, b)),
                lentigines_floor_01: f0.lentigines_floor_01.max(f1.lentigines_floor_01),
            };
        }
    }
    path.frames.last().unwrap().1.clone()
}

#[derive(Debug, Clone)]
pub struct AgeingHostContext {
    pub is_male: bool,
    pub horizon_days: f64,
    pub smoking_pack_years: f64,
    pub active_smoker: bool,
    pub smoking_quit_day: Option<f64>,
    pub chemo_dose_eff: f64,
    pub chemo_schedule: Vec<(f64, f64)>,
    pub chronic_inflammation_01: f64,
    /// Left-endpoint vascular input. Never smear a terminal host observation backwards.
    pub daily_signals: Vec<(f64, f64)>,
    pub collect_daily_excess: bool,
    pub tert_l2: f64,
    pub lv_scar: f64,
    pub alveolar_loss: f64,
    pub liver_scar: f64,
    pub nephron_loss: f64,
    pub brain_atrophy: f64,
    pub bone_osteolysis: f64,
    /// Optional v1/v2 checkpoint-restored state (for exact stateful life continuation!)
    pub initial_age_override: Option<f64>,
    pub initial_senescent_load: Option<f64>,
    pub initial_telomere_kb: Option<f64>,
    pub checkpoint_v2: Option<AgeingCheckpointV2>,
    pub migrated_from_v1: bool,
}

#[derive(Debug, Clone)]
pub struct AgeingSenescenceOutput {
    pub daily_excess: Vec<f64>,
    pub active: bool,
    pub chronological_age_years: f64,
    pub biological_age_years: f64,
    pub senescent_load: f64,
    pub senescent_fraction_01: f64,
    pub sasp_intensity_01: f64,
    pub telomere_kb: f64,
    pub organ_senescence: [(&'static str, f64); 7],
    pub atlas: Option<AgeAtlas>,
    pub appearance_v1: Option<AppearanceV1>,
    pub checkpoint_v2: Option<AgeingCheckpointV2>,
    pub path: Option<AgePath>,
    pub json: Value,
}

fn inactive(age: f64, biological: f64, x_ref: f64, l_ref: f64) -> AgeingSenescenceOutput {
    AgeingSenescenceOutput {
        daily_excess: Vec::new(),
        active: false,
        chronological_age_years: age,
        biological_age_years: biological,
        senescent_load: x_ref,
        senescent_fraction_01: 0.0,
        sasp_intensity_01: 0.0,
        telomere_kb: l_ref,
        organ_senescence: [
            ("heart", 0.0),
            ("lungs", 0.0),
            ("liver", 0.0),
            ("kidney", 0.0),
            ("brain", 0.0),
            ("skin", 0.0),
            ("bone", 0.0),
        ],
        atlas: None,
        appearance_v1: None,
        checkpoint_v2: None,
        path: None,
        json: json!({
            "active": false,
            "pmids": AGEING_SENESCENCE_PMIDS,
        }),
    }
}

// V1 has no reference shadow. Only resume the disabled reference curve if
// the entire saved clock matches its writer, including its decimal round trip.
pub(crate) fn resume_inactive_v1(
    saved: &crate::life_checkpoint::LifeCheckpoint,
    start_us: u64,
    dt_us: u64,
) -> Option<AgeingSenescenceOutput> {
    const US_DAY: f64 = 86_400_000_000.;
    let age = default_baseline_age() + start_us as f64 / US_DAY / 365.25;
    let (x, tel) = healthy_baseline_at_age(age);
    let same = |stored: f64, reference: f64| {
        stored == reference || serde_json::from_str::<f64>(&reference.to_string()).ok() == Some(stored)
    };
    let stocks = &saved.irreversible_state;
    if (saved.lived_days * US_DAY).round() as u64 == start_us
        && same(saved.age_years, age) && same(saved.biological_age_years, age)
        && same(stocks.senescent_load, x) && same(stocks.telomere_kb, tel)
    {
        let end = default_baseline_age() + (start_us + dt_us) as f64 / US_DAY / 365.25;
        let (x_end, tel_end) = healthy_baseline_at_age(end);
        Some(inactive(end, end, x_end, tel_end))
    } else if dt_us == 0 {
        // No time passed. A legacy non-reference age cannot be reconstructed
        // from aggregate injury alone. Preserve it and its measured stocks.
        Some(inactive(saved.age_years, saved.biological_age_years,
            stocks.senescent_load, stocks.telomere_kb))
    } else {
        None
    }
}

/// Integrate the basal healthy Karin-Alon SR ODE & telomere trajectory from age 18 to `target_age`.
pub fn healthy_baseline_at_age(target_age: f64) -> (f64, f64) {
    let age_end = target_age.clamp(18.0, 125.0);
    let span = (age_end - 18.0).max(0.0);
    let mut x = 1.40_f64;
    let mut l_kb = TELOMERE_AGE18_KB;
    const DT_YR: f64 = 0.05;
    let full = (span / DT_YR).floor() as usize;
    let rem = span - (full as f64) * DT_YR;
    let mut a = 18.0_f64;
    for i in 0..=(full) {
        let dt = if i < full {
            DT_YR
        } else if rem > 1e-12 {
            rem
        } else {
            break;
        };
        let a_mid = a + 0.5 * dt;
        let prod = SR_ETA * a_mid;
        let rem_rate = SR_BETA * x / (SR_KAPPA + x);
        x = (x + dt * (prod - rem_rate)).clamp(0.05, 100.0);
        l_kb = (l_kb - dt * TELOMERE_BASE_LOSS_KB_YR).max(TELOMERE_HAYFLICK_FLOOR_KB);
        a += dt;
    }
    (x, l_kb)
}

#[inline]
fn sen_frac(x: f64) -> f64 {
    (x / (x + 18.0)).clamp(0.0, 1.0)
}

/// Background SASP relative to the healthy young adult. Share the
/// senescent fraction and rapamycin response with the ageing readout.
pub(crate) fn basal_sasp(age: f64, input: &AgeingSenescenceInput) -> f64 {
    if !input.enabled || age <= 35. { return 0.; }
    let fraction = |y| sen_frac(healthy_baseline_at_age(y).0);
    let factor = 1. - 0.62 * input.rapamycin_scale.clamp(0., 1.);
    // Local SASP is not a plasma concentration. A single, explicitly
    // calibrated transfer fraction maps the excess tissue signal into
    // circulation. PolSenior (PMC4891873, Table 1), successfully ageing
    // adults 75–79: median IL-6 1.9 pg/mL (n=231). This is a level anchor,
    // not an observed causal fraction or independent validation.
    let young = fraction(35.);
    let systemic_fraction = (1.9 - 1.2) / (18.5 * (fraction(77.) - young));
    (fraction(age) * factor - young).max(0.) * systemic_fraction
}

pub fn evaluate_ageing_senescence(
    input: &AgeingSenescenceInput,
    ctx: &AgeingHostContext,
) -> AgeingSenescenceOutput {
    evaluate_on_timeline(input, ctx, 0.0)
}

// A V1 opening state is already at the migration date. Use the same absolute
// days as the regional clock and interventions, without integrating the prefix.
pub(crate) fn evaluate_on_timeline(
    input: &AgeingSenescenceInput,
    ctx: &AgeingHostContext,
    migration_day: f64,
) -> AgeingSenescenceOutput {
    // Section A0 zero-effect contract: when disabled, ignore ALL non-default input modifiers
    // (baseline_age_years, uv, senolytic_dq, rapamycin, radiation, fmp) so explicit disabled
    // with valid nonzero modifiers reproduces omitted bytes identically at every boundary!
    let neutral_in = AgeingSenescenceInput::default();
    let eff_in = if input.enabled { input } else { &neutral_in };
    let start_age_fallback = ctx
        .initial_age_override
        .unwrap_or(eff_in.baseline_age_years)
        .clamp(18.0, 125.0);
    let horizon = ctx.horizon_days.max(0.0);

    if !eff_in.enabled && ctx.initial_senescent_load.is_none() && ctx.checkpoint_v2.is_none() {
        let end_age = start_age_fallback + horizon / 365.25;
        let (x_ref, l_ref) = healthy_baseline_at_age(end_age);
        return inactive(end_age, end_age, x_ref, l_ref);
    }
    let input = eff_in;

    // Resolve age origin, elapsed timeline, shadows, and path-continuous structural stocks
    let fmp_opt = if !ctx.is_male {
        Some(
            input
                .final_menstrual_period_age_years
                .or_else(|| ctx.checkpoint_v2.as_ref().and_then(|v| v.fmp_age_years))
                .unwrap_or(51.0)
                .clamp(40.0, 60.0),
        )
    } else {
        None
    };
    let adult_height = input
        .adult_height_cm
        .or_else(|| ctx.checkpoint_v2.as_ref().and_then(|v| v.adult_height_cm));
    let bsa_m2 = input
        .bsa_m2
        .or_else(|| ctx.checkpoint_v2.as_ref().and_then(|v| v.bsa_m2));

    let v_uv = clamp01(input.uv_photoaging_index);
    let chemo_sig = ctx
        .chemo_schedule
        .iter()
        .fold(0.0_f64, |acc, &(dose, sd)| acc + dose * (1.0 + sd));
    let cur_interval_sig: [f64; 7] = [
        v_uv,
        input.senolytic_dq,
        input.senolytic_start_day,
        input.rapamycin_scale,
        input.radiation_dose_gy,
        if ctx.active_smoker { 1.0 } else { 0.0 },
        chemo_sig,
    ];
    let (
        age_origin,
        mut cur_elapsed,
        target_elapsed,
        mut x,
        mut x_ref,
        mut x_no_smoke,
        mut l_kb,
        mut h_wrinkle,
        mut h_thin,
        mut h_elast,
        mut h_grey,
        mut uv_y_int,
        mut y_int,
        mut lent_floor,
        mut pack_years_cum,
        _host_chemo_for_step,
        _prior_host_infl,
        host_organ_dmg_for_step,
    ) = if let Some(ref v2) = ctx.checkpoint_v2 {
        let tgt = v2.elapsed_days + horizon;
        // Re-evaluate from partial-day anchor ONLY when interval inputs are identical (never rewrite
        // already-completed fractional days when UV, senolytic, smoking, or chemo changed at resume!)
        let (st_t, sx, sxr, sxns, stel, shw, sht, she, shg, suvy, syi, slf, spy) =
            if horizon > 0.0 {
                if let Some(ref anc) = v2
                    .partial_day_anchor
                    .as_ref()
                    .filter(|a| a.interval_sig == cur_interval_sig)
                {
                    (
                        anc.anchor_elapsed_days,
                        anc.x,
                        anc.x_ref,
                        anc.x_no_smoke,
                        anc.telomere_kb,
                        anc.h_wrinkle,
                        anc.h_thin,
                        anc.h_elast,
                        anc.h_grey,
                        anc.uv_y_integral,
                        anc.y_integral,
                        anc.lentigines_floor_01,
                        anc.pack_years_cum,
                    )
                } else {
                    (
                        v2.elapsed_days,
                        v2.x,
                        v2.x_ref,
                        v2.x_no_smoke,
                        v2.telomere_kb,
                        v2.h_wrinkle,
                        v2.h_thin,
                        v2.h_elast,
                        v2.h_grey,
                        v2.uv_y_integral,
                        v2.y_integral,
                        v2.lentigines_floor_01,
                        v2.pack_years_cum,
                    )
                }
            } else {
                (
                    v2.elapsed_days,
                    v2.x,
                    v2.x_ref,
                    v2.x_no_smoke,
                    v2.telomere_kb,
                    v2.h_wrinkle,
                    v2.h_thin,
                    v2.h_elast,
                    v2.h_grey,
                    v2.uv_y_integral,
                    v2.y_integral,
                    v2.lentigines_floor_01,
                    v2.pack_years_cum,
                )
            };
        (
            v2.age_origin_years,
            st_t,
            tgt,
            sx,
            sxr,
            sxns,
            stel,
            shw,
            sht,
            she,
            shg,
            suvy,
            syi,
            slf,
            spy.max(ctx.smoking_pack_years.max(0.0)),
            v2.last_host_chemo,
            v2.last_host_infl,
            v2.last_host_organ_dmg,
        )
    } else {
        let age0 = start_age_fallback;
        let (base_x0, base_l0) = healthy_baseline_at_age(age0);
        let x0 = ctx.initial_senescent_load.unwrap_or(base_x0).clamp(0.05, 100.0);
        let l0 = ctx
            .initial_telomere_kb
            .unwrap_or(base_l0)
            .clamp(TELOMERE_HAYFLICK_FLOOR_KB, 14.0);
        let py0 = ctx.smoking_pack_years.max(0.0);
        let p0 = 1.0 - (-py0 / 40.0).exp();
        let y0 = pos(age0 - 25.0);
        let e0 = clamp01((sen_frac(x0) - sen_frac(base_x0)) / 0.35);
        let w0 = 1.0 + 0.55 * v_uv + 0.32 * p0 + 0.25 * e0;
        let hw0 = 0.018 * y0 * w0;
        let ht0 = 0.0045 * y0 * (1.0 + 0.35 * v_uv + 0.20 * p0 + 0.25 * e0);
        let he0 = y0 * (0.003 + 0.013 * v_uv + 0.004 * p0 + 0.002 * e0);
        let hg0 = 0.315 * (y0 / 30.0).powi(2) * (1.0 + 0.25 * p0 + 0.15 * e0);
        let lent0 = clamp01((1.0 - (-0.024 * y0).exp()) * (0.10 + 0.90 * v_uv));
        (
            age0 - migration_day / 365.25,
            migration_day,
            migration_day + horizon,
            x0,
            base_x0,
            x0,
            l0,
            hw0,
            ht0,
            he0,
            hg0,
            v_uv * y0,
            y0,
            lent0,
            py0,
            ctx.chemo_dose_eff,
            ctx.chronic_inflammation_01,
            (0.25 * ctx.lv_scar
                + 0.25 * ctx.alveolar_loss
                + 0.20 * ctx.liver_scar
                + 0.20 * ctx.nephron_loss
                + 0.15 * ctx.brain_atrophy)
                .clamp(0.0, 1.0),
        )
    };

    let start = ctx.checkpoint_v2.as_ref().map_or(migration_day, |v| v.elapsed_days);
    let mut daily_excess = Vec::new();
    let rad_dmg = 0.70 * input.radiation_dose_gy.clamp(0.0, 20.0);

    // Canonical absolute-day breakpoint grid: integer days + intervention/quit/knot boundaries.
    // Guarantees identical substeps for continuous `0..365` vs resumed `0..180` + `180..365`!
    let mut bps: Vec<f64> = Vec::with_capacity(((target_elapsed - cur_elapsed).ceil() as usize) + 32);
    bps.push(cur_elapsed);
    bps.push(target_elapsed);
    let first_int = (cur_elapsed.floor() as i64) + 1;
    let last_int = target_elapsed.floor() as i64;
    for d_int in first_int..=last_int {
        let d_f = d_int as f64;
        if d_f > cur_elapsed + 1e-12 && d_f < target_elapsed - 1e-12 {
            bps.push(d_f);
        }
    }
    if input.senolytic_dq > 0.0
        && input.senolytic_start_day > cur_elapsed + 1e-12
        && input.senolytic_start_day < target_elapsed - 1e-12
    {
        bps.push(input.senolytic_start_day);
    }
    for &(_, sd) in &ctx.chemo_schedule {
        if sd > cur_elapsed + 1e-12 && sd < target_elapsed - 1e-12 {
            bps.push(sd);
        }
    }
    if let Some(qd) = ctx.smoking_quit_day {
        if qd > cur_elapsed + 1e-12 && qd < target_elapsed - 1e-12 {
            bps.push(qd);
        }
    }
    const AGE_KNOTS: [f64; 14] = [
        25.0, 30.0, 35.0, 40.0, 50.0, 55.0, 60.0, 65.0, 70.0, 75.0, 80.0, 85.0, 90.0, 95.0,
    ];
    for &ak in &AGE_KNOTS {
        let t_k = (ak - age_origin) * 365.25;
        if t_k > cur_elapsed + 1e-12 && t_k < target_elapsed - 1e-12 {
            bps.push(t_k);
        }
    }
    if let Some(fmp) = fmp_opt {
        for &off in &[-6.1, -2.05, -2.0, -1.0, 2.0] {
            let t_k = (fmp + off - age_origin) * 365.25;
            if t_k > cur_elapsed + 1e-12 && t_k < target_elapsed - 1e-12 {
                bps.push(t_k);
            }
        }
    }
    bps.sort_by(|a, b| a.total_cmp(b));
    bps.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);

    let senomorphic_factor = (1.0 - 0.62 * input.rapamycin_scale.clamp(0.0, 1.0)).clamp(0.30, 1.0);

    // Track partial-day anchor at last completed integer day `target_elapsed.floor()`
    let anchor_target_day = target_elapsed.floor();
    let needs_partial_anchor = (target_elapsed - anchor_target_day) > 1e-12;
    let mut partial_anchor: Option<Box<PartialDayAnchor>> = if horizon == 0.0 {
        // A read has no interval. Keep the original anchor and signature so
        // the next positive leg can decide whether its inputs still match.
        ctx.checkpoint_v2.as_ref().and_then(|v| v.partial_day_anchor.clone())
    } else if needs_partial_anchor
        && (cur_elapsed - anchor_target_day).abs() <= 1e-12
    {
        Some(Box::new(PartialDayAnchor {
            anchor_elapsed_days: cur_elapsed,
            x,
            x_ref,
            x_no_smoke,
            telomere_kb: l_kb,
            h_wrinkle,
            h_thin,
            h_elast,
            h_grey,
            uv_y_integral: uv_y_int,
            y_integral: y_int,
            lentigines_floor_01: lent_floor,
            pack_years_cum,
            interval_sig: cur_interval_sig,
        }))
    } else {
        None
    };

    let make_frame = |a_now: f64,
                      x_now: f64,
                      xr_now: f64,
                      xns_now: f64,
                      l_now: f64,
                      hw: f64,
                      ht: f64,
                      he: f64,
                      hg: f64,
                      uvy: f64,
                      yi: f64,
                      lf: f64,
                      py_now: f64|
     -> AgeFrame {
        let sf = sen_frac(x_now);
        let sf_ref = sen_frac(xr_now);
        let sf_ns = sen_frac(xns_now);
        let sasp_now = (sf * senomorphic_factor).clamp(0.0, 1.0);
        let excess = clamp01((sf - sf_ref) / 0.35);
        let excess_no_smoke = clamp01((sf_ns - sf_ref) / 0.35);
        let excess_sasp_signal = clamp01((sasp_now - sf_ref) / 0.35);
        let uv_eff = if yi > 1e-12 {
            clamp01(uvy / yi)
        } else {
            v_uv
        };
        AgeFrame {
            age_y: a_now.clamp(18.0, 100.0),
            x: x_now,
            tel_kb: l_now,
            sasp: sasp_now,
            excess,
            excess_no_smoke,
            excess_sasp_signal,
            pack_years: py_now,
            uv: v_uv,
            fmp_y: fmp_opt,
            adult_height_cm: adult_height,
            bsa_m2,
            h_wrinkle: Some(hw),
            h_thin: Some(ht),
            h_elast: Some(he),
            h_grey: Some(hg),
            uv_effective: Some(uv_eff),
            lentigines_floor_01: lf,
        }
    };

    let mut path_frames: Vec<(f64, AgeFrame)> = Vec::new();
    if input.enabled {
        let a_init = age_origin + cur_elapsed / 365.25;
        path_frames.push((
            0.0,
            make_frame(
                a_init,
                x,
                x_ref,
                x_no_smoke,
                l_kb,
                h_wrinkle,
                h_thin,
                h_elast,
                h_grey,
                uv_y_int,
                y_int,
                lent_floor,
                pack_years_cum,
            ),
        ));
    }

    for &next_day in bps.iter().skip(1) {
        let dt_d = next_day - cur_elapsed;
        if dt_d <= 0.0 {
            continue;
        }
        let t_mid_d = cur_elapsed + 0.5 * dt_d;
        let day = (cur_elapsed - start).max(0.0).floor() as usize;
        if ctx.collect_daily_excess && daily_excess.len() == day {
            daily_excess.push(((x - x_ref) / 10.0).clamp(0.0, 1.0));
        }
        let (vascular, tert) = ctx.daily_signals.get(day).copied().unwrap_or((0.0, ctx.tert_l2));
        let host_infl_for_step = (ctx.chronic_inflammation_01 + vascular).clamp(0.0, 1.0);
        let tert_l2 = if input.couple_host_context { tert } else { 0.0 };
        let tert_atten = 2.0_f64
            .powf(-0.45 * tert_l2.clamp(-2.0, 4.0))
            .clamp(0.25, 1.80);
        let infl_dmg = if input.couple_host_context { 1.5 * host_infl_for_step } else { 0.0 };
        let dt_yr = dt_d / 365.25;
        let age0_step = age_origin + cur_elapsed / 365.25;
        let age1_step = age_origin + next_day / 365.25;
        let age_mid = age_origin + t_mid_d / 365.25;

        let smoking_active_now = ctx.active_smoker
            && ctx
                .smoking_quit_day
                .map_or(true, |qd| cur_elapsed + 1e-12 < qd);
        let smk_dmg_now = if input.couple_host_context {
            1.6 * (pack_years_cum / 40.0).min(1.5) + if smoking_active_now { 0.85 } else { 0.0 }
        } else {
            0.0
        };
        let k_senolytic = if input.senolytic_dq > 0.0
            && (input.senolytic_start_day <= 0.0 || cur_elapsed + 1e-12 >= input.senolytic_start_day)
        {
            6.5 * input.senolytic_dq
        } else {
            0.0
        };
        let hayflick_crisis = if l_kb < 4.5 {
            3.5 * ((4.5 - l_kb) / 0.5).clamp(0.0, 1.0)
        } else {
            0.0
        };

        let chemo_eff_now = if input.couple_host_context {
            if !ctx.chemo_schedule.is_empty() {
                ctx.chemo_schedule
                    .iter()
                    .map(|&(dose, sd)| {
                        dose * crate::research::oncology::drug_onset_factor(t_mid_d, sd, 4.0)
                    })
                    .fold(0.0_f64, f64::max)
            } else if ctx.checkpoint_v2.is_none() {
                ctx.chemo_dose_eff
            } else {
                0.0
            }
        } else {
            0.0
        };
        let non_smoke_extrinsic_dmg =
            rad_dmg + infl_dmg + 2.6 * chemo_eff_now.clamp(0.0, 2.0);

        // 1. Advance primary senescent load `x`
        let prod_x = SR_ETA * age_mid + smk_dmg_now + non_smoke_extrinsic_dmg + hayflick_crisis;
        let denom_x = 1.0 + dt_yr * (SR_BETA / (SR_KAPPA + x) + k_senolytic);
        x = ((x + dt_yr * prod_x) / denom_x).clamp(0.05, 100.0);

        // 2. Advance matched healthy shadow `x_ref` (same grid, zero damage, zero senolytic)
        let prod_ref = SR_ETA * age_mid;
        let denom_ref = 1.0 + dt_yr * (SR_BETA / (SR_KAPPA + x_ref));
        x_ref = ((x_ref + dt_yr * prod_ref) / denom_ref).clamp(0.05, 100.0);

        // 3. Advance no-smoking shadow `x_no_smoke` (so tobacco enters skin once!)
        let prod_ns = SR_ETA * age_mid + non_smoke_extrinsic_dmg + hayflick_crisis;
        let denom_ns = 1.0 + dt_yr * (SR_BETA / (SR_KAPPA + x_no_smoke) + k_senolytic);
        x_no_smoke = ((x_no_smoke + dt_yr * prod_ns) / denom_ns).clamp(0.05, 100.0);

        // 4. Advance telomeres
        let stress_telomere = (0.012 * (pack_years_cum / 30.0).min(1.5)
            + if input.couple_host_context && smoking_active_now {
                0.008
            } else {
                0.0
            }
            + 0.014 * host_infl_for_step.clamp(0.0, 1.0)
            + 0.004 * input.radiation_dose_gy.clamp(0.0, 20.0))
            * if input.couple_host_context { 1.0 } else { 0.5 };
        let telomere_rate_kb_yr = (TELOMERE_BASE_LOSS_KB_YR + stress_telomere) * tert_atten;
        l_kb = (l_kb - dt_yr * telomere_rate_kb_yr).max(TELOMERE_HAYFLICK_FLOOR_KB);

        // 5. Advance monotonic skin/hair exposure hazard stocks (no retroactive lifelong rewriting!)
        let y0_s = pos(age0_step - 25.0);
        let y1_s = pos(age1_step - 25.0);
        let dy = (y1_s - y0_s).max(0.0);
        if dy > 0.0 {
            let p_mid = 1.0 - (-pack_years_cum / 40.0).exp();
            let e_ns_mid = clamp01((sen_frac(x_no_smoke) - sen_frac(x_ref)) / 0.35);
            let w_mid = 1.0 + 0.55 * v_uv + 0.32 * p_mid + 0.25 * e_ns_mid;
            h_wrinkle += 0.018 * w_mid * dy;
            h_thin += 0.0045 * (1.0 + 0.35 * v_uv + 0.20 * p_mid + 0.25 * e_ns_mid) * dy;
            h_elast += (0.003 + 0.013 * v_uv + 0.004 * p_mid + 0.002 * e_ns_mid) * dy;
            let dg_base = ((y1_s / 30.0).powi(2) - (y0_s / 30.0).powi(2)).max(0.0);
            h_grey += 0.315 * dg_base * (1.0 + 0.25 * p_mid + 0.15 * e_ns_mid);
            uv_y_int += v_uv * dy;
            y_int += dy;
            let uv_eff_now = if y_int > 1e-12 {
                clamp01(uv_y_int / y_int)
            } else {
                v_uv
            };
            let lent_now = clamp01((1.0 - (-0.024 * y1_s).exp()) * (0.10 + 0.90 * uv_eff_now));
            lent_floor = lent_floor.max(lent_now);
        }
        if smoking_active_now {
            pack_years_cum += dt_yr;
        }

        cur_elapsed = next_day;
        if needs_partial_anchor && (cur_elapsed - anchor_target_day).abs() <= 1e-12 {
            partial_anchor = Some(Box::new(PartialDayAnchor {
                anchor_elapsed_days: cur_elapsed,
                x,
                x_ref,
                x_no_smoke,
                telomere_kb: l_kb,
                h_wrinkle,
                h_thin,
                h_elast,
                h_grey,
                uv_y_integral: uv_y_int,
                y_integral: y_int,
                lentigines_floor_01: lent_floor,
                pack_years_cum,
                interval_sig: cur_interval_sig,
            }));
        }
    }

    let end_age = age_origin + target_elapsed / 365.25;
    let senescent_fraction_01 = sen_frac(x);
    let sasp_intensity_01 = (senescent_fraction_01 * senomorphic_factor).clamp(0.0, 1.0);
    let sasp_il6_pg_ml = 1.2 + 18.5 * sasp_intensity_01;
    let sasp_tgfb_index = 0.95 * sasp_intensity_01;
    let sasp_mmp9_index = 0.85 * sasp_intensity_01;

    let current_organ_dmg_01 = if input.couple_host_context {
        (0.25 * ctx.lv_scar
            + 0.25 * ctx.alveolar_loss
            + 0.20 * ctx.liver_scar
            + 0.20 * ctx.nephron_loss
            + 0.15 * ctx.brain_atrophy)
            .clamp(0.0, 1.0)
    } else {
        0.0
    };
    let (_x_ref_end, l_ref_end) = healthy_baseline_at_age(end_age);
    let age_accel = ((x - x_ref) * 0.45
        + (l_ref_end - l_kb) * 3.5
        + 10.0 * host_organ_dmg_for_step.max(current_organ_dmg_01))
    .clamp(-12.0, 35.0);
    let bio_age = (end_age + age_accel).clamp(18.0, 125.0);

    let sex_skin_factor = if ctx.is_male { 1.0 } else { 0.96 };
    let organ_senescence: [(&'static str, f64); 7] = [
        ("heart", (senescent_fraction_01 * 0.95 + 0.35 * ctx.lv_scar).clamp(0.0, 1.0)),
        ("lungs", (senescent_fraction_01 * 0.95 + 0.40 * ctx.alveolar_loss).clamp(0.0, 1.0)),
        ("liver", (senescent_fraction_01 * 0.90 + 0.35 * ctx.liver_scar).clamp(0.0, 1.0)),
        ("kidney", (senescent_fraction_01 * 1.02 + 0.38 * ctx.nephron_loss).clamp(0.0, 1.0)),
        ("brain", (senescent_fraction_01 * 0.88 + 0.35 * ctx.brain_atrophy).clamp(0.0, 1.0)),
        ("skin", (senescent_fraction_01 * 1.05 * sex_skin_factor).clamp(0.0, 1.0)),
        ("bone", (senescent_fraction_01 * 0.96 + 0.30 * ctx.bone_osteolysis).clamp(0.0, 1.0)),
    ];

    let senolytic_active_now = input.senolytic_dq > 0.0
        && (input.senolytic_start_day <= 0.0 || target_elapsed > input.senolytic_start_day);

    let end_frame = make_frame(
        end_age,
        x,
        x_ref,
        x_no_smoke,
        l_kb,
        h_wrinkle,
        h_thin,
        h_elast,
        h_grey,
        uv_y_int,
        y_int,
        lent_floor,
        pack_years_cum,
    );
    if input.enabled && horizon > 0.0 {
        path_frames.push((horizon, end_frame.clone()));
    }

    let (atlas_opt, appearance_opt, cp_v2_opt, path_opt) = if input.enabled {
        let atlas = age_at(&end_frame, ctx.is_male);
        let app = atlas.appearance_v1();
        let cp_v2 = AgeingCheckpointV2 {
            age_origin_years: age_origin,
            elapsed_days: target_elapsed,
            x,
            x_ref,
            x_no_smoke,
            telomere_kb: l_kb,
            h_wrinkle,
            h_thin,
            h_elast,
            h_grey,
            uv_y_integral: uv_y_int,
            y_integral: y_int,
            lentigines_floor_01: lent_floor,
            pack_years_cum,
            fmp_age_years: fmp_opt,
            adult_height_cm: adult_height,
            bsa_m2,
            last_host_chemo: ctx.chemo_dose_eff,
            last_host_infl: (ctx.chronic_inflammation_01
                + ctx.daily_signals.last().map_or(0.0, |s| s.0)).clamp(0.0, 1.0),
            last_host_organ_dmg: current_organ_dmg_01,
            partial_day_anchor: partial_anchor,
        };
        (
            Some(atlas),
            Some(app),
            Some(cp_v2),
            Some(AgePath {
                frames: path_frames,
            }),
        )
    } else {
        (None, None, None, None)
    };

    let mut json = json!({
        "active": true,
        "chronological_age_years": round3(end_age),
        "biological_age_years": round3(bio_age),
        "age_acceleration_years": round3(age_accel),
        "senescent_load": round4(x),
        "senescent_fraction_01": round4(senescent_fraction_01),
        "telomere_kb": round4(l_kb),
        "hayflick_crisis_active": l_kb <= 4.5,
        "sasp": {
            "sasp_intensity_01": round4(sasp_intensity_01),
            "il6_pg_ml": round3(sasp_il6_pg_ml),
            "tgfb_index": round4(sasp_tgfb_index),
            "mmp9_index": round4(sasp_mmp9_index),
            "rapamycin_senomorphic_factor": round4(senomorphic_factor),
        },
        "interventions": {
            "senolytic_dq": round4(input.senolytic_dq),
            "senolytic_start_day": round3(input.senolytic_start_day),
            "senolytic_active_by_horizon": senolytic_active_now,
            "rapamycin_scale": round4(input.rapamycin_scale),
            "radiation_dose_gy": round3(input.radiation_dose_gy),
            "uv_photoaging_index": round4(v_uv),
        },
        "organ_senescence": {
            "heart": round4(organ_senescence[0].1),
            "lungs": round4(organ_senescence[1].1),
            "liver": round4(organ_senescence[2].1),
            "kidneys": round4(organ_senescence[3].1),
            "brain": round4(organ_senescence[4].1),
            "skin": round4(organ_senescence[5].1),
            "bone": round4(organ_senescence[6].1),
        },
        "pmids": AGEING_SENESCENCE_PMIDS,
        "atlas_pmids": AGEING_ATLAS_PMIDS.as_slice(),
        "role": "illustrative_mechanistic_ageing_senescence_model",
    });
    if let Some(ref atlas) = atlas_opt {
        if let Some(obj) = json.as_object_mut() {
            obj.insert("atlas_v1".into(), atlas.to_json());
            obj.insert("appearance_v1".into(), atlas.appearance_v1().to_json());
            if ctx.migrated_from_v1 {
                obj.insert("migrated_from_v1_checkpoint".into(), json!(true));
            }
        }
    }

    AgeingSenescenceOutput {
        daily_excess,
        active: true,
        chronological_age_years: end_age,
        biological_age_years: bio_age,
        senescent_load: x,
        senescent_fraction_01,
        sasp_intensity_01,
        telomere_kb: l_kb,
        organ_senescence,
        atlas: atlas_opt,
        appearance_v1: appearance_opt,
        checkpoint_v2: cp_v2_opt,
        path: path_opt,
        json,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ctx(horizon_days: f64) -> AgeingHostContext {
        AgeingHostContext {
            is_male: false,
            horizon_days,
            smoking_pack_years: 0.0,
            active_smoker: false,
            smoking_quit_day: None,
            chemo_dose_eff: 0.0,
            chemo_schedule: Vec::new(),
            chronic_inflammation_01: 0.0,
            daily_signals: Vec::new(),
            collect_daily_excess: false,
            tert_l2: 0.0,
            lv_scar: 0.0,
            alveolar_loss: 0.0,
            liver_scar: 0.0,
            nephron_loss: 0.0,
            brain_atrophy: 0.0,
            bone_osteolysis: 0.0,
            initial_age_override: None,
            initial_senescent_load: None,
            initial_telomere_kb: None,
            checkpoint_v2: None,
            migrated_from_v1: false,
        }
    }

    #[test]
    fn karin_alon_age_progression_senomorphic_vs_senolytic_and_causality() {
        let mut inp = AgeingSenescenceInput::default();
        inp.enabled = true;

        inp.baseline_age_years = 30.0;
        let a30 = evaluate_ageing_senescence(&inp, &ctx(365.0));
        inp.baseline_age_years = 60.0;
        let a60 = evaluate_ageing_senescence(&inp, &ctx(365.0));
        inp.baseline_age_years = 85.0;
        let a85 = evaluate_ageing_senescence(&inp, &ctx(365.0));

        assert!(a30.senescent_load < a60.senescent_load);
        assert!(a60.senescent_load < a85.senescent_load);
        assert!(a30.telomere_kb > a60.telomere_kb && a60.telomere_kb > a85.telomere_kb);
        assert!(a85.telomere_kb >= TELOMERE_HAYFLICK_FLOOR_KB);

        // Rapamycin senomorphic: drops SASP while leaving senescent_load X bit-identical!
        let mut base75 = AgeingSenescenceInput::default();
        base75.enabled = true;
        base75.baseline_age_years = 75.0;
        let r_base = evaluate_ageing_senescence(&base75, &ctx(180.0));

        let mut rapa = base75.clone();
        rapa.rapamycin_scale = 1.0;
        let r_rapa = evaluate_ageing_senescence(&rapa, &ctx(180.0));
        assert_eq!(r_rapa.senescent_load, r_base.senescent_load);
        assert!(r_rapa.sasp_intensity_01 < r_base.sasp_intensity_01 * 0.5);

        // D+Q senolytic: clears BOTH X and SASP!
        let mut dq = base75.clone();
        dq.senolytic_dq = 1.0;
        let r_dq = evaluate_ageing_senescence(&dq, &ctx(180.0));
        assert!(r_dq.senescent_load < r_base.senescent_load * 0.5);
        assert!(r_dq.sasp_intensity_01 < r_base.sasp_intensity_01 * 0.6);

        // Future senolytic start_day=200 has ZERO effect at horizon=180!
        let mut dq_future = dq.clone();
        dq_future.senolytic_start_day = 200.0;
        let r_fut = evaluate_ageing_senescence(&dq_future, &ctx(180.0));
        assert_eq!(r_fut.senescent_load, r_base.senescent_load);
        assert_eq!(r_fut.sasp_intensity_01, r_base.sasp_intensity_01);
    }

    #[test]
    fn oracle_age_25_and_80_exact_match_and_v2_checkpoint_continuity() {
        for is_male in [false, true] {
            // Age 25 neutral pivot
            let mut c25 = ctx(0.0);
            c25.is_male = is_male;
            let mut i25 = AgeingSenescenceInput::default();
            i25.enabled = true;
            i25.baseline_age_years = 25.0;
            let out25 = evaluate_ageing_senescence(&i25, &c25);
            let atl25 = out25.atlas.as_ref().unwrap();
            assert_eq!(atl25.skin.skin_wrinkle_01, 0.0);
            assert_eq!(atl25.skin.hair_grey_01, 0.0);
            assert_eq!(atl25.skin.dermal_thinning_01, 0.0);
            assert_eq!(atl25.skin.hair_density_scale, 1.0);
            assert_eq!(atl25.renal.gfr_rel_r, 1.0);
            assert_eq!(atl25.liver.hepatic_flow_q_rel, 1.0);

            // Age 80 oracle targets
            let mut c80 = ctx(0.0);
            c80.is_male = is_male;
            let mut i80 = AgeingSenescenceInput::default();
            i80.enabled = true;
            i80.baseline_age_years = 80.0;
            let out80 = evaluate_ageing_senescence(&i80, &c80);
            let atl80 = out80.atlas.as_ref().unwrap();
            assert!((atl80.renal.gfr_indexed_ml_min_173m2 - if is_male { 70.0 } else { 63.0 }).abs() < 1e-12);
            assert!((atl80.renal.host_gfr_reference_ml_min - if is_male { 73.5 } else { 105.0 * 63.0 / 99.0 }).abs() < 1e-12);
            assert!((atl80.liver.hepatic_flow_reference_ml_min - 1091.125).abs() < 1e-12);
            assert!((atl80.cv.hr_max_bpm - 152.0).abs() < 1e-12);
            assert!((atl80.skin.skin_wrinkle_01 - 0.6284233089779543).abs() < 1e-12);
            assert!((atl80.skin.dermal_thinning_01 - 0.2192497791890743).abs() < 1e-12);
            assert!((atl80.skin.hair_grey_01 - 0.6531108491256143).abs() < 1e-12);
            assert!((atl80.skin.hair_density_scale - 0.7261490370736909).abs() < 1e-12);
            assert!((atl80.neuro.accommodation_dioptres - 0.0017866110454001882).abs() < 1e-12);
            assert_eq!(atl80.hormones.menopause_drive, if is_male { 0.0 } else { 1.0 });
            if !is_male {
                assert_eq!(atl80.hormones.prostate_growth_rel, 0.0);
                assert_eq!(atl80.hormones.prostate_volume_ml, 0.0);
            } else {
                assert!((atl80.hormones.prostate_growth_rel - 0.8868975384274838).abs() < 1e-12);
            }

            // Exact v2 checkpoint continuity: 180 + 185 d === continuous 365 d (< 1e-12)!
            let mut inp = AgeingSenescenceInput::default();
            inp.enabled = true;
            inp.baseline_age_years = 55.0;
            inp.uv_photoaging_index = 0.5;
            let mut c365 = ctx(365.0);
            c365.is_male = is_male;
            let full = evaluate_ageing_senescence(&inp, &c365);

            let mut c180 = ctx(180.0);
            c180.is_male = is_male;
            let p1 = evaluate_ageing_senescence(&inp, &c180);
            let mut c185 = ctx(185.0);
            c185.is_male = is_male;
            c185.checkpoint_v2 = p1.checkpoint_v2.clone();
            let p2 = evaluate_ageing_senescence(&inp, &c185);

            assert!((p2.senescent_load - full.senescent_load).abs() < 1e-12);
            assert!((p2.telomere_kb - full.telomere_kb).abs() < 1e-12);
            assert!((p2.atlas.as_ref().unwrap().skin.skin_wrinkle_01 - full.atlas.as_ref().unwrap().skin.skin_wrinkle_01).abs() < 1e-12);

            // Fractional partial-day anchor continuity: 180.4 + 184.6 d === continuous 365 d (< 1e-12)!
            let mut c180f = ctx(180.4);
            c180f.is_male = is_male;
            let pf1 = evaluate_ageing_senescence(&inp, &c180f);
            let mut c184f = ctx(184.6);
            c184f.is_male = is_male;
            c184f.checkpoint_v2 = pf1.checkpoint_v2.clone();
            let pf2 = evaluate_ageing_senescence(&inp, &c184f);
            assert!((pf2.senescent_load - full.senescent_load).abs() < 1e-12);
            assert!((pf2.atlas.as_ref().unwrap().skin.skin_wrinkle_01 - full.atlas.as_ref().unwrap().skin.skin_wrinkle_01).abs() < 1e-12);
        }
    }
}
