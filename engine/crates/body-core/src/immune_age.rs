//! C3 · Immune Ageing Across the Lifespan (`immune_age.rs`).
//!
//! Pure-Rust longitudinal observation & single-link CRP forecast module implementing
//! WAVE_BC_IMPLEMENTATION_SPEC.md Section 1 Table 2 & Section 4 C3:
//! - Exposes all 7 separately labelled `ImmuneAge` proxies from `ageing_senescence.rs`
//!   with exact Table 2 formulas (`thymic_export_rel`, `naive_repertoire_richness`,
//!   `myeloid_bias_index`, `cd8_efficacy_rel`, `chip_prevalence_prior`, `il6_rel`, `crp_rel`),
//!   ZERO direct sex coefficient, ZERO universal "immune strength %", and explicit support /
//!   extrapolation flags (e.g. childhood `< 18` unsupported; Whiting 40-97 / Lin 24-90).
//! - Separates **"same person later"** (fixed stable person intercept `b_i`, within-person change)
//!   vs **"different people at the same age"** (between-person + residual prediction interval),
//!   including the exact overlapping-distribution counterexample (`age 75 * 1.10 = 0.931333` >
//!   `age 25 * 0.90 = 0.900000`).
//! - Single first testable observational link: later measured serum CRP forecast comparing
//!   baseline comparator (`last_log_crp + age + elapsed_years + covariates`) vs adding
//!   residualised `log(crp_rel)` (purely age-determined component contributes exact `0.0`),
//!   controlled by an explicit `link_enabled` ablation switch with ZERO feedback into acute
//!   infection, recovery, inflammation, or mortality!
//! - Exact continuous (`365.0 d`) === split (`180.4 + 184.6 d` with JSON save/reload) ===
//!   extra read-only observations invariance!

use crate::longitudinal::{person_persistent_rng, MAX_LIFESPAN_US};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};

pub const US_PER_DAY: i64 = 86_400_000_000;

pub const IMMUNE_AGE_PMIDS: &[&str] = &[
    "26197454", // Whiting et al. 2015 PLoS One (243 healthy adults 40-97; age, sex, CMV)
    "27547234", // Lin et al. 2016 Immun Ageing (165 people 24-90, mean 5.6 yr longitudinal)
    "10525041", // Flores et al. 1999 J Clin Invest (thymic involution)
    "20646007", // Mitchell et al. 2010 Clin Exp Immunol (sjTREC sex heterogeneity)
    "25157137", // Qi et al. 2014 PNAS (2-5x lower naive T-cell richness in older adults)
    "25426837", // Jaiswal et al. 2014 NEJM (CHIP prevalence 9.5%, 11.7%, 18.4%)
    "33592278", // Zabielska et al. 2021 (IL-6 / CRP marker association)
    "20081092", // Ferrucci et al. 2010 (IL-6 / hepcidin / inflammation context)
];

#[inline]
fn smoothstep(a: f64, lo: f64, hi: f64) -> f64 {
    let u = ((a - lo) / (hi - lo)).clamp(0.0, 1.0);
    u * u * (3.0 - 2.0 * u)
}

/// Exact Table 2 `ageing_senescence.rs` (A:1003-1014) seven immune-age proxy equations.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct SevenImmuneFields {
    pub thymic_export_rel: f64,
    pub naive_repertoire_richness: f64,
    pub myeloid_bias_index: f64,
    pub cd8_efficacy_rel: f64,
    pub chip_prevalence_prior: f64,
    pub il6_rel: f64,
    pub crp_rel: f64,
}

pub fn compute_seven_fields(age_years: f64, senescent_excess_01: f64, sasp_excess_01: f64) -> SevenImmuneFields {
    let a = age_years.clamp(18.0, 100.0);
    let e = senescent_excess_01.clamp(0.0, 1.0);
    let s = sasp_excess_01.clamp(0.0, 1.0);

    let thymic_export_rel = 2.0_f64.powf(-(a - 20.0).max(0.0) / 20.0);
    let naive_repertoire_richness = 3.0_f64.powf(-((a - 25.0) / 50.0).clamp(0.0, 1.0));
    let myeloid_bias_index = smoothstep(a, 40.0, 90.0);
    let cd8_efficacy_rel = (1.0 - 0.23 * (1.0 - naive_repertoire_richness) - 0.10 * e).clamp(0.60, 1.0);

    let knots: [(f64, f64); 8] = [
        (18.0, 0.0),
        (25.0, 0.0),
        (50.0, 0.01),
        (65.0, 0.045),
        (75.0, 0.095),
        (85.0, 0.117),
        (95.0, 0.184),
        (100.0, 0.184),
    ];
    let mut chip = 0.0;
    for w in knots.windows(2) {
        let (x0, y0) = w[0];
        let (x1, y1) = w[1];
        if a >= x0 && a <= x1 {
            chip = y0 + (y1 - y0) * (a - x0) / (x1 - x0);
            break;
        }
    }

    let il6_rel = 1.0 + 0.65 * smoothstep(a, 45.0, 85.0) + 0.25 * s;
    let crp_rel = 1.0 + 0.60 * (il6_rel - 1.0);

    SevenImmuneFields {
        thymic_export_rel,
        naive_repertoire_richness,
        myeloid_bias_index,
        cd8_efficacy_rel,
        chip_prevalence_prior: chip,
        il6_rel,
        crp_rel,
    }
}

/// Stable saved person-level between-individual offsets (drawn once per person & persisted across saves!).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct StablePersonEffects {
    pub person_id: String,
    pub seed: u64,
    /// Multiplicative stable CD8 functional assay offset (e.g. `1.10` or `0.90`, default deterministic draw).
    pub cd8_assay_offset: f64,
    /// Additive log-scale stable CRP person intercept `b_i`.
    pub log_crp_intercept_bi: f64,
    /// Optional CMV serostatus (`None` = unknown, NEVER defaulted to negative!).
    #[serde(default)]
    pub cmv_seropositive: Option<bool>,
}

impl StablePersonEffects {
    pub fn draw_deterministic(person_id: &str, seed: u64, cmv_seropositive: Option<bool>) -> Self {
        let u1 = person_persistent_rng(person_id, seed, "immune_age_cd8_offset", 0);
        let u2 = person_persistent_rng(person_id, seed, "immune_age_log_crp_bi", 0);
        // Exact 12-decimal round-trip safe offsets around 1.0 (+/- 18%) and 0.0 (+/- 0.35 log-units)
        let cd8_off = (((0.82 + 0.36 * u1) * 1e9).round()) / 1e9;
        let bi = (((-0.35 + 0.70 * u2) * 1e9).round()) / 1e9;
        Self {
            person_id: person_id.into(),
            seed,
            cd8_assay_offset: cd8_off,
            log_crp_intercept_bi: bi,
            cmv_seropositive,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct ImmuneAgeCheckpoint {
    pub schema: String,
    pub person_id: String,
    pub subject: String,
    pub baseline_age_years: f64,
    pub elapsed_us: i64,
    pub senescent_excess_01: f64,
    pub sasp_excess_01: f64,
    pub person_effects: StablePersonEffects,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct CrpForecastInput {
    /// Last measured stable outpatient serum CRP in clinical units (`mg/L`, strictly > 0).
    pub last_measured_crp_mg_l: f64,
    pub assay_id: String,
    pub target_horizon_months: f64,
    /// Explicit ablation switch: `false` = baseline comparator only (zero residual delta!).
    pub link_enabled: bool,
    /// Illustrative sensitivity coefficient on residualised `log(crp_rel)` (only active when `link_enabled`).
    #[serde(default = "default_residual_beta")]
    pub beta_residual_log_crp_rel: f64,
    /// True if visit falls inside an acute illness window (recorded & excluded/flagged separately).
    #[serde(default)]
    pub acute_illness_window: bool,
}

fn default_residual_beta() -> f64 {
    0.35
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ImmuneAgeEvaluateRequest {
    pub person_id: String,
    pub subject: String,
    pub baseline_age_years: f64,
    #[serde(default)]
    pub biological_age_years: Option<f64>,
    #[serde(default)]
    pub elapsed_us: Option<i64>,
    #[serde(default)]
    pub elapsed_days: Option<f64>,
    #[serde(default)]
    pub senescent_excess_01: Option<f64>,
    #[serde(default)]
    pub sasp_excess_01: Option<f64>,
    #[serde(default)]
    pub seed: Option<u64>,
    #[serde(default)]
    pub person_effects: Option<StablePersonEffects>,
    #[serde(default)]
    pub cmv_seropositive: Option<bool>,
    #[serde(default)]
    pub checkpoint: Option<ImmuneAgeCheckpoint>,
    #[serde(default)]
    pub crp_forecast: Option<CrpForecastInput>,
    /// Optional extra read-only observation timestamps (in days) — MUST NOT alter state/checkpoint!
    #[serde(default)]
    pub extra_observation_days: Vec<f64>,
    /// Optional later age offset (years) for "same person later" paired comparison.
    #[serde(default)]
    pub later_elapsed_years: Option<f64>,
}

fn elapsed_us(days: f64) -> Result<i64, String> {
    let us = (days * US_PER_DAY as f64).round_ties_even();
    if days < 0.0 || !(0.0..=MAX_LIFESPAN_US as f64).contains(&us) {
        return Err("elapsed days outside the supported clock".into());
    }
    Ok(us as i64)
}

pub fn immune_age_evaluate_json(raw: &str) -> Result<Value, String> {
    let req: ImmuneAgeEvaluateRequest =
        serde_json::from_str(raw).map_err(|e| format!("invalid immune_age JSON: {e}"))?;
    if req.person_id.trim().is_empty() {
        return Err("person_id must be non-empty".into());
    }
    if !matches!(req.subject.as_str(), "female_ref" | "male_ref") {
        return Err(format!("invalid subject '{}' (expected female_ref or male_ref)", req.subject));
    }
    if !req.baseline_age_years.is_finite() || !(0.0..=120.0).contains(&req.baseline_age_years) {
        return Err("baseline_age_years must be finite and within 0..=120".into());
    }
    let day_clock = req.elapsed_days.map(elapsed_us).transpose()?;
    if matches!((day_clock, req.elapsed_us), (Some(a), Some(b)) if a != b) {
        return Err("conflicting elapsed_us and elapsed_days".into());
    }
    let add_us = req.elapsed_us.or(day_clock).unwrap_or(0);
    if !(0..=MAX_LIFESPAN_US).contains(&add_us) {
        return Err("elapsed_us outside supported clock".into());
    }
    let cp = req.checkpoint.as_ref();
    let unit = |v: f64| (0.0..=1.0).contains(&v);
    if let Some(saved) = cp {
        if saved.schema != "kc_immune_age_v1" {
            return Err("unsupported immune_age checkpoint schema".into());
        }
        if saved.person_id != req.person_id || saved.subject != req.subject {
            return Err("cross-patient or cross-subject immune_age checkpoint rejected".into());
        }
        if saved.baseline_age_years != req.baseline_age_years
            || !(0..=MAX_LIFESPAN_US).contains(&saved.elapsed_us)
            || !unit(saved.senescent_excess_01)
            || !unit(saved.sasp_excess_01)
            || req
                .person_effects
                .as_ref()
                .is_some_and(|p| p != &saved.person_effects)
        {
            return Err("invalid or conflicting immune_age checkpoint".into());
        }
    }
    let base_age = req.baseline_age_years;
    let start = cp.map_or(0, |c| c.elapsed_us);
    let total_elapsed_us = start
        .checked_add(add_us)
        .filter(|&t| t <= MAX_LIFESPAN_US)
        .ok_or("immune_age clock overflow")?;
    let effects = cp
        .map(|c| &c.person_effects)
        .or(req.person_effects.as_ref())
        .cloned()
        .unwrap_or_else(|| {
            StablePersonEffects::draw_deterministic(
                &req.person_id,
                req.seed.unwrap_or(42),
                req.cmv_seropositive,
            )
        });
    if effects.person_id != req.person_id
        || effects.cd8_assay_offset <= 0.0
        || req.seed.is_some_and(|s| s != effects.seed)
        || req
            .cmv_seropositive
            .is_some_and(|v| Some(v) != effects.cmv_seropositive)
        || req.later_elapsed_years.is_some_and(|dy| dy < 0.0)
        || req.biological_age_years.is_some_and(|a| a < 0.0)
    {
        return Err("incompatible person effects or age context".into());
    }
    // Omission carries the saved state. Only explicit zero clears an excess.
    let e = req
        .senescent_excess_01
        .or(cp.map(|c| c.senescent_excess_01))
        .unwrap_or(0.);
    let s = req
        .sasp_excess_01
        .or(cp.map(|c| c.sasp_excess_01))
        .unwrap_or(0.);
    if !unit(e) || !unit(s) {
        return Err("immune excesses must be within 0..=1".into());
    }
    let calendar_age = base_age + (total_elapsed_us as f64) / ((US_PER_DAY as f64) * 365.25);
    let biological_age = req.biological_age_years.unwrap_or(calendar_age);

    let childhood_extrapolation = calendar_age < 18.0;
    let whiting_supported = (40.0..=97.0).contains(&calendar_age);
    let lin_supported = (24.0..=90.0).contains(&calendar_age);
    let support_flag = if childhood_extrapolation {
        "unsupported_childhood_extrapolation_below_18"
    } else if calendar_age > 97.0 {
        "extrapolated_above_whiting_97"
    } else if calendar_age < 24.0 {
        "outside_both_adult_reference_cohorts"
    } else if calendar_age > 90.0 {
        "within_whiting_outside_lin"
    } else if !whiting_supported {
        "young_adult_outside_whiting_40_97_within_lin_24_90"
    } else {
        "within_adult_reference_support"
    };

    let fields = compute_seven_fields(calendar_age, e, s);
    let cd8_assay_personal = fields.cd8_efficacy_rel * effects.cd8_assay_offset;

    // Separate "same person later" vs "different people at the same age" intervals
    let sigma_between_cd8 = 0.10_f64;
    let sigma_within_cd8 = 0.03_f64;
    let same_person_later = req.later_elapsed_years.map(|dy| {
        let later_age = calendar_age + dy.max(0.0);
        let later_fields = compute_seven_fields(later_age, e, s);
        let later_cd8_personal = later_fields.cd8_efficacy_rel * effects.cd8_assay_offset;
        let paired_delta = later_cd8_personal - cd8_assay_personal;
        let half_w = 1.96 * sigma_within_cd8 * (2.0_f64).sqrt();
        json!({
            "mode": "same_person_later",
            "later_age_years": later_age,
            "fixed_person_offset": effects.cd8_assay_offset,
            "baseline_cd8_assay": cd8_assay_personal,
            "later_cd8_assay": later_cd8_personal,
            "paired_change": paired_delta,
            "paired_change_95ci": [paired_delta - half_w, paired_delta + half_w],
        })
    });
    let pop_half_w = 1.96 * (sigma_between_cd8.powi(2) + sigma_within_cd8.powi(2)).sqrt();
    let different_people_same_age = json!({
        "mode": "different_people_at_same_age",
        "age_years": calendar_age,
        "population_reference_cd8": fields.cd8_efficacy_rel,
        "population_95_prediction_interval": [
            fields.cd8_efficacy_rel * (1.0 - pop_half_w),
            fields.cd8_efficacy_rel * (1.0 + pop_half_w),
        ],
    });

    // Single first testable link: later measured serum CRP forecast (strictly downstream, read-only!)
    let crp_forecast_out = if let Some(ref cf) = req.crp_forecast {
        if !cf.last_measured_crp_mg_l.is_finite() || cf.last_measured_crp_mg_l <= 0.0 {
            return Err("crp_forecast.last_measured_crp_mg_l must be finite and > 0".into());
        }
        if !cf.target_horizon_months.is_finite() || cf.target_horizon_months <= 0.0 {
            return Err("crp_forecast.target_horizon_months must be finite and > 0".into());
        }
        if cf.assay_id.trim().is_empty() {
            return Err("CRP forecast requires an assay".into());
        }
        let dt_yr = cf.target_horizon_months / 12.0;
        let ln_last = cf.last_measured_crp_mg_l.ln();
        // Comparator: last log CRP + baseline age + elapsed years + stable person intercept
        let comp_log = 0.05 + 0.72 * ln_last + 0.008 * (calendar_age - 50.0) + 0.012 * dt_yr + 0.15 * effects.log_crp_intercept_bi;
        // Residualise log(A.CRP_rel) on purely age-determined CRP_rel (s=0) -> purely age part adds ZERO!
        let age_only_fields = compute_seven_fields(calendar_age, e, 0.0);
        let residual_log_crp_rel = fields.crp_rel.ln() - age_only_fields.crp_rel.ln();
        let extended_log = if cf.link_enabled {
            comp_log + cf.beta_residual_log_crp_rel * residual_log_crp_rel
        } else {
            comp_log
        };
        if !extended_log.exp().is_finite() || !comp_log.exp().is_finite() {
            return Err("CRP forecast outside representable range".into());
        }
        json!({
            "evidence": "illustrative_sensitivity_only_no_clinical_calibration",
            "residual_method": "subtract_age_only_log_proxy_no_fitted_covariate_projection",
            "stable_outpatient_eligible": !cf.acute_illness_window,
            "assay_id": cf.assay_id,
            "unit": "mg/L",
            "index_crp_rel_units": "relative_to_age_le_45_NOT_mg_per_L",
            "index_crp_rel_value": fields.crp_rel,
            "residual_log_crp_rel": residual_log_crp_rel,
            "link_enabled": cf.link_enabled,
            "acute_illness_window": cf.acute_illness_window,
            "comparator_predicted_crp_mg_l": comp_log.exp(),
            "predicted_crp_mg_l": extended_log.exp(),
            "incremental_log_delta": extended_log - comp_log,
            "downstream_feedback_to_organs": false,
        })
    } else {
        Value::Null
    };

    // Read-only extra observations NEVER alter state or checkpoint!
    let mut obs_samples = Vec::with_capacity(req.extra_observation_days.len());
    for &d in &req.extra_observation_days {
        // Samples use absolute elapsed days from baseline, never future times.
        let at = elapsed_us(d)?;
        if at > total_elapsed_us {
            return Err("observation outside replay interval".into());
        }
        let sample_age = base_age + at as f64 / (US_PER_DAY as f64 * 365.25);
        // A new excess at a restart must not rewrite pre-restart samples.
        let (sample_e, sample_s) = if let Some(saved) = cp.filter(|_| at < start) {
            (saved.senescent_excess_01, saved.sasp_excess_01)
        } else {
            (e, s)
        };
        obs_samples.push(json!({
            "at_days": d,
            "calendar_age_years": sample_age,
            "fields": compute_seven_fields(sample_age, sample_e, sample_s),
        }));
    }

    let next_cp = ImmuneAgeCheckpoint {
        schema: "kc_immune_age_v1".into(),
        person_id: req.person_id.clone(),
        subject: req.subject.clone(),
        baseline_age_years: base_age,
        elapsed_us: total_elapsed_us,
        senescent_excess_01: e,
        sasp_excess_01: s,
        person_effects: effects.clone(),
    };

    Ok(json!({
        "schema": "kc_immune_age_v1",
        "person_id": req.person_id,
        "subject": req.subject,
        "calendar_age_years": calendar_age,
        "biological_age_years": biological_age,
        "evidence": "illustrative_proxies_and_uncalibrated_intervals",
        "support_flag": support_flag,
        "childhood_extrapolation_unsupported": childhood_extrapolation,
        "whiting_40_97_supported": whiting_supported,
        "lin_24_90_supported": lin_supported,
        "direct_sex_coefficient_applied": false,
        "universal_immune_strength_pct": Value::Null,
        "seven_fields": fields,
        "crp_rel_unit": "relative_units_not_mg_per_L",
        "person_effects": effects,
        "cd8_assay_personal": cd8_assay_personal,
        "same_person_later": same_person_later,
        "different_people_same_age": different_people_same_age,
        "crp_forecast": crp_forecast_out,
        "observation_samples": obs_samples,
        "checkpoint": next_cp,
        "provenance_pmids": IMMUNE_AGE_PMIDS,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn table2_boundaries_crp65_and_overlap_counterexample_oracles() {
        let f18 = compute_seven_fields(18.0, 0.0, 0.0);
        let f100 = compute_seven_fields(100.0, 1.0, 1.0);
        assert!((f18.thymic_export_rel - 1.0).abs() < 1e-12);
        assert!((f100.thymic_export_rel - 0.0625).abs() < 1e-12);
        assert!((f100.naive_repertoire_richness - (1.0 / 3.0)).abs() < 1e-9);
        assert!((f100.myeloid_bias_index - 1.0).abs() < 1e-12);
        assert!((f100.cd8_efficacy_rel - 0.74666666667).abs() < 1e-8);
        assert!((f100.chip_prevalence_prior - 0.184).abs() < 1e-12);
        assert!((f100.il6_rel - 1.90).abs() < 1e-12);
        assert!((f100.crp_rel - 1.54).abs() < 1e-12);

        // Age 65, s=0 -> crp_rel == 1.195 relative units
        let f65 = compute_seven_fields(65.0, 0.0, 0.0);
        assert!((f65.crp_rel - 1.195).abs() < 1e-9);

        // Overlap counterexample: age 75 * 1.10 = 0.931333333 > age 25 * 0.90 = 0.900000000
        let cd8_75 = compute_seven_fields(75.0, 0.0, 0.0).cd8_efficacy_rel * 1.10;
        let cd8_25 = compute_seven_fields(25.0, 0.0, 0.0).cd8_efficacy_rel * 0.90;
        assert!((cd8_75 - 0.9313333333).abs() < 1e-8);
        assert!((cd8_25 - 0.9).abs() < 1e-12);
        assert!(cd8_75 > cd8_25);
    }
}
