//! Pure-Rust, first-principles Organ-by-Organ Clinical Disease Depth Engine (Section D, Batch 1).
//!
//! Implements four coupled acute/subacute clinical organ-disease cascades on the continuous
//! living-body clock (zero RNG, zero external runtime APIs, zero curve-fitting):
//!   1. Liver — Paracetamol/Acetaminophen Zone-3 CYP2E1 NAPQI/GSH DILI + N-acetylcysteine (NAC) rescue
//!   2. Heart — Drug-Induced QTc / hERG (KCNH2) Arrhythmia Risk & Unified Plaque Rupture -> Thrombus
//!   3. Lungs — Viral Pneumonia / ARDS (Berlin P/F) & Reversible Asthma vs Permanent COPD
//!   4. Immune & Bone Marrow — Live Bacterial Sepsis ODE + Chemo-Induced Neutropenia (Day 10-14 ANC nadir) & G-CSF
//!
//! Live NCBI PubMed XML-verified, ZERO-retraction references (explicit evidence types):
//! - Jaeschke et al. 2019 Liver Res (PMID 32655976; review/experimental): mitochondrial NAPQI/GSH damage in APAP DILI.
//! - Rumack & Matthew 1975 Pediatrics (PMID 1134886; clinical nomogram / toxicity report, no PubMed indexed abstract): acetaminophen poisoning toxicity nomogram.
//! - Larson et al. 2005 Hepatology (PMID 16317692; human multicenter prospective cohort): APAP acute liver failure.
//! - Smilkstein et al. 1988 NEJM (PMID 3059186; human multicenter clinical trial): NAC efficacy <=8 h vs late.
//! - Roden 2004 NEJM (PMID 14999113; review): drug-induced QT prolongation & hERG (KCNH2).
//! - Bentzon et al. 2014 Circ Res (PMID 24902970; review) & Libby et al. 2019 Nat Rev Dis Primers (PMID 31420554; review):
//!   atherosclerotic plaque rupture mechanisms.
//! - Ferguson, Ranieri et al. 2012 Intensive Care Med (PMID 22926653; consensus rationale; linked ErratumIn 38(10):1731-1732): Berlin ARDS P/F thresholds.
//! - Pellegrino et al. 2005 Eur Respir J (PMID 16264058; practice guideline) & Papi et al. 2018 Lancet (PMID 29273246; review):
//!   reversible asthma bronchoconstriction vs permanent COPD.
//! - Singer et al. 2016 JAMA (PMID 26903338; consensus statement): Sepsis-3 definitions & SOFA/lactate.
//! - Kumar et al. 2006 Crit Care Med (PMID 16625125; human multicenter cohort): antimicrobial delay vs septic shock survival.
//! - Crawford et al. 2004 Cancer (PMID 14716755; review): chemotherapy-induced neutropenia nadir kinetics.
//! - Crawford et al. 1991 NEJM (PMID 1711156; human multicenter clinical trial): G-CSF (filgrastim) attenuation of neutropenia.
//!
//! Scope: Illustrative mechanistic disease ODEs grounded in published human clinical & experimental
//! literature — numerical kinetic constants are illustrative model choices, NOT patient-specific
//! diagnosis, ICU triage, or clinical dosing guidance.

use serde::Deserialize;
use serde_json::{json, Value};

pub const ACUTE_CLINICAL_PMIDS: [&str; 14] = [
    "32655976", // Jaeschke 2019 Liver Res (review/experimental — APAP DILI)
    "1134886",  // Rumack & Matthew 1975 Pediatrics (clinical nomogram / toxicity report, no PubMed indexed abstract — APAP)
    "16317692", // Larson 2005 Hepatology (human multicenter cohort — APAP ALF)
    "3059186",  // Smilkstein 1988 NEJM (human multicenter trial — NAC rescue)
    "14999113", // Roden 2004 NEJM (review — drug-induced QT / hERG)
    "24902970", // Bentzon 2014 Circ Res (review — plaque rupture)
    "31420554", // Libby 2019 Nat Rev Dis Primers (review — atherosclerosis)
    "22926653", // Ferguson/Ranieri 2012 Intensive Care Med (consensus rationale; linked ErratumIn 38(10):1731-1732 — Berlin ARDS)
    "16264058", // Pellegrino 2005 Eur Respir J (guideline — bronchodilator reversibility)
    "29273246", // Papi 2018 Lancet (review — asthma)
    "26903338", // Singer 2016 JAMA (consensus — Sepsis-3)
    "16625125", // Kumar 2006 Crit Care Med (human multicenter cohort — antibiotic timing)
    "14716755", // Crawford 2004 Cancer (review — chemo neutropenia)
    "1711156",  // Crawford 1991 NEJM (human multicenter trial — G-CSF filgrastim)
];

fn default_potassium() -> f64 {
    4.2
}
fn default_fio2() -> f64 {
    0.21
}
fn round3(x: f64) -> f64 {
    (x * 1000.0).round() / 1000.0
}
fn round4(x: f64) -> f64 {
    (x * 10000.0).round() / 10000.0
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AcuteClinicalInput {
    #[serde(default)]
    pub acetaminophen_overdose_g: f64,
    #[serde(default)]
    pub nac_delay_hours: Option<f64>,
    #[serde(default = "default_potassium")]
    pub serum_potassium_mmol_l: f64,
    #[serde(default)]
    pub herg_blocker_load: f64,
    #[serde(default)]
    pub viral_pneumonia_severity: f64,
    #[serde(default = "default_fio2")]
    pub fio2_fraction: f64,
    #[serde(default)]
    pub asthma_exacerbation_severity: f64,
    #[serde(default)]
    pub bacterial_sepsis_inoculum: f64,
    #[serde(default)]
    pub sepsis_antibiotic_delay_hours: Option<f64>,
    #[serde(default)]
    pub sepsis_fluids_given: bool,
    #[serde(default)]
    pub chemo_cycle_day: Option<f64>,
}

impl Default for AcuteClinicalInput {
    fn default() -> Self {
        Self {
            acetaminophen_overdose_g: 0.0,
            nac_delay_hours: None,
            serum_potassium_mmol_l: 4.2,
            herg_blocker_load: 0.0,
            viral_pneumonia_severity: 0.0,
            fio2_fraction: 0.21,
            asthma_exacerbation_severity: 0.0,
            bacterial_sepsis_inoculum: 0.0,
            sepsis_antibiotic_delay_hours: None,
            sepsis_fluids_given: false,
            chemo_cycle_day: None,
        }
    }
}

impl AcuteClinicalInput {
    pub fn validate(&self) -> Result<(), String> {
        if !self.acetaminophen_overdose_g.is_finite()
            || !(0.0..=60.0).contains(&self.acetaminophen_overdose_g)
        {
            return Err("acute_clinical.acetaminophen_overdose_g must be within 0..=60".into());
        }
        if let Some(h) = self.nac_delay_hours {
            if !h.is_finite() || !(0.0..=96.0).contains(&h) {
                return Err("acute_clinical.nac_delay_hours must be within 0..=96".into());
            }
        }
        if !self.serum_potassium_mmol_l.is_finite()
            || !(2.0..=9.0).contains(&self.serum_potassium_mmol_l)
        {
            return Err("acute_clinical.serum_potassium_mmol_l must be within 2.0..=9.0".into());
        }
        if !self.herg_blocker_load.is_finite() || !(0.0..=3.0).contains(&self.herg_blocker_load) {
            return Err("acute_clinical.herg_blocker_load must be within 0..=3.0".into());
        }
        if !self.viral_pneumonia_severity.is_finite()
            || !(0.0..=1.0).contains(&self.viral_pneumonia_severity)
        {
            return Err("acute_clinical.viral_pneumonia_severity must be within 0..=1.0".into());
        }
        if !self.fio2_fraction.is_finite() || !(0.21..=1.0).contains(&self.fio2_fraction) {
            return Err("acute_clinical.fio2_fraction must be within 0.21..=1.0".into());
        }
        if !self.asthma_exacerbation_severity.is_finite()
            || !(0.0..=1.0).contains(&self.asthma_exacerbation_severity)
        {
            return Err("acute_clinical.asthma_exacerbation_severity must be within 0..=1.0".into());
        }
        if !self.bacterial_sepsis_inoculum.is_finite()
            || !(0.0..=1.0).contains(&self.bacterial_sepsis_inoculum)
        {
            return Err("acute_clinical.bacterial_sepsis_inoculum must be within 0..=1.0".into());
        }
        if let Some(h) = self.sepsis_antibiotic_delay_hours {
            if !h.is_finite() || !(0.0..=72.0).contains(&h) {
                return Err("acute_clinical.sepsis_antibiotic_delay_hours must be within 0..=72".into());
            }
        }
        if let Some(d) = self.chemo_cycle_day {
            if !d.is_finite() || !(0.0..=60.0).contains(&d) {
                return Err("acute_clinical.chemo_cycle_day must be within 0..=60".into());
            }
        }
        Ok(())
    }
}

/// ARDS hypoxaemia coupling computed prior to `ClosedLoopClinicalState` so ARDS updates live PaO2/SaO2
/// continuously across ALL `viral_pneumonia_severity in [0, 1]` and `FiO2 in [0.21, 1.0]` with ZERO
/// step discontinuity at `severity = 0 -> 1e-9 -> 1e-6`!
/// At `severity = 0, FiO2 = 0.21`, returns exact `95.0 mmHg`. At `severity = 0, FiO2 = 1.0`, returns
/// healthy hyperoxic `95.0 / 0.21 ≈ 452.38 mmHg`, decreasing monotonically as `severity` increases.
/// Returns `(target_pao2_mmhg, shunt_fraction, reconciled_pf_ratio, berlin_pf_class)`.
/// Note: Berlin ARDS consensus (Ferguson/Ranieri 2012 PMID 22926653, ErratumIn 38(10):1731-1732;
/// Ranieri 2012 JAMA) also requires PEEP >= 5 cmH2O, bilateral opacities on imaging, and exclusion
/// of hydrostatic oedema, which are not modelled here.
pub fn compute_ards_target_pao2_mmhg(
    viral_pneumonia_severity: f64,
    fio2_fraction: f64,
) -> (f64, f64, f64, &'static str) {
    let sev = viral_pneumonia_severity.clamp(0.0, 1.0);
    let fio2 = fio2_fraction.clamp(0.21, 1.0);
    let shunt = (0.03 + 0.42 * sev.powf(1.25)).clamp(0.03, 0.48);
    // Healthy uninjured baseline P/F = 95.0 / 0.21 = 452.381 mmHg -> exact 95.0 mmHg on room air (FiO2=0.21)
    // and continuous monotonically non-increasing PaO2(sev) for every FiO2 in [0.21, 1.0].
    let pf_healthy = 95.0 / 0.21;
    let pf_latent = (pf_healthy * (1.0 - 0.85 * sev.powf(1.05))).clamp(65.0, pf_healthy);
    let pao2_ards = (pf_latent * fio2).clamp(15.0, 500.0);
    let pf_ratio = pao2_ards / fio2;
    let class = classify_berlin_pf(sev, pf_ratio);
    (pao2_ards, shunt, pf_ratio, class)
}

/// Berlin ARDS P/F tier classification with inclusive upper bounds per Ranieri / Ferguson 2012:
/// severe <= 100, moderate <= 200, mild <= 300 (evaluated on unrounded `pf_ratio`).
pub fn classify_berlin_pf(viral_pneumonia_severity: f64, pf_ratio: f64) -> &'static str {
    if viral_pneumonia_severity <= 0.0 {
        "none"
    } else if pf_ratio <= 100.0 {
        "severe_ards"
    } else if pf_ratio <= 200.0 {
        "moderate_ards"
    } else if pf_ratio <= 300.0 {
        "mild_ards"
    } else {
        "pneumonia_no_ards"
    }
}

/// Backward-compatible wrapper returning `(pao2_drop_from_95_mmhg, shunt, reconciled_pf_ratio, class)`.
pub fn compute_ards_pao2_drop_mmhg(viral_pneumonia_severity: f64, fio2_fraction: f64) -> (f64, f64, f64, &'static str) {
    let (pao2_ards, shunt, pf_ratio, class) = compute_ards_target_pao2_mmhg(viral_pneumonia_severity, fio2_fraction);
    let drop = (95.0 - pao2_ards).max(0.0);
    (drop, shunt, pf_ratio, class)
}

#[derive(Debug, Clone)]
pub struct AcuteClinicalContext {
    pub is_male: bool,
    pub horizon_days: f64,
    pub alcohol_drinks_day: f64,
    pub liver_albumin_g_dl: f64,
    pub heart_scar_fraction: f64,
    pub lung_alveolar_integrity: f64,
    pub lung_fev1_proxy_pct: f64,
    pub live_pao2_mmhg: f64,
    pub vessel_plaque_burden: f64,
    pub vessel_plaque_instability: f64,
    pub vessel_endothelial_integrity: f64,
    pub kidney_egfr_ml_min: f64,
    /// Dose-scaled unbound exposure relative to 1.0x healthy clinical dose (`unbound_auc_fold * dose_scale`).
    pub sotalol_auc_fold: Option<f64>,
    /// Dose-scaled unbound exposure relative to 1.0x healthy clinical dose (`unbound_auc_fold * dose_scale`).
    pub amiodarone_auc_fold: Option<f64>,
    pub other_herg_auc_fold: f64,
    pub rhabdo_k_delta_meq_l: f64,
    pub dka_arterial_ph: f64,
    /// Effective time-local cytotoxic chemo dose scale (0..=2.0); `None` defaults to 1.0 when chemo drug present.
    pub chemo_effective_dose: Option<f64>,
    /// Elapsed days since chemotherapy initiation when evaluating time-local ANC (prevents premature Day-12 nadir).
    pub chemo_elapsed_days: Option<f64>,
}

pub(crate) use crate::apap_zonal::ApapTrace;

#[derive(Debug, Clone)]
pub struct AcuteClinicalOutput {
    pub(crate) apap_trace: ApapTrace,
    // Prefix maxima at the existing hourly knots, including the initial
    // condition. The JSON peak remains the full 72 h challenge projection.
    pub(crate) cytokine_prefix: Option<Box<[f64; 73]>>,
    pub json: Value,
    pub ards_pao2_drop_mmhg: f64,
}

/// Evaluate all four Section D Batch-1 clinical organ-disease cascades.
pub fn evaluate_acute_clinical(
    input: &AcuteClinicalInput,
    all_drug_ids: &[&str],
    ctx: &AcuteClinicalContext,
) -> AcuteClinicalOutput {
    evaluate_with_qtc(input, all_drug_ids, ctx, None)
}

pub(crate) fn evaluate_with_qtc(
    input: &AcuteClinicalInput,
    all_drug_ids: &[&str],
    ctx: &AcuteClinicalContext,
    inherited: Option<crate::genetic_profile::InheritedQtc>,
) -> AcuteClinicalOutput {
    let trace = crate::apap_zonal::simulate(
        input.acetaminophen_overdose_g, (ctx.horizon_days * 24.).clamp(0., 720.),
        input.nac_delay_hours.or_else(|| all_drug_ids.contains(&"nac").then_some(4.)),
        ctx.is_male, ctx.alcohol_drinks_day, 1450.);
    evaluate_with_trace_at_marrow_day(input, all_drug_ids, ctx, trace, ctx.horizon_days, inherited)
}

// The acute interval can be zero on a checkpoint read. Only the automatic
// maintenance-cycle selector needs the accumulated observation clock.
pub(crate) fn evaluate_with_trace_at_marrow_day(
    input: &AcuteClinicalInput,
    all_drug_ids: &[&str],
    ctx: &AcuteClinicalContext,
    apap_trace: ApapTrace,
    marrow_day: f64,
    inherited: Option<crate::genetic_profile::InheritedQtc>,
) -> AcuteClinicalOutput {
    let has_nac = apap_trace.nac.is_some();
    let has_albuterol = all_drug_ids.contains(&"albuterol");
    let has_steroid = all_drug_ids.contains(&"dexamethasone");
    let has_filgrastim = all_drug_ids.contains(&"filgrastim");
    // A cycle day selects an observation time. Only an active cytotoxic
    // exposure can injure the progenitor pool. This is not a TKI toxicity model.
    let fluorouracil = all_drug_ids.contains(&"5-FU");
    let other_cytotoxic = all_drug_ids.contains(&"doxorubicin")
        || all_drug_ids.contains(&"mercaptopurine");
    let has_agent = fluorouracil || other_cytotoxic;
    let chemo_dose = if has_agent { ctx.chemo_effective_dose.unwrap_or(1.).max(0.) } else { 0. };
    let has_chemo = chemo_dose > 0.;
    let chemo_dose_factor = if fluorouracil && !other_cytotoxic {
        // The host already applied DPYD through marrow_scale. Express this
        // single-agent drive relative to its own wild-type reference, once.
        // PMID 16719540 motivates exposure dependence. Hill 2 and EC50
        // 1.5 reference courses are illustrative assumptions for the
        // requested nadir band, not fitted clinical PK/PD coefficients.
        let reference = crate::pk_barrier::PharmacogenomicsInput::default().marrow_scale("5-FU");
        let exposure = ctx.chemo_effective_dose.map_or(1., |_| chemo_dose / reference);
        exposure.powi(2) / (1.5_f64.powi(2) + exposure.powi(2))
    } else {
        // The host supplies a single maximum for mixed cytotoxic regimens.
        (chemo_dose * 1.25 / (0.25 + chemo_dose)).clamp(0.0, 1.20)
    };
    let has_abx = all_drug_ids.contains(&"broad_spectrum_antibiotic")
        || input.sepsis_antibiotic_delay_hours.is_some();

    // ========================================================================
    // 1. LIVER — PARACETAMOL (ACETAMINOPHEN) ZONE-3 DILI + NAC RESCUE
    //    (Jaeschke 2019 PMID 32655976; Rumack 1975 PMID 1134886;
    //     Larson 2005 PMID 16317692; Smilkstein 1988 NEJM PMID 3059186)
    // ========================================================================
    let apap_g = apap_trace.dose;
    let dili_active = apap_g > 0.;
    let nac_delay_h = apap_trace.nac.unwrap_or(f64::INFINITY);
    let as_of_h = apap_trace.hours;
    let nac_started_by_horizon = has_nac && nac_delay_h < as_of_h;

    let (
        gsh_nadir,
        peak_zone3_necrosis,
        end_zone3_viable,
        peak_alt_u_l,
        peak_ast_u_l,
        peak_inr,
        dili_albumin_g_dl,
        nac_window_status,
    ) = if !dili_active {
        (1.0, 0.0, 1.0, 24.0, 22.0, 1.0, ctx.liver_albumin_g_dl, "none")
    } else {
        // Chronic alcohol induces CYP2E1 (~up to 1.6x NAPQI conversion)
        let gsh_min = apap_trace.nadir;
        let max_necrosis = apap_trace.peak_loss;
        let zone3_viable = 1. - apap_trace.z[2].loss;
        let max_alt = apap_trace.peak_alt;
        let ast_peak = apap_trace.peak_ast;
        let inr_peak = (1.0 + 3.4 * max_necrosis.powf(1.35)).clamp(1.0, 5.5);
        let alb_floor = 2.1_f64.min(ctx.liver_albumin_g_dl);
        let alb_drop = (ctx.liver_albumin_g_dl - 1.1 * max_necrosis.powf(1.1))
            .clamp(alb_floor, ctx.liver_albumin_g_dl);
        let status = if !has_nac {
            "no_nac"
        } else if !nac_started_by_horizon {
            "pending_future_nac"
        } else if nac_delay_h <= 8.0 {
            "early_nac_rescue"
        } else if nac_delay_h < 24.0 {
            "intermediate_nac_partial"
        } else {
            "late_nac_limited_salvage"
        };
        (
            gsh_min,
            max_necrosis,
            zone3_viable,
            max_alt,
            ast_peak,
            inr_peak,
            alb_drop,
            status,
        )
    };

    // ========================================================================
    // 2. HEART — DRUG-INDUCED QTc / hERG (KCNH2) & UNIFIED PLAQUE RUPTURE
    //    (Roden 2004 NEJM PMID 14999113; Bentzon 2014 PMID 24902970; Libby 2019 PMID 31420554)
    // ========================================================================
    // Inherited QTc is a baseline term. Acquired delta, hERG exposure and
    // the ECG's rate correction retain their existing individual owners.
    let qtc_base_ms = (if ctx.is_male { 410.0 } else { 420.0 })
        + inherited.map_or(0., |qt| qt.delta_ms);
    let mut herg_exposure = input.herg_blocker_load.clamp(0.0, 3.0);
    if let Some(sot_auc) = ctx.sotalol_auc_fold {
        // Sotalol: strong Class III hERG blocker, 85% renally cleared -> CKD dramatically amplifies exposure!
        herg_exposure += 0.55 * sot_auc;
    }
    if let Some(amio_auc) = ctx.amiodarone_auc_fold {
        // Amiodarone: hepatically cleared CYP3A4 hERG blocker -> cirrhosis amplifies exposure!
        herg_exposure += 0.48 * amio_auc;
    }
    herg_exposure += ctx.other_herg_auc_fold;

    // Hill hERG channel block (Roden 2004 PMID 14999113) — strictly continuous at exposure -> 0
    let herg_block_frac = if herg_exposure <= 0.0 {
        0.0
    } else {
        (herg_exposure / (0.95 + herg_exposure)).clamp(0.0, 0.92)
    };
    let effective_k_mmol_l = (input.serum_potassium_mmol_l + ctx.rhabdo_k_delta_meq_l).clamp(2.0, 9.0);
    let hypokalemia_ms = ((3.8 - effective_k_mmol_l).max(0.0) * 22.0).clamp(0.0, 45.0);
    let scar_reentry_ms = (26.0 * ctx.heart_scar_fraction).clamp(0.0, 26.0);
    let delta_qtc_ms = 115.0 * herg_block_frac + hypokalemia_ms + scar_reentry_ms;
    let qtc_ms = (qtc_base_ms + delta_qtc_ms).clamp(380.0, 650.0);
    let tdp_risk = if delta_qtc_ms <= 1e-6 && ctx.heart_scar_fraction <= 1e-6 {
        0.0
    } else {
        let qtc_excess = ((qtc_ms - 450.0).max(0.0) / 80.0).clamp(0.0, 1.5);
        (0.65 * qtc_excess.powf(1.35) + 0.35 * ctx.heart_scar_fraction).clamp(0.0, 1.0)
    };
    let tdp_high_risk = qtc_ms >= 500.0;
    // Cross-system closure: rhabdomyolysis hyperkalaemia (K+ > 5.5 mEq/L) & severe DKA acidosis (pH < 7.30)
    // elevate cardiac conduction-block / arrest risk (Bosch 2009 PMID 19571284; Kitabchi 2009 PMID 19564476)
    let hyperkalemia_arrhythmia_risk = if effective_k_mmol_l > 5.5 {
        (((effective_k_mmol_l - 5.2) / 2.0).powf(1.35)).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let acidosis_cardiac_risk = if ctx.dka_arterial_ph < 7.30 {
        (((7.30 - ctx.dka_arterial_ph) / 0.35).clamp(0.0, 1.0) * 0.45).clamp(0.0, 0.60)
    } else {
        0.0
    };
    let total_cardiac_arrhythmia_risk = tdp_risk
        .max(hyperkalemia_arrhythmia_risk)
        .max(acidosis_cardiac_risk);

    // Unified Plaque Rupture -> Acute Thrombus Risk (Bentzon 2014; Libby 2019)
    let plaque_rupture_risk = if ctx.vessel_plaque_burden <= 1e-6 && ctx.vessel_plaque_instability <= 1e-6 {
        0.0
    } else {
        (0.55 * ctx.vessel_plaque_instability
            + 0.30 * ctx.vessel_plaque_burden
            + 0.15 * (1.0 - ctx.vessel_endothelial_integrity).max(0.0))
        .clamp(0.0, 1.0)
    };
    let coronary_thrombus_risk = (0.88 * plaque_rupture_risk).clamp(0.0, 1.0);
    let cerebral_thrombus_risk = (0.72 * plaque_rupture_risk).clamp(0.0, 1.0);

    // ========================================================================
    // 3. LUNGS — VIRAL PNEUMONIA / ARDS & REVERSIBLE ASTHMA vs PERMANENT COPD
    //    (Ferguson/Ranieri 2012 PMID 22926653; Pellegrino 2005 PMID 16264058; Papi 2018 PMID 29273246)
    // ========================================================================
    let (ards_pao2_drop_mmhg, shunt_frac, _, _) =
        compute_ards_pao2_drop_mmhg(input.viral_pneumonia_severity, input.fio2_fraction);
    let fio2_eff = input.fio2_fraction.clamp(0.21, 1.0);
    // Reconcile reported P/F strictly with live closed-loop PaO2 / FiO2 so numerator & ratio NEVER disagree!
    let pf_ratio = ctx.live_pao2_mmhg / fio2_eff;
    let berlin_class = classify_berlin_pf(input.viral_pneumonia_severity, pf_ratio);
    let evlw_index = (0.90 * input.viral_pneumonia_severity.clamp(0.0, 1.0)).clamp(0.0, 1.0);

    let asthma_sev = input.asthma_exacerbation_severity.clamp(0.0, 1.0);
    let bronchodilator_relief = if has_albuterol && has_steroid {
        0.92
    } else if has_albuterol {
        0.84
    } else if has_steroid {
        0.48
    } else {
        0.0
    };
    let residual_bronchospasm = asthma_sev * (1.0 - bronchodilator_relief);
    let fev1_pre_bd = (ctx.lung_fev1_proxy_pct * (1.0 - 0.48 * asthma_sev)).clamp(18.0, 100.0);
    let fev1_post_bd = (ctx.lung_fev1_proxy_pct * (1.0 - 0.48 * residual_bronchospasm)).clamp(18.0, 100.0);
    let bronchodilator_reversibility_pct = if fev1_pre_bd > 1e-6 && asthma_sev > 0.05 && bronchodilator_relief > 0.0 {
        100.0 * (fev1_post_bd - fev1_pre_bd) / fev1_pre_bd
    } else {
        0.0
    };

    // ========================================================================
    // 4. IMMUNE & BONE MARROW — CHEMO NEUTROPENIA (DAY 10-14 NADIR) + SEPSIS ODE
    //    (Crawford 2004 PMID 14716755; Crawford 1991 NEJM PMID 1711156;
    //     Singer 2016 JAMA PMID 26903338; Kumar 2006 Crit Care Med PMID 16625125)
    // ========================================================================
    let anc_baseline = 4.2_f64; // x 10^9 / L
    let dt_anc = 0.25_f64; // 6-hour substeps
    let max_anc_day = input
        .chemo_cycle_day
        .map(|d| (d + 3.5).ceil().max(28.0))
        .unwrap_or(28.0)
        .clamp(28.0, 64.0) as usize;
    let (
        anc_nadir,
        anc_nadir_day,
        severe_neutropenia_days,
        anc_day12,
        anc_day24,
        anc_series_days,
        anc_series,
        anc_grid,
    ) = if !has_chemo {
        (
            anc_baseline,
            None,
            0.0,
            anc_baseline,
            anc_baseline,
            vec![0.0, 12.0, 24.0],
            vec![4.2, 4.2, 4.2],
            vec![anc_baseline; max_anc_day * 4 + 1],
        )
    } else {
        // 3-compartment marrow transit ODE: proliferating progenitors -> maturing pool -> circulating ANC
        // (illustrative kinetics matching Crawford 2004 Day 10-14 nadir & Crawford 1991 G-CSF rescue)
        let mut prog = 1.0_f64;
        let mut mat1 = 1.0_f64;
        let mut mat2 = 1.0_f64;
        let mut anc = anc_baseline;
        let mut min_anc = anc_baseline;
        let mut min_day = 0.0_f64;
        let mut severe_days = 0.0_f64;
        let mut anc_d12 = anc_baseline;
        let mut anc_d24 = anc_baseline;
        let mut s_days = Vec::with_capacity(29);
        let mut s_vals = Vec::with_capacity(29);
        let mut grid = Vec::with_capacity(max_anc_day * 4 + 1);

        for step_i in 0..=(max_anc_day * 4) {
            let d = (step_i as f64) * dt_anc;
            grid.push(anc);
            if step_i <= 28 * 4 {
                if step_i % 4 == 0 {
                    s_days.push(d);
                    s_vals.push(round3(anc));
                }
                if (d - 12.0).abs() < 1e-6 {
                    anc_d12 = anc;
                }
                if (d - 24.0).abs() < 1e-6 {
                    anc_d24 = anc;
                }
                if anc < min_anc {
                    min_anc = anc;
                    min_day = d;
                }
                if anc < 0.5 {
                    severe_days += dt_anc;
                }
            }
            // Cytotoxic DNA-damage progenitor suppression Days 0..6.5 (Crawford 2004 PMID 14716755)
            // Scaled continuously by effective dose_factor (0 -> 1e-9 smooth, 1.0 exact at clinical dose!)
            let (chemo_kill, k_prolif, k_tr) = marrow_rates(d, has_filgrastim, chemo_dose_factor);
            let k_clear = 0.80; // circulating neutrophil clearance

            let prog_cap = 1.0 + 0.25 * chemo_dose_factor.clamp(0.0, 1.0);
            let dprog = k_prolif * prog.max(0.02) * (prog_cap - prog).max(0.0) - chemo_kill * prog;
            let dmat1 = k_tr * (prog - mat1);
            let dmat2 = k_tr * (mat1 - mat2);
            let danc = k_clear * (anc_baseline * mat2 - anc);

            prog = (prog + dt_anc * dprog).clamp(0.01, 1.35);
            mat1 = (mat1 + dt_anc * dmat1).clamp(0.01, 1.35);
            mat2 = (mat2 + dt_anc * dmat2).clamp(0.01, 1.35);
            anc = (anc + dt_anc * danc).clamp(0.08, 8.0);
        }
        (min_anc, Some(min_day), severe_days, anc_d12, anc_d24, s_days, s_vals, grid)
    };

    let sample_anc = |day: f64| -> f64 {
        let pos = (day / dt_anc).clamp(0.0, (anc_grid.len().saturating_sub(1)) as f64);
        let lo = pos.floor() as usize;
        let hi = (lo + 1).min(anc_grid.len().saturating_sub(1));
        let frac = pos - lo as f64;
        anc_grid[lo] * (1.0 - frac) + anc_grid[hi] * frac
    };
    let anc_to_fn_mult = |anc_val: f64, sev_days_ctx: f64| -> f64 {
        if anc_val < 0.5 {
            (1.0 + 1.8 * ((0.5 - anc_val) / 0.5).clamp(0.0, 1.0) + 0.12 * sev_days_ctx.min(8.0))
                .clamp(1.0, 3.5)
        } else if anc_val < 1.0 {
            1.25
        } else {
            1.0
        }
    };

    // Time-resolved chemo cycle-day coupling with repeating 21-day multi-cycle ANC oscillation:
    // - Explicit `chemo_cycle_day` is honored directly.
    // - Delayed-start or short-horizon (`< 13 d`) `chemo_elapsed_days` wraps modulo 21 d past day 21
    //   while remaining 100% unchanged for days 0..=21 (preserving `1e-9` & delayed-start causality).
    // - Immediate maintenance from day 13 uses the cumulative observation day
    //   modulo 21 d so ANC oscillates across repeated 21-day cycles
    //   (nadir d10-14 -> recovery d21 -> cycle-2 nadir d31-35), while keeping worst-in-cycle
    //   `febrile_neutropenia_risk_mult` intact for multi-week sepsis-neutropenia coupling!
    let wrap_21 = |d: f64| -> f64 {
        if d <= 21.0 {
            d.max(0.0)
        } else {
            ((d - 1.0) % 21.0) + 1.0
        }
    };
    let (evaluated_cycle_day, anc_at_eval_day, severe_days_for_eval, febrile_neutropenia_risk_mult) =
        if !has_chemo {
            (None, anc_baseline, 0.0, 1.0)
        } else if let Some(req_day) = input.chemo_cycle_day {
            let a0 = sample_anc(req_day);
            let mut sev_win = 0.0_f64;
            for h in 0..72 {
                if sample_anc(req_day + (h as f64) / 24.0) < 0.5 {
                    sev_win += 1.0 / 24.0;
                }
            }
            (Some(req_day), a0, sev_win, anc_to_fn_mult(a0, sev_win))
        } else if let Some(el) = ctx.chemo_elapsed_days {
            let cyc_day = wrap_21(el);
            let a0 = sample_anc(cyc_day);
            let mut sev_win = 0.0_f64;
            for h in 0..72 {
                if sample_anc(cyc_day + (h as f64) / 24.0) < 0.5 {
                    sev_win += 1.0 / 24.0;
                }
            }
            (Some(cyc_day), a0, sev_win, anc_to_fn_mult(a0, sev_win))
        } else if marrow_day >= 13.0 {
            let cyc_day = ((marrow_day - 1.0) % 21.0) + 1.0;
            let a0 = sample_anc(cyc_day);
            (
                Some(cyc_day),
                a0,
                severe_neutropenia_days,
                anc_to_fn_mult(anc_nadir, severe_neutropenia_days),
            )
        } else {
            (
                anc_nadir_day,
                anc_nadir,
                severe_neutropenia_days,
                anc_to_fn_mult(anc_nadir, severe_neutropenia_days),
            )
        };

    // Explicit 72-hour acute bacterial sepsis ODE (Singer 2016 Sepsis-3; Kumar 2006 hourly antibiotic delay)
    let sepsis_active = input.bacterial_sepsis_inoculum > 1e-6;
    let mut cytokine_prefix = None;
    let abx_delay_h = input
        .sepsis_antibiotic_delay_hours
        .unwrap_or(if has_abx { 1.0 } else { 999.0 });

    let (
        sepsis_peak_pathogen,
        sepsis_cytokine_peak,
        sepsis_min_map_mmhg,
        sepsis_peak_lactate_mmol_l,
        sepsis_sofa_proxy,
        sepsis_aki_egfr_drop,
        sepsis_survival_proxy,
        sepsis_status,
    ) = if !sepsis_active {
        (0.0, 0.0, 90.0, 1.0, 0.0, 0.0, 1.0, "none")
    } else {
        let mut path = (0.18 * input.bacterial_sepsis_inoculum).clamp(0.02, 0.30);
        let mut cyto = 0.05 * input.bacterial_sepsis_inoculum;
        let mut leak = 0.0_f64;
        let mut peak_p = path;
        let mut peak_c = cyto;
        let mut prefix = Box::new([round4(cyto); 73]);
        let mut min_map = 90.0_f64;
        let mut peak_lac = 1.0_f64;

        for hr in 0..72 {
            let t_h = hr as f64;
            // Time-resolved neutrophil-dependent bacterial clearance across the 72 h acute episode
            let immune_clear_hr = if has_chemo {
                if let Some(req_day) = input.chemo_cycle_day {
                    let anc_hr = sample_anc(req_day + t_h / 24.0);
                    let mult_hr = anc_to_fn_mult(anc_hr, severe_days_for_eval);
                    let anc_frac = (anc_hr / anc_baseline).clamp(0.15, 1.0).powf(0.25);
                    (0.045 * anc_frac / mult_hr).clamp(0.010, 0.045)
                } else {
                    (0.045 / febrile_neutropenia_risk_mult).clamp(0.012, 0.05)
                }
            } else {
                0.045
            };
            let abx_on = has_abx && t_h >= abx_delay_h;
            let abx_kill = if abx_on { 0.44 } else { 0.0 };
            let dp = 0.24 * path * (1.0 - path) - (immune_clear_hr + abx_kill) * path;
            path = (path + dp).clamp(0.0, 1.0);

            let dc = 0.28 * path * (1.0 - cyto) - 0.045 * cyto;
            cyto = (cyto + dc).clamp(0.0, 1.0);

            let dl = 0.20 * cyto * (1.0 - leak) - 0.03 * leak;
            leak = (leak + dl).clamp(0.0, 1.0);

            let fluid_support = if input.sepsis_fluids_given { 9.0 } else { 0.0 };
            let map = (90.0 - 46.0 * (0.55 * cyto + 0.45 * leak) + fluid_support * (1.0 - 0.35 * leak))
                .clamp(38.0, 95.0);
            let lac = (1.0 + 6.5 * ((72.0 - map).max(0.0) / 34.0).powf(1.25) + 1.4 * cyto).clamp(1.0, 12.0);

            peak_p = peak_p.max(path);
            peak_c = peak_c.max(cyto);
            prefix[hr + 1] = round4(peak_c);
            min_map = min_map.min(map);
            peak_lac = peak_lac.max(lac);
        }

        cytokine_prefix = Some(prefix);
        let sofa = (18.0 * (0.50 * peak_c + 0.50 * ((90.0 - min_map).max(0.0) / 52.0))).clamp(0.0, 20.0);
        let aki_drop = (ctx.kidney_egfr_ml_min * 0.55 * ((75.0 - min_map).max(0.0) / 37.0)).clamp(0.0, 70.0);
        let surv = (1.0 - 0.78 * (sofa / 16.0).powf(1.35)).clamp(0.08, 0.99);
        let status = if !has_abx {
            "untreated_septic_shock"
        } else if abx_delay_h <= 3.0 {
            "early_antibiotic_rescue"
        } else {
            "delayed_antibiotic_shock"
        };
        (peak_p, peak_c, min_map, peak_lac, sofa, aki_drop, surv, status)
    };

    let mut json = json!({
        "liver_dili": {
            "active": dili_active,
            "sinusoidal": apap_trace.report(),
            "as_of_horizon_hours": round3(as_of_h),
            "acetaminophen_overdose_g": round3(apap_g),
            "nac_active": nac_started_by_horizon,
            "nac_delay_hours": if nac_started_by_horizon { Some(round3(nac_delay_h)) } else { None },
            "nac_scheduled_delay_hours": if has_nac { Some(round3(nac_delay_h)) } else { None },
            "nac_window_status": nac_window_status,
            "gsh_nadir_fraction": round4(gsh_nadir),
            "peak_zone3_necrosis_fraction": round4(peak_zone3_necrosis),
            "end_zone3_viable_fraction": round4(end_zone3_viable),
            "peak_alt_u_l": round3(peak_alt_u_l),
            "peak_ast_u_l": round3(peak_ast_u_l),
            "peak_inr": round3(peak_inr),
            "dili_albumin_g_dl": round3(dili_albumin_g_dl),
            "pmids": ["32655976", "1134886", "16317692", "3059186"],
        },
        "heart_arrhythmia_and_thrombus": {
            "serum_potassium_mmol_l": round3(input.serum_potassium_mmol_l),
            "effective_serum_k_mmol_l": round3(effective_k_mmol_l),
            "herg_block_fraction": round4(herg_block_frac),
            "qtc_baseline_ms": round3(qtc_base_ms),
            "delta_qtc_ms": round3(delta_qtc_ms),
            "qtc_ms": round3(qtc_ms),
            "tdp_arrhythmia_risk_index": round4(tdp_risk),
            "tdp_high_risk_flag": tdp_high_risk,
            "hyperkalemia_arrhythmia_risk_index": round4(hyperkalemia_arrhythmia_risk),
            "acidosis_cardiac_depression_risk": round4(acidosis_cardiac_risk),
            "total_cardiac_arrhythmia_risk_index": round4(total_cardiac_arrhythmia_risk),
            "plaque_rupture_trigger_risk": round4(plaque_rupture_risk),
            "coronary_thrombus_risk_index": round4(coronary_thrombus_risk),
            "cerebral_thrombus_risk_index": round4(cerebral_thrombus_risk),
            "pmids": ["14999113", "24902970", "31420554"],
        },
        "lungs_ards_and_asthma": {
            "ards_active": input.viral_pneumonia_severity > 1e-6,
            "viral_pneumonia_severity": round4(input.viral_pneumonia_severity),
            "fio2_fraction": round3(input.fio2_fraction),
            "extravascular_lung_water_index": round4(evlw_index),
            "intrapulmonary_shunt_fraction": round4(shunt_frac),
            "pao2_fio2_ratio": round3(pf_ratio),
            "berlin_ards_class": berlin_class,
            "berlin_criteria_scope": "P/F ratio stratification only (Ferguson/Ranieri 2012 PMID 22926653); PEEP >= 5 cmH2O, chest imaging, and hydrostatic oedema exclusion criteria are not modelled.",
            "ards_pao2_drop_mmhg": round3(ards_pao2_drop_mmhg),
            "asthma_active": asthma_sev > 1e-6,
            "asthma_exacerbation_severity": round4(asthma_sev),
            "alveolar_integrity": round4(ctx.lung_alveolar_integrity),
            "fev1_pre_bronchodilator_pct": round3(fev1_pre_bd),
            "fev1_post_bronchodilator_pct": round3(fev1_post_bd),
            "bronchodilator_reversibility_pct": round3(bronchodilator_reversibility_pct),
            "albuterol_active": has_albuterol,
            "steroid_active": has_steroid,
            "pmids": ["22926653", "16264058", "29273246"],
        },
        "immune_sepsis_and_marrow": {
            "chemo_neutropenia_active": has_chemo,
            "filgrastim_active": has_filgrastim,
            "anc_baseline_1e9_l": anc_baseline,
            "anc_nadir_1e9_l": round3(anc_nadir),
            "anc_nadir_day": anc_nadir_day.map(round3),
            "severe_neutropenia_days": round3(severe_neutropenia_days),
            "anc_day12_1e9_l": round3(anc_day12),
            "anc_day24_1e9_l": round3(anc_day24),
            "anc_series_days": anc_series_days,
            "anc_series_1e9_l": anc_series,
            "chemo_cycle_day_evaluated": evaluated_cycle_day.map(round3),
            "anc_at_evaluated_day_1e9_l": round3(anc_at_eval_day),
            "febrile_neutropenia_sepsis_multiplier": round3(febrile_neutropenia_risk_mult),
            "sepsis_active": sepsis_active,
            "sepsis_projection_window_hours": 72,
            "sepsis_projection_scope": "Explicit 72-hour acute-episode projection from evaluated chemo cycle-day ANC (distinct from chronic living-body horizon).",
            "sepsis_antibiotic_delay_hours": if has_abx && sepsis_active { Some(round3(abx_delay_h)) } else { None },
            "sepsis_fluids_given": input.sepsis_fluids_given,
            "sepsis_status": sepsis_status,
            "sepsis_peak_pathogen_load": round4(sepsis_peak_pathogen),
            "sepsis_cytokine_storm_peak": round4(sepsis_cytokine_peak),
            "sepsis_min_map_mmhg": round3(sepsis_min_map_mmhg),
            "sepsis_peak_lactate_mmol_l": round3(sepsis_peak_lactate_mmol_l),
            "sepsis_sofa_score_proxy": round3(sepsis_sofa_proxy),
            "sepsis_aki_egfr_drop_ml_min": round3(sepsis_aki_egfr_drop),
            "sepsis_survival_proxy": round4(sepsis_survival_proxy),
            "pmids": ["26903338", "16625125", "14716755", "1711156"],
        },
        "pmids": ACUTE_CLINICAL_PMIDS,
        "role": "illustrative_mechanistic_clinical_disease_model",
    });

    if let Some(qt) = inherited {
        json["heart_arrhythmia_and_thrombus"]["qtc_baseline_input"] = qt.attribution();
    }
    AcuteClinicalOutput {
        apap_trace,
        cytokine_prefix,
        json,
        ards_pao2_drop_mmhg,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn healthy_ctx() -> AcuteClinicalContext {
        AcuteClinicalContext {
            is_male: true,
            horizon_days: 30.0,
            alcohol_drinks_day: 0.0,
            liver_albumin_g_dl: 4.3,
            heart_scar_fraction: 0.0,
            lung_alveolar_integrity: 1.0,
            lung_fev1_proxy_pct: 100.0,
            live_pao2_mmhg: 95.0,
            vessel_plaque_burden: 0.0,
            vessel_plaque_instability: 0.0,
            vessel_endothelial_integrity: 1.0,
            kidney_egfr_ml_min: 105.0,
            sotalol_auc_fold: None,
            amiodarone_auc_fold: None,
            other_herg_auc_fold: 0.0,
            rhabdo_k_delta_meq_l: 0.0,
            dka_arterial_ph: 7.401,
            chemo_effective_dose: None,
            chemo_elapsed_days: None,
        }
    }

    #[test]
    fn healthy_acute_clinical_baseline_is_exact() {
        let out = evaluate_acute_clinical(&AcuteClinicalInput::default(), &[], &healthy_ctx());
        assert_eq!(out.ards_pao2_drop_mmhg, 0.0);
        assert_eq!(out.json["liver_dili"]["peak_zone3_necrosis_fraction"], 0.0);
        assert_eq!(out.json["heart_arrhythmia_and_thrombus"]["qtc_ms"], 410.0);
        assert_eq!(out.json["heart_arrhythmia_and_thrombus"]["tdp_arrhythmia_risk_index"], 0.0);
        assert_eq!(out.json["lungs_ards_and_asthma"]["berlin_ards_class"], "none");
        assert_eq!(out.json["immune_sepsis_and_marrow"]["anc_nadir_1e9_l"], 4.2);
        assert_eq!(out.json["immune_sepsis_and_marrow"]["sepsis_min_map_mmhg"], 90.0);
    }

    #[test]
    fn apap_dili_early_nac_rescues_while_late_nac_leaves_necrosis_without_instant_vanish() {
        let mut ctx2d = healthy_ctx();
        ctx2d.horizon_days = 2.0; // 48 h check: dead cells must NOT instantaneously vanish
        let early = evaluate_acute_clinical(
            &AcuteClinicalInput {
                acetaminophen_overdose_g: 25.0,
                nac_delay_hours: Some(4.0),
                ..AcuteClinicalInput::default()
            },
            &["nac"],
            &ctx2d,
        );
        let late = evaluate_acute_clinical(
            &AcuteClinicalInput {
                acetaminophen_overdose_g: 25.0,
                nac_delay_hours: Some(26.0),
                ..AcuteClinicalInput::default()
            },
            &["nac"],
            &ctx2d,
        );
        let nec_e = early.json["liver_dili"]["peak_zone3_necrosis_fraction"].as_f64().unwrap();
        let nec_l = late.json["liver_dili"]["peak_zone3_necrosis_fraction"].as_f64().unwrap();
        let viable_48h = late.json["liver_dili"]["end_zone3_viable_fraction"].as_f64().unwrap();
        assert!(nec_e < 0.12, "early 4 h NAC must rescue Zone-3 hepatocytes ({nec_e})");
        assert!(nec_l > 0.35, "late 26 h NAC must suffer severe Zone-3 necrosis ({nec_l})");
        assert!(viable_48h < 0.65, "dead hepatocytes must NOT instantaneously vanish at 48 h ({viable_48h})");
    }

    #[test]
    fn herg_qtc_compounds_ckd_sotalol_hypokalemia_and_scar() {
        let mut ctx = healthy_ctx();
        ctx.sotalol_auc_fold = Some(1.0);
        let base = evaluate_acute_clinical(&AcuteClinicalInput::default(), &["sotalol"], &ctx);

        ctx.sotalol_auc_fold = Some(3.0);
        ctx.heart_scar_fraction = 0.35;
        let high = evaluate_acute_clinical(
            &AcuteClinicalInput {
                serum_potassium_mmol_l: 2.9,
                ..AcuteClinicalInput::default()
            },
            &["sotalol"],
            &ctx,
        );
        assert!(high.json["heart_arrhythmia_and_thrombus"]["qtc_ms"].as_f64().unwrap() >= 500.0);
        assert_eq!(high.json["heart_arrhythmia_and_thrombus"]["tdp_high_risk_flag"], true);
        assert!(
            high.json["heart_arrhythmia_and_thrombus"]["qtc_ms"].as_f64().unwrap()
                > base.json["heart_arrhythmia_and_thrombus"]["qtc_ms"].as_f64().unwrap() + 55.0
        );
    }

    #[test]
    fn ards_berlin_tiers_and_asthma_bronchodilator_reversibility() {
        let (_, _, pf_mild, c_mild) = compute_ards_pao2_drop_mmhg(0.42, 0.21);
        let (_, _, pf_mod, c_mod) = compute_ards_pao2_drop_mmhg(0.68, 0.21);
        let (_, _, pf_sev, c_sev) = compute_ards_pao2_drop_mmhg(0.95, 0.21);
        assert_eq!(c_mild, "mild_ards");
        assert_eq!(c_mod, "moderate_ards");
        assert_eq!(c_sev, "severe_ards");
        assert!(pf_sev < 100.0 && pf_mod < 200.0 && pf_mild < 300.0);

        let ast_unt = evaluate_acute_clinical(
            &AcuteClinicalInput {
                asthma_exacerbation_severity: 0.85,
                ..AcuteClinicalInput::default()
            },
            &[],
            &healthy_ctx(),
        );
        let ast_tx = evaluate_acute_clinical(
            &AcuteClinicalInput {
                asthma_exacerbation_severity: 0.85,
                ..AcuteClinicalInput::default()
            },
            &["albuterol", "dexamethasone"],
            &healthy_ctx(),
        );
        assert_eq!(ast_unt.json["lungs_ards_and_asthma"]["alveolar_integrity"], 1.0);
        assert!(ast_unt.json["lungs_ards_and_asthma"]["fev1_post_bronchodilator_pct"].as_f64().unwrap() < 65.0);
        assert!(ast_tx.json["lungs_ards_and_asthma"]["fev1_post_bronchodilator_pct"].as_f64().unwrap() > 93.0);
    }

    #[test]
    fn chemo_day10_14_anc_nadir_gcsf_rescue_and_sepsis_early_vs_delayed_abx() {
        let chemo = evaluate_acute_clinical(&AcuteClinicalInput::default(), &["doxorubicin"], &healthy_ctx());
        let gcsf = evaluate_acute_clinical(
            &AcuteClinicalInput::default(),
            &["doxorubicin", "filgrastim"],
            &healthy_ctx(),
        );
        let nadir_day = chemo.json["immune_sepsis_and_marrow"]["anc_nadir_day"].as_f64().unwrap();
        let nadir_c = chemo.json["immune_sepsis_and_marrow"]["anc_nadir_1e9_l"].as_f64().unwrap();
        let nadir_g = gcsf.json["immune_sepsis_and_marrow"]["anc_nadir_1e9_l"].as_f64().unwrap();
        assert!((9.0..=15.0).contains(&nadir_day), "ANC nadir must occur Day 10-14, got {nadir_day}");
        assert!(nadir_c < 0.5, "chemo must induce severe neutropenia (<0.5), got {nadir_c}");
        assert!(nadir_g > nadir_c * 2.0, "G-CSF must substantially lift ANC nadir ({nadir_g} vs {nadir_c})");

        let sep_1h = evaluate_acute_clinical(
            &AcuteClinicalInput {
                bacterial_sepsis_inoculum: 0.85,
                sepsis_antibiotic_delay_hours: Some(1.0),
                sepsis_fluids_given: true,
                ..AcuteClinicalInput::default()
            },
            &["broad_spectrum_antibiotic"],
            &healthy_ctx(),
        );
        let sep_12h = evaluate_acute_clinical(
            &AcuteClinicalInput {
                bacterial_sepsis_inoculum: 0.85,
                sepsis_antibiotic_delay_hours: Some(12.0),
                sepsis_fluids_given: false,
                ..AcuteClinicalInput::default()
            },
            &["broad_spectrum_antibiotic"],
            &healthy_ctx(),
        );
        assert!(
            sep_1h.json["immune_sepsis_and_marrow"]["sepsis_min_map_mmhg"].as_f64().unwrap()
                > sep_12h.json["immune_sepsis_and_marrow"]["sepsis_min_map_mmhg"].as_f64().unwrap() + 15.0
        );
        assert!(
            sep_1h.json["immune_sepsis_and_marrow"]["sepsis_survival_proxy"].as_f64().unwrap()
                > sep_12h.json["immune_sepsis_and_marrow"]["sepsis_survival_proxy"].as_f64().unwrap() + 0.30
        );
    }

    #[test]
    fn peer_section_d_apap_causality_chemo_cycle_day_dose_qtc_and_ards_pf_reconcile() {
        // 1. APAP causality: future NAC (>= 24 h) at 24 h horizon MUST be identical to no NAC
        let mut ctx24 = healthy_ctx();
        ctx24.horizon_days = 1.0;
        let apap_none = evaluate_acute_clinical(
            &AcuteClinicalInput {
                acetaminophen_overdose_g: 25.0,
                nac_delay_hours: None,
                ..AcuteClinicalInput::default()
            },
            &[],
            &ctx24,
        );
        let apap_36 = evaluate_acute_clinical(
            &AcuteClinicalInput {
                acetaminophen_overdose_g: 25.0,
                nac_delay_hours: Some(36.0),
                ..AcuteClinicalInput::default()
            },
            &["nac"],
            &ctx24,
        );
        let apap_24 = evaluate_acute_clinical(
            &AcuteClinicalInput {
                acetaminophen_overdose_g: 25.0,
                nac_delay_hours: Some(24.0),
                ..AcuteClinicalInput::default()
            },
            &["nac"],
            &ctx24,
        );
        assert_eq!(
            apap_36.json["liver_dili"]["end_zone3_viable_fraction"],
            apap_none.json["liver_dili"]["end_zone3_viable_fraction"]
        );
        assert_eq!(
            apap_24.json["liver_dili"]["end_zone3_viable_fraction"],
            apap_none.json["liver_dili"]["end_zone3_viable_fraction"]
        );
        assert_eq!(
            apap_36.json["liver_dili"]["peak_zone3_necrosis_fraction"],
            apap_none.json["liver_dili"]["peak_zone3_necrosis_fraction"]
        );
        assert_eq!(apap_36.json["liver_dili"]["nac_active"], false);

        // 2. Chemo cycle day time-resolved ANC sepsis coupling: chem12 worst vs chem0/chem60 near-normal
        let run_chem = |day: f64| {
            evaluate_acute_clinical(
                &AcuteClinicalInput {
                    bacterial_sepsis_inoculum: 0.65,
                    chemo_cycle_day: Some(day),
                    ..AcuteClinicalInput::default()
                },
                &["doxorubicin"],
                &healthy_ctx(),
            )
        };
        let c0 = run_chem(0.0);
        let c12 = run_chem(12.0);
        let c60 = run_chem(60.0);
        let m0 = c0.json["immune_sepsis_and_marrow"]["febrile_neutropenia_sepsis_multiplier"].as_f64().unwrap();
        let m12 = c12.json["immune_sepsis_and_marrow"]["febrile_neutropenia_sepsis_multiplier"].as_f64().unwrap();
        let m60 = c60.json["immune_sepsis_and_marrow"]["febrile_neutropenia_sepsis_multiplier"].as_f64().unwrap();
        let map0 = c0.json["immune_sepsis_and_marrow"]["sepsis_min_map_mmhg"].as_f64().unwrap();
        let map12 = c12.json["immune_sepsis_and_marrow"]["sepsis_min_map_mmhg"].as_f64().unwrap();
        let map60 = c60.json["immune_sepsis_and_marrow"]["sepsis_min_map_mmhg"].as_f64().unwrap();
        assert_eq!(m0, 1.0);
        assert_eq!(m60, 1.0);
        assert!(m12 > 1.5, "Day 12 nadir must elevate FN multiplier, got {m12}");
        assert!(map12 < map0 && map12 < map60, "Day 12 nadir must worsen sepsis MAP ({map12} vs {map0}/{map60})");

        // 3. Dose-dependent sotalol QTc continuity & monotonicity
        let mut qtc_vals = Vec::new();
        for scale in [0.0_f64, 1e-6, 0.01, 1.0, 2.0] {
            let mut c = healthy_ctx();
            c.sotalol_auc_fold = if scale > 0.0 { Some(scale) } else { None };
            let r = evaluate_acute_clinical(&AcuteClinicalInput::default(), &[], &c);
            qtc_vals.push(r.json["heart_arrhythmia_and_thrombus"]["qtc_ms"].as_f64().unwrap());
        }
        assert!((qtc_vals[1] - qtc_vals[0]).abs() < 0.01, "1e-6 dose must produce ~0 ms QTc shift: {:?}", qtc_vals);
        assert!(qtc_vals[2] > qtc_vals[1] && qtc_vals[3] > qtc_vals[2] + 35.0 && qtc_vals[4] > qtc_vals[3] + 15.0);

        // 4. ARDS P/F ratio exact reconciliation with live_pao2_mmhg / fio2
        for (sev, fio2) in [(1.0_f64, 0.21_f64), (0.5, 1.0), (0.95, 0.60)] {
            let (pao2_t, _, _, _) = compute_ards_target_pao2_mmhg(sev, fio2);
            let mut c = healthy_ctx();
            c.live_pao2_mmhg = pao2_t;
            let r = evaluate_acute_clinical(
                &AcuteClinicalInput {
                    viral_pneumonia_severity: sev,
                    fio2_fraction: fio2,
                    ..AcuteClinicalInput::default()
                },
                &[],
                &c,
            );
            let pf = r.json["lungs_ards_and_asthma"]["pao2_fio2_ratio"].as_f64().unwrap();
            assert!((pf - pao2_t / fio2).abs() < 0.002, "P/F mismatch for ({sev},{fio2}): {pf} vs {}", pao2_t / fio2);
        }

        // 5. PEER_SECTION_D_R2: FiO2=1.0 severity continuity, inclusive Berlin endpoints & fractional NAC
        let (p0, _, _, _) = compute_ards_target_pao2_mmhg(0.0, 1.0);
        let (pe, _, _, _) = compute_ards_target_pao2_mmhg(1e-9, 1.0);
        let (pm, _, _, _) = compute_ards_target_pao2_mmhg(1.01e-6, 1.0);
        assert!((pe - p0).abs() < 1e-4 && (pm - p0).abs() < 1e-2 && pm <= p0 + 1e-9);
        assert_eq!(classify_berlin_pf(0.5, 100.0), "severe_ards");
        assert_eq!(classify_berlin_pf(0.5, 200.0), "moderate_ards");
        assert_eq!(classify_berlin_pf(0.5, 300.0), "mild_ards");
        assert_eq!(classify_berlin_pf(0.5, 300.01), "pneumonia_no_ards");
        assert_eq!(classify_berlin_pf(0.0, 95.0), "none");

        let mut ctx48 = healthy_ctx();
        ctx48.horizon_days = 2.0;
        let nac4 = evaluate_acute_clinical(
            &AcuteClinicalInput { acetaminophen_overdose_g: 25.0, nac_delay_hours: Some(4.0), ..AcuteClinicalInput::default() },
            &["nac"],
            &ctx48,
        );
        let nac4p = evaluate_acute_clinical(
            &AcuteClinicalInput { acetaminophen_overdose_g: 25.0, nac_delay_hours: Some(4.000001), ..AcuteClinicalInput::default() },
            &["nac"],
            &ctx48,
        );
        let d_nec = (nac4.json["liver_dili"]["peak_zone3_necrosis_fraction"].as_f64().unwrap()
            - nac4p.json["liver_dili"]["peak_zone3_necrosis_fraction"].as_f64().unwrap())
        .abs();
        assert!(d_nec < 0.001, "NAC 4.0 -> 4.000001 h must be continuous, got delta={d_nec}");
        let nac2399 = evaluate_acute_clinical(
            &AcuteClinicalInput { acetaminophen_overdose_g: 25.0, nac_delay_hours: Some(23.999999), ..AcuteClinicalInput::default() },
            &["nac"],
            &ctx24,
        );
        assert_eq!(nac2399.json["liver_dili"]["nac_active"], true);
    }
}

// Shared with the continuous marrow. The dated acute assay keeps its
// original solver, endpoint definitions and clearance calibration.
pub(crate) fn marrow_rates(d: f64, has_filgrastim: bool, chemo_dose_factor: f64) -> (f64, f64, f64) {
    let chemo_kill = if d <= 6.5 {
        (if has_filgrastim { 0.95 } else { 2.15 }) * chemo_dose_factor
    } else {
        0.0
    };
    // Human granulopoiesis transit (~5 d post-mitotic maturation); G-CSF (filgrastim)
    // accelerates progenitor proliferation & marrow transit release (Crawford 1991 PMID 1711156)
    let k_prolif = if has_filgrastim && d >= 1.0 { 0.85 } else { 0.48 };
    let k_tr = if has_filgrastim && d >= 1.0 { 0.50 } else { 0.42 };
    (chemo_kill, k_prolif, k_tr)
}
