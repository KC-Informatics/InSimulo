//! Seeded pure-Rust Stochastic Biology Engine (zero external RNG crates).
//!
//! Models five strictly domain-isolated, prefix-causal stochastic biological processes:
//! 1. All-12-cancers stochastic clonal branching (6 subclones: `wild_type`, `drug_bypass`,
//!    `immune_escape_b2m`, `emt_invasive`, `hypermutator`, `dual_resistant`) with exact
//!    discrete birth/death at low cell counts (`< 200` cells), clinical-detection presenting
//!    resistance founders (Diaz 2012 PMID 22722843; Bozic 2013 PMID 23805382), and strict
//!    separation of `primary_extinct` vs `disease_free_extinct` (`primary == 0 && total_met_cells == 0`).
//! 2. Rare-event solid-tumour metastatic seeding & dormancy awakening (strictly zero
//!    extracranial seeding for `cancer_gbm` across all seeds; non-solid `cancer_aml` cleanly
//!    separated from solid-tumour EMT/vascular invasion).
//! 3. Stochastic acute catastrophic triggers: atherosclerotic plaque rupture (causal MI/stroke
//!    onset gating, human-scale ~4–12%/yr high-risk band), hERG QTc Torsades de Pointes
//!    (reconciled directly with live host `acute_clinical` Hill QTc model, continuous DDI
//!    exposure weighting, strictly zero hazard when `qtc_ms <= 450.0`), and VTE / PE (~5–15%/yr
//!    high-risk band).
//! 4. Stochastic multiple sclerosis (MS) relapse flares (additive continuous drive, 30-day
//!    refractory clinical relapse consolidation, causal steroid start-day gating, ~0.4–1.5/yr).
//! 5. Stochastic low-inoculum sepsis clearance vs runaway + graded-exposure AMR emergence
//!    (exporting `terminal_bacterial_load`), and continuous exposure-weighted product-specific
//!    humoral anti-drug antibody (ADA) triggering (e.g. pembrolizumab ~2–3%/yr, trace mAb ~0%).
//!
//! All random draws are driven by pure-Rust `SplitMix64` keyed deterministically per
//! `(seed, DOMAIN_TAG, day_idx)` so:
//! - Activating or mutating Domain B NEVER changes a single draw in Domain A.
//! - Querying `horizon_days = 180` vs `730` produces bit-identical histories for all `t <= 180`.
//! - Adding a future drug, future MI, or future steroid produces bit-identical histories prior
//!   to its onset day.
//! - When `stochastic_seed` is `None`, callers skip this module completely (bit-exact parity).
//!
//! Conceptual evolutionary & metastatic background (all PMIDs verified in corpus):
//! - Bozic et al. 2013 eLife (PMID 23805382): targeted monotherapy vs combination branching dynamics.
//! - Diaz et al. 2012 Nature (PMID 22722843): pre-existing resistant subclones under EGFR blockade.
//! - Goldie & Coldman 1979 Cancer Treat Rep (PMID 526911): somatic mutation vs tumour burden.
//! - Tomasetti & Vogelstein 2015 Science (PMID 25554788): somatic division/mutation scaling.
//! - Massague & Obenauf 2016 Nature (PMID 26791720): metastatic colonization & dormancy awakening.
//!
//! Scope: Illustrative mechanistic stochastic exploration engine — NOT clinical prognosis,
//! individual survival prediction, or treatment recommendation.

use crate::ageing_senescence;
use crate::life_clock::{ticks, Interval, DAY_US};
mod ms;
pub(crate) use ms::MsHistory;
use crate::life_checkpoint::{
    SavedCancerState, SavedLifeCourseState, SavedMetastaticSite, SavedSpontaneousCancer,
    SavedTimelineEvent,
};
use crate::pk_barrier;
use crate::research::oncology as research_oncology;
use crate::research::oncology::{drug_onset_factor, drug_pd_onset_tau_days};
use serde_json::{json, Value};
use std::collections::BTreeMap;

pub const STOCHASTIC_BIOLOGY_PMIDS: [&str; 5] = [
    "23805382", // Bozic et al. 2013 eLife
    "22722843", // Diaz et al. 2012 Nature
    "526911",   // Goldie & Coldman 1979 Cancer Treat Rep
    "25554788", // Tomasetti & Vogelstein 2015 Science
    "26791720", // Massague & Obenauf 2016 Nature
];

// Orthogonal 64-bit domain separation tags so domains never share PRNG state.
const TAG_CANCER: u64 = 0xD1B5_4A32_D192_ED03;
const TAG_METASTASIS: u64 = 0x94D0_49BB_1331_11EB;
const TAG_PLAQUE: u64 = 0xBF58_476D_1CE4_E5B9;
const TAG_TDP: u64 = 0x369D_EA0F_31A5_3F85;
const TAG_VTE: u64 = 0xDB4F_0B91_75AE_2165;
const TAG_MS: u64 = 0xA076_1D64_78BD_642F;
const TAG_SEPSIS: u64 = 0xE703_7ED1_A0B4_28DB;
const TAG_ADA: u64 = 0x8EBC_6AF0_9C88_C6E3;
const TAG_DE_NOVO_CANCER: u64 = 0x5C1F_91A7_E42B_38C9;
const TAG_MORTALITY: u64 = 0x7A4E_29D3_C68F_15B1;

const INIT_DAY_TAG: u64 = 0xFFFF_FFFF_FFFF_FFFE;
const GOLDEN_GAMMA: u64 = 0x9E37_79B9_7F4A_7C15;

#[inline]
pub fn splitmix64_hash(mut x: u64) -> u64 {
    x = x.wrapping_add(GOLDEN_GAMMA);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

#[inline]
fn fnv1a_64(bytes: &[u8]) -> u64 {
    let mut h: u64 = 0xCBF2_9CE4_8422_2325;
    for &b in bytes {
        h ^= b as u64;
        h = h.wrapping_mul(0x0000_0100_0000_01B3);
    }
    h
}

#[inline]
fn hill(x: f64, k: f64) -> f64 {
    let xp = x.max(0.0);
    if xp <= 0.0 {
        0.0
    } else {
        xp / (k + xp)
    }
}

#[derive(Debug, Clone)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    #[inline]
    pub fn from_day(seed: u64, domain_tag: u64, day_idx: u64) -> Self {
        let base = splitmix64_hash(seed.wrapping_add(domain_tag));
        let mixed = splitmix64_hash(base ^ day_idx.wrapping_mul(GOLDEN_GAMMA));
        Self { state: mixed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(GOLDEN_GAMMA);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Uniform float strictly in `[0, 1)`.
    #[inline]
    pub fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    /// Standard Normal `N(0, 1)` via Box-Muller transform.
    #[inline]
    pub fn next_normal(&mut self) -> f64 {
        let u1 = self.next_f64().max(1e-15);
        let u2 = self.next_f64();
        (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
    }

    /// Exact Poisson draw:
    /// - `lambda <= 0`: `0`
    /// - `lambda < 10`: exact Knuth algorithm
    /// - `10 <= lambda <= 1e6`: exact Hoermann PTRS transformed rejection algorithm
    /// - `lambda > 1e6`: Normal approximation with exact variance `lambda`
    pub fn next_poisson(&mut self, lambda: f64) -> u64 {
        if !lambda.is_finite() || lambda <= 0.0 {
            return 0;
        }
        if lambda < 10.0 {
            let l = (-lambda).exp();
            let mut k: u64 = 0;
            let mut p = 1.0_f64;
            loop {
                k += 1;
                p *= self.next_f64();
                if p <= l {
                    return k - 1;
                }
            }
        }
        if lambda <= 1.0e6 {
            let sl = lambda.sqrt();
            let b = 0.931 + 2.53 * sl;
            let a = -0.059 + 0.02483 * b;
            let inv_alpha = 1.1239 + 1.1328 / (b - 3.4);
            let v_r = 0.9277 - 3.6224 / (b - 2.0);
            let ln_lam = lambda.ln();
            for _ in 0..1024 {
                let u = self.next_f64() - 0.5;
                let v = self.next_f64();
                let us = 0.5 - u.abs();
                let kf = ((2.0 * a / us + b) * u + lambda + 0.43).floor();
                if kf < 0.0 {
                    continue;
                }
                let k = kf as u64;
                if us >= 0.07 && v <= v_r {
                    return k;
                }
                if us < 0.013 && v > us {
                    continue;
                }
                let lhs = (v * inv_alpha / (a / (us * us) + b)).ln();
                let rhs = -lambda + kf * ln_lam - lgamma_int(k + 1);
                if lhs <= rhs {
                    return k;
                }
            }
        }
        let z = self.next_normal();
        (lambda + lambda.sqrt() * z).round().max(0.0) as u64
    }

    /// Exact Binomial draw `Binomial(n, p)` for `n <= 256` (exact Bernoulli trials) and
    /// Poisson/Normal approximation for larger `n`.
    pub fn next_binomial(&mut self, n: u64, p_in: f64) -> u64 {
        if n == 0 || !p_in.is_finite() || p_in <= 0.0 {
            return 0;
        }
        let p = p_in.clamp(0.0, 1.0);
        if p >= 1.0 {
            return n;
        }
        if n <= 256 {
            let mut hits = 0u64;
            for _ in 0..n {
                if self.next_f64() < p {
                    hits += 1;
                }
            }
            return hits;
        }
        let nf = n as f64;
        if nf * p < 25.0 {
            self.next_poisson(nf * p).min(n)
        } else if nf * (1.0 - p) < 25.0 {
            n.saturating_sub(self.next_poisson(nf * (1.0 - p)).min(n))
        } else {
            let mean = nf * p;
            let sd = (nf * p * (1.0 - p)).sqrt();
            (mean + sd * self.next_normal()).round().clamp(0.0, nf) as u64
        }
    }
}

/// Lanczos/Stirling approximation to `ln(Gamma(n))` for integer `n >= 1` (`< 1e-12` error).
fn lgamma_int(n: u64) -> f64 {
    if n <= 1 {
        return 0.0;
    }
    const SMALL: [f64; 13] = [
        0.0,
        0.0,
        0.0,
        0.693_147_180_559_945_3,
        1.791_759_469_228_055,
        3.178_053_830_347_945_8,
        4.787_491_742_782_046,
        6.579_251_212_010_101,
        8.525_161_361_065_415,
        10.604_602_902_745_25,
        12.801_827_480_081_469,
        15.104_412_573_075_516,
        17.502_307_845_873_887,
    ];
    if (n as usize) < SMALL.len() {
        return SMALL[n as usize];
    }
    let z = n as f64;
    let inv = 1.0 / z;
    let inv2 = inv * inv;
    (z - 0.5) * z.ln() - z + 0.5 * std::f64::consts::TAU.ln()
        + inv * (1.0 / 12.0 - inv2 * (1.0 / 360.0 - inv2 / 1260.0))
}

#[inline]
fn round3(x: f64) -> f64 {
    (x * 1000.0).round() / 1000.0
}

#[inline]
fn round4(x: f64) -> f64 {
    (x * 10000.0).round() / 10000.0
}

/// Strictly time-scheduled drug entry passed into the stochastic engine.
#[derive(Debug, Clone)]
pub struct ScheduledDrugSpec {
    pub id: String,
    pub dose_scale: f64,
    pub start_day: f64,
    pub is_biologic: bool,
}

// PendingDay stores request order, including in older saves. Match the
// full ID/dose set without reordering the wire or draws. The host checks
// absolute dates before supplying the anchor (including legacy eligibility).
fn pending_regimen_matches(saved: &[(String, f64)], current: &[ScheduledDrugSpec]) -> bool {
    if saved.len() != current.len() {
        return false;
    }
    let mut doses = BTreeMap::new();
    for (id, dose) in saved {
        if doses.insert(id.as_str(), *dose).is_some() {
            return false;
        }
    }
    current.iter().all(|d| doses.remove(d.id.as_str()) == Some(d.dose_scale))
}

/// Unrounded, left-endpoint injury state on the same day grid as the event draws.
#[derive(Default, Debug, Clone, Copy)]
pub struct DailyInjury {
    pub lv: f64,
    pub alveolar: f64,
    pub nephron: f64,
    pub liver: f64,
    pub senescence: f64,
}

/// Provisional state for a day that has not yet reached its single hazard draw.
/// Only stores history up to the save, never the next exposure or outcome.
#[derive(Debug, Clone, Copy, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PendingPlaque {
    start: f64,
    drive: f64,
    stabilization: f64,
}

/// Purely time-local, horizon-independent biological context for `evaluate_stochastic_biology`.
/// NEVER pass horizon-snapped end-states here — every hazard must be a causal function of `t`
/// so `horizon_days = 180` vs `730`, future drugs `start_day = 500`, future MI `day = 500`,
/// and future steroid `start_day = 30` stay 100% bit-identical prior to onset!
#[derive(Debug, Clone)]
pub struct StochasticContext {
    pub spatial_growth:Vec<[f64;6]>,
    pub regulation: Option<crate::functional_regulation::Course>,
    pub partial_tumour: Option<crate::functional_regulation::PendingDay>,
    pub seed: u64,
    pub is_male: bool,
    pub horizon_days: f64,
    // Domain 1 & 2 (Cancer & Metastasis — strictly host-sex-eligible!)
    pub cancer_id: Option<String>,
    pub cancer_primary_organ: Option<String>,
    pub cancer_solid: bool,
    /// Optional AJCC-inspired clinical stage (1..=4; None = default Stage-3 equivalent presentation).
    pub cancer_stage: Option<u8>,
    /// Chronological day offset when resuming from a `LifeCheckpoint` (0 for fresh runs).
    pub day_offset: u64,
    pub day_fraction: f64,
    /// True when resuming from an existing `LifeCheckpoint` (forbids re-seeding Day-0 PM2.5 vulnerability!).
    pub is_continuation: bool,
    pub daily_injury: Vec<DailyInjury>,
    pub prior_plaque_vulnerability: Option<f64>,
    pub pending_plaque: Option<PendingPlaque>,
    pub prior_vascular_event: bool,
    /// Optional saved 6-clone + metastatic state when continuing from a `LifeCheckpoint`.
    pub initial_cancer_state: Option<SavedCancerState>,
    pub ddr_loss_score: f64,
    pub smoking_pack_years: f64,
    pub active_smoker: bool,
    pub quit_day: Option<f64>,
    pub pm25_ug_m3: f64,
    /// Optional single-owner time-varying raw PM2.5 series `(start_day, end_day, raw_ug_m3)`
    /// resolved once by `environment_exposure.rs` (Table 1). `None` keeps legacy scalar path bit-exact.
    pub pm25_series: Option<Vec<(f64, f64, f64)>>,
    pub chronic_hypertension_mmhg: f64,
    pub chronic_hyperglycemia_mmol_l: f64,
    // Strictly chronological MI & stroke onset days (NEVER an ever-present Boolean!)
    pub mi_onset_days: Vec<f64>,
    pub stroke_onset_days: Vec<f64>,
    // Domain 3b (QTc TdP — reconciled with live host acute_clinical Hill QTc model)
    pub herg_block_fraction: f64,
    pub serum_potassium_meq_l: Option<f64>,
    pub baseline_egfr_scale: f64,
    // Domain 3c (VTE / PE)
    pub vte_prothrombotic_drive: f64,
    pub doac_anticoag_active: bool,
    // Domain 4 (MS Relapse Flares)
    pub ms_relapse_activity: f64,
    // Domain 5 (Sepsis / AMR & Humoral ADA)
    pub bacterial_sepsis_inoculum: f64,
    pub sepsis_antibiotic_start_day: Option<f64>,
    /// Continuous Day-0 humoral mAb dose (nmol) — zero Boolean cliff at 1e-9!
    pub humoral_mab_nmol_day0: f64,
    /// Continuous Day-0 custom biologic exposure (0.0 when absent, 1.0 when custom biologic present)
    pub custom_biologic_exposure_day0: f64,
    /// Immunosuppressive steroid fraction [0..=1] gated strictly at `t >= steroid_start_day`!
    pub steroid_immunosuppression: f64,
    pub steroid_start_day: f64,
    // All requested drugs with causal start_day (strictly ignored while t <= start_day!)
    pub drugs: Vec<ScheduledDrugSpec>,
    // Domain 6 & 7: Spontaneous De Novo Cancer Incidence & Mechanistic Lifespan Mortality
    // Strictly active ONLY when `ageing_senescence.enabled && stochastic_seed.is_some()`!
    pub life_course_enabled: bool,
    pub age_origin_years: f64,
    pub uv_photoaging_index: f64,
    pub senescent_excess_01: f64,
    pub lv_scar_floor: f64,
    pub alveolar_loss_floor: f64,
    pub nephron_loss_floor: f64,
    pub liver_scar_floor: f64,
    pub fmp_age_years: Option<f64>,
    pub initial_life_course: Option<SavedLifeCourseState>,
}

#[derive(Debug, Clone)]
pub struct SeededMetSiteSummary {
    pub organ_id: String,
    pub colony_burden_01: f64,
}

#[derive(Debug, Clone)]
pub struct StochasticSummary {
    pub partial_tumour: Option<crate::functional_regulation::PendingDay>,
    pub plaque_vulnerability: Option<f64>,
    pub pending_plaque: Option<PendingPlaque>,
    pub cancer_active: bool,
    pub cancer_primary_organ: Option<String>,
    pub cancer_burden_fraction: f64,
    pub spontaneous_cancer_occurred: bool,
    pub primary_extinct: bool,
    pub disease_free_extinct: bool,
    pub stochastic_extinct: bool,
    pub total_viable_metastatic_cells: u64,
    pub has_viable_metastatic_disease: bool,
    pub relapsed: bool,
    pub relapse_day: Option<f64>,
    pub dominant_escape_clone: Option<String>,
    pub resistant_fraction: f64,
    pub immune_escape_fraction: f64,
    pub emt_fraction: f64,
    pub shannon_diversity_01: f64,
    pub total_seeded_organs: usize,
    pub earliest_met_awakened_day: Option<f64>,
    pub seeded_met_sites: Vec<SeededMetSiteSummary>,
    pub plaque_rupture_occurred: bool,
    pub plaque_rupture_day: Option<f64>,
    pub tdp_occurred: bool,
    pub tdp_day: Option<f64>,
    pub vte_occurred: bool,
    pub vte_day: Option<f64>,
    pub ms_total_flares: usize,
    pub earliest_event_day: Option<f64>,
    pub saved_cancer_state: Option<SavedCancerState>,
    pub selected_mixture: Option<crate::functional_regulation::Mixture>,
    pub saved_life_course_state: Option<SavedLifeCourseState>,
    pub json: Value,
}

fn is_checkpoint_drug(id: &str) -> bool {
    matches!(id, "pembrolizumab" | "nivolumab" | "atezolizumab" | "ipilimumab")
}

fn is_anti_vegf_drug(id: &str) -> bool {
    matches!(id, "bevacizumab" | "sunitinib" | "sorafenib" | "belzutifan")
}

pub fn is_biologic_drug_id(id: &str) -> bool {
    matches!(
        id,
        "pembrolizumab"
            | "nivolumab"
            | "atezolizumab"
            | "ipilimumab"
            | "bevacizumab"
            | "cetuximab"
            | "trastuzumab"
            | "lecanemab"
    )
}

/// Product-specific annualized ADA immunogenicity hazard (1/year at full clinical exposure).
/// Grounded in FDA prescribing labels / clinical cohorts (e.g. pembrolizumab ~2.1% evaluable ADA).
fn biologic_annual_ada_rate(id: &str) -> f64 {
    match id {
        "pembrolizumab" => 0.024,
        "nivolumab" => 0.030,
        "atezolizumab" => 0.140,
        "ipilimumab" => 0.045,
        "bevacizumab" => 0.015,
        "cetuximab" => 0.055,
        "trastuzumab" => 0.018,
        "lecanemab" => 0.040,
        _ => 0.030,
    }
}

/// Unified cancer-to-matched-drug eligibility aligned strictly with `signatures_and_drugs.json`
/// and `research_horizon.rs` (note: `cancer_pdac` has `matched_drug: null` — KRAS activity does
/// NOT identify a KRAS G12C allele, so `sotorasib` is NEVER treated as matched on `cancer_pdac`!).
fn cancer_matched_targeted_drugs(cancer_id: &str) -> &'static [&'static str] {
    match cancer_id {
        "cancer_luad" => &["osimertinib"],
        "cancer_luminal" => &["palbociclib", "tamoxifen"],
        "cancer_her2" => &["trastuzumab"],
        "cancer_tnbc" => &["olaparib"],
        "cancer_crc" => &["cetuximab"],
        "cancer_ccrcc" => &["sunitinib", "belzutifan"],
        "cancer_pdac" => &[], // No allele-matched targeted drug in catalog (KRAS != G12C!)
        "cancer_gbm" => &["temozolomide"],
        "cancer_melanoma" => &["vemurafenib"],
        "cancer_hcc" => &["sorafenib"],
        "cancer_prostate" => &["enzalutamide"],
        "cancer_aml" => &["venetoclax"],
        _ => &[],
    }
}

/// Static baseline score. Raw expression inputs are fold ratios just as in
/// research_horizon. The signature contribution is already on the score scale.
pub fn compute_ddr_loss_score(genes: &BTreeMap<String, f64>, cancer_id: Option<&str>) -> f64 {
    let ddr_weights: [(&str, f64); 7] = [
        ("TP53", 0.34),
        ("BRCA1", 0.24),
        ("BRCA2", 0.16),
        ("MLH1", 0.28),
        ("MSH2", 0.28),
        ("ATM", 0.14),
        ("CHEK2", 0.12),
    ];
    let sig_loss = match cancer_id {
        Some("cancer_tnbc") => 0.85,
        Some("cancer_gbm") => 0.70,
        Some("cancer_luad") => 0.55,
        Some("cancer_crc") => 0.60,
        Some("cancer_pdac") => 0.65,
        Some("cancer_melanoma") => 0.45,
        Some("cancer_hcc") => 0.50,
        Some("cancer_her2") => 0.40,
        Some("cancer_aml") => 0.40,
        Some("cancer_prostate") => 0.30,
        Some("cancer_ccrcc") => 0.25,
        Some("cancer_luminal") => 0.20,
        _ => 0.0,
    };
    let explicit_loss: f64 = ddr_weights
        .iter()
        .map(|(sym, w)| {
            let v = genes
                .get(*sym)
                .copied()
                .or_else(|| {
                    genes
                        .iter()
                        .find(|(k, _)| k.trim().eq_ignore_ascii_case(sym))
                        .map(|(_, &val)| val)
                })
                .unwrap_or(1.0);
            w * (-v.log2()).max(0.0)
        })
        .sum();
    sig_loss + explicit_loss
}

/// Evaluate all 5 strictly isolated, prefix-causal stochastic biology domains.
pub fn evaluate_stochastic_biology(ctx: &StochasticContext) -> StochasticSummary {
    let interval = Interval {
        start_us: ctx.day_offset.saturating_mul(DAY_US).saturating_add(ticks(ctx.day_fraction)),
        duration_us: ticks(ctx.horizon_days),
    };
    evaluate_interval(ctx, interval, None).0
}

pub(crate) fn evaluate_interval(
    ctx: &StochasticContext,
    clock: Interval,
    prior_ms: Option<MsHistory>,
) -> (StochasticSummary, Option<MsHistory>) {
    let horizon = ctx.horizon_days.max(0.0);
    // The random stream and prescription dates use elapsed day. Quitting
    // remains local to the requested interval.
    let offset = ctx.day_offset as f64 + ctx.day_fraction;
    let injury_at = |i: u64| {
        ctx.daily_injury.get(i as usize).copied().unwrap_or(DailyInjury {
            lv: ctx.lv_scar_floor,
            alveolar: ctx.alveolar_loss_floor,
            nephron: ctx.nephron_loss_floor,
            liver: ctx.liver_scar_floor,
            senescence: ctx.senescent_excess_01,
        })
    };
    let full_days = horizon.floor() as u64;
    let rem_dt = horizon - (full_days as f64);
    let total_steps = full_days + u64::from(rem_dt > 1e-12);

    // Strictly causal drug effective dose at time `t` (exact 0.0 while t <= start_day when start_day > 0).
    let eff_drug_at = |d: &ScheduledDrugSpec, t: f64| -> f64 {
        if d.dose_scale <= 0.0 {
            return 0.0;
        }
        let tau = drug_pd_onset_tau_days(&d.id);
        d.dose_scale.clamp(0.0, 2.0) * drug_onset_factor(t, d.start_day, tau)
    };

    // Strictly causal steroid immunosuppression at time `t` (exact 0.0 before steroid_start_day!).
    let steroid_at = |t: f64| -> f64 {
        if ctx.steroid_immunosuppression <= 0.0 {
            0.0
        } else if ctx.steroid_start_day <= 0.0 || t >= ctx.steroid_start_day {
            ctx.steroid_immunosuppression.clamp(0.0, 1.0)
        } else {
            0.0
        }
    };

    // ==================== DOMAIN 6 (PRE-SCAN): SPONTANEOUS DE NOVO CANCER ====================
    // Strictly gated on `ctx.life_course_enabled`: skipped completely when ageing is disabled!
    // Uses isolated `TAG_DE_NOVO_CANCER` keyed by chronological `global_step_idx` for exact
    // prefix causality & v2 checkpoint continuation.
    struct DeNovoSite {
        id: &'static str,
        label: &'static str,
        organ: &'static str,
        solid: bool,
        base_weight: f64,
    }
    const FEMALE_SITES: [DeNovoSite; 11] = [
        DeNovoSite { id: "cancer_luminal", label: "HR+ luminal breast cancer", organ: "breast", solid: true, base_weight: 0.210 },
        DeNovoSite { id: "cancer_her2", label: "HER2+ breast cancer", organ: "breast", solid: true, base_weight: 0.055 },
        DeNovoSite { id: "cancer_tnbc", label: "Triple-negative breast cancer", organ: "breast", solid: true, base_weight: 0.045 },
        DeNovoSite { id: "cancer_luad", label: "Lung adenocarcinoma", organ: "lungs", solid: true, base_weight: 0.150 },
        DeNovoSite { id: "cancer_crc", label: "Colorectal adenocarcinoma", organ: "colon", solid: true, base_weight: 0.140 },
        DeNovoSite { id: "cancer_melanoma", label: "Cutaneous melanoma", organ: "skin", solid: true, base_weight: 0.095 },
        DeNovoSite { id: "cancer_pdac", label: "Pancreatic ductal adenocarcinoma", organ: "pancreas", solid: true, base_weight: 0.075 },
        DeNovoSite { id: "cancer_ccrcc", label: "Clear-cell renal cell carcinoma", organ: "kidney", solid: true, base_weight: 0.065 },
        DeNovoSite { id: "cancer_hcc", label: "Hepatocellular carcinoma", organ: "liver", solid: true, base_weight: 0.050 },
        DeNovoSite { id: "cancer_gbm", label: "Glioblastoma (IDH-wildtype)", organ: "brain", solid: true, base_weight: 0.045 },
        DeNovoSite { id: "cancer_aml", label: "Acute myeloid leukaemia", organ: "bone_marrow", solid: false, base_weight: 0.070 },
    ];
    const MALE_SITES: [DeNovoSite; 9] = [
        DeNovoSite { id: "cancer_prostate", label: "Prostate adenocarcinoma", organ: "prostate", solid: true, base_weight: 0.275 },
        DeNovoSite { id: "cancer_luad", label: "Lung adenocarcinoma", organ: "lungs", solid: true, base_weight: 0.165 },
        DeNovoSite { id: "cancer_crc", label: "Colorectal adenocarcinoma", organ: "colon", solid: true, base_weight: 0.145 },
        DeNovoSite { id: "cancer_melanoma", label: "Cutaneous melanoma", organ: "skin", solid: true, base_weight: 0.105 },
        DeNovoSite { id: "cancer_pdac", label: "Pancreatic ductal adenocarcinoma", organ: "pancreas", solid: true, base_weight: 0.075 },
        DeNovoSite { id: "cancer_ccrcc", label: "Clear-cell renal cell carcinoma", organ: "kidney", solid: true, base_weight: 0.075 },
        DeNovoSite { id: "cancer_hcc", label: "Hepatocellular carcinoma", organ: "liver", solid: true, base_weight: 0.060 },
        DeNovoSite { id: "cancer_gbm", label: "Glioblastoma (IDH-wildtype)", organ: "brain", solid: true, base_weight: 0.040 },
        DeNovoSite { id: "cancer_aml", label: "Acute myeloid leukaemia", organ: "bone_marrow", solid: false, base_weight: 0.060 },
    ];
    let cancer_label_for_id = |cid: &str| -> &'static str {
        match cid {
            "cancer_luminal" => "HR+ luminal breast cancer",
            "cancer_her2" => "HER2+ breast cancer",
            "cancer_tnbc" => "Triple-negative breast cancer",
            "cancer_luad" => "Lung adenocarcinoma",
            "cancer_crc" => "Colorectal adenocarcinoma",
            "cancer_melanoma" => "Cutaneous melanoma",
            "cancer_pdac" => "Pancreatic ductal adenocarcinoma",
            "cancer_ccrcc" => "Clear-cell renal cell carcinoma",
            "cancer_hcc" => "Hepatocellular carcinoma",
            "cancer_gbm" => "Glioblastoma (IDH-wildtype)",
            "cancer_aml" => "Acute myeloid leukaemia",
            "cancer_prostate" => "Prostate adenocarcinoma",
            _ => "Malignant neoplasm",
        }
    };

    let alive_at_start = ctx
        .initial_life_course
        .as_ref()
        .map(|lc| lc.alive)
        .unwrap_or(true);
    let prior_spont = ctx
        .initial_life_course
        .as_ref()
        .and_then(|lc| lc.spontaneous_cancer.clone());

    let explicit_or_saved_cid = ctx
        .cancer_id
        .as_deref()
        .or_else(|| ctx.initial_cancer_state.as_ref().map(|s| s.cancer_id.as_str()));
    let has_preexisting_cancer = explicit_or_saved_cid.is_some()
        || ctx.cancer_primary_organ.is_some()
        || prior_spont.is_some();

    let mut newly_emerged_spont: Option<(u64, SavedSpontaneousCancer, bool)> = None;
    if ctx.life_course_enabled && alive_at_start && !has_preexisting_cancer {
        let sites: &[DeNovoSite] = if ctx.is_male { &MALE_SITES } else { &FEMALE_SITES };
        let c0_yr = if ctx.is_male { 0.040 } else { 0.036 };
        let uv_c = ctx.uv_photoaging_index.clamp(0.0, 1.0);
        let ddr_inc_mult = 1.0 + 2.5 * (0.55 * ctx.ddr_loss_score.max(0.0)).tanh();

        let exposure = |id: &str, smk_sat: f64, liv_c: f64| match id {
            "cancer_luad" => 1.0 + 10.5 * smk_sat,
            "cancer_pdac" | "cancer_ccrcc" | "cancer_aml" => 1.0 + 0.85 * smk_sat,
            "cancer_melanoma" => 1.0 + 4.0 * uv_c,
            "cancer_hcc" => 1.0 + 5.0 * liv_c,
            _ => 1.0,
        };

        // Individual draws are keyed by day. Reject impossible hits before computing
        // daily hazards: 1-exp(-lambda) <= lambda, age <= 100, dt <= 1 day,
        // SASP <= 1.35 and site exposures monotone in both saturated inputs.
        // Keep a rounding margin and the original calculation for every possible hit.
        let max_weight: f64 = sites.iter().map(|s| s.base_weight * exposure(s.id, 1.0, 1.0)).sum();
        let upper = c0_yr * (80.0_f64 / 60.0).powf(4.2) / 365.25
            * max_weight * 1.35 * ddr_inc_mult + 1e-12;

        for step_idx in 0..total_steps {
            let global_step_idx = ctx.day_offset.saturating_add(step_idx);
            let mut rng = SplitMix64::from_day(ctx.seed, TAG_DE_NOVO_CANCER, global_step_idx);
            let draw = rng.next_f64();
            if draw > upper {
                continue;
            }
            let t_start = offset + step_idx as f64;
            let dt = if step_idx < full_days { 1.0 } else { rem_dt };
            let t_next = t_start + dt;
            let t_eval = t_start + 0.5 * dt;
            let a_eval = (ctx.age_origin_years + t_eval / 365.25).clamp(18.0, 100.0);

            let injury = injury_at(step_idx);
            let liv_c = injury.liver.clamp(0.0, 1.0);
            let sasp_mult = 1.0 + 0.35 * injury.senescence.clamp(0.0, 1.0);
            let age_span = (a_eval - 20.0).max(0.0);
            let h_base_yr = c0_yr * (age_span / 60.0).powf(4.2);
            let active_smk_days = if ctx.active_smoker {
                let stop = ctx.quit_day.unwrap_or(f64::INFINITY);
                (t_eval - offset).min(stop).max(0.0)
            } else {
                0.0
            };
            let py_t = ctx.smoking_pack_years.max(0.0) + active_smk_days / 365.0;
            let smk_sat = 1.0 - (-py_t / 25.0).exp();

            let mut site_lams = [0.0_f64; 11];
            let mut lam_tot = 0.0_f64;
            for (idx, s) in sites.iter().enumerate() {
                let exp_mult = exposure(s.id, smk_sat, liv_c);
                let lam = (h_base_yr / 365.25) * s.base_weight * exp_mult * sasp_mult * ddr_inc_mult * dt;
                site_lams[idx] = lam;
                lam_tot += lam;
            }

            let p_any = 1.0 - (-lam_tot).exp();
            if lam_tot > 0.0 && draw < p_any {
                let u_pick = rng.next_f64() * lam_tot;
                let mut acc = 0.0_f64;
                let mut chosen = &sites[0];
                for (idx, s) in sites.iter().enumerate() {
                    acc += site_lams[idx];
                    if u_pick <= acc {
                        chosen = s;
                        break;
                    }
                }
                let onset_age = (ctx.age_origin_years + t_next / 365.25).clamp(18.0, 100.0);
                newly_emerged_spont = Some((
                    step_idx,
                    SavedSpontaneousCancer {
                        onset_age_years: round3(onset_age),
                        onset_day: round3(t_next),
                        cancer_id: chosen.id.to_owned(),
                        cancer_label: chosen.label.to_owned(),
                        primary_organ: chosen.organ.to_owned(),
                    },
                    chosen.solid,
                ));
                break;
            }
        }
    }

    // ==================== DOMAIN 1 & 2: CANCER CLONAL BRANCHING & METASTATIC SEEDING ====================
    let cat = research_oncology::tropism_catalog();
    // Host-sex eligibility belt-and-suspenders: female_ref NEVER runs cancer_prostate!
    let eff_cid_opt = explicit_or_saved_cid
        .or_else(|| newly_emerged_spont.as_ref().map(|(_, sc, _)| sc.cancer_id.as_str()));
    let sex_ineligible_prostate = !ctx.is_male && eff_cid_opt == Some("cancer_prostate");
    let cancer_start_step: u64 = newly_emerged_spont.as_ref().map(|(s, _, _)| *s).unwrap_or(0);
    let cancer_active_raw = !sex_ineligible_prostate
        && (eff_cid_opt.is_some() || ctx.cancer_primary_organ.is_some());
    let freeze_dead_cancer = ctx.life_course_enabled && !alive_at_start;
    let cancer_active = cancer_active_raw;

    let mut partial_tumour = None;
    let mut selected_mixture = None;
    let mut daily_cancer_load: Vec<(f64, u64)> = if ctx.life_course_enabled && alive_at_start {
        vec![(0.0, 0); total_steps as usize]
    } else {
        Vec::new()
    };

    let (
        mut cancer_json,
        mut met_json,
        mut cancer_burden_fraction,
        mut primary_extinct,
        mut disease_free_extinct,
        mut total_viable_met_cells,
        mut has_viable_met,
        mut relapsed,
        mut relapse_day,
        mut dominant_escape_clone,
        mut resistant_fraction,
        mut immune_escape_fraction,
        mut emt_fraction,
        mut shannon_diversity_01,
        mut total_seeded_organs,
        mut earliest_met_awakened_day,
        mut seeded_met_sites,
        mut resolved_primary_organ,
        mut saved_cancer_state,
    ) = if cancer_active {
        let cid_str = eff_cid_opt.unwrap_or("custom_cancer");
        let spont_solid = newly_emerged_spont.as_ref().map(|(_, _, sol)| *sol);
        let spec = eff_cid_opt
            .and_then(|id| cat.cancers.get(id))
            .cloned()
            .unwrap_or_else(|| {
                let org = ctx
                    .cancer_primary_organ
                    .clone()
                    .or_else(|| {
                        newly_emerged_spont
                            .as_ref()
                            .map(|(_, sc, _)| sc.primary_organ.clone())
                    })
                    .unwrap_or_else(|| "lungs".to_owned());
                let is_sol = spont_solid.unwrap_or(ctx.cancer_solid);
                research_oncology::CancerEvolutionSpec {
                    primary_organ: org.clone(),
                    solid: is_sol,
                    extracranial_seeding_scale: if org == "brain" { 0.0 } else { 0.90 },
                    local_recurrence_note: String::new(),
                    clonal_kinetics: research_oncology::ClonalKineticsSpec {
                        base_growth_per_day: 0.0085,
                        base_mutation_rate: 3.0e-6,
                        resistance_fitness_cost: 0.08,
                        resistance_mechanism:
                            "Acquired bypass signaling or target-site somatic mutation".to_owned(),
                        resistance_pmids: vec!["23805382".to_owned(), "526911".to_owned()],
                    },
                    organ_tropism: if org == "brain" || !is_sol {
                        Vec::new()
                    } else {
                        vec![
                            research_oncology::TropismSiteSpec {
                                organ_id: "liver".to_owned(),
                                organ_label: "Liver".to_owned(),
                                tropism_weight: 0.75,
                                pmid: "26791720".to_owned(),
                            },
                            research_oncology::TropismSiteSpec {
                                organ_id: "lungs".to_owned(),
                                organ_label: "Lungs".to_owned(),
                                tropism_weight: 0.65,
                                pmid: "26791720".to_owned(),
                            },
                            research_oncology::TropismSiteSpec {
                                organ_id: "bone".to_owned(),
                                organ_label: "Skeleton / Bone".to_owned(),
                                tropism_weight: 0.55,
                                pmid: "26791720".to_owned(),
                            },
                        ]
                    },
                }
            });

        let primary_organ = spec.primary_organ.clone();
        let primary_is_brain = primary_organ == "brain";
        let matched_list = cancer_matched_targeted_drugs(cid_str);

        let clone_ids: [&str; 6] = [
            "wild_type",
            "drug_bypass",
            "immune_escape_b2m",
            "emt_invasive",
            "hypermutator",
            "dual_resistant",
        ];
        let bypass_label = spec.clonal_kinetics.resistance_mechanism.clone();
        let clone_labels: [String; 6] = [
            "Drug-sensitive wild-type".to_owned(),
            bypass_label,
            "B2M / HLA-I antigen-loss immune escape".to_owned(),
            "EMT / SNAI1-ZEB1 invasive subclone".to_owned(),
            "TP53 / MMR hypermutator (3x mutation rate)".to_owned(),
            "Dual-resistant bypass + immune/combo escape".to_owned(),
        ];

        // Clinical-detection presenting progenitor compartment (scaled by optional cancer_stage 1..=4;
        // spontaneous de novo emergence always starts at Stage 1 = 0.08x!).
        let eff_stage = if newly_emerged_spont.is_some() {
            Some(1)
        } else {
            ctx.initial_cancer_state
                .as_ref()
                .and_then(|s| s.stage)
                .or(ctx.cancer_stage)
        };
        let stage_scale: f64 = match eff_stage {
            Some(1) => 0.08,
            Some(2) => 0.40,
            Some(4) => 2.50,
            _ => 1.00,
        };
        const N0_REF: u64 = 100_000;
        let n0_eff: u64 = ((N0_REF as f64) * stage_scale).round().max(100.0) as u64;
        let n_detect_pool: f64 = 750_000.0 * stage_scale;
        const K_CAP: f64 = 10_000_000.0;
        let ddr_mult = 1.0 + 3.5 * (0.55 * ctx.ddr_loss_score).tanh();
        let base_mu = spec.clonal_kinetics.base_mutation_rate * ddr_mult;
        let smk_init_mult = if ctx.smoking_pack_years > 0.0 || ctx.active_smoker {
            1.0 + 1.8 * (ctx.smoking_pack_years / 40.0).min(1.5)
        } else {
            1.0
        };
        let mu_init = base_mu * smk_init_mult;

        let met_active =
            spec.solid && spec.extracranial_seeding_scale > 0.0 && !spec.organ_tropism.is_empty();
        struct MetSiteState {
            organ_id: String,
            organ_label: String,
            tropism_weight: f64,
            tag: u64,
            seeded: bool,
            seeded_day: Option<f64>,
            awakened: bool,
            awakened_day: Option<f64>,
            dormant: bool,
            colony_cells: u64,
        }

        let mut cells: [u64; 6] = [n0_eff, 0, 0, 0, 0, 0];
        let mut clone_events: Vec<Value> = Vec::new();
        let mut ever_emerged = [true, false, false, false, false, false];
        let mut met_sites: Vec<MetSiteState>;
        let mut min_total_cells: f64;
        let mut had_therapy_pressure = false;
        let mut had_response = false;
        let mut relapsed_flag = false;
        let mut relapse_day_val: Option<f64> = None;

        // The host verifies the complete dated course before passing a
        // pending anchor. A known future onset remains gated at each draw.
        let stable = ctx.regulation.is_some() && !ctx.active_smoker && !freeze_dead_cancer;
        let regimen = || {
            ctx.drugs
                .iter()
                .map(|d| (d.id.clone(), d.dose_scale))
                .collect::<Vec<_>>()
        };
        let matching = ctx.partial_tumour.as_ref().filter(|p| {
            stable
                && ctx.day_fraction > 0.
                && p.seed == ctx.seed
                && p.day == ctx.day_offset
                && p.anchor.cancer_id == cid_str
                && p.ddr == ctx.ddr_loss_score
                && p.smoking == ctx.smoking_pack_years
                && pending_regimen_matches(&p.drugs, &ctx.drugs)
        });
        // A read observes the saved clones without rewinding or drawing events.
        // Carry the matching day anchor for the next positive interval only.
        let pending = if horizon > 0. {
            matching
        } else {
            partial_tumour = matching.cloned();
            None
        };
        let replay_days = if pending.is_some() {
            ctx.day_fraction
        } else {
            0.
        };
        let offset = offset - replay_days;
        // Use the same microsecond observation clock as the radial tumour
        // domain, avoiding an extra rounding of partial-day drug selection.
        let us_per_day = 86_400_000_000.;
        let horizon = ((horizon * us_per_day).round() + (replay_days * us_per_day).round()) / us_per_day;
        let full_days = horizon.floor() as u64;
        let rem_dt = horizon - full_days as f64;
        let total_steps = full_days + u64::from(rem_dt > 1e-12);
        if let Some(saved) = pending
            .map(|p| &p.anchor)
            .or(ctx.initial_cancer_state.as_ref())
        {
            // Exact stateful checkpoint continuation: restore clones, met sites & relapse flags!
            cells = saved.clones;
            ever_emerged = saved.ever_emerged;
            met_sites = saved
                .metastatic_sites
                .iter()
                .map(|s| MetSiteState {
                    organ_id: s.organ_id.clone(),
                    organ_label: s.organ_label.clone(),
                    tropism_weight: s.tropism_weight,
                    tag: TAG_METASTASIS ^ fnv1a_64(s.organ_id.as_bytes()),
                    seeded: s.seeded,
                    seeded_day: s.seeded_day,
                    awakened: s.awakened,
                    awakened_day: s.awakened_day,
                    dormant: s.dormant,
                    colony_cells: s.colony_cells,
                })
                .collect();
            min_total_cells = saved.min_total_cells;
            had_therapy_pressure = saved.had_therapy_pressure;
            had_response = saved.had_response;
            relapsed_flag = saved.relapsed;
            relapse_day_val = saved.relapse_day;
        } else {
            // Fresh t=0 (or spontaneous onset_step) initialization via dedicated init sub-stream
            let init_tag = if newly_emerged_spont.is_some() {
                INIT_DAY_TAG ^ ctx.day_offset.saturating_add(cancer_start_step)
            } else {
                INIT_DAY_TAG
            };
            let init_day_val = if let Some((_, ref sc, _)) = newly_emerged_spont {
                sc.onset_day
            } else {
                0.0
            };
            let mut rng_init = SplitMix64::from_day(ctx.seed, TAG_CANCER, init_tag);
            let pre_scales = [
                0.0,
                0.70,
                0.45,
                if spec.solid { 0.60 } else { 0.0 },
                0.35,
                0.0,
            ];
            for c in 1..5 {
                let pre = rng_init.next_poisson(mu_init * n_detect_pool * pre_scales[c]);
                if pre > 0 {
                    let founder_size = if c == 3 && spec.solid {
                        pre.saturating_mul(250)
                    } else {
                        pre
                    };
                    cells[c] = founder_size;
                    ever_emerged[c] = true;
                    clone_events.push(json!({
                        "day": init_day_val,
                        "parent": "pre_existing",
                        "clone": clone_ids[c],
                        "label": clone_labels[c],
                    }));
                }
            }

            met_sites = if met_active {
                spec.organ_tropism
                    .iter()
                    .map(|s| MetSiteState {
                        organ_id: s.organ_id.clone(),
                        organ_label: s.organ_label.clone(),
                        tropism_weight: s.tropism_weight,
                        tag: TAG_METASTASIS ^ fnv1a_64(s.organ_id.as_bytes()),
                        seeded: false,
                        seeded_day: None,
                        awakened: false,
                        awakened_day: None,
                        dormant: false,
                        colony_cells: 0,
                    })
                    .collect()
            } else {
                Vec::new()
            };

            // Stage 4 solid non-GBM cancers present with 1-2 pre-established distant tropic micromets!
            // (GBM has met_active == false -> strictly 0 extracranial mets even at Stage 4!)
            if eff_stage == Some(4) && met_active && !met_sites.is_empty() {
                let n_pre_mets = (1 + (rng_init.next_u64() as usize % 2)).min(met_sites.len());
                for site in met_sites.iter_mut().take(n_pre_mets) {
                    let init_colony = 60 + (rng_init.next_u64() % 240);
                    site.seeded = true;
                    site.seeded_day = Some(0.0);
                    site.dormant = false;
                    site.awakened = true;
                    site.awakened_day = Some(0.0);
                    site.colony_cells = init_colony;
                }
            }

            min_total_cells = cells.iter().sum::<u64>() as f64;
        }

        let g_eff = (2.6 * spec.clonal_kinetics.base_growth_per_day).clamp(0.012, 0.036);
        let fit_cost = spec.clonal_kinetics.resistance_fitness_cost.clamp(0.02, 0.25);

        // Accounting follows the original branching draws, without spending
        // another random variate. Mutant offspring are additional births in
        // this branching model. Metastatic founders are successful arrivals,
        // not a measurement of the number shed into blood.
        let start_cells = cells.iter().sum::<u64>();
        let start_met = met_sites.iter().map(|s| s.colony_cells).sum::<u64>();
        let (mut born_total, mut died_total, mut mutant_births) = (0u64, 0u64, 0u64);
        let (mut founders, mut met_births, mut met_deaths) = (0u64, 0u64, 0u64);
        let mut last_flux = 0.0;
        let course = ctx
            .regulation
            .map(|c| pending.map_or(c, |p| c.at_checkpoint(p.mixture, replay_days)))
            .or_else(|| {
                crate::functional_regulation::Course::new(
                    Some(cid_str),
                    None,
                    None,
                    ctx.drugs
                        .iter()
                        .map(|d| (d.id.as_str(), d.dose_scale, d.start_day)),
                )
                .ok()
                .flatten()
            });
        // Absolute prescriptions already have their onset factor. Only
        // legacy continuation at zero needs the saved residual ramp.
        let tumour_dose = |d: &ScheduledDrugSpec, day: f64| {
            let dose = eff_drug_at(d, day);
            if d.start_day > 0. {
                dose
            } else {
                dose * course.map_or(1., |c| c.continuation_factor(&d.id, day - offset))
            }
        };
        let snapshot = |cells,
                        ever_emerged,
                        met_sites: &[MetSiteState],
                        min_total_cells,
                        had_therapy_pressure,
                        had_response,
                        relapsed_flag,
                        relapse_day_val| SavedCancerState {
            cancer_id: cid_str.to_owned(),
            primary_organ: primary_organ.clone(),
            solid: spec.solid,
            stage: eff_stage,
            clones: cells,
            ever_emerged,
            metastatic_sites: met_sites
                .iter()
                .map(|s| SavedMetastaticSite {
                    organ_id: s.organ_id.clone(),
                    organ_label: s.organ_label.clone(),
                    tropism_weight: s.tropism_weight,
                    seeded: s.seeded,
                    seeded_day: s.seeded_day,
                    awakened: s.awakened,
                    awakened_day: s.awakened_day,
                    dormant: s.dormant,
                    colony_cells: s.colony_cells,
                })
                .collect(),
            min_total_cells,
            had_therapy_pressure,
            had_response,
            relapsed: relapsed_flag,
            relapse_day: relapse_day_val,
        };

        let loop_start = if freeze_dead_cancer {
            total_steps
        } else {
            cancer_start_step
        };
        for step_idx in loop_start..total_steps {
            let global_step_idx = ctx.day_offset.saturating_add(step_idx);
            let t_start = offset + step_idx as f64;
            let dt = if step_idx < full_days { 1.0 } else { rem_dt };
            let t_next = t_start + dt;
            let t_eval = t_start + 0.5 * dt;

            if stable && dt < 1. && offset.fract() == 0. {
                if let Some(c) = course {
                    partial_tumour = Some(crate::functional_regulation::PendingDay {
                        day: global_step_idx,
                        seed: ctx.seed,
                        drugs: regimen(),
                        ddr: ctx.ddr_loss_score,
                        smoking: ctx.smoking_pack_years,
                        mixture: c.state(step_idx as f64),
                        anchor: snapshot(
                            cells,
                            ever_emerged,
                            &met_sites,
                            min_total_cells,
                            had_therapy_pressure,
                            had_response,
                            relapsed_flag,
                            relapse_day_val,
                        ),
                    });
                }
            }

            // Time-local smoking mutation multiplier (horizon-independent!)
            let active_smk_days = if ctx.active_smoker {
                let stop = ctx.quit_day.unwrap_or(f64::INFINITY);
                (t_eval - offset).min(stop).max(0.0)
            } else {
                0.0
            };
            let smk_py_t = ctx.smoking_pack_years + active_smk_days / 365.0;
            let smk_mult_t = if smk_py_t > 0.0 {
                1.0 + 1.8 * (smk_py_t / 40.0).min(1.5)
            } else {
                1.0
            };
            let mu_t = base_mu * smk_mult_t;

            // Strictly biomarker-gated therapy decomposition matching `research_horizon.rs`!
            let mut regulated_pot = 0.0;
            let mut targeted_pots: Vec<f64> = Vec::new();
            let mut checkpoint_pot = 0.0_f64;
            let mut anti_vegf_pot = 0.0_f64;

            for d in &ctx.drugs {
                let eff = tumour_dose(d, t_eval);
                if eff <= 0.0 {
                    continue;
                }
                let bbb_f = if primary_is_brain {
                    pk_barrier::bbb_cns_potency_factor(&d.id)
                } else {
                    1.0
                };
                if is_checkpoint_drug(&d.id) {
                    checkpoint_pot += 0.90 * eff * (0.25 + 0.75 * bbb_f);
                } else if is_anti_vegf_drug(&d.id) {
                    if spec.solid {
                        anti_vegf_pot += 0.85 * eff;
                        if matched_list.contains(&d.id.as_str()) {
                            targeted_pots.push(0.65 * eff * bbb_f);
                        }
                    }
                } else if matched_list.contains(&d.id.as_str()) {
                    if course.is_some_and(|c| c.drug() == d.id) {
                        regulated_pot = eff * bbb_f;
                    }
                    targeted_pots.push(1.0 * eff * bbb_f);
                } else if matches!(d.id.as_str(), "doxorubicin" | "5-FU" | "temozolomide") {
                    targeted_pots.push(0.55 * eff * bbb_f);
                }
            }
            targeted_pots.sort_by(|a, b| b.total_cmp(a));
            let p1 = targeted_pots.first().copied().unwrap_or(0.0);
            let p2 = targeted_pots.get(1).copied().unwrap_or(0.0);
            let p_extra: f64 = targeted_pots.iter().skip(2).sum();
            let k_targ1 = 0.068 * p1;
            let k_targ2 = 0.052 * p2;
            let k_targ_ex = 0.024 * p_extra;
            let k_imm = 0.058 * checkpoint_pot.min(1.6);
            let k_vegf = 0.016 * anti_vegf_pot.min(1.5);

            if k_targ1 + k_targ2 + k_imm + k_vegf > 1e-6 {
                had_therapy_pressure = true;
            }

            let total_before: u64 = cells.iter().sum();
            let mut day_rng = SplitMix64::from_day(ctx.seed, TAG_CANCER, global_step_idx);

            if total_before > 0 {
                let crowd = (1.0 - (total_before as f64) / K_CAP).clamp(0.02, 1.0);
                let b_base = (g_eff + 0.016) * crowd;
                let d_base = 0.016;

                let mut clone_b = [
                    b_base,
                    b_base * (1.0 - fit_cost),
                    b_base * (1.0 - 0.5 * fit_cost),
                    b_base * (1.0 - 0.35 * fit_cost),
                    b_base * (1.0 - 0.7 * fit_cost),
                    (b_base * (1.0 - 1.35 * fit_cost)).max(0.55 * b_base),
                ];
                let mut clone_d = [
                    d_base + k_targ1 + k_targ2 + k_targ_ex + k_imm + k_vegf,
                    d_base
                        + 0.05 * k_targ1
                        + 0.85 * k_targ2
                        + 0.75 * k_targ_ex
                        + 0.90 * k_imm
                        + 0.70 * k_vegf,
                    d_base
                        + 0.92 * k_targ1
                        + 0.92 * k_targ2
                        + 0.85 * k_targ_ex
                        + 0.08 * k_imm
                        + 0.80 * k_vegf,
                    d_base
                        + 0.55 * k_targ1
                        + 0.65 * k_targ2
                        + 0.65 * k_targ_ex
                        + 0.75 * k_imm
                        + 0.50 * k_vegf,
                    d_base
                        + 0.95 * k_targ1
                        + 0.95 * k_targ2
                        + 0.90 * k_targ_ex
                        + 0.70 * k_imm
                        + 0.85 * k_vegf,
                    d_base
                        + 0.05 * k_targ1
                        + 0.10 * k_targ2
                        + 0.25 * k_targ_ex
                        + 0.10 * k_imm
                        + 0.35 * k_vegf,
                ];

                if let Some(c) = course {
                    let elapsed = (t_eval - offset - cancer_start_step as f64).max(0.);
                    let state = c.state(elapsed);
                    clone_b[0] *= state.cycling();
                    let rate = if p1 == regulated_pot {
                        k_targ1
                    } else if p2 == regulated_pot {
                        k_targ2
                    } else {
                        0.024 * regulated_pot
                    };
                    if regulated_pot > 0. {
                        clone_d[0] -= rate * (1. - state.effective());
                    }
                }
                if let Some(&delta)=ctx.spatial_growth.get(step_idx as usize) {
                    for (i,shift) in delta.into_iter().enumerate() {
                        clone_b[i]+=shift.max(0.)*crowd;
                        clone_d[i]+=(-shift).max(0.);
                    }
                }
                let mut births = [0u64; 6];
                for c in 0..6 {
                    let n_c = cells[c];
                    if n_c == 0 {
                        continue;
                    }
                    if n_c < 200 {
                        let p_die = (1.0 - (-clone_d[c] * dt).exp()).clamp(0.0, 1.0);
                        let died = day_rng.next_binomial(n_c, p_die);
                        let surv = n_c - died;
                        let born = if surv > 0 {
                            day_rng.next_poisson((surv as f64) * clone_b[c] * dt)
                        } else {
                            0
                        };
                        died_total += died;
                        born_total += born;
                        births[c] = born;
                        cells[c] = surv.saturating_add(born);
                    } else {
                        let p_die = (1.0 - (-clone_d[c] * dt).exp()).clamp(0.0, 1.0);
                        let died = day_rng.next_poisson((n_c as f64) * p_die).min(n_c);
                        let born = day_rng.next_poisson((n_c as f64) * clone_b[c] * dt);
                        died_total += died;
                        born_total += born;
                        births[c] = born;
                        cells[c] = (n_c - died).saturating_add(born);
                    }
                }

                let mut record_mut = |parent_idx: usize, child_idx: usize, count: u64| {
                    if count > 0 {
                        mutant_births += count;
                        cells[child_idx] = cells[child_idx].saturating_add(count);
                        if !ever_emerged[child_idx] {
                            ever_emerged[child_idx] = true;
                            clone_events.push(json!({
                                "day": round3(t_next),
                                "parent": clone_ids[parent_idx],
                                "clone": clone_ids[child_idx],
                                "label": clone_labels[child_idx],
                            }));
                        }
                    }
                };

                // From wild_type (0)
                let b0 = births[0] as f64;
                let m01 = day_rng.next_poisson(b0 * mu_t * 0.55);
                let m02 = day_rng.next_poisson(b0 * mu_t * 0.35);
                let m03 = if spec.solid {
                    day_rng.next_poisson(b0 * mu_t * 0.45)
                } else {
                    0
                };
                let m04 = day_rng.next_poisson(b0 * mu_t * 0.30);
                record_mut(0, 1, m01);
                record_mut(0, 2, m02);
                record_mut(0, 3, m03);
                record_mut(0, 4, m04);

                // From hypermutator (4): 3x mutation rate
                let b4 = births[4] as f64;
                let m41 = day_rng.next_poisson(b4 * 3.0 * mu_t * 0.55);
                let m42 = day_rng.next_poisson(b4 * 3.0 * mu_t * 0.35);
                let m43 = if spec.solid {
                    day_rng.next_poisson(b4 * 3.0 * mu_t * 0.45)
                } else {
                    0
                };
                let m45 = day_rng.next_poisson(b4 * 3.0 * mu_t * 0.25);
                record_mut(4, 1, m41);
                record_mut(4, 2, m42);
                record_mut(4, 3, m43);
                record_mut(4, 5, m45);

                // Second-hit dual_resistant (5)
                let m15 = day_rng.next_poisson((births[1] as f64) * mu_t * 0.50);
                let m25 = day_rng.next_poisson((births[2] as f64) * mu_t * 0.50);
                let m35 = day_rng.next_poisson((births[3] as f64) * mu_t * 0.30);
                record_mut(1, 5, m15);
                record_mut(2, 5, m25);
                record_mut(3, 5, m35);

                let total_after = cells.iter().sum::<u64>() as f64;
                if total_after < min_total_cells {
                    min_total_cells = total_after;
                }
                if had_therapy_pressure && min_total_cells < 0.70 * (n0_eff as f64) {
                    had_response = true;
                }
                if !relapsed_flag && had_therapy_pressure && total_after > 0.0 {
                    let res_cells = (cells[1] + cells[2] + cells[5]) as f64;
                    let res_frac_now = res_cells / total_after;
                    let rebound_floor = (15_000.0 * stage_scale).max(1_500.0);
                    let sweep_floor = (30_000.0 * stage_scale).max(3_000.0);
                    let rebound_hit =
                        had_response && total_after >= (min_total_cells * 2.5).max(rebound_floor);
                    let sweep_hit = res_frac_now >= 0.50 && total_after >= sweep_floor;
                    if rebound_hit || sweep_hit {
                        relapsed_flag = true;
                        relapse_day_val = Some(round3(t_next));
                    }
                }
            }

            // Domain 2: Rare-event solid-tumour metastatic seeding & dormancy awakening
            // Logarithmic/saturating CTC shedding so untreated solid tumours exhibit realistic
            // heterogeneous organ-by-organ incidence (~25-45% per major organ at 2y, NOT 100/100
            // saturated across every organ!) while EMT fraction visibly modulates invasion.
            if met_active {
                let total_now = cells.iter().sum::<u64>() as f64;
                let emt_frac_now = if total_now > 0.0 {
                    (cells[3] as f64) / total_now
                } else {
                    0.0
                };
                let anti_vegf_atten = (1.0 - 0.55 * anti_vegf_pot.min(1.0)).clamp(0.35, 1.0);
                let ctc_flux = ((1.0 + (total_now / (N0_REF as f64)).max(0.0)).ln() / 2.4)
                    * (1.0 + 3.0 * emt_frac_now)
                    * spec.extracranial_seeding_scale
                    * anti_vegf_atten;
                last_flux = ctc_flux;
                let systemic_ctrl = ((k_targ1 + k_targ2 + k_imm) / 0.12).clamp(0.0, 1.0);

                for site in &mut met_sites {
                    let mut site_rng = SplitMix64::from_day(ctx.seed, site.tag, global_step_idx);
                    if !site.seeded {
                        if total_now > 0.0 {
                            let lam_seed = 0.00048 * ctc_flux * site.tropism_weight * dt;
                            let arrived = site_rng.next_poisson(lam_seed);
                            if arrived > 0 {
                                site.seeded = true;
                                site.seeded_day = Some(round3(t_next));
                                site.dormant = true;
                                founders += arrived;
                                site.colony_cells = arrived;
                            }
                        }
                    } else if site.dormant && !site.awakened {
                        let lam_wake =
                            0.0038 * (1.0 + 1.2 * emt_frac_now) * (1.0 - 0.45 * systemic_ctrl) * dt;
                        if site_rng.next_poisson(lam_wake) > 0 {
                            site.awakened = true;
                            site.dormant = false;
                            site.awakened_day = Some(round3(t_next));
                        }
                    } else if site.awakened && site.colony_cells > 0 {
                        const K_MET: f64 = 2_000_000.0;
                        let crowd_m = (1.0 - (site.colony_cells as f64) / K_MET).clamp(0.02, 1.0);
                        let b_m = (g_eff * 0.92 + 0.015) * crowd_m;
                        let site_is_brain = site.organ_id == "brain";
                        let mut k_site_drug = 0.0_f64;
                        for d in &ctx.drugs {
                            let eff = tumour_dose(d, t_eval);
                            if eff <= 0.0 {
                                continue;
                            }
                            let bf = if site_is_brain {
                                pk_barrier::bbb_cns_potency_factor(&d.id)
                            } else {
                                1.0
                            };
                            if is_checkpoint_drug(&d.id) {
                                k_site_drug += 0.032 * eff * (0.25 + 0.75 * bf);
                            } else if matched_list.contains(&d.id.as_str()) {
                                k_site_drug += 0.030 * eff * bf;
                            } else if matches!(d.id.as_str(), "doxorubicin" | "5-FU" | "temozolomide") {
                                k_site_drug += 0.018 * eff * bf;
                            }
                        }
                        let d_m = 0.015 + k_site_drug * 0.55;
                        let n_m = site.colony_cells;
                        let p_die = (1.0 - (-d_m * dt).exp()).clamp(0.0, 1.0);
                        if n_m < 200 {
                            let died = site_rng.next_binomial(n_m, p_die);
                            let surv = n_m - died;
                            let born = if surv > 0 {
                                site_rng.next_poisson((surv as f64) * b_m * dt)
                            } else {
                                0
                            };
                            met_births += born;
                            met_deaths += died;
                            site.colony_cells = surv.saturating_add(born);
                        } else {
                            let died = site_rng.next_poisson((n_m as f64) * p_die).min(n_m);
                            let born = site_rng.next_poisson((n_m as f64) * b_m * dt);
                            met_births += born;
                            met_deaths += died;
                            site.colony_cells = (n_m - died).saturating_add(born);
                        }
                    }
                }
            }

            if !daily_cancer_load.is_empty() {
                let tot_c: u64 = cells.iter().sum();
                let b_now = ((tot_c as f64) / K_CAP).clamp(0.0, 1.0);
                let awake_met: u64 = met_sites
                    .iter()
                    .filter(|s| s.awakened)
                    .map(|s| s.colony_cells)
                    .sum();
                let index = (step_idx as usize).min(daily_cancer_load.len() - 1);
                daily_cancer_load[index] = (b_now, awake_met);
            }
        }

        let total_cells: u64 = cells.iter().sum();
        let total_met_cells: u64 = met_sites.iter().map(|s| s.colony_cells).sum();
        let viable_met_flag = total_met_cells > 0;
        let prim_extinct = total_cells == 0;
        // Strict disease-free extinction: NEVER count any run with dormant or awake viable metastases as cured!
        let df_extinct = prim_extinct && total_met_cells == 0;

        let burden_fraction = round4(((total_cells as f64) / K_CAP).clamp(0.0, 1.0));
        let mut fracs = [0.0_f64; 6];
        let mut shannon_h = 0.0_f64;
        if total_cells > 0 {
            let tf = total_cells as f64;
            for c in 0..6 {
                let p = (cells[c] as f64) / tf;
                fracs[c] = p;
                if p > 1e-12 {
                    shannon_h -= p * p.ln();
                }
            }
        }
        let shannon_01 = round4((shannon_h / 6.0_f64.ln()).clamp(0.0, 1.0));
        let res_frac = round4((fracs[1] + fracs[2] + fracs[5]).clamp(0.0, 1.0));
        let imm_esc_frac = round4((fracs[2] + 0.5 * fracs[5]).clamp(0.0, 1.0));
        let emt_frac = if spec.solid {
            round4(fracs[3].clamp(0.0, 1.0))
        } else {
            0.0
        };

        let dom_escape = if df_extinct {
            Some("extinct".to_owned())
        } else if prim_extinct && viable_met_flag {
            Some("metastatic_residual".to_owned())
        } else {
            let mut best_idx = 0usize;
            let mut best_val = 0u64;
            for c in 1..6 {
                if cells[c] > best_val {
                    best_val = cells[c];
                    best_idx = c;
                }
            }
            if best_val > 0 {
                Some(clone_ids[best_idx].to_owned())
            } else {
                Some("wild_type".to_owned())
            }
        };

        let clones_json: Vec<Value> = (0..6)
            .map(|c| {
                json!({
                    "id": clone_ids[c],
                    "label": clone_labels[c],
                    "cells": cells[c],
                    "fraction": round4(fracs[c]),
                })
            })
            .collect();

        let mut cancer_j = json!({
            "active": true,
            "cancer_id": cid_str,
            "solid": spec.solid,
            "total_cells": total_cells,
            "burden_fraction": burden_fraction,
            "primary_extinct": prim_extinct,
            "disease_free_extinct": df_extinct,
            "stochastic_extinct": df_extinct,
            "total_viable_metastatic_cells": total_met_cells,
            "has_viable_metastatic_disease": viable_met_flag,
            "relapsed": relapsed_flag,
            "relapse_day": relapse_day_val,
            "shannon_diversity_01": shannon_01,
            "clones": clones_json,
            "clone_events": clone_events,
            "resistant_fraction": res_frac,
            "immune_escape_fraction": imm_esc_frac,
            "emt_fraction": emt_frac,
        });
        cancer_j["episode_ledger"] = json!({
            "replayed_prefix_days":replay_days,
            "initial_primary": start_cells,"births":born_total,"mutant_births":mutant_births,
            "deaths":died_total,"final_primary":total_cells,
            "initial_distant":start_met,"founder_arrivals":founders,"distant_births":met_births,
            "distant_deaths":met_deaths,"final_distant":total_met_cells,
            "last_ctc_shedding_index":last_flux,
            "scope":"model cells; arrivals are successful founders, not a whole-blood count"
        });
        if let Some(c) = course {
            let t = (horizon - cancer_start_step as f64).max(0.);
            selected_mixture = Some(c.state(t));
            let mut selection = c.describe(t);
            selection["wild_type_cells_by_state"] = json!(c.partition(t, cells[0]));
            cancer_j["regulatory_selection"] = selection;
        }
        if let Some(st) = eff_stage {
            if let Some(obj) = cancer_j.as_object_mut() {
                obj.insert("stage".into(), json!(st));
            }
        }

        let mut total_seeded = 0usize;
        let mut earliest_wake: Option<f64> = None;
        let mut seeded_summaries: Vec<SeededMetSiteSummary> = Vec::new();
        let sites_json: Vec<Value> = met_sites
            .iter()
            .map(|s| {
                let burden = round4(((s.colony_cells as f64) / 2_000_000.0).clamp(0.0, 1.0));
                if s.seeded {
                    total_seeded += 1;
                    seeded_summaries.push(SeededMetSiteSummary {
                        organ_id: s.organ_id.clone(),
                        colony_burden_01: burden,
                    });
                }
                if let Some(wd) = s.awakened_day {
                    earliest_wake = Some(earliest_wake.map_or(wd, |cur| cur.min(wd)));
                }
                json!({
                    "organ_id": s.organ_id,
                    "organ_label": s.organ_label,
                    "seeded": s.seeded,
                    "seeded_day": s.seeded_day,
                    "awakened": s.awakened,
                    "awakened_day": s.awakened_day,
                    "dormant": s.dormant,
                    "colony_cells": s.colony_cells,
                    "colony_burden_01": burden,
                })
            })
            .collect();

        let dissem_mode = if !spec.solid {
            "liquid_hematologic_extramedullary_separated_from_solid_emt"
        } else if spec.extracranial_seeding_scale <= 0.0 {
            "cns_confined_zero_extracranial_control"
        } else {
            "solid_hematogenous_metastasis"
        };

        let met_j = json!({
            "active": met_active,
            "dissemination_mode": dissem_mode,
            "total_seeded_organs": total_seeded,
            "total_viable_metastatic_cells": total_met_cells,
            "has_viable_metastatic_disease": viable_met_flag,
            "sites": sites_json,
        });

        let saved_cs = snapshot(
            cells,
            ever_emerged,
            &met_sites,
            min_total_cells,
            had_therapy_pressure,
            had_response,
            relapsed_flag,
            relapse_day_val,
        );

        (
            cancer_j,
            met_j,
            burden_fraction,
            prim_extinct,
            df_extinct,
            total_met_cells,
            viable_met_flag,
            relapsed_flag,
            relapse_day_val,
            dom_escape,
            res_frac,
            imm_esc_frac,
            emt_frac,
            shannon_01,
            total_seeded,
            earliest_wake,
            seeded_summaries,
            Some(primary_organ),
            Some(saved_cs),
        )
    } else {
        (
            json!({
                "active": false,
                "cancer_id": Value::Null,
                "solid": false,
                "total_cells": 0,
                "burden_fraction": 0.0,
                "primary_extinct": false,
                "disease_free_extinct": false,
                "stochastic_extinct": false,
                "total_viable_metastatic_cells": 0,
                "has_viable_metastatic_disease": false,
                "relapsed": false,
                "relapse_day": Value::Null,
                "shannon_diversity_01": 0.0,
                "clones": [],
                "clone_events": [],
                "resistant_fraction": 0.0,
                "immune_escape_fraction": 0.0,
                "emt_fraction": 0.0,
            }),
            json!({
                "active": false,
                "dissemination_mode": "inactive",
                "total_seeded_organs": 0,
                "total_viable_metastatic_cells": 0,
                "has_viable_metastatic_disease": false,
                "sites": [],
            }),
            0.0,
            false,
            false,
            0,
            false,
            false,
            None,
            None,
            0.0,
            0.0,
            0.0,
            0.0,
            0,
            None,
            Vec::new(),
            None,
            None,
        )
    };

    // ==================== DOMAIN 3: STOCHASTIC ACUTE CATASTROPHIC TRIGGERS ====================
    // 3a. Plaque Rupture (isolated TAG_PLAQUE; strictly causal MI/stroke onset; ~4-12%/yr high risk!)
    let pm25_series_raw_at = |t_day: f64| -> f64 {
        if let Some(ref segs) = ctx.pm25_series {
            for &(s, e, val) in segs {
                if t_day < e - 1e-12 || (t_day >= s - 1e-12 && t_day < e) {
                    return val;
                }
            }
            segs.last().map(|x| x.2).unwrap_or(0.0)
        } else {
            ctx.pm25_ug_m3
        }
    };
    let pm25_series_drive_mean = |t0: f64, t1: f64| -> f64 {
        if let Some(ref segs) = ctx.pm25_series {
            let dur = t1 - t0;
            if dur <= 1e-12 {
                return (pm25_series_raw_at(t0) - 12.0).max(0.0) / 160.0;
            }
            let mut acc = 0.0;
            let mut cov = 0.0;
            for &(s, e, val) in segs {
                let lo = t0.max(s);
                let hi = t1.min(e);
                if hi > lo {
                    acc += (hi - lo) * ((val - 12.0).max(0.0) / 160.0);
                    cov += hi - lo;
                }
            }
            if cov > 1e-12 {
                acc / cov
            } else {
                (pm25_series_raw_at(t0) - 12.0).max(0.0) / 160.0
            }
        } else {
            (ctx.pm25_ug_m3 - 12.0).max(0.0) / 160.0
        }
    };
    let any_pm25_above_12 = match ctx.pm25_series {
        Some(ref segs) => segs.iter().any(|x| x.2 > 12.0),
        None => ctx.pm25_ug_m3 > 12.0,
    };
    let static_non_pm_athero_risk = ctx.smoking_pack_years > 0.0
        || ctx.active_smoker
        || ctx.chronic_hypertension_mmhg > 125.0
        || ctx.chronic_hyperglycemia_mmol_l > 5.6;
    let baseline_athero_risk = static_non_pm_athero_risk || any_pm25_above_12;
    let mut plaque_vulnerability = ctx.prior_plaque_vulnerability;
    // PM life-course draws belong to completed absolute days. The rest of the
    // engine retains its original timestep contract, including scalar exposure.
    let calendar_pm = ctx.life_course_enabled && ctx.pm25_series.is_some();
    let completed_days = if calendar_pm {
        ((offset + horizon).floor() as u64).saturating_sub(ctx.day_offset)
    } else { total_steps };
    let mut pending_plaque = ctx.pending_plaque.filter(|_| calendar_pm && ctx.day_fraction > 0.0);
    // Domain 3 records a first rupture. Resuming a saved trajectory must
    // not open another first-event lottery or forget a prior MI.
    let prior_rupture = ctx.initial_life_course.as_ref().is_some_and(|lc|
        lc.timeline_events.iter().any(|e| e.kind == "plaque_rupture"));
    let has_any_mi_or_stroke = ctx.prior_vascular_event || !ctx.mi_onset_days.is_empty() || !ctx.stroke_onset_days.is_empty();
    let mut plaque_hazard_active = false;
    let mut plaque_occurred = false;
    let mut plaque_event_day: Option<f64> = None;
    let mut plaque_event_step: Option<u64> = None;
    let mut plaque_territory: Option<&'static str> = None;

    if (baseline_athero_risk || has_any_mi_or_stroke || plaque_vulnerability.is_some()) && !freeze_dead_cancer {
        // Seed initial vulnerability ONCE at fresh entry from known Day-0 PM2.5;
        // NEVER re-seed on checkpoint continuation or clean-to-polluted moves!
        let mut plaque_vuln = if ctx.is_continuation && ctx.pm25_series.is_some() {
            plaque_vulnerability.unwrap_or(0.0)
        } else {
            let p0_raw = pm25_series_raw_at(0.0);
            let seeded = ((ctx.smoking_pack_years / 50.0).min(0.6)
                + ((ctx.chronic_hypertension_mmhg - 125.0).max(0.0) / 80.0).min(0.5)
                + ((ctx.chronic_hyperglycemia_mmol_l - 5.6).max(0.0) / 10.0).min(0.4)
                + ((p0_raw - 12.0).max(0.0) / 100.0).min(0.25))
            .clamp(0.0, 1.0);
            plaque_vulnerability.unwrap_or(seeded)
        };
        let segments = if calendar_pm {
            ((offset + horizon).ceil() as u64).saturating_sub(ctx.day_offset)
        } else { total_steps };
        for step_idx in 0..segments {
            let t_start = if calendar_pm {
                (step_idx as f64 - ctx.day_fraction).max(0.0)
            } else { step_idx as f64 };
            let t_next = if calendar_pm {
                (step_idx as f64 + 1.0 - ctx.day_fraction).min(horizon)
            } else { t_start + if step_idx < full_days { 1.0 } else { rem_dt } };
            if t_next <= t_start { continue; }
            let rng_day = if ctx.life_course_enabled {
                ctx.day_offset.saturating_add(step_idx)
            } else {
                step_idx
            };
            let dt = t_next - t_start;
            let t_eval = t_start + 0.5 * dt;
            let carry = if calendar_pm && step_idx == 0 { ctx.day_fraction } else { 0.0 };
            let interval = if calendar_pm && step_idx < completed_days { 1.0 } else { carry + dt };

            // Strictly causal: an MI or stroke scheduled at day 500 has ZERO effect before day 500!
            let prior_vasc_event = ctx.prior_vascular_event || ctx.mi_onset_days.iter().any(|&d| t_eval >= d)
                || ctx.stroke_onset_days.iter().any(|&d| t_eval >= d);
            let pm25_drive = pm25_series_drive_mean(t_start, t_next);
            if ctx.pm25_series.is_some() {
                // Time-varying mode: stay idle strictly before any risk or stored vulnerability exists,
                // then retain vulnerability across subsequent clean intervals!
                if !static_non_pm_athero_risk && !prior_vasc_event && pm25_drive <= 0.0
                    && plaque_vuln <= 1e-12 && pending_plaque.is_none() {
                    continue;
                }
            } else if !baseline_athero_risk && !prior_vasc_event {
                // Consume zero hazard before onset; stay bit-identical to no-event baseline!
                continue;
            }

            let smoking_now =
                ctx.active_smoker && t_eval < ctx.quit_day.unwrap_or(f64::INFINITY);
            let mut risk_drive = ((ctx.chronic_hypertension_mmhg - 125.0).max(0.0) / 120.0)
                + ((ctx.chronic_hyperglycemia_mmol_l - 5.6).max(0.0) / 14.0)
                + pm25_drive
                + if smoking_now { 0.35 } else { 0.0 }
                + if prior_vasc_event { 0.30 } else { 0.0 };
            risk_drive = risk_drive.clamp(0.0, 1.0);

            // Even an interval-only vulnerability observes the continuing
            // prescription clock. Do not invent V1 life-course memory.
            let prescription_day = clock.absolute_day(t_eval);
            let mut stab = 1.0_f64;
            for d in &ctx.drugs {
                let eff = eff_drug_at(d, prescription_day);
                if eff <= 0.0 {
                    continue;
                }
                match d.id.as_str() {
                    "atorvastatin" => stab *= (1.0 - 0.50 * eff.min(1.2)).max(0.35),
                    "lisinopril" | "losartan" => stab *= (1.0 - 0.25 * eff.min(1.2)).max(0.60),
                    "aspirin" | "clopidogrel" => stab *= (1.0 - 0.25 * eff.min(1.2)).max(0.65),
                    _ => {}
                }
            }
            // Reconstitute the one-day update from its left stock and the
            // time-weighted drive. A relocation never replaces the elapsed part.
            // A legacy save without an anchor can only advance its remaining time.
            let mut integration_dt = dt;
            if let Some(prev) = pending_plaque.take() {
                let weight = dt / interval;
                risk_drive = prev.drive + (risk_drive - prev.drive) * weight;
                stab = prev.stabilization + (stab - prev.stabilization) * weight;
                plaque_vuln = prev.start;
                integration_dt = interval;
            } else if carry > 0.0 && plaque_vulnerability.is_none() {
                // No risk yet in the elapsed part of the first active day.
                risk_drive *= dt / interval;
                integration_dt = interval;
            }
            let target_v = (plaque_vuln.max(risk_drive) * stab).clamp(0.0, 1.0);
            let start = plaque_vuln;
            plaque_vuln += (target_v - plaque_vuln) * (1.0 - (-0.015 * integration_dt).exp());
            if calendar_pm && step_idx >= completed_days {
                pending_plaque = Some(PendingPlaque { start, drive: risk_drive, stabilization: stab });
                plaque_vulnerability = Some(plaque_vuln);
                plaque_hazard_active |= plaque_vuln > 1e-6;
                continue;
            }

            let mut rng = SplitMix64::from_day(ctx.seed, TAG_PLAQUE, rng_day);
            // Human-calibrated plaque rupture hazard (~1-2%/yr mild, ~6-10%/yr high risk, 0% healthy)
            let lam = if plaque_vuln > 1e-6 {
                plaque_hazard_active = true;
                0.00028 * plaque_vuln.powf(1.5) * interval
            } else {
                0.0
            };
            plaque_vulnerability = Some(plaque_vuln);
            if !prior_rupture && !plaque_occurred && lam > 0.0 && rng.next_poisson(lam) > 0 {
                plaque_occurred = true;
                plaque_event_day = Some(round3(t_next));
                plaque_event_step = Some(step_idx);
                let territories = [
                    "lad_anterior",
                    "lcx_lateral",
                    "rca_inferior",
                    "mca_left",
                    "mca_right",
                ];
                let idx = (rng.next_u64() as usize) % territories.len();
                plaque_territory = Some(territories[idx]);
            }
        }
    }

    // 3b. hERG QTc Torsades de Pointes (reconciled with host `acute_clinical.rs` Hill QTc model!)
    // Exact host base: 410 ms male / 420 ms female; continuous CYP3A4 DDI weighting (ZERO Boolean
    // 1e-9 cliff!); strictly 0 hazard when qtc_ms <= 450.0!
    let base_qtc = if ctx.is_male { 410.0 } else { 420.0 };
    let mut tdp_hazard_active = false;
    let mut tdp_occurred = false;
    let mut tdp_event_day: Option<f64> = None;
    let mut tdp_event_step: Option<u64> = None;
    let mut end_qtc_ms = base_qtc;

    let hypo_k_ms = ctx
        .serum_potassium_meq_l
        .map(|k| ((3.8 - k).max(0.0) * 22.0).clamp(0.0, 45.0))
        .unwrap_or(0.0);
    let ckd_sot_mult = (1.0 / ctx.baseline_egfr_scale.clamp(0.25, 1.30)).clamp(0.85, 3.5);

    let compute_qtc_at = |t_eval: f64| -> f64 {
        let mut sot_exp = 0.0_f64;
        let mut amio_exp = 0.0_f64;
        let mut osi_exp = 0.0_f64;
        let mut sun_exp = 0.0_f64;
        let mut clr_exp = 0.0_f64;
        let mut other_exp = 0.0_f64;
        for d in &ctx.drugs {
            let eff = eff_drug_at(d, t_eval);
            if eff <= 0.0 {
                continue;
            }
            match d.id.as_str() {
                "sotalol" => sot_exp += eff * ckd_sot_mult,
                "amiodarone" => amio_exp += eff,
                "osimertinib" => osi_exp += eff,
                "sunitinib" => sun_exp += eff,
                "clarithromycin" => clr_exp += eff,
                "ondansetron" => other_exp += 0.08 * eff,
                "haloperidol" => other_exp += 0.14 * eff,
                _ => {}
            }
        }
        // Strictly continuous Michaelis-Menten CYP3A4 inhibition (0 at 0, ~4e-9 at 1e-9, ~0.80 at 1.0!)
        let clr_inh = hill(clr_exp, 0.25);
        let cyp3a4_ddi_mult = 1.0 + 0.65 * clr_inh;
        let herg_exposure = ctx.herg_block_fraction.clamp(0.0, 3.0)
            + 0.55 * sot_exp
            + 0.48 * amio_exp * (1.0 + 0.35 * clr_inh)
            + 0.14 * (osi_exp + sun_exp) * cyp3a4_ddi_mult
            + 0.06 * clr_exp
            + other_exp;
        let herg_block_frac = if herg_exposure <= 0.0 {
            0.0
        } else {
            (herg_exposure / (0.95 + herg_exposure)).clamp(0.0, 0.92)
        };
        // Strictly causal post-MI scar reentry QTc prolongation (0 before MI onset day!)
        let prior_mi_count = ctx.mi_onset_days.iter().filter(|&&d| t_eval >= d).count();
        let scar_reentry_ms = if prior_mi_count > 0 {
            (8.0 * (prior_mi_count as f64)).min(24.0)
        } else {
            0.0
        };
        (base_qtc + 115.0 * herg_block_frac + hypo_k_ms + scar_reentry_ms).clamp(380.0, 650.0)
    };

    if total_steps == 0 {
        end_qtc_ms = compute_qtc_at(0.0);
        if end_qtc_ms > 460.0 {
            tdp_hazard_active = true;
        }
    } else if !freeze_dead_cancer {
        for step_idx in 0..total_steps {
            let rng_day = if ctx.life_course_enabled {
                ctx.day_offset.saturating_add(step_idx)
            } else {
                step_idx
            };
            let t_start = step_idx as f64;
            let dt = if step_idx < full_days { 1.0 } else { rem_dt };
            let t_next = t_start + dt;
            let t_eval = t_start + 0.5 * dt;
            let qtc = compute_qtc_at(t_eval);
            end_qtc_ms = qtc;

            let mut rng = SplitMix64::from_day(ctx.seed, TAG_TDP, rng_day);
            let lam = if qtc <= 450.0 {
                0.0
            } else if qtc > 460.0 {
                tdp_hazard_active = true;
                let ex = qtc - 460.0;
                let high = if qtc > 500.0 {
                    0.00055 * ((qtc - 500.0) / 30.0).powf(1.8)
                } else {
                    0.0
                };
                (0.000045 * (ex / 20.0).powf(2.0) + high) * dt
            } else {
                0.0
            };
            if !tdp_occurred && lam > 0.0 && rng.next_poisson(lam) > 0 {
                tdp_occurred = true;
                tdp_event_day = Some(round3(t_next));
                tdp_event_step = Some(step_idx);
            }
        }
    }

    // 3c. VTE / Pulmonary Embolism (isolated TAG_VTE; human-calibrated ~2%/yr mild, ~8-12%/yr high risk!)
    let mut vte_hazard_active = false;
    let mut vte_occurred = false;
    let mut vte_event_day: Option<f64> = None;
    let mut vte_event_step: Option<u64> = None;
    let base_vte_drive = ctx.vte_prothrombotic_drive.clamp(0.0, 1.5);
    if base_vte_drive > 1e-6 && !freeze_dead_cancer {
        let baseline_anticoag = if ctx.doac_anticoag_active { 0.25 } else { 1.0 };
        let baseline_rate = 0.00032 * (base_vte_drive * baseline_anticoag).powf(1.4);
        for step_idx in 0..total_steps {
            let rng_day = if ctx.life_course_enabled {
                ctx.day_offset.saturating_add(step_idx)
            } else {
                step_idx
            };
            let t_start = step_idx as f64;
            let dt = if step_idx < full_days { 1.0 } else { rem_dt };
            let t_next = t_start + dt;
            let t_eval = t_start + 0.5 * dt;
            let mut anticoag = baseline_anticoag;
            for d in &ctx.drugs {
                let eff = eff_drug_at(d, t_eval);
                if eff <= 0.0 {
                    continue;
                }
                if matches!(d.id.as_str(), "warfarin" | "apixaban" | "rivaroxaban" | "heparin") {
                    anticoag *= (1.0 - 0.72 * eff.min(1.2)).max(0.18);
                }
            }
            let drive_t = base_vte_drive * anticoag;
            let mut rng = SplitMix64::from_day(ctx.seed, TAG_VTE, rng_day);
            if drive_t > 1e-6 {
                vte_hazard_active = true;
                let rate = if anticoag == baseline_anticoag {
                    baseline_rate
                } else {
                    0.00032 * drive_t.powf(1.4)
                };
                let lam = rate * dt;
                if !vte_occurred && rng.next_poisson(lam) > 0 {
                    vte_occurred = true;
                    vte_event_day = Some(round3(t_next));
                    vte_event_step = Some(step_idx);
                    break; // Only the first VTE is recorded; later days have independent streams.
                }
            }
        }
    }

    // ==================== DOMAIN 4: STOCHASTIC MS RELAPSE FLARES ====================
    let ms = ms::sample(ctx, clock, prior_ms, steroid_at);

    // ==================== DOMAIN 5: SEPSIS / AMR EMERGENCE & HUMORAL ADA ====================
    // 5a. Low-inoculum sepsis stochastic clearance vs runaway & continuous graded antibiotic AMR
    let sepsis_active = ctx.bacterial_sepsis_inoculum > 1e-9;
    let mut bacterial_cleared = false;
    let mut amr_emerged = false;
    let mut amr_emerged_day: Option<f64> = None;
    let mut terminal_bacterial_load: u64 = 0;
    let mut peak_bacterial_load: u64 = 0;
    if sepsis_active {
        let inoc = ctx.bacterial_sepsis_inoculum.clamp(0.0, 1.0);
        let mut bact_sens: u64 = (inoc * 80.0).round().max(1.0) as u64;
        let mut bact_res: u64 = 0;
        peak_bacterial_load = bact_sens;
        let acute_cap = total_steps.min(30);
        for step_idx in 0..acute_cap {
            let t_start = step_idx as f64;
            let dt = if step_idx < full_days { 1.0 } else { rem_dt };
            let t_next = t_start + dt;
            let t_eval = t_start + 0.5 * dt;

            // Continuous graded antibiotic pressure [0..=1] (eliminates Boolean 1e-9 cliff!)
            let mut abx_pressure: f64 = ctx
                .sepsis_antibiotic_start_day
                .map(|sd| {
                    if t_eval > sd || (sd <= 0.0 && t_next > 0.0) {
                        1.0
                    } else {
                        0.0
                    }
                })
                .unwrap_or(0.0);
            for d in &ctx.drugs {
                if matches!(
                    d.id.as_str(),
                    "broad_spectrum_antibiotic" | "clarithromycin" | "rifampicin"
                ) {
                    let eff = eff_drug_at(d, t_eval);
                    if eff > 0.0 {
                        abx_pressure = abx_pressure.max(hill(eff, 0.25));
                    }
                }
            }

            let mut rng = SplitMix64::from_day(ctx.seed, TAG_SEPSIS, step_idx);
            let total_b = bact_sens.saturating_add(bact_res);
            if total_b > 0 {
                let innate_clear = if total_b <= 35 { 0.42 } else { 0.18 };
                let abx_kill = 0.72 * abx_pressure;
                let b_rate = 0.34 * (1.0 - (total_b as f64 / 5000.0).min(0.95));

                if bact_sens > 0 {
                    let p_die = (1.0 - (-(innate_clear + abx_kill) * dt).exp()).clamp(0.0, 1.0);
                    let died = if bact_sens < 200 {
                        rng.next_binomial(bact_sens, p_die)
                    } else {
                        rng.next_poisson((bact_sens as f64) * p_die).min(bact_sens)
                    };
                    let surv = bact_sens - died;
                    let born = if surv > 0 {
                        rng.next_poisson((surv as f64) * b_rate * dt)
                    } else {
                        0
                    };
                    bact_sens = surv.saturating_add(born);

                    // Continuous exposure-scaled AMR emergence (1e-9 dose -> ~1e-10 hazard -> 0 AMR!)
                    if abx_pressure > 0.0 && !amr_emerged && bact_sens > 0 {
                        let lam_amr =
                            0.045 * abx_pressure * ((bact_sens as f64) / 25.0).clamp(0.2, 3.0) * dt;
                        let muts = rng.next_poisson(lam_amr);
                        if muts > 0 {
                            amr_emerged = true;
                            amr_emerged_day = Some(round3(t_next));
                            bact_res = bact_res.saturating_add(muts);
                        }
                    }
                }
                if bact_res > 0 {
                    let p_die_r = (1.0 - (-innate_clear * 0.75 * dt).exp()).clamp(0.0, 1.0);
                    let died_r = if bact_res < 200 {
                        rng.next_binomial(bact_res, p_die_r)
                    } else {
                        rng.next_poisson((bact_res as f64) * p_die_r).min(bact_res)
                    };
                    let surv_r = bact_res - died_r;
                    let born_r = if surv_r > 0 {
                        rng.next_poisson((surv_r as f64) * b_rate * 0.90 * dt)
                    } else {
                        0
                    };
                    bact_res = surv_r.saturating_add(born_r);
                }
            }
            let now_total = bact_sens.saturating_add(bact_res);
            if now_total > peak_bacterial_load {
                peak_bacterial_load = now_total;
            }
            if now_total == 0 {
                bacterial_cleared = true;
            }
        }
        terminal_bacterial_load = bact_sens.saturating_add(bact_res);
    }

    // 5b. Humoral ADA triggering — continuous exposure-weighted, product-specific, causal steroid!
    let mut ada_active = false;
    let mut ada_triggered = false;
    let mut ada_onset_day: Option<f64> = None;
    let raw_mab_exposure = hill(ctx.humoral_mab_nmol_day0, 10.0)
        + hill(ctx.custom_biologic_exposure_day0, 0.25);

    for step_idx in 0..total_steps {
        let t_start = step_idx as f64;
        let dt = if step_idx < full_days { 1.0 } else { rem_dt };
        let t_next = t_start + dt;
        let t_eval = t_start + 0.5 * dt;

        // Sum continuous daily ADA hazard across each active biologic product after its 7-day lag
        let mut daily_ada_rate = 0.0_f64;
        let mut any_bio_now = false;
        if raw_mab_exposure > 0.0 {
            any_bio_now = true;
            if t_eval >= 7.0 {
                daily_ada_rate += (0.040 / 365.0) * raw_mab_exposure;
            }
        }
        for d in &ctx.drugs {
            if d.is_biologic {
                let eff = eff_drug_at(d, t_eval);
                if eff > 0.0 {
                    any_bio_now = true;
                    if t_eval >= d.start_day + 7.0 {
                        let exp_w = hill(eff, 0.20) / hill(1.0, 0.20);
                        daily_ada_rate += (biologic_annual_ada_rate(&d.id) / 365.0) * exp_w;
                    }
                }
            }
        }

        let mut rng = SplitMix64::from_day(ctx.seed, TAG_ADA, step_idx);
        if any_bio_now {
            ada_active = true;
            if !ada_triggered && daily_ada_rate > 0.0 {
                let ster_atten = (1.0 - 0.55 * steroid_at(t_eval)).clamp(0.30, 1.0);
                let lam_ada = daily_ada_rate * ster_atten * dt;
                if rng.next_poisson(lam_ada) > 0 {
                    ada_triggered = true;
                    ada_onset_day = Some(round3(t_next));
                }
            }
        }
    }

    // ==================== DOMAIN 7: MECHANISTIC LIFESPAN MORTALITY & LIFE COURSE ====================
    // Strictly active ONLY when `ctx.life_course_enabled == true` (zero overhead & exact legacy
    // JSON parity when false!).
    let mut spontaneous_cancer_occurred = prior_spont.is_some();
    let (life_course_json_opt, saved_life_course_state) = if ctx.life_course_enabled {
        let mut lc_alive = alive_at_start;
        let mut death_age_years = ctx
            .initial_life_course
            .as_ref()
            .and_then(|lc| lc.death_age_years);
        let mut death_day = ctx.initial_life_course.as_ref().and_then(|lc| lc.death_day);
        let mut cause_of_death = ctx
            .initial_life_course
            .as_ref()
            .and_then(|lc| lc.cause_of_death.clone());
        let mut cause_category = ctx
            .initial_life_course
            .as_ref()
            .and_then(|lc| lc.cause_category.clone());
        let mut active_spont = prior_spont.clone();
        let mut menopause_recorded = ctx
            .initial_life_course
            .as_ref()
            .map(|lc| lc.menopause_recorded)
            .unwrap_or(false);
        let mut timeline_events: Vec<SavedTimelineEvent> = ctx
            .initial_life_course
            .as_ref()
            .map(|lc| lc.timeline_events.clone())
            .unwrap_or_default();

        let fmp_age = if !ctx.is_male {
            Some(ctx.fmp_age_years.unwrap_or(51.0).clamp(40.0, 60.0))
        } else {
            None
        };
        let end_age_if_alive = (ctx.age_origin_years
            + (offset + horizon) / 365.25)
            .clamp(18.0, 100.0);

        if lc_alive {
            let cancer_label_active = eff_cid_opt.map(cancer_label_for_id).unwrap_or("Malignant neoplasm");
            let h0_gomp = if ctx.is_male { 0.00042 } else { 0.00027 };
            let gamma_gomp = 0.094_f64;

            let mut death_step_opt: Option<u64> = None;
            let mut spont_committed_in_loop = active_spont.is_some();

            // Keep competing mortality and its triggering rupture on the
            // same absolute day, including a terminal replay after a save.
            for step_idx in 0..completed_days {
                let global_step_idx = ctx.day_offset.saturating_add(step_idx);
                let t_start = if calendar_pm { global_step_idx as f64 } else { offset + step_idx as f64 };
                let dt = if calendar_pm || step_idx < full_days { 1.0 } else { rem_dt };
                let t_next = t_start + dt;
                let t_eval = t_start + 0.5 * dt;
                let a_prev = (ctx.age_origin_years + t_start / 365.25).clamp(18.0, 100.0);
                let a_eval = (ctx.age_origin_years + t_eval / 365.25).clamp(18.0, 100.0);
                let a_next = (ctx.age_origin_years + t_next / 365.25).clamp(18.0, 100.0);

                // Record female menopause milestone when age crosses FMP while alive
                if let Some(fmp) = fmp_age {
                    if !menopause_recorded && a_prev < fmp && a_next >= fmp {
                        menopause_recorded = true;
                        let fmp_day = ((fmp - ctx.age_origin_years) * 365.25).max(0.0);
                        timeline_events.push(SavedTimelineEvent {
                            age_years: round3(fmp),
                            day: round3(fmp_day),
                            kind: "menopause".to_owned(),
                            summary: "Menopausal transition".to_owned(),
                        });
                    }
                }

                // Commit newly emerged spontaneous cancer on its exact onset day while alive
                if !spont_committed_in_loop {
                    if let Some((onset_s, ref sc, _)) = newly_emerged_spont {
                        if step_idx == onset_s {
                            spont_committed_in_loop = true;
                            active_spont = Some(sc.clone());
                            timeline_events.push(SavedTimelineEvent {
                                age_years: sc.onset_age_years,
                                day: sc.onset_day,
                                kind: "spontaneous_cancer".to_owned(),
                                summary: format!("Spontaneous {} emerged", sc.cancer_label),
                            });
                        }
                    }
                }

                // Record acute non-fatal/fatal events on their exact day
                if plaque_event_step == Some(step_idx) {
                    timeline_events.push(SavedTimelineEvent {
                        age_years: round3(a_next),
                        day: round3(t_next),
                        kind: "plaque_rupture".to_owned(),
                        summary: format!(
                            "Acute plaque rupture ({})",
                            plaque_territory.unwrap_or("coronary")
                        ),
                    });
                }
                if tdp_event_step == Some(step_idx) {
                    timeline_events.push(SavedTimelineEvent {
                        age_years: round3(a_next),
                        day: round3(t_next),
                        kind: "torsades_tdp".to_owned(),
                        summary: "Torsades de Pointes ventricular arrhythmia".to_owned(),
                    });
                }
                if vte_event_step == Some(step_idx) {
                    timeline_events.push(SavedTimelineEvent {
                        age_years: round3(a_next),
                        day: round3(t_next),
                        kind: "vte_pe".to_owned(),
                        summary: "Acute venous thromboembolism / pulmonary embolism".to_owned(),
                    });
                }

                // Evaluate isolated mortality draw for `global_step_idx`
                let mut rng = SplitMix64::from_day(ctx.seed, TAG_MORTALITY, global_step_idx);

                // 1. Acute catastrophic event case-fatality on exact event day
                if plaque_event_step == Some(step_idx) {
                    let p_fat = (0.28 + 0.14 * ((a_eval - 55.0) / 35.0).clamp(0.0, 1.0)).clamp(0.20, 0.55);
                    if rng.next_f64() < p_fat {
                        lc_alive = false;
                        death_step_opt = Some(step_idx);
                        death_age_years = Some(round3(a_next));
                        death_day = Some(t_next);
                        cause_of_death = Some("Acute myocardial infarction (plaque rupture)".to_owned());
                        cause_category = Some("acute_cardiovascular".to_owned());
                    }
                }
                if lc_alive && tdp_event_step == Some(step_idx) && rng.next_f64() < 0.35 {
                    lc_alive = false;
                    death_step_opt = Some(step_idx);
                    death_age_years = Some(round3(a_next));
                    death_day = Some(t_next);
                    cause_of_death = Some("Fatal ventricular arrhythmia (Torsades de Pointes)".to_owned());
                    cause_category = Some("acute_arrhythmia".to_owned());
                }
                if lc_alive && vte_event_step == Some(step_idx) && rng.next_f64() < 0.25 {
                    lc_alive = false;
                    death_step_opt = Some(step_idx);
                    death_age_years = Some(round3(a_next));
                    death_day = Some(t_next);
                    cause_of_death = Some("Massive pulmonary embolism (VTE/PE)".to_owned());
                    cause_category = Some("acute_thromboembolism".to_owned());
                }
                if lc_alive && sepsis_active && !bacterial_cleared && terminal_bacterial_load > 2500 && step_idx >= 10 && step_idx < 30 {
                    let p_sep = 1.0 - (-0.08 * dt).exp();
                    if rng.next_f64() < p_sep {
                        lc_alive = false;
                        death_step_opt = Some(step_idx);
                        death_age_years = Some(round3(a_next));
                        death_day = Some(t_next);
                        cause_of_death = Some("Refractory septic shock".to_owned());
                        cause_category = Some("acute_sepsis".to_owned());
                    }
                }

                let injury = injury_at(step_idx);
                let lv_s = injury.lv.clamp(0.0, 1.0);
                let alv_s = injury.alveolar.clamp(0.0, 1.0);
                let neph_s = injury.nephron.clamp(0.0, 1.0);
                let liv_s = injury.liver.clamp(0.0, 1.0);
                let scar_mult = 1.0 + 2.2 * lv_s + 1.8 * alv_s + 1.5 * neph_s + 2.0 * liv_s;
                let sen_mult = 1.0 + 0.85 * injury.senescence.clamp(0.0, 1.0);
                let dominant_frailty_cause = || -> (&'static str, &'static str) {
                    let mut best = (0.249_f64, "Multi-organ senescent frailty / cardiopulmonary arrest");
                    if lv_s > best.0 {
                        best = (lv_s, "End-stage ischaemic heart failure");
                    }
                    if alv_s > best.0 {
                        best = (alv_s, "End-stage COPD / respiratory failure");
                    }
                    if liv_s > best.0 {
                        best = (liv_s, "End-stage cirrhosis / hepatic failure");
                    }
                    if neph_s > best.0 {
                        best = (neph_s, "End-stage renal failure");
                    }
                    (best.1, "senescent_frailty")
                };

                // 2. Competing continuous daily hazards: fatal malignancy + Gompertz-Makeham frailty/vascular
                if lc_alive {
                    let (b_t, awake_met_t) = daily_cancer_load
                        .get(step_idx as usize)
                        .copied()
                        .unwrap_or((0.0, 0));
                    let lam_cancer = if b_t >= 0.72 || awake_met_t >= 400_000 {
                        let ex_load = ((b_t - 0.72).max(0.0) / 0.28).clamp(0.0, 1.0)
                            + ((awake_met_t as f64) / 800_000.0).clamp(0.0, 1.5);
                        (0.0028 + 0.0045 * ex_load) * dt
                    } else {
                        0.0
                    };

                    let active_smk_days = if ctx.active_smoker {
                        let stop = ctx.quit_day.unwrap_or(f64::INFINITY);
                        (t_eval - offset).min(stop).max(0.0)
                    } else {
                        0.0
                    };
                    let py_t = ctx.smoking_pack_years.max(0.0) + active_smk_days / 365.0;
                    let smk_active_now = ctx.active_smoker
                        && t_eval - offset < ctx.quit_day.unwrap_or(f64::INFINITY);
                    let smk_mort_mult = 1.0
                        + 0.72 * (1.0 - (-py_t / 30.0).exp())
                        + if smk_active_now { 0.28 } else { 0.0 };
                    let gfr_r = ageing_senescence::gfr_rel_ratio(a_eval, ctx.is_male);
                    let organ_age_mult = 1.0 + 0.40 * (1.0 - gfr_r).max(0.0);

                    let h_gomp_yr = h0_gomp
                        * (gamma_gomp * (a_eval - 30.0)).exp()
                        * sen_mult
                        * smk_mort_mult
                        * scar_mult
                        * organ_age_mult;
                    let lam_gomp = (h_gomp_yr / 365.25) * dt;
                    let vasc_share = 0.22 * ((a_eval - 50.0).clamp(0.0, 20.0) / 20.0);
                    let lam_vasc = lam_gomp * vasc_share;
                    let lam_frailty = lam_gomp - lam_vasc;
                    let lam_total = lam_cancer + lam_vasc + lam_frailty;

                    if lam_total > 0.0 && rng.next_f64() < (1.0 - (-lam_total).exp()) {
                        let u_cause = rng.next_f64() * lam_total;
                        let (cod, cat_str) = if u_cause < lam_cancer {
                            (
                                format!("Malignant neoplasm ({cancer_label_active}, metastatic/advanced)"),
                                "malignancy".to_owned(),
                            )
                        } else if u_cause < lam_cancer + lam_vasc {
                            (
                                "Acute cardiovascular / cerebrovascular event".to_owned(),
                                "acute_cardiovascular".to_owned(),
                            )
                        } else {
                            let (f_cod, f_cat) = dominant_frailty_cause();
                            (f_cod.to_owned(), f_cat.to_owned())
                        };
                        lc_alive = false;
                        death_step_opt = Some(step_idx);
                        death_age_years = Some(round3(a_next));
                        death_day = Some(t_next);
                        cause_of_death = Some(cod);
                        cause_category = Some(cat_str);
                    }
                }

                if !lc_alive {
                    timeline_events.push(SavedTimelineEvent {
                        age_years: death_age_years.unwrap_or(round3(a_next)),
                        day: death_day.unwrap_or(round3(t_next)),
                        kind: "death".to_owned(),
                        summary: format!(
                            "Deceased: {}",
                            cause_of_death.as_deref().unwrap_or("unspecified")
                        ),
                    });
                    break;
                }
            }

            // If person died BEFORE a pre-scanned spontaneous cancer onset step, discard post-mortem cancer!
            if let (Some(d_step), Some((onset_s, _, _))) = (death_step_opt, &newly_emerged_spont) {
                if d_step < *onset_s {
                    active_spont = None;
                    cancer_json = json!({
                        "active": false,
                        "cancer_id": Value::Null,
                        "solid": false,
                        "total_cells": 0,
                        "burden_fraction": 0.0,
                        "primary_extinct": false,
                        "disease_free_extinct": false,
                        "stochastic_extinct": false,
                        "total_viable_metastatic_cells": 0,
                        "has_viable_metastatic_disease": false,
                        "relapsed": false,
                        "relapse_day": Value::Null,
                        "shannon_diversity_01": 0.0,
                        "clones": [],
                        "clone_events": [],
                        "resistant_fraction": 0.0,
                        "immune_escape_fraction": 0.0,
                        "emt_fraction": 0.0,
                    });
                    met_json = json!({
                        "active": false,
                        "dissemination_mode": "inactive",
                        "total_seeded_organs": 0,
                        "total_viable_metastatic_cells": 0,
                        "has_viable_metastatic_disease": false,
                        "sites": [],
                    });
                    cancer_burden_fraction = 0.0;
                    primary_extinct = false;
                    disease_free_extinct = false;
                    total_viable_met_cells = 0;
                    has_viable_met = false;
                    relapsed = false;
                    relapse_day = None;
                    dominant_escape_clone = None;
                    resistant_fraction = 0.0;
                    immune_escape_fraction = 0.0;
                    emt_fraction = 0.0;
                    shannon_diversity_01 = 0.0;
                    total_seeded_organs = 0;
                    earliest_met_awakened_day = None;
                    seeded_met_sites.clear();
                    resolved_primary_organ = None;
                    saved_cancer_state = None;
                }
            }
        }

        spontaneous_cancer_occurred = active_spont.is_some();
        let current_age_out = if lc_alive {
            round3(end_age_if_alive)
        } else {
            death_age_years.unwrap_or_else(|| {
                ctx.initial_life_course
                    .as_ref()
                    .map(|lc| lc.current_age_years)
                    .unwrap_or(round3(end_age_if_alive))
            })
        };

        let spont_json = if let Some(ref sc) = active_spont {
            json!({
                "occurred": true,
                "onset_age_years": sc.onset_age_years,
                "onset_day": sc.onset_day,
                "cancer_id": sc.cancer_id,
                "cancer_label": sc.cancer_label,
                "primary_organ": sc.primary_organ,
            })
        } else {
            json!({
                "occurred": false,
                "onset_age_years": Value::Null,
                "onset_day": Value::Null,
                "cancer_id": Value::Null,
                "cancer_label": Value::Null,
                "primary_organ": Value::Null,
            })
        };

        let lc_json = json!({
            "alive": lc_alive,
            "current_age_years": current_age_out,
            "death_age_years": death_age_years,
            "death_day": death_day,
            "cause_of_death": cause_of_death,
            "cause_category": cause_category,
            "heartbeat_active": lc_alive,
            "spontaneous_cancer": spont_json,
            "timeline_events": timeline_events,
        });
        let lc_saved = SavedLifeCourseState {
            alive: lc_alive,
            current_age_years: current_age_out,
            death_age_years,
            death_day,
            cause_of_death,
            cause_category,
            spontaneous_cancer: active_spont,
            menopause_recorded,
            timeline_events,
        };
        (Some(lc_json), Some(lc_saved))
    } else {
        (None, None)
    };

    let final_cancer_active = cancer_json["active"].as_bool().unwrap_or(false);

    // Earliest composite event day for Kaplan-Meier EFS in cohort mode
    let mut earliest_event_day: Option<f64> = None;
    for cand in [
        relapse_day,
        earliest_met_awakened_day,
        plaque_event_day,
        tdp_event_day,
        vte_event_day,
    ]
    .into_iter()
    .flatten()
    {
        earliest_event_day = Some(earliest_event_day.map_or(cand, |cur| cur.min(cand)));
    }

    let mut json = json!({
        "seed": ctx.seed,
        "cancer_evolution": cancer_json,
        "metastatic_seeding": met_json,
        "acute_events": {
            "plaque_rupture": {
                "hazard_active": plaque_hazard_active,
                "occurred": plaque_occurred,
                "event_day": plaque_event_day,
                "territory": plaque_territory,
            },
            "torsades_tdp": {
                "hazard_active": tdp_hazard_active,
                "occurred": tdp_occurred,
                "event_day": tdp_event_day,
                "qtc_ms": round3(end_qtc_ms),
            },
            "vte_pe": {
                "hazard_active": vte_hazard_active,
                "occurred": vte_occurred,
                "event_day": vte_event_day,
            },
        },
        "ms_relapses": {
            "active": ms.active,
            "total_flares": ms.days.len(),
            "relapse_days": ms.days,
            "cumulative_relapse_burden": round4(ms.burden),
        },
        "infection_and_ada": {
            "sepsis_active": sepsis_active,
            "bacterial_cleared": bacterial_cleared,
            "terminal_bacterial_load": terminal_bacterial_load,
            "peak_bacterial_load": peak_bacterial_load,
            "amr_emerged": amr_emerged,
            "amr_emerged_day": amr_emerged_day,
            "ada_active": ada_active,
            "ada_triggered": ada_triggered,
            "ada_onset_day": ada_onset_day,
        },
        "pmids": STOCHASTIC_BIOLOGY_PMIDS,
        "role": "illustrative_mechanistic_stochastic_biology_model",
    });
    if let Some(lc_j) = life_course_json_opt {
        if let Some(obj) = json.as_object_mut() {
            obj.insert("life_course".into(), lc_j);
        }
    }

    if let Some(start) = ms.history_from_us {
        json["ms_relapses"]["history_from_us"] = json!(start);
    }
    let summary = StochasticSummary {
        partial_tumour,
        selected_mixture: if final_cancer_active {
            selected_mixture
        } else {
            None
        },
        plaque_vulnerability,
        pending_plaque,
        cancer_active: final_cancer_active,
        cancer_primary_organ: resolved_primary_organ,
        cancer_burden_fraction,
        spontaneous_cancer_occurred,
        primary_extinct,
        disease_free_extinct,
        stochastic_extinct: disease_free_extinct,
        total_viable_metastatic_cells: total_viable_met_cells,
        has_viable_metastatic_disease: has_viable_met,
        relapsed,
        relapse_day,
        dominant_escape_clone,
        resistant_fraction,
        immune_escape_fraction,
        emt_fraction,
        shannon_diversity_01,
        total_seeded_organs,
        earliest_met_awakened_day,
        seeded_met_sites,
        plaque_rupture_occurred: plaque_occurred,
        plaque_rupture_day: plaque_event_day,
        tdp_occurred,
        tdp_day: tdp_event_day,
        vte_occurred,
        vte_day: vte_event_day,
        ms_total_flares: ms.days.len(),
        earliest_event_day,
        saved_cancer_state,
        saved_life_course_state,
        json,
    };
    (summary, ms.history)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn healthy_ctx(seed: u64, is_male: bool, horizon_days: f64) -> StochasticContext {
        StochasticContext {
            spatial_growth:vec![],
            regulation: None,
            partial_tumour: None,
            seed,
            is_male,
            horizon_days,
            cancer_id: None,
            cancer_primary_organ: None,
            cancer_solid: false,
            cancer_stage: None,
            day_offset: 0,
            day_fraction: 0.0,
            is_continuation: false,
            daily_injury: Vec::new(),
            prior_plaque_vulnerability: None,
            pending_plaque: None,
            prior_vascular_event: false,
            initial_cancer_state: None,
            ddr_loss_score: 0.0,
            smoking_pack_years: 0.0,
            active_smoker: false,
            quit_day: None,
            pm25_ug_m3: 0.0,
            pm25_series: None,
            chronic_hypertension_mmhg: 120.0,
            chronic_hyperglycemia_mmol_l: 5.0,
            mi_onset_days: Vec::new(),
            stroke_onset_days: Vec::new(),
            herg_block_fraction: 0.0,
            serum_potassium_meq_l: None,
            baseline_egfr_scale: 1.0,
            vte_prothrombotic_drive: 0.0,
            doac_anticoag_active: false,
            ms_relapse_activity: 0.0,
            bacterial_sepsis_inoculum: 0.0,
            sepsis_antibiotic_start_day: None,
            humoral_mab_nmol_day0: 0.0,
            custom_biologic_exposure_day0: 0.0,
            steroid_immunosuppression: 0.0,
            steroid_start_day: 0.0,
            drugs: Vec::new(),
            life_course_enabled: false,
            age_origin_years: 35.0,
            uv_photoaging_index: 0.0,
            senescent_excess_01: 0.0,
            lv_scar_floor: 0.0,
            alveolar_loss_floor: 0.0,
            nephron_loss_floor: 0.0,
            liver_scar_floor: 0.0,
            fmp_age_years: None,
            initial_life_course: None,
        }
    }

    #[test]
    fn ms_day_closes_once_across_midpoint_and_microsecond_cuts() {
        let mut c = healthy_ctx(2033, false, 45.);
        // Same as the public multiple_sclerosis preset plus unit input.
        c.ms_relapse_activity = 0.65 + 1.;
        let run = |ctx: &StochasticContext, a, b, prior| {
            let mut local = ctx.clone();
            local.horizon_days = (b - a) as f64 / DAY_US as f64;
            let clock = Interval { start_us: a, duration_us: b - a };
            let (s, history) = evaluate_interval(&local, clock, prior);
            (s.json["ms_relapses"].clone(), history)
        };
        let end = 45 * DAY_US;
        let noon = end - DAY_US / 2;
        let (full, _) = run(&c, 0, end, None);
        assert_eq!(full["relapse_days"], json!([45.0]));
        let mut changed = c.clone();
        changed.steroid_immunosuppression = 1.;
        changed.steroid_start_day = 44.5;
        assert_eq!(run(&changed, 0, end, None).0["total_flares"], 0);
        for cut in [noon - 1, noon, noon + 1, end - 1] {
            let (left, saved) = run(&c, 0, cut, None);
            assert_eq!(left["total_flares"], 0);
            let wire = serde_json::to_string(&saved).unwrap();
            let restored: MsHistory = serde_json::from_str(&wire).unwrap();
            restored.validate(cut, true).unwrap();
            assert!(restored.validate(cut + 1, true).is_err());
            assert!(restored.validate(cut, false).is_err());
            let (read, same) = run(&changed, cut, cut, Some(restored));
            assert_eq!(read["total_flares"], 0);
            assert_eq!(serde_json::to_string(&same).unwrap(), wire);
            let (right, _) = run(&c, cut, end, same);
            assert_eq!(right["cumulative_relapse_burden"], full["cumulative_relapse_burden"]);
            assert_eq!(right["relapse_days"], json!([(end - cut) as f64 / DAY_US as f64]));
            assert_eq!(run(&changed, cut, end, same).0["total_flares"], u64::from(cut > noon));
        }
    }

    #[test]
    fn tumour_zero_read_keeps_matching_anchor_without_replaying_it() {
        for male in [false, true] {
            let mut c = healthy_ctx(42, male, 60. * 0.137123);
            c.cancer_id = Some("cancer_luad".into());
            c.regulation = crate::functional_regulation::Course::new(
                c.cancer_id.as_deref(), None, None, std::iter::empty(),
            ).unwrap();
            let saved = evaluate_stochastic_biology(&c);
            assert!(saved.partial_tumour.is_some());
            c.day_offset = c.horizon_days.floor() as u64;
            c.day_fraction = c.horizon_days.fract();
            c.horizon_days = 0.;
            c.is_continuation = true;
            c.initial_cancer_state = saved.saved_cancer_state;
            c.partial_tumour = saved.partial_tumour;
            c.regulation = crate::functional_regulation::Course::new(
                c.cancer_id.as_deref(), None, saved.selected_mixture, std::iter::empty(),
            ).unwrap();
            let read = evaluate_stochastic_biology(&c);
            assert_eq!(read.partial_tumour, c.partial_tumour);
            assert_eq!(read.saved_cancer_state, c.initial_cancer_state);
            let tumour = &read.json["cancer_evolution"];
            assert_eq!(tumour["episode_ledger"]["replayed_prefix_days"], 0.);
            assert_eq!(tumour["clone_events"], json!([]));
            c.seed += 1;
            assert!(evaluate_stochastic_biology(&c).partial_tumour.is_none());
        }
    }

    #[test]
    fn healthy_baseline_100_seeds_zero_spurious_events() {
        for is_male in [false, true] {
            for s in 1u64..=100 {
                let out = evaluate_stochastic_biology(&healthy_ctx(s, is_male, 730.0));
                assert!(!out.cancer_active);
                assert!(!out.plaque_rupture_occurred);
                assert!(!out.tdp_occurred);
                assert!(!out.vte_occurred);
                assert_eq!(out.ms_total_flares, 0);
                assert_eq!(out.json["infection_and_ada"]["sepsis_active"], false);
                assert_eq!(out.json["infection_and_ada"]["amr_emerged"], false);
                assert_eq!(out.json["infection_and_ada"]["ada_triggered"], false);
            }
        }
    }

    #[test]
    fn prefix_causality_mi_steroid_and_domain_isolation_exact() {
        let mut c180 = healthy_ctx(20261213, false, 180.0);
        c180.cancer_id = Some("cancer_luad".to_owned());
        c180.cancer_primary_organ = Some("lungs".to_owned());
        c180.cancer_solid = true;
        c180.ddr_loss_score = 0.6;
        c180.drugs = vec![ScheduledDrugSpec {
            id: "osimertinib".to_owned(),
            dose_scale: 1.0,
            start_day: 0.0,
            is_biologic: false,
        }];
        let mut c730 = c180.clone();
        c730.horizon_days = 730.0;

        let r180 = evaluate_stochastic_biology(&c180);
        let r730 = evaluate_stochastic_biology(&c730);
        let ev180: Vec<Value> = r180.json["cancer_evolution"]["clone_events"]
            .as_array()
            .unwrap()
            .clone();
        let ev730_prefix: Vec<Value> = r730.json["cancer_evolution"]["clone_events"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|e| e["day"].as_f64().unwrap_or(9999.0) <= 180.0)
            .cloned()
            .collect();
        assert_eq!(ev180, ev730_prefix);

        // Day-500 MI must produce ZERO plaque rupture before day 500!
        for s in 1u64..=100 {
            let mut m = healthy_ctx(s, false, 180.0);
            m.mi_onset_days = vec![500.0];
            let r = evaluate_stochastic_biology(&m);
            assert!(!r.plaque_rupture_occurred, "seed {s} leaked day-500 MI into day <= 180");
        }

        // Day-30 steroid must produce bit-identical MS & ADA through day 29!
        let mut ms_a = healthy_ctx(19, false, 29.0);
        ms_a.ms_relapse_activity = 1.0;
        ms_a.humoral_mab_nmol_day0 = 100.0;
        let mut ms_b = ms_a.clone();
        ms_b.steroid_immunosuppression = 0.8;
        ms_b.steroid_start_day = 30.0;
        assert_eq!(
            evaluate_stochastic_biology(&ms_a).json,
            evaluate_stochastic_biology(&ms_b).json
        );
    }

    #[test]
    fn gbm_zero_extracranial_and_female_prostate_excluded() {
        for s in 1u64..=100 {
            let mut g = healthy_ctx(s, true, 730.0);
            g.cancer_id = Some("cancer_gbm".to_owned());
            g.cancer_primary_organ = Some("brain".to_owned());
            g.cancer_solid = true;
            g.ddr_loss_score = 0.7;
            let out = evaluate_stochastic_biology(&g);
            assert_eq!(out.total_seeded_organs, 0);
            assert!(out.seeded_met_sites.is_empty());
        }
        let mut fp = healthy_ctx(42, false, 730.0);
        fp.cancer_id = Some("cancer_prostate".to_owned());
        fp.cancer_primary_organ = Some("prostate".to_owned());
        fp.cancer_solid = true;
        let out_fp = evaluate_stochastic_biology(&fp);
        assert!(!out_fp.cancer_active);
        assert_eq!(out_fp.total_seeded_organs, 0);
    }

    #[test]
    fn life_course_n200_calibration_sex_gating_causality_and_dead_stays_dead() {
        let run_full_life = |seed: u64, is_male: bool, smoke_py: f64, uv: f64| -> (f64, bool, Option<String>, Option<f64>, Option<String>) {
            let mut lc_state = None;
            let mut cs_state = None;
            let mut day_offset = 0u64;
            let chunks: [f64; 8] = [3650.0, 3650.0, 3650.0, 3650.0, 3650.0, 3650.0, 3650.0, 1843.0];
            let mut last_out = None;
            for &h in &chunks {
                let mut c = healthy_ctx(seed, is_male, h);
                c.life_course_enabled = true;
                c.age_origin_years = 25.0;
                c.day_offset = day_offset;
                c.smoking_pack_years = smoke_py;
                c.uv_photoaging_index = uv;
                c.initial_life_course = lc_state.clone();
                c.initial_cancer_state = cs_state.clone();
                let out = evaluate_stochastic_biology(&c);
                lc_state = out.saved_life_course_state.clone();
                cs_state = out.saved_cancer_state.clone().or(cs_state);
                day_offset += h.round() as u64;
                last_out = Some(out);
            }
            let out = last_out.unwrap();
            let lc = &out.json["life_course"];
            let alive = lc["alive"].as_bool().unwrap();
            let death_age = lc["death_age_years"].as_f64().unwrap_or(100.0);
            let cause_cat = lc["cause_category"].as_str().map(|s| s.to_owned());
            let sc = &lc["spontaneous_cancer"];
            let sc_id = if sc["occurred"].as_bool().unwrap_or(false) {
                sc["cancer_id"].as_str().map(|s| s.to_owned())
            } else {
                None
            };
            let sc_age = if sc["occurred"].as_bool().unwrap_or(false) {
                sc["onset_age_years"].as_f64()
            } else {
                None
            };
            (death_age, alive, cause_cat, sc_age, sc_id)
        };

        let median = |vals: &mut [f64]| -> f64 {
            vals.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let n = vals.len();
            if n % 2 == 1 {
                vals[n / 2]
            } else {
                0.5 * (vals[n / 2 - 1] + vals[n / 2])
            }
        };

        let n = 200usize;
        let mut f_ages = Vec::with_capacity(n);
        let mut m_ages = Vec::with_capacity(n);
        let mut f_smk_ages = Vec::with_capacity(n);
        let mut m_smk_ages = Vec::with_capacity(n);
        let mut f_c85 = 0usize;
        let mut m_c85 = 0usize;
        let mut f_c40 = 0usize;
        let mut m_c40 = 0usize;
        let mut f_luad = 0usize;
        let mut f_smk_luad = 0usize;
        let mut f_mel = 0usize;
        let mut f_uv_mel = 0usize;
        let mut f_uv_luad = 0usize;
        let mut cause_counts: BTreeMap<String, usize> = BTreeMap::new();

        for i in 1..=(n as u64) {
            let seed = 1000 + i * 7919;
            let (fa, _, fcat, f_sc_age, f_sc_id) = run_full_life(seed, false, 0.0, 0.0);
            f_ages.push(fa);
            if let Some(c) = fcat {
                *cause_counts.entry(c).or_insert(0) += 1;
            }
            if let Some(id) = f_sc_id.as_deref() {
                assert_ne!(id, "cancer_prostate", "female must NEVER get prostate cancer");
                if f_sc_age.unwrap_or(999.0) <= 85.0 {
                    f_c85 += 1;
                }
                if f_sc_age.unwrap_or(999.0) < 40.0 {
                    f_c40 += 1;
                }
                if id == "cancer_luad" {
                    f_luad += 1;
                }
                if id == "cancer_melanoma" {
                    f_mel += 1;
                }
            }

            let (ma, _, mcat, m_sc_age, m_sc_id) = run_full_life(seed, true, 0.0, 0.0);
            m_ages.push(ma);
            if let Some(c) = mcat {
                *cause_counts.entry(c).or_insert(0) += 1;
            }
            if let Some(id) = m_sc_id.as_deref() {
                assert!(
                    !matches!(id, "cancer_luminal" | "cancer_her2" | "cancer_tnbc"),
                    "male must NEVER get breast cancer ({id})"
                );
                if m_sc_age.unwrap_or(999.0) <= 85.0 {
                    m_c85 += 1;
                }
                if m_sc_age.unwrap_or(999.0) < 40.0 {
                    m_c40 += 1;
                }
            }

            let (fsa, _, _, _, fs_id) = run_full_life(seed, false, 40.0, 0.0);
            f_smk_ages.push(fsa);
            if fs_id.as_deref() == Some("cancer_luad") {
                f_smk_luad += 1;
            }
            let (msa, _, _, _, _) = run_full_life(seed, true, 40.0, 0.0);
            m_smk_ages.push(msa);

            let (_, _, _, _, uv_id) = run_full_life(seed, false, 0.0, 1.0);
            if uv_id.as_deref() == Some("cancer_melanoma") {
                f_uv_mel += 1;
            }
            if uv_id.as_deref() == Some("cancer_luad") {
                f_uv_luad += 1;
            }
        }

        let med_f = median(&mut f_ages);
        let med_m = median(&mut m_ages);
        let med_f_smk = median(&mut f_smk_ages);
        let med_m_smk = median(&mut m_smk_ages);
        eprintln!(
            "CALIBRATION N={n}: med_F={med_f:.2}y med_M={med_m:.2}y | smk40 med_F={med_f_smk:.2}y (-{:.2}y) med_M={med_m_smk:.2}y (-{:.2}y) | c85 F={:.1}% M={:.1}% | c40 F={:.1}% M={:.1}% | LUAD {f_luad}->{f_smk_luad} | MEL {f_mel}->UV {f_uv_mel} (UV LUAD={f_uv_luad}) | causes={cause_counts:?}",
            med_f - med_f_smk,
            med_m - med_m_smk,
            100.0 * f_c85 as f64 / n as f64,
            100.0 * m_c85 as f64 / n as f64,
            100.0 * f_c40 as f64 / n as f64,
            100.0 * m_c40 as f64 / n as f64,
        );

        assert!((81.0..=86.5).contains(&med_f), "female median {med_f:.2} outside 81-86.5");
        assert!((77.0..=83.0).contains(&med_m), "male median {med_m:.2} outside 77-83");
        assert!(med_f > med_m, "female median {med_f:.2} must exceed male {med_m:.2}");
        assert!(med_f - med_f_smk >= 5.0, "female 40-py smoker shift {:.2} < 5y", med_f - med_f_smk);
        assert!(med_m - med_m_smk >= 5.0, "male 40-py smoker shift {:.2} < 5y", med_m - med_m_smk);
        assert!((0.25..=0.48).contains(&(f_c85 as f64 / n as f64)), "female c85={f_c85}/{n}");
        assert!((0.25..=0.48).contains(&(m_c85 as f64 / n as f64)), "male c85={m_c85}/{n}");
        assert!((f_c40 as f64 / n as f64) < 0.05, "female c40={f_c40}/{n} >= 5%");
        assert!((m_c40 as f64 / n as f64) < 0.05, "male c40={m_c40}/{n} >= 5%");
        assert!(f_smk_luad > f_luad * 2, "smoking must raise LUAD ({f_luad} -> {f_smk_luad})");
        assert!(f_uv_mel > f_mel * 2, "UV must raise melanoma ({f_mel} -> {f_uv_mel})");
        assert!(f_uv_luad <= f_luad + 3, "UV must NOT raise LUAD ({f_luad} -> {f_uv_luad})");
        assert!(cause_counts.get("malignancy").copied().unwrap_or(0) >= 20);
        assert!(cause_counts.get("acute_cardiovascular").copied().unwrap_or(0) >= 20);
        assert!(cause_counts.get("senescent_frailty").copied().unwrap_or(0) >= 20);
    }
}
