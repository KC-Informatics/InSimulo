//! Deterministic clonal evolution, post-treatment MRD nadir/relapse, and organ-specific
//! metastatic tropism engine (pure Rust, zero RNG, zero external runtime APIs).
//!
//! Model structure (assumed two-hit threshold resistance model):
//! - Clipped linear R1 seeding, threshold-gated R2 seeding/conversion, and assumed independent
//!   per-drug kill assignments scaling continuously to 0 as `dose_scale -> 0` (NOT a general mu^2
//!   suppression law; all kinetic constants are illustrative model assumptions).
//!
//! Conceptual evolutionary & clinical context (all PMIDs verified live via NCBI PubMed XML):
//! - Bozic et al. 2013 eLife (PMID 23805382): conceptual evolutionary background on targeted monotherapy vs combination.
//! - Diaz et al. 2012 Nature (PMID 22722843): conceptual background on pre-existing resistant subclones.
//! - Goldie & Coldman 1979 (PMID 526911): conceptual mutation-vs-burden background.
//! - Tomasetti & Vogelstein 2015 Science (PMID 25554788): somatic division/mutation context.
//! - Disibio & French 2008 (PMID 18517275), Hess et al. 2006 (PMID 16518827),
//!   Budczies et al. 2015 (PMID 25402435), Riihimaki et al. 2016 (PMID 27416752),
//!   Massague & Obenauf 2016 (PMID 26791720), Obenauf & Massague 2015 (PMID 28741564).
//!
//! Scope: Exploratory assumed two-hit threshold model and relative organ tropism —
//! NOT patient-specific prognosis, survival prediction, or clinical dosing guidance.

use crate::pk_barrier;
use crate::tissue_microenv as tme;
use serde::Deserialize;
use serde_json::{json, Value};
use std::collections::BTreeMap;
use std::sync::OnceLock;

const TROPISM_JSON: &str =
    include_str!("../../../../data/routes/research/metastasis_tropism.json");

#[derive(Debug, Clone, Deserialize)]
pub struct TropismSiteSpec {
    pub organ_id: String,
    pub organ_label: String,
    pub tropism_weight: f64,
    pub pmid: String,
}

#[derive(Debug, Clone, Deserialize)]
pub struct ClonalKineticsSpec {
    pub base_growth_per_day: f64,
    pub base_mutation_rate: f64,
    pub resistance_fitness_cost: f64,
    pub resistance_mechanism: String,
    pub resistance_pmids: Vec<String>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct CancerEvolutionSpec {
    pub primary_organ: String,
    pub solid: bool,
    pub extracranial_seeding_scale: f64,
    pub local_recurrence_note: String,
    pub clonal_kinetics: ClonalKineticsSpec,
    pub organ_tropism: Vec<TropismSiteSpec>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct TropismCatalog {
    pub cancers: BTreeMap<String, CancerEvolutionSpec>,
}

static CATALOG: OnceLock<TropismCatalog> = OnceLock::new();

pub fn tropism_catalog() -> &'static TropismCatalog {
    CATALOG.get_or_init(|| {
        serde_json::from_str(TROPISM_JSON).expect("embedded metastasis_tropism.json must be valid")
    })
}

/// Active therapeutic agent descriptor resolved from request drugs + catalog metadata.
#[derive(Debug, Clone)]
pub struct ActiveDrug {
    pub id: String,
    pub is_matched: bool,
    pub potency: f64,
    pub start_day: f64,
    pub tau_onset_days: f64,
}

fn is_immune_checkpoint_agent(id: &str) -> bool {
    matches!(id, "pembrolizumab" | "nivolumab" | "atezolizumab" | "ipilimumab")
}

/// Illustrative pharmacodynamic onset time constants (days) for mid-course therapy addition:
/// - Anti-VEGF / anti-angiogenic vascular normalization & CTC clearance: 10 d (illustrative assumption)
/// - Checkpoint blockade CD8+ T-cell recruitment & reinvigoration: 7 d (illustrative assumption;
///   Tumeh et al. 2014 Nature PMID 25428505 reports qualitative CD8+ proliferation in responding
///   metastatic melanoma, not this 7-day time constant or LUAD trajectory)
/// - Targeted TKIs / cytotoxics / endocrine agents: 4 d (illustrative assumption)
pub fn drug_pd_onset_tau_days(drug_id: &str) -> f64 {
    match drug_id {
        "bevacizumab" | "sunitinib" | "sorafenib" | "belzutifan" => 10.0,
        "pembrolizumab" | "nivolumab" | "atezolizumab" | "ipilimumab" => 7.0,
        _ => 4.0,
    }
}

/// Strictly causal, C0-continuous pharmacodynamic onset ramp in [0, 1]:
/// - `start_day <= 0.0` -> exact `1.0` for all `t >= 0` (100% bit-identical legacy parity)
/// - `t_days <= start_day` -> exact `0.0` (zero future leakage before drug administration)
/// - `t_days > start_day` -> `1 - exp(-(t_days - start_day) / tau_onset_days)`
pub fn drug_onset_factor(t_days: f64, start_day: f64, tau_onset_days: f64) -> f64 {
    if start_day <= 0.0 {
        1.0
    } else if t_days <= start_day {
        0.0
    } else {
        let dt = (t_days - start_day).max(0.0);
        (1.0 - (-dt / tau_onset_days.max(1.0)).exp()).clamp(0.0, 1.0)
    }
}

/// Output bundle attached inside `long_horizon.oncology` plus optional distant-organ impact deltas.
#[derive(Debug, Clone)]
pub struct OncologyEvolutionOutput {
    pub clonal_relapse: Value,
    pub metastatic_tropism: Value,
    pub tissue_microenv: Value,
    /// Distant organ impact contributions (applied ONLY when `horizon_days >= 180.0` so Day-1 is bit-exact).
    pub distant_organ_blends: Vec<(String, f64, String)>,
}

fn round3(x: f64) -> f64 {
    (x * 1000.0).round() / 1000.0
}

fn round4(x: f64) -> f64 {
    (x * 10000.0).round() / 10000.0
}

fn default_custom_spec(organ: &str, solid: bool) -> CancerEvolutionSpec {
    CancerEvolutionSpec {
        primary_organ: organ.to_owned(),
        solid,
        extracranial_seeding_scale: if organ == "brain" { 0.0 } else { 0.90 },
        local_recurrence_note: if organ == "brain" {
            "CNS primary tumour; extracranial systemic dissemination is reported in ~0.4-2% of cases (Burns 2026 PMID 42872786); zero-seeding is an illustrative negative-control scenario."
                .to_owned()
        } else {
            String::new()
        },
        clonal_kinetics: ClonalKineticsSpec {
            base_growth_per_day: 0.0085,
            base_mutation_rate: 3.0e-6,
            resistance_fitness_cost: 0.08,
            resistance_mechanism:
                "Acquired bypass signaling or target-site somatic mutation under selective pressure"
                    .to_owned(),
            resistance_pmids: vec!["23805382".to_owned(), "526911".to_owned()],
        },
        organ_tropism: if organ == "brain" {
            Vec::new()
        } else {
            vec![
                TropismSiteSpec {
                    organ_id: "liver".to_owned(),
                    organ_label: "Liver".to_owned(),
                    tropism_weight: 0.75,
                    pmid: "18517275".to_owned(),
                },
                TropismSiteSpec {
                    organ_id: "lungs".to_owned(),
                    organ_label: "Lungs".to_owned(),
                    tropism_weight: 0.70,
                    pmid: "18517275".to_owned(),
                },
                TropismSiteSpec {
                    organ_id: "bone".to_owned(),
                    organ_label: "Skeleton / Bone".to_owned(),
                    tropism_weight: 0.55,
                    pmid: "16518827".to_owned(),
                },
            ]
        },
    }
}

/// Evaluate deterministic clonal evolution (S, R_single, R_dual), unified native tissue
/// microenvironment (CAFs/ECM/LOX/MMP9-TIMP1, avascular->angiogenic switch, 4 immune evasion
/// shields), and 4-gate organ-specific micrometastatic seeding & re-emergence along `days`.
///
/// Legacy convenience wrapper when all drugs start at Day 0 (`start_day == 0.0`).
#[allow(clippy::too_many_arguments, dead_code)]
pub fn simulate_evolution(
    cancer_id: Option<&str>,
    primary_organ: &str,
    solid: bool,
    horizon_days: f64,
    days: &[f64],
    active_drugs: &[ActiveDrug],
    all_drug_scales: &[(&str, f64)],
    drive: f64,
    x: &impl Fn(&str) -> f64,
) -> OncologyEvolutionOutput {
    let sched: Vec<(&str, f64, f64, f64)> = all_drug_scales
        .iter()
        .map(|&(id, s)| (id, s, 0.0, drug_pd_onset_tau_days(id)))
        .collect();
    let course = crate::functional_regulation::Course::new(
        cancer_id,
        None,
        None,
        sched.iter().map(|&(id, v, start, _)| (id, v, start)),
    )
    .expect("default regional profile");
    simulate_evolution_scheduled(
        course,
        cancer_id,
        primary_organ,
        solid,
        horizon_days,
        days,
        active_drugs,
        &sched,
        drive,
        x,
        &|_, sym| x(sym),
    )
}

// Only owned by an immediate-treatment graph entry. Store the complete
// unrounded RK4 state *before* the horizon-dependent final step, including
// event detectors and the samples already emitted at common grid points.
pub(super) struct Prefix {
    days: Vec<f64>,
    samples: Samples,
    t: f64,
    clones: [f64; 3],
    ms: Vec<f64>,
    mr: Vec<f64>,
    stroma: tme::TissueStromaState,
    drivers: tme::MicroenvDrivers,
    pre_dx: tme::MicroenvDrivers,
    switch: Option<f64>,
    nadir: f64,
    nadir_day: Option<f64>,
    relapse: Option<f64>,
}

#[derive(Clone, Default)]
struct Samples {
    sens_series: Vec<f64>,
    res_series: Vec<f64>,
    tot_series: Vec<f64>,
    site_seeded: Vec<Vec<f64>>,
    site_reemerge: Vec<Vec<f64>>,
    fib_series: Vec<f64>,
    caf_series: Vec<f64>,
    ecm_col_series: Vec<f64>,
    ecm_stiff_series: Vec<f64>,
    bm_series: Vec<f64>,
    vessel_series: Vec<f64>,
    leak_series: Vec<f64>,
    hypoxia_series: Vec<f64>,
    tcell_eff_series: Vec<f64>,
    tcell_inf_series: Vec<f64>,
    evasion_series: Vec<f64>,
    ctc_flux_series: Vec<f64>,
}

/// Time-scheduled clonal evolution & TME ODE supporting strictly causal mid-course drug
/// additions (`start_day > 0`) with smooth exponential pharmacodynamic onset (`tau_onset_days`)
/// while remaining 100% bit-identical to Day-0 runs when all drugs have `start_day == 0.0`.
#[allow(clippy::too_many_arguments)]
pub fn simulate_evolution_scheduled(
    course: Option<crate::functional_regulation::Course>,
    cancer_id: Option<&str>,
    primary_organ: &str,
    solid: bool,
    horizon_days: f64,
    days: &[f64],
    active_drugs: &[ActiveDrug],
    scheduled_drug_scales: &[(&str, f64, f64, f64)],
    drive: f64,
    x_base: &impl Fn(&str) -> f64,
    x_at: &impl Fn(f64, &str) -> f64,
) -> OncologyEvolutionOutput {
    evolve(course, cancer_id, primary_organ, solid, horizon_days, days,
           active_drugs, scheduled_drug_scales, drive, x_base, x_at, None, None)
}

#[allow(clippy::too_many_arguments)]
pub(super) fn evolve(
    course: Option<crate::functional_regulation::Course>,
    cancer_id: Option<&str>,
    primary_organ: &str,
    solid: bool,
    horizon_days: f64,
    days: &[f64],
    active_drugs: &[ActiveDrug],
    scheduled_drug_scales: &[(&str, f64, f64, f64)],
    drive: f64,
    x_base: &impl Fn(&str) -> f64,
    x_at: &impl Fn(f64, &str) -> f64,
    mut prefix: Option<&mut Option<Prefix>>,
    mut prior: Option<&mut Value>,
) -> OncologyEvolutionOutput {
    let cat = tropism_catalog();
    let custom;
    let spec = if let Some(s) = cancer_id.and_then(|id| cat.cancers.get(id)) {
        s
    } else {
        custom = default_custom_spec(primary_organ, solid);
        &custom
    };

    let max_day = days.last().copied().unwrap_or(0.0);
    let has_delayed = active_drugs
        .iter()
        .any(|d| d.start_day > 0.0 && d.start_day < max_day && d.potency > 0.0)
        || scheduled_drug_scales
            .iter()
            .any(|&(_, s, sd, _)| sd > 0.0 && sd < max_day && s > 0.0);
    let min_delayed_start = active_drugs
        .iter()
        .filter(|d| d.start_day > 0.0 && d.potency > 0.0)
        .map(|d| d.start_day)
        .chain(
            scheduled_drug_scales
                .iter()
                .filter(|&&(_, s, sd, _)| sd > 0.0 && s > 0.0)
                .map(|&(_, _, sd, _)| sd),
        )
        .fold(f64::INFINITY, f64::min);

    // 1. Genomic instability multiplier from DNA-damage-response / MMR tumour suppressor loss.
    // All 7 symbols are verified present in data/routes/research/research_graph.json.
    let ddr_weights: [(&str, f64); 7] = [
        ("TP53", 0.34),
        ("BRCA1", 0.24),
        ("BRCA2", 0.16),
        ("MLH1", 0.28),
        ("MSH2", 0.28),
        ("ATM", 0.14),
        ("CHEK2", 0.12),
    ];
    let ddr_loss: f64 = ddr_weights
        .iter()
        .map(|(g, w)| w * (-x_base(g)).max(0.0))
        .sum();
    let genomic_instability_multiplier = 1.0 + 3.5 * (0.55 * ddr_loss).tanh();
    let mu_eff = spec.clonal_kinetics.base_mutation_rate * genomic_instability_multiplier;

    // 2. Assumed two-hit threshold therapeutic pressure decomposition (conceptual background:
    //    Bozic et al. 2013 PMID 23805382; continuous in dose_scale -> 0 AND start_day onset -> 0):
    let primary_is_brain = spec.primary_organ == "brain";
    let mut bbb_attenuated_drugs: Vec<String> = Vec::new();
    for d in active_drugs {
        let base_p = d.potency.clamp(0.0, 1.8);
        let bbb_f = pk_barrier::bbb_cns_potency_factor(&d.id);
        let eff_at_end = base_p * drug_onset_factor(max_day, d.start_day, d.tau_onset_days);
        if bbb_f < 0.25 && eff_at_end > 0.0 {
            bbb_attenuated_drugs.push(d.id.clone());
        }
    }

    let calc_kills = |pots: &[f64]| -> (f64, f64, f64) {
        let kk1 = if !pots.is_empty() { 0.036 * pots[0] } else { 0.0 };
        let kk2 = if pots.len() >= 2 {
            0.028 * pots[1].min(1.6)
        } else {
            0.0
        };
        let kk_ex: f64 = if pots.len() >= 3 {
            pots[2..].iter().map(|&p| 0.014 * p.min(1.2)).sum()
        } else {
            0.0
        };
        (kk1, kk2, kk_ex)
    };

    #[derive(Clone, Copy)]
    struct KillRegime {
        sensitive_reduction: f64,
        cycling: f64,
        k1: f64,
        k2: f64,
        k_extra: f64,
        k1_periph: f64,
        k2_periph: f64,
        k_extra_periph: f64,
        k1_cns: f64,
        k2_cns: f64,
        k_extra_cns: f64,
        combo_weight_primary: f64,
        combo_weight_periph: f64,
        combo_weight_cns: f64,
    }

    let eval_kills_at = |t_day: f64, immune_access_gate: f64| -> KillRegime {
        let mut matched_p = 0.0;
        let mut periph_potencies: Vec<f64> = Vec::with_capacity(active_drugs.len());
        let mut cns_potencies: Vec<f64> = Vec::with_capacity(active_drugs.len());
        for d in active_drugs {
            let onset = drug_onset_factor(t_day, d.start_day, d.tau_onset_days);
            if onset <= 0.0 {
                continue;
            }
            let cp_gate = if is_immune_checkpoint_agent(&d.id) {
                immune_access_gate
            } else {
                1.0
            };
            let onset = onset * course.map_or(1., |c| c.continuation_factor(&d.id, t_day));
            let base_p = (d.potency * onset * cp_gate).clamp(0.0, 1.8);
            periph_potencies.push(base_p);
            let bbb_f = pk_barrier::bbb_cns_potency_factor(&d.id);
            cns_potencies.push(base_p * bbb_f);
            if course.is_some_and(|c| c.drug() == d.id) {
                matched_p = if primary_is_brain {
                    base_p * bbb_f
                } else {
                    base_p
                };
            }
        }
        periph_potencies.sort_by(|a, b| b.total_cmp(a));
        cns_potencies.sort_by(|a, b| b.total_cmp(a));

        let combo_weight_periph =
            (periph_potencies.get(1).copied().unwrap_or(0.0) / 0.25).clamp(0.0, 1.0);
        let combo_weight_cns =
            (cns_potencies.get(1).copied().unwrap_or(0.0) / 0.25).clamp(0.0, 1.0);
        let combo_weight_primary = if primary_is_brain {
            combo_weight_cns
        } else {
            combo_weight_periph
        };
        let (k1_periph, k2_periph, k_extra_periph) = calc_kills(&periph_potencies);
        let (k1_cns, k2_cns, k_extra_cns) = calc_kills(&cns_potencies);
        let (k1, k2, k_extra) = if primary_is_brain {
            (k1_cns, k2_cns, k_extra_cns)
        } else {
            (k1_periph, k2_periph, k_extra_periph)
        };
        // Apply only to the primary sensitive cells and only to this
        // agent's existing rank. Fixed resistant and distant lineages keep
        // the original kill law. No independent second anti-tumour hazard.
        let selection = course.map(|c| c.state(t_day));
        let sensitive_reduction = if matched_p > 0. {
            let ordered = if primary_is_brain {
                &cns_potencies
            } else {
                &periph_potencies
            };
            let rank = ordered.iter().position(|&p| p == matched_p).unwrap();
            let contribution = match rank {
                0 => k1,
                1 => 0.55 * k2,
                _ => 0.014 * matched_p.min(1.2),
            };
            contribution * (1. - selection.unwrap().effective())
        } else {
            0.
        };
        KillRegime {
            sensitive_reduction,
            cycling: selection.map_or(1., |s| s.cycling()),
            k1,
            k2,
            k_extra,
            k1_periph,
            k2_periph,
            k_extra_periph,
            k1_cns,
            k2_cns,
            k_extra_cns,
            combo_weight_primary,
            combo_weight_periph,
            combo_weight_cns,
        }
    };

    let has_checkpoint_drug = active_drugs.iter().any(|d| is_immune_checkpoint_agent(&d.id));
    let kills_base = eval_kills_at(0.0, 1.0);
    let active_drug_count = active_drugs
        .iter()
        .filter(|d| d.potency * drug_onset_factor(max_day, d.start_day, d.tau_onset_days) >= 0.05)
        .count();

    // Baseline presenting burden (assumed unitless capacity fraction n0 = 0.12)
    let n0 = 0.12_f64;
    let r_base = spec.clonal_kinetics.base_growth_per_day * (1.0 + 0.30 * (drive / 4.0).tanh());
    let fit_r1 = 1.0 - spec.clonal_kinetics.resistance_fitness_cost;
    let fit_r2 = (1.0 - 1.6 * spec.clonal_kinetics.resistance_fitness_cost).max(0.70);

    // Assumed two-hit threshold initial subclone seeding (conceptual background: Goldie-Coldman / Bozic 2013):
    let f_r1_init = (650.0 * mu_eff).clamp(4.0e-4, 0.035);
    let f_r2_init = if genomic_instability_multiplier > 2.8 {
        (1.0e-5 * (genomic_instability_multiplier - 2.8) * f_r1_init).clamp(0.0, 2.0e-7)
    } else {
        0.0
    };
    let mut s_cur = n0 * (1.0 - f_r1_init - f_r2_init);
    let mut r1_cur = n0 * f_r1_init;
    let mut r2_cur = n0 * f_r2_init;

    // 3. Unified native tissue microenvironment (CAFs, ECM/LOX/MMP9-TIMP1, vasculature, immune evasion)
    //    driven by the 31 native stroma/vascular/immune/EMT genes already in research_graph.json.
    let base_drug_scales: Vec<(&str, f64)> = scheduled_drug_scales
        .iter()
        .filter(|&&(_, s, sd, _)| sd <= 0.0 && s > 0.0)
        .map(|&(id, s, _, _)| (id, s))
        .collect();
    let fixed = prefix.as_deref().and_then(Option::as_ref);
    let drivers_base = fixed.map_or_else(|| tme::extract_drivers_scaled(
        spec.solid, spec.extracranial_seeding_scale, &base_drug_scales, x_base,
    ), |p| p.drivers);
    let eval_drivers_at = |t_day: f64| -> tme::MicroenvDrivers {
        if !has_delayed || t_day <= min_delayed_start {
            return drivers_base;
        }
        let mut scales_t: Vec<(&str, f64)> = Vec::with_capacity(scheduled_drug_scales.len());
        for &(id, s, sd, tau) in scheduled_drug_scales {
            let onset = drug_onset_factor(t_day, sd, tau);
            let eff = s * onset;
            if eff > 0.0 {
                scales_t.push((id, eff));
            }
        }
        let x_t = |sym: &str| -> f64 { x_at(t_day, sym) };
        tme::extract_drivers_scaled(
            spec.solid,
            spec.extracranial_seeding_scale,
            &scales_t,
            &x_t,
        )
    };

    let pre_dx_drivers = fixed.map_or_else(
        || tme::extract_drivers_scaled(spec.solid, spec.extracranial_seeding_scale, &[], x_base),
        |p| p.pre_dx,
    );
    let pre_dx_mmp = (pre_dx_drivers.mmp9_drive / pre_dx_drivers.timp1_brake).clamp(0.10, 4.0);
    let pre_dx_st = tme::TissueStromaState {
        bm_integrity: if spec.solid {
            (0.86 - 0.16 * pre_dx_mmp).clamp(0.22, 0.96)
        } else {
            0.35
        },
        vessel_density: if spec.solid {
            (0.18 + 0.30 * pre_dx_drivers.vegf_angio_drive).clamp(0.15, 0.78)
        } else {
            0.85
        },
        vascular_leakiness: if spec.solid {
            (0.20 + 0.25 * pre_dx_drivers.vegf_angio_drive / pre_dx_drivers.vessel_maturation)
                .clamp(0.10, 0.75)
        } else {
            0.35
        },
        ..tme::TissueStromaState::tumour_initial(spec.solid)
    };
    let pre_dx_ro = tme::readout(&pre_dx_st, &pre_dx_drivers, n0);

    // Distant sites state: (sensitive micrometastasis, resistant micrometastasis) per site
    let n_sites = spec.organ_tropism.len();
    let mut ms_cur = vec![0.0_f64; n_sites];
    let mut mr_cur = vec![0.0_f64; n_sites];
    // Pre-existing occult micrometastatic cells seeded before diagnosis (t <= 0) under baseline genotype
    for (idx, site) in spec.organ_tropism.iter().enumerate() {
        let occ = 0.004 * pre_dx_ro.ctc_flux * site.tropism_weight;
        ms_cur[idx] = occ * (1.0 - f_r1_init);
        mr_cur[idx] = occ * f_r1_init;
    }

    // Effective per-day clonal mutation conversion rates (scaled for fractional-capacity ODE)
    let mu_ode = (18.0 * mu_eff).clamp(1.0e-6, 0.002);
    // Secondary R1 -> R2 double-hit conversion rate is much rarer (requires a second independent
    // resistance hit while R1 is actively dividing; gated by macroscopic R1 burden > 0.005).
    let mu_r2_ode = (0.0015 * mu_ode).clamp(1.0e-9, 5.0e-6);

    let dt = 2.0_f64; // 2-day RK4 substep (smooth, accurate, <0.15 ms even for 10 yr = 1,825 steps)

    let deriv = |s: f64,
                 r1: f64,
                 r2: f64,
                 kr: &KillRegime,
                 ro: &tme::MicroenvReadout|
     -> (f64, f64, f64) {
        let n_tot = (s + r1 + r2).clamp(0.0, 1.0);
        let room = (1.0 - n_tot).max(0.0);
        let r_eff = r_base * ro.vascular_growth_factor;
        let pen = ro.drug_penetration_factor;
        // Primary sensitive clone killed by active drugs (impeded by CAF/LOX ECM wall) + live immune kill
        let kill_s = pen * (kr.k1 + 0.55 * kr.k2 + kr.k_extra - kr.sensitive_reduction) + ro.immune_kill_rate;
        // Single-drug resistant R1 escapes drug 1, killed continuously by drug 2 (+ extra drugs) + live immune kill
        let kill_r1 = pen * (kr.k2 + 0.85 * kr.k_extra) + ro.immune_kill_rate;
        // Cross-resistant R2 feels slight partial suppression continuously from >=3rd agents + partial immune surveillance
        let kill_r2 = pen * 0.45 * kr.k_extra + 0.50 * ro.immune_kill_rate;
        // De novo R1 -> R2 hit only emerges when macroscopic R1 exceeds ~0.005 (>5e7 cells)
        let r1_to_r2 = if r1 > 0.005 {
            mu_r2_ode * (r1 - 0.005)
        } else {
            0.0
        };
        let r2_growth_gate = if r2 > 1.0e-6 {
            1.0
        } else {
            1.0 - kr.combo_weight_primary
        };
        let r2_growth = r2_growth_gate * r_eff * fit_r2 * r2 * room;
        let ds = r_eff * kr.cycling * s * room - kill_s * s - mu_ode * kr.cycling * s;
        let dr1 = r_eff * fit_r1 * r1 * room - kill_r1 * r1 + mu_ode * kr.cycling * s - r1_to_r2;
        let dr2 = r2_growth - kill_r2 * r2 + r1_to_r2;
        (ds, dr1, dr2)
    };

    let deriv_met = |ms: f64,
                     mr: f64,
                     s: f64,
                     r1: f64,
                     r2: f64,
                     w: f64,
                     site_is_brain: bool,
                     kr: &KillRegime,
                     dr: &tme::MicroenvDrivers,
                     ro: &tme::MicroenvReadout|
     -> (f64, f64) {
        let m_tot = (ms + mr).clamp(0.0, 1.0);
        let room = (1.0 - m_tot).max(0.0);
        // Live 4-gate mechanistic CTC flux (EMT x BM breach x vascular escape x immune survival)
        let seed_rate = 0.0022 * ro.ctc_flux * w;
        let pen = ro.drug_penetration_factor;
        let (mk1, mk2, mk_ex, cw) = if site_is_brain {
            (kr.k1_cns, kr.k2_cns, kr.k_extra_cns, kr.combo_weight_cns)
        } else {
            (
                kr.k1_periph,
                kr.k2_periph,
                kr.k_extra_periph,
                kr.combo_weight_periph,
            )
        };
        let kill_ms = pen * (mk1 + 0.55 * mk2 + mk_ex) + 0.70 * ro.immune_kill_rate;
        // Distant resistant seeds match primary R1/R2 dominance smoothly with combo weight cw in [0, 1]
        let r_escaping = r2 + (1.0 - 0.92 * cw) * r1;
        let kill_mr = pen * (0.75 * mk2 + 0.70 * mk_ex) + 0.70 * ro.immune_kill_rate;
        // Folkman angiogenic dormancy: solid micrometastases require neoangiogenesis to expand rapidly
        let anti_angio_met_brake = if spec.solid {
            1.0 - 0.32 * dr.anti_angiogenic_block
        } else {
            1.0
        };
        let r_site = r_base * (0.75 + 0.25 * w) * ro.vascular_growth_factor * anti_angio_met_brake;
        let dms = seed_rate * s * room + r_site * ms * room - kill_ms * ms - mu_ode * ms;
        let dmr = seed_rate * r_escaping * room + r_site * fit_r1 * mr * room - kill_mr * mr
            + mu_ode * ms;
        (dms, dmr)
    };

    // Sample outputs at exact `days` grid AND track fine-resolution nadir, relapse, & angiogenic switch days
    let common = &days[..days.len().saturating_sub(1)];
    let resume = fixed.filter(|p| p.days == common && p.t < max_day - 1e-6);
    // For a one-step extension the owned host document already contains
    // all prior samples. Do not clone 17 vectors merely to read their tail.
    let tail_only = prior.is_some() && resume.is_some_and(|p| max_day - p.t <= dt);
    let mut samples = Samples {
        site_seeded: vec![Vec::with_capacity(days.len()); n_sites],
        site_reemerge: vec![Vec::with_capacity(days.len()); n_sites],
        ..Samples::default()
    };

    let mut st = tme::TissueStromaState::tumour_initial(spec.solid);
    let mut angiogenic_switch_day: Option<f64> = None;

    let mut nadir_val = n0;
    let mut nadir_day: Option<f64> = None;
    let mut relapse_day: Option<f64> = None;
    let mut next_idx = 0usize;

    #[allow(clippy::too_many_arguments)]
    let record_if_due = |samples: &mut Samples,
                             t: f64,
                             next_idx: &mut usize,
                             s: f64,
                             r1: f64,
                             r2: f64,
                             ms: &[f64],
                             mr: &[f64],
                             st_cur: &tme::TissueStromaState,
                             ro_cur: &tme::MicroenvReadout| {
        while *next_idx < days.len() && t + 1e-6 >= days[*next_idx] {
            let sv = s.clamp(0.0, 1.0);
            let rv = (r1 + r2).clamp(0.0, 1.0);
            let tv = (sv + rv).clamp(0.0, 1.0);
            samples.sens_series.push(round4(sv));
            samples.res_series.push(round4(rv));
            samples.tot_series.push(round4(tv));
            for i in 0..ms.len() {
                samples.site_seeded[i].push(round4((ms[i] + mr[i]).clamp(0.0, 1.0)));
                samples.site_reemerge[i].push(round4(mr[i].clamp(0.0, 1.0)));
            }
            samples.fib_series.push(round4(st_cur.fibroblast_activity));
            samples.caf_series.push(round4(st_cur.caf_activation));
            samples.ecm_col_series.push(round4(st_cur.ecm_collagen));
            samples.ecm_stiff_series.push(round4(st_cur.ecm_stiffness));
            samples.bm_series.push(round4(st_cur.bm_integrity));
            samples.vessel_series.push(round4(st_cur.vessel_density));
            samples.leak_series.push(round4(st_cur.vascular_leakiness));
            samples.hypoxia_series.push(round4(st_cur.hypoxia_index));
            samples.tcell_eff_series.push(round4(st_cur.t_cell_effector));
            samples.tcell_inf_series.push(round4(ro_cur.t_cell_infiltration));
            samples.evasion_series.push(round4(ro_cur.immune_evasion_index));
            samples.ctc_flux_series.push(round4(ro_cur.ctc_flux));
            *next_idx += 1;
        }
    };

    let mut t = 0.0_f64;
    // Delayed treatments never own a prefix. A backwards scrub must
    // not consume future results or a previously shortened step.
    if let Some(p) = resume {
        t = p.t;
        next_idx = common.len();
        if !tail_only {
            samples = p.samples.clone();
        }
        [s_cur, r1_cur, r2_cur] = p.clones;
        ms_cur.clone_from(&p.ms);
        mr_cur.clone_from(&p.mr);
        st = p.stroma;
        angiogenic_switch_day = p.switch;
        nadir_val = p.nadir;
        nadir_day = p.nadir_day;
        relapse_day = p.relapse;
    } else {
        let init_ro = tme::readout(&st, &drivers_base, (s_cur + r1_cur + r2_cur).clamp(0.0, 1.0));
        record_if_due(
            &mut samples,
            t,
            &mut next_idx,
            s_cur,
            r1_cur,
            r2_cur,
            &ms_cur,
            &mr_cur,
            &st,
            &init_ro,
        );
    }

    while t < max_day - 1e-6 {
        if !tail_only && next_idx == common.len() && max_day - t <= dt {
            if let Some(slot) = prefix.as_deref_mut() {
                if slot.as_ref().is_none_or(|p| p.t != t || p.days != common) {
                    *slot = Some(Prefix {
                        days: common.to_vec(), samples: samples.clone(), t,
                        clones: [s_cur, r1_cur, r2_cur],
                        ms: ms_cur.clone(), mr: mr_cur.clone(), stroma: st,
                        drivers: drivers_base, pre_dx: pre_dx_drivers,
                        switch: angiogenic_switch_day, nadir: nadir_val,
                        nadir_day, relapse: relapse_day,
                    });
                }
            }
        }
        let target_next = if next_idx < days.len() {
            days[next_idx]
        } else {
            max_day
        };
        let h = dt.min((target_next - t).max(1e-6)).min((max_day - t).max(1e-6));
        let t_mid = t + 0.5 * h;
        let drivers_step = if !has_delayed || t_mid <= min_delayed_start {
            drivers_base
        } else {
            eval_drivers_at(t_mid)
        };

        let b0 = (s_cur + r1_cur + r2_cur).clamp(0.0, 1.0);
        let ro_cur = tme::readout(&st, &drivers_step, b0);
        let kills_step = if course.is_none_or(|c| c.static_response())
            && !has_checkpoint_drug
            && (!has_delayed || t_mid <= min_delayed_start)
        {
            kills_base
        } else {
            // Checkpoint blockade (e.g. pembrolizumab) requires live CD8+ T-cell access past CAF/ECM
            // and Treg walls (Mariathasan 2018 PMID 29443960); immune-desert tumours blunt its effect!
            let immune_access = (ro_cur.t_cell_infiltration
                * (1.0 - ro_cur.caf_ecm_wall_shield)
                * (1.0 - ro_cur.treg_cytokine_shield))
                .clamp(0.0, 1.0);
            let immune_gate = (immune_access / 0.18).clamp(0.03, 1.0);
            eval_kills_at(t_mid, immune_gate)
        };

        // RK4 step for primary S, R1, R2 coupled with live TME readout
        let (ds1, dr11, dr21) = deriv(s_cur, r1_cur, r2_cur, &kills_step, &ro_cur);
        let (ds2, dr12, dr22) = deriv(
            (s_cur + 0.5 * h * ds1).max(0.0),
            (r1_cur + 0.5 * h * dr11).max(0.0),
            (r2_cur + 0.5 * h * dr21).max(0.0),
            &kills_step,
            &ro_cur,
        );
        let (ds3, dr13, dr23) = deriv(
            (s_cur + 0.5 * h * ds2).max(0.0),
            (r1_cur + 0.5 * h * dr12).max(0.0),
            (r2_cur + 0.5 * h * dr22).max(0.0),
            &kills_step,
            &ro_cur,
        );
        let (ds4, dr14, dr24) = deriv(
            (s_cur + h * ds3).max(0.0),
            (r1_cur + h * dr13).max(0.0),
            (r2_cur + h * dr23).max(0.0),
            &kills_step,
            &ro_cur,
        );

        let s_mid = (s_cur + 0.5 * h * ds2).max(0.0);
        let r1_mid = (r1_cur + 0.5 * h * dr12).max(0.0);
        let r2_mid = (r2_cur + 0.5 * h * dr22).max(0.0);

        let s_next = (s_cur + h / 6.0 * (ds1 + 2.0 * ds2 + 2.0 * ds3 + ds4)).clamp(0.0, 1.0);
        let r1_next = (r1_cur + h / 6.0 * (dr11 + 2.0 * dr12 + 2.0 * dr13 + dr14)).clamp(0.0, 1.0);
        let r2_next = (r2_cur + h / 6.0 * (dr21 + 2.0 * dr22 + 2.0 * dr23 + dr24)).clamp(0.0, 1.0);

        let b_mid = (s_mid + r1_mid + r2_mid).clamp(0.0, 1.0);
        let b1 = (s_next + r1_next + r2_next).clamp(0.0, 1.0);

        // RK4 step for each distant metastatic organ site using live 4-gate ctc_flux
        for (idx, site) in spec.organ_tropism.iter().enumerate() {
            let w = site.tropism_weight;
            let is_br = site.organ_id == "brain";
            let (dms1, dmr1) = deriv_met(
                ms_cur[idx],
                mr_cur[idx],
                s_cur,
                r1_cur,
                r2_cur,
                w,
                is_br,
                &kills_step,
                &drivers_step,
                &ro_cur,
            );
            let (dms2, dmr2) = deriv_met(
                (ms_cur[idx] + 0.5 * h * dms1).max(0.0),
                (mr_cur[idx] + 0.5 * h * dmr1).max(0.0),
                s_mid,
                r1_mid,
                r2_mid,
                w,
                is_br,
                &kills_step,
                &drivers_step,
                &ro_cur,
            );
            let (dms3, dmr3) = deriv_met(
                (ms_cur[idx] + 0.5 * h * dms2).max(0.0),
                (mr_cur[idx] + 0.5 * h * dmr2).max(0.0),
                s_mid,
                r1_mid,
                r2_mid,
                w,
                is_br,
                &kills_step,
                &drivers_step,
                &ro_cur,
            );
            let (dms4, dmr4) = deriv_met(
                (ms_cur[idx] + h * dms3).max(0.0),
                (mr_cur[idx] + h * dmr3).max(0.0),
                s_next,
                r1_next,
                r2_next,
                w,
                is_br,
                &kills_step,
                &drivers_step,
                &ro_cur,
            );
            ms_cur[idx] =
                (ms_cur[idx] + h / 6.0 * (dms1 + 2.0 * dms2 + 2.0 * dms3 + dms4)).clamp(0.0, 1.0);
            mr_cur[idx] =
                (mr_cur[idx] + h / 6.0 * (dmr1 + 2.0 * dmr2 + 2.0 * dmr3 + dmr4)).clamp(0.0, 1.0);
        }

        // Lockstep RK4 step for unified native tissue microenvironment (CAFs/ECM/vasculature/immune)
        st = tme::rk4_step(&st, &drivers_step, b0, b_mid, b1, 0.0, h);

        s_cur = s_next;
        r1_cur = r1_next;
        r2_cur = r2_next;
        t += h;

        if spec.solid && angiogenic_switch_day.is_none() && st.vessel_density >= 0.45 {
            angiogenic_switch_day = Some(t);
        }

        let any_drug_active_now = active_drug_count > 0
            && (!has_delayed
                || active_drugs
                    .iter()
                    .any(|d| d.potency * drug_onset_factor(t, d.start_day, d.tau_onset_days) >= 0.05));
        if any_drug_active_now {
            let tot = s_cur + r1_cur + r2_cur;
            if tot < nadir_val {
                nadir_val = tot;
                nadir_day = Some(t);
            } else if relapse_day.is_none() {
                // Relapse = resistant rebound exceeding max(2 * nadir, presenting burden n0)
                // with resistant fraction constituting >50% of rebounding burden
                let r_tot = r1_cur + r2_cur;
                let threshold = (2.0 * nadir_val).max(n0);
                if nadir_val < 0.85 * n0 && tot >= threshold && r_tot > s_cur {
                    relapse_day = Some(t);
                }
            }
        }

        let drivers_next = if !has_delayed || t <= min_delayed_start {
            drivers_base
        } else {
            eval_drivers_at(t)
        };
        let ro_next = tme::readout(&st, &drivers_next, (s_cur + r1_cur + r2_cur).clamp(0.0, 1.0));
        record_if_due(
            &mut samples,
            t,
            &mut next_idx,
            s_cur,
            r1_cur,
            r2_cur,
            &ms_cur,
            &mr_cur,
            &st,
            &ro_next,
        );
    }

    let Samples {
        sens_series, res_series, tot_series, site_seeded, site_reemerge,
        fib_series, caf_series, ecm_col_series, ecm_stiff_series, bm_series,
        vessel_series, leak_series, hypoxia_series, tcell_eff_series, tcell_inf_series,
        evasion_series, ctc_flux_series,
    } = samples;
    let end_drivers = eval_drivers_at(max_day);
    let end_ro = tme::readout(&st, &end_drivers, (s_cur + r1_cur + r2_cur).clamp(0.0, 1.0));
    // Same static annotations and grid prefix as build_oncology_json.
    // Use the actual new RK4 readout, including all shields and escape
    // gates. The independent cold solve is the byte-parity oracle.
    let tissue_microenv = if tail_only {
        let mut tm = prior.as_deref_mut().unwrap()["tissue_microenv"].take();
        let tail = common.len();
        for (key, value) in [
            ("fibroblast_activity", fib_series[0]), ("caf_activation", caf_series[0]),
            ("ecm_collagen", ecm_col_series[0]), ("ecm_stiffness", ecm_stiff_series[0]),
            ("bm_integrity", bm_series[0]), ("vessel_density", vessel_series[0]),
            ("vascular_leakiness", leak_series[0]), ("hypoxia_index", hypoxia_series[0]),
            ("t_cell_effector", tcell_eff_series[0]), ("t_cell_infiltration", tcell_inf_series[0]),
            ("immune_evasion_index", evasion_series[0]), ("ctc_flux", ctc_flux_series[0]),
        ] {
            tm[key][tail] = Value::from(value);
        }
        tm["angiogenic_switch_day"] = json!(angiogenic_switch_day.map(f64::round));
        tm["drug_penetration_barrier_factor"] = Value::from(round4(end_ro.drug_penetration_factor));
        tm["immune_kill_rate"] = Value::from(round4(end_ro.immune_kill_rate));
        let shields = &mut tm["shields"];
        shields["checkpoint"] = Value::from(round4(end_ro.checkpoint_shield));
        shields["treg_cytokine"] = Value::from(round4(end_ro.treg_cytokine_shield));
        shields["caf_ecm_wall"] = Value::from(round4(end_ro.caf_ecm_wall_shield));
        shields["hypoxia"] = Value::from(round4(end_ro.hypoxia_shield));
        let gates = &mut tm["escape_gates"];
        gates["emt"] = Value::from(round4(end_ro.gate_emt));
        gates["bm_breach"] = Value::from(round4(end_ro.gate_bm_breach));
        gates["vascular_escape"] = Value::from(round4(end_ro.gate_vascular_escape));
        gates["immune_survival"] = Value::from(round4(end_ro.gate_immune_survival));
        tm
    } else {
        tme::build_oncology_json(
            fib_series,
            caf_series,
            ecm_col_series,
            ecm_stiff_series,
            bm_series,
            vessel_series,
            leak_series,
            hypoxia_series,
            tcell_eff_series,
            tcell_inf_series,
            evasion_series,
            ctc_flux_series,
            angiogenic_switch_day,
            &end_ro,
        )
    };

    let nadir_censored = nadir_day.is_some_and(|d| (d - max_day).abs() < 1e-3);
    let horizon_int = max_day.round() as i64;
    let effective_drugs: Vec<&ActiveDrug> = active_drugs
        .iter()
        .filter(|d| d.potency * drug_onset_factor(max_day, d.start_day, d.tau_onset_days) >= 0.05)
        .collect();
    let combination_suppression_note = match effective_drugs.len() {
        0 => "Untreated tumour: drug-sensitive clone expands without therapeutic selection pressure."
            .to_owned(),
        1 => match relapse_day {
            Some(rd) => format!(
                "Monotherapy ({}): reached MRD nadir (day {}) and relapsed on day {} under assumed two-hit threshold resistance ({}; potency scales continuously to 0 at zero dose; conceptual background: Bozic 2013 PMID 23805382, Diaz 2012 PMID 22722843).",
                effective_drugs[0].id,
                nadir_day.map(|d| d.round() as i64).unwrap_or(0),
                rd.round() as i64,
                spec.clonal_kinetics.resistance_mechanism
            ),
            None => format!(
                "Monotherapy ({}): no relapse observed through day {} under assumed two-hit threshold resistance (last-day nadir is right-censored; conceptual background: Bozic 2013 PMID 23805382).",
                effective_drugs[0].id, horizon_int
            ),
        },
        _ => {
            let names: Vec<&str> = effective_drugs.iter().map(|d| d.id.as_str()).collect();
            match relapse_day {
                Some(rd) => format!(
                    "Weak combination ({}) delayed relapse to day {} under assumed two-hit threshold resistance (conceptual background: Bozic 2013 PMID 23805382).",
                    names.join(" + "),
                    rd.round() as i64
                ),
                None => format!(
                    "Combination ({}): No relapse observed through day {} under assumed two-hit threshold resistance (rounded zero is below 1e-4 display precision, not proven eradication; {}conceptual background: Bozic 2013 PMID 23805382).",
                    names.join(" + "),
                    horizon_int,
                    if nadir_censored {
                        "last-day nadir is right-censored; "
                    } else {
                        ""
                    }
                ),
            }
        }
    };

    // Same engine, graph, day-zero regimen and schedule prefix. Keep the
    // immutable annotations and previous samples in their owned JSON buffers.
    // Host projections do not consume the organ-impact blends.
    if let Some(prior) = prior {
        let last = days.len() - 1;
        let sample = if tail_only { 0 } else { last };
        let mut clonal_relapse = prior["clonal_relapse"].take();
        clonal_relapse["sensitive_fraction"][last] = json!(sens_series[sample]);
        clonal_relapse["resistant_fraction"][last] = json!(res_series[sample]);
        clonal_relapse["total_burden_fraction"][last] = json!(tot_series[sample]);
        clonal_relapse["nadir_day"] = json!(nadir_day.map(f64::round));
        clonal_relapse["nadir_fraction"] = json!(round4(nadir_val));
        clonal_relapse["nadir_censored"] = json!(nadir_censored);
        clonal_relapse["relapse_day"] = json!(relapse_day.map(f64::round));
        clonal_relapse["combination_suppression_note"] = Value::String(combination_suppression_note);
        if let Some(c) = course {
            // Compare full-precision mixtures, never display-rounded fractions.
            let old_day = prior["days"][last].as_f64().unwrap();
            if c.state(old_day) != c.state(max_day) {
                clonal_relapse["regulatory_selection"] = c.describe(max_day);
            }
        }
        let mut metastatic_tropism = prior["metastatic_tropism"].take();
        metastatic_tropism["ctc_shedding_index"] = json!(round3(end_ro.ctc_flux));
        for i in 0..n_sites {
            let site = &mut metastatic_tropism["sites"][i];
            let b = site_seeded[i][sample];
            let r = site_reemerge[i][sample];
            site["seeded_burden_series"][last] = json!(b);
            site["resistant_reemergence_series"][last] = json!(r);
            site["end_burden"] = json!(round4(b));
            site["relapse_driven"] = json!(active_drug_count > 0 && r > 0.5 * b && r >= 0.005);
        }
        return OncologyEvolutionOutput {
            clonal_relapse, metastatic_tropism, tissue_microenv,
            distant_organ_blends: Vec::new(),
        };
    }

    let mut pmids = spec.clonal_kinetics.resistance_pmids.clone();
    for p in ["23805382", "22722843", "526911", "25554788"] {
        if !pmids.iter().any(|x| x == p) {
            pmids.push(p.to_owned());
        }
    }
    let has_brain_target =
        primary_is_brain || spec.organ_tropism.iter().any(|s| s.organ_id == "brain");
    if has_brain_target {
        for p in ["23406896", "24552317"] {
            if !pmids.iter().any(|x| x == p) {
                pmids.push(p.to_owned());
            }
        }
    }

    let scheduled_drugs_json: Vec<Value> = scheduled_drug_scales
        .iter()
        .filter(|&&(_, s, sd, _)| s > 0.0 && (sd <= 0.0 || sd < max_day))
        .map(|&(id, s, sd, tau)| {
            json!({
                "id": id,
                "dose_scale": round4(s),
                "start_day": round3(sd),
                "tau_onset_days": tau,
            })
        })
        .collect();
    let active_drug_names: Vec<&str> = active_drugs
        .iter()
        .filter(|d| d.potency * drug_onset_factor(max_day, d.start_day, d.tau_onset_days) > 0.0)
        .map(|d| d.id.as_str())
        .collect();

    let mut clonal_relapse = json!({
        "sensitive_fraction": sens_series,
        "resistant_fraction": res_series,
        "total_burden_fraction": tot_series,
        "presenting_burden_fraction": n0,
        "nadir_day": nadir_day.map(|d| d.round()),
        "nadir_fraction": round4(nadir_val),
        "nadir_censored": nadir_censored,
        "relapse_day": relapse_day.map(|d| d.round()),
        "effective_mutation_rate": mu_eff,
        "genomic_instability_multiplier": round3(genomic_instability_multiplier),
        "active_drug_count": active_drug_count,
        "active_drugs": active_drug_names,
        "scheduled_drugs": scheduled_drugs_json,
        "bbb_attenuated_cns_drugs": if has_brain_target { bbb_attenuated_drugs } else { Vec::new() },
        "cns_bbb_note": if has_brain_target {
            "CNS parenchymal direct kill is modulated by an illustrative BBB proxy (qualitative context: Shah & Betts 2013 PMID 23406896 reports mixed-species ~0.351% brain/plasma antibody concentration ratios, which does not validate the specific 0.06/0.65/1.0 action proxy factors; Gilbert et al. 2014 NEJM PMID 24552317 supplies glioblastoma clinical trial context for bevacizumab; temozolomide/osimertinib penetrate CNS)."
        } else {
            ""
        },
        "active_drug_efficacy_floor": 0.0,
        "resistance_mechanism": spec.clonal_kinetics.resistance_mechanism,
        "combination_suppression_note": combination_suppression_note,
        "pmids": pmids,
        "role": "assumed_two_hit_threshold_evolution_model",
        "scope": "Assumed two-hit threshold 3-compartment (S/R1/R2) ODE (clipped linear R1 seed, threshold-gated R2 seed/conversion, independent per-drug kills, and continuous 0.0 zero-dose potency scaling; conceptual background: Bozic 2013 PMID 23805382, not a general mu^2 law). Rounded zero is below 1e-4 display precision, not proven eradication; legacy logistic burden_fraction is independent of clonal suppression; unitless fractions have no clinical prognostic or dosing interpretation."
    });

    // Build distant metastatic sites output & optional long-horizon (>= 180 d) organ impact blends
    let mut sites_json = Vec::with_capacity(n_sites);
    let mut distant_organ_blends = Vec::new();
    for (idx, site) in spec.organ_tropism.iter().enumerate() {
        let end_burden = site_seeded[idx].last().copied().unwrap_or(0.0);
        let end_res = site_reemerge[idx].last().copied().unwrap_or(0.0);
        let relapse_driven = active_drug_count > 0 && end_res > 0.5 * end_burden && end_res >= 0.005;
        sites_json.push(json!({
            "organ_id": site.organ_id,
            "organ_label": site.organ_label,
            "tropism_weight": site.tropism_weight,
            "seeded_burden_series": site_seeded[idx],
            "resistant_reemergence_series": site_reemerge[idx],
            "end_burden": round4(end_burden),
            "relapse_driven": relapse_driven,
            "pmid": site.pmid,
        }));
        if horizon_days >= 180.0 && end_burden >= 0.01 {
            let pts = (35.0 * end_burden).min(35.0);
            let driver = if relapse_driven {
                "Distant resistant re-emergence (illustrative)".to_owned()
            } else {
                "Metastatic seeding (illustrative)".to_owned()
            };
            distant_organ_blends.push((site.organ_id.clone(), pts, driver));
        }
    }

    let metastatic_tropism = json!({
        "primary_organ": spec.primary_organ,
        "extracranial_seeding_scale": spec.extracranial_seeding_scale,
        "ctc_shedding_index": round3(end_ro.ctc_flux),
        "local_recurrence_note": spec.local_recurrence_note,
        "sites": sites_json,
        "pmids": ["18517275", "16518827", "25402435", "27416752", "26791720", "28741564"],
        "role": "illustrative_mechanistic_evolution_model",
        "scope": "Illustrative assumed normalized tropism weights with human autopsy/registry cohorts (Disibio & French 2008; Hess 2006; Budczies 2015; Riihimaki 2016) providing broader clinical ranking context, driven by live 4-gate EMT x BM-breach x vascular-escape x immune-survival CTC flux. Micrometastatic capacity fractions are illustrative assumptions, not diagnostic staging."
    });

    if let Some(c) = course {
        clonal_relapse["regulatory_selection"] = c.describe(max_day);
    }
    OncologyEvolutionOutput {
        clonal_relapse,
        metastatic_tropism,
        tissue_microenv,
        distant_organ_blends,
    }
}
