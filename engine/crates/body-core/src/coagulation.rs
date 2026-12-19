//! Tier 1.1 — Coagulation, Platelets & Fibrinolysis Cascade (`coagulation.rs`).
//!
//! Pure-Rust, deterministic, mass-conserving reduced hemostasis & thrombosis model following the
//! cell-based framework (Hoffman 2001 PMID 11434702) and stoichiometric kinetic models
//! (Hockin 2002 PMID 11893748; Zhu 2007 PMID 17890951), across 6 non-overlapping reaction beds:
//! `wound`, `coronary_plaque`, `cerebral_plaque`, `disseminated_microvascular`, `deep_venous`,
//! and `pulmonary`.
//!
//! Strictly enforces:
//! - Exact fibrinogen-equivalent mass closure:
//!   `fg + sum(f_soft + f_cross) + f_degraded + d_eq + d_cleared + f_lost == initial + synth + transfused`
//! - Exact platelet count closure:
//!   `p_rest + p_act + sum(p_bound) + p_lost == initial + prod + transfused`
//! - Exact zero-delta when disabled/omitted, strict $C^0$ continuity (`0 -> 1e-9`), strict `as-of`
//!   causality, and fail-closed validation.
//!
//! All cited PMIDs are live-verified retraction/erratum-free (`CITATION_AUDIT.tsv`):
//! 11434702, 11893748, 17890951, 23382888, 35242978, 24139507, 35507991, 36942151, 36759279,
//! 24226379, 19106084, 35034351, 7045161, 30609341, 22566220, 6388898, 25159247, 36836706, 18216292.
//!
//! Note: Kinetic rate constants are declared illustrative engineering assumptions (`mechanism_test_v1`)
//! calibrated for mechanistic directionality and conservation, not clinical coagulation assay prediction.

use serde::Deserialize;
use serde_json::{json, Value};

pub const COAGULATION_PMIDS: &[&str] = &[
    "11434702", // Hoffman 2001 Thromb Haemost (cell-based hemostasis)
    "11893748", // Hockin 2002 J Biol Chem (stoichiometric coagulation model)
    "17890951", // Zhu 2007 Blood Coagul Fibrinolysis (intrinsic/extrinsic kinetics)
    "23382888", // Biino 2013 PLoS One (human platelet reference intervals)
    "35242978", // Zhu 2022 Pract Lab Med (human fibrinogen, AT, D-dimer reference intervals)
    "24139507", // Haase 2013 Thromb Res (D-dimer age/sex reference limitations)
    "35507991", // Rios 2022 Sao Paulo Med J (human thrombin generation intervals)
    "36942151", // Risman 2023 Res Pract Thromb Haemost (fibrinolysis review)
    "36759279", // Zheng 2023 J Thromb Haemost (ISTH fibrinolysis assay guidance)
    "24226379", // De Caterina 2013 Thromb Haemost (VKA / warfarin mechanism)
    "19106084", // Mega 2009 N Engl J Med (CYP2C19 & clopidogrel)
    "35034351", // Lee 2022 Clin Pharmacol Ther (CPIC CYP2C19 clopidogrel guideline)
    "7045161",  // Patrignani 1982 J Clin Invest (low-dose aspirin COX inhibition)
    "30609341", // Kitajima 2016 Rinsho Byori (DOAC Xa/IIa mechanisms)
    "22566220", // Gray 2012 Handb Exp Pharmacol (heparin AT enhancement)
    "6388898",  // Collen 1984 Circulation (rt-PA thrombolysis RCT)
    "25159247", // Deras 2014 J Trauma Acute Care Surg (trauma fibrinogen deficit)
    "36836706", // Tsantes 2023 Life (sepsis-induced coagulopathy)
    "18216292", // Khorana 2008 Blood (cancer-associated VTE)
];

pub const BED_NAMES: [&str; 6] = [
    "wound",
    "coronary_plaque",
    "cerebral_plaque",
    "disseminated_microvascular",
    "deep_venous",
    "pulmonary",
];

fn hill(x: f64, k: f64) -> f64 {
    let xp = x.max(0.0);
    if xp <= 0.0 {
        0.0
    } else {
        xp / (k + xp)
    }
}

fn bounded_union(drives: &[f64]) -> f64 {
    let mut prod = 1.0_f64;
    for &u in drives {
        prod *= 1.0 - u.clamp(0.0, 1.0);
    }
    (1.0 - prod).clamp(0.0, 1.0)
}

fn round3(x: f64) -> f64 {
    let v = (x * 1000.0).round() / 1000.0;
    if v == 0.0 { 0.0 } else { v }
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
    60.0
}

fn default_one() -> f64 {
    1.0
}

fn deserialize_non_null_opt_f64<'de, D>(deserializer: D) -> Result<Option<f64>, D::Error>
where
    D: serde::Deserializer<'de>,
{
    match Option::<f64>::deserialize(deserializer)? {
        Some(v) => Ok(Some(v)),
        None => Err(serde::de::Error::custom(
            "a scheduled time cannot be null; omit the field if unscheduled",
        )),
    }
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CoagulationInput {
    #[serde(skip)]
    pub(crate) inherited_ix: Option<crate::genetic_profile::InheritedIx>,
    #[serde(skip)]
    pub(crate) type_i_at_deficiency: bool,
    #[serde(skip)]
    plg_challenge: bool,
    #[serde(default)]
    pub enabled: bool,
    /// Fraction of normal hepatic synthesis available throughout the exposure.
    #[serde(default = "default_one")]
    pub hepatic_synthetic_reserve: f64,
    /// End of oral warfarin dosing (hours since origin). Residual
    /// S-warfarin continues to inhibit VKORC1 during elimination.
    #[serde(default, deserialize_with = "deserialize_non_null_opt_f64")]
    pub vk_inhibition_stop_h: Option<f64>,
    /// Optional duration of acute coagulation simulation window in minutes (0..=1440).
    #[serde(default = "default_elapsed_min")]
    pub elapsed_min: f64,
    /// Direct wound tissue factor exposure [0..=1].
    #[serde(default)]
    pub wound_tf_drive: f64,
    /// Direct contact / collagen vascular exposure [0..=1].
    #[serde(default)]
    pub contact_injury_drive: f64,
    /// Local ADP platelet agonist challenge [0..=1].
    #[serde(default)]
    pub adp_agonist_drive: f64,
    /// Local thromboxane A2 platelet agonist challenge [0..=1].
    #[serde(default)]
    pub tx_agonist_drive: f64,
    /// Explicit venous stasis / endothelial prothrombotic trigger [0..=1].
    #[serde(default)]
    pub venous_stasis_drive: f64,
    /// Disseminated microvascular endothelial TF trigger [0..=1].
    #[serde(default)]
    pub disseminated_tf_drive: f64,
    /// Direct Xa inhibitor occupancy u_Xa [0..=1] (e.g., apixaban/rivaroxaban).
    #[serde(default)]
    pub xa_inhibitor_occupancy: f64,
    /// Direct thrombin inhibitor occupancy u_IIa [0..=1] (e.g., dabigatran).
    #[serde(default)]
    pub thrombin_inhibitor_occupancy: f64,
    /// Heparin antithrombin enhancement u_hep [0..=1].
    #[serde(default)]
    pub heparin_effect: f64,
    /// Explicit exogenous tPA / fibrinolytic exposure drive u_lysis [0..=1].
    #[serde(default)]
    pub lytic_exposure: f64,
    /// Optional causal start time (minutes from window start) for lytic exposure.
    #[serde(default, deserialize_with = "deserialize_non_null_opt_f64")]
    pub lytic_start_min: Option<f64>,
    /// Optional preformed cross-linked fibrin substrate in wound/venous bed (g, 0..=5.0) for C3 lysis tests.
    #[serde(default)]
    pub initial_crosslinked_fibrin_g: f64,
    /// Optional preformed soft (non-crosslinked) fibrin substrate (g, 0..=5.0) for C3 negative control.
    #[serde(default)]
    pub initial_soft_fibrin_g: f64,
    /// Relative plasminogen availability [0..=2.0] (0.0 disables plasmin generation for C3 control).
    #[serde(default = "default_one")]
    pub plasminogen_scale: f64,
    /// Relative venous-to-pulmonary embolisation rate scale [0..=2.0] (0.0 disables PE for C4 control).
    #[serde(default = "default_one")]
    pub embolisation_rate_scale: f64,
    /// Explicit platelet transfusion (10^9 platelets, 0..=600) & fibrinogen concentrate (g, 0..=10).
    #[serde(default)]
    pub transfused_platelets_1e9: f64,
    #[serde(default)]
    pub transfused_fibrinogen_g: f64,
    /// When true, isolates preformed fibrin lysis from platelet binding/losses (Spec C3 fixture).
    #[serde(default)]
    pub disable_platelet_binding: bool,
}

impl Default for CoagulationInput {
    fn default() -> Self {
        Self {
            enabled: false,
            type_i_at_deficiency: false,
            inherited_ix: None,
            plg_challenge: false,
            elapsed_min: 60.0,
            hepatic_synthetic_reserve: 1.,
            vk_inhibition_stop_h: None,
            wound_tf_drive: 0.0,
            contact_injury_drive: 0.0,
            adp_agonist_drive: 0.0,
            tx_agonist_drive: 0.0,
            venous_stasis_drive: 0.0,
            disseminated_tf_drive: 0.0,
            xa_inhibitor_occupancy: 0.0,
            thrombin_inhibitor_occupancy: 0.0,
            heparin_effect: 0.0,
            lytic_exposure: 0.0,
            lytic_start_min: None,
            initial_crosslinked_fibrin_g: 0.0,
            initial_soft_fibrin_g: 0.0,
            plasminogen_scale: 1.0,
            embolisation_rate_scale: 1.0,
            transfused_platelets_1e9: 0.0,
            transfused_fibrinogen_g: 0.0,
            disable_platelet_binding: false,
        }
    }
}

impl CoagulationInput {
    /// Quantitative substrate intervention for the preformed wound-bed assay
    /// only. Keep legacy systemic scale semantics outside this opt-in path.
    pub(crate) fn bind_type_i_plg(&mut self, residual: f64) -> Result<(), String> {
        if self.plasminogen_scale != 1.0 {
            return Err("PLG conflicts with a manual plasminogen_scale".into());
        }
        if residual != 1.0 {
            self.enabled = true;
            self.plg_challenge = true;
            self.plasminogen_scale = residual;
        }
        Ok(())
    }

    /// Integrator adapter. The two estimates describe the same remaining
    /// capacity. Do not multiply the same lesion into the supply twice.
    pub fn with_host_reserve(&self, reserve: f64) -> Self {
        let mut x = self.clone();
        x.hepatic_synthetic_reserve = self.hepatic_synthetic_reserve.min(reserve.clamp(0.05, 1.));
        x
    }

    pub fn is_engaged(&self) -> bool {
        self.enabled
            || self.hepatic_synthetic_reserve < 1.
            || self.vk_inhibition_stop_h.is_some()
            || self.wound_tf_drive > 0.0
            || self.contact_injury_drive > 0.0
            || self.adp_agonist_drive > 0.0
            || self.tx_agonist_drive > 0.0
            || self.venous_stasis_drive > 0.0
            || self.disseminated_tf_drive > 0.0
            || self.xa_inhibitor_occupancy > 0.0
            || self.thrombin_inhibitor_occupancy > 0.0
            || self.heparin_effect > 0.0
            || self.lytic_exposure > 0.0
            || self.initial_crosslinked_fibrin_g > 0.0
            || self.initial_soft_fibrin_g > 0.0
            || self.transfused_platelets_1e9 > 0.0
            || self.transfused_fibrinogen_g > 0.0
    }

    pub fn validate(&self) -> Result<(), String> {
        self.validate_at(0.)
    }

    pub(crate) fn validate_at(&self, admission_day: f64) -> Result<(), String> {
        let check = |v: f64, lo: f64, hi: f64, name: &str| -> Result<(), String> {
            if !v.is_finite() || !(lo..=hi).contains(&v) {
                return Err(format!("coagulation.{name} must be finite and within {lo}..={hi}"));
            }
            Ok(())
        };
        check(self.hepatic_synthetic_reserve, 0.05, 1., "hepatic_synthetic_reserve")?;
        if let Some(t) = self.vk_inhibition_stop_h {
            check(t, 0., (admission_day + 3650.) * 24., "vk_inhibition_stop_h")?;
        }
        check(self.elapsed_min, 0.0, 1440.0, "elapsed_min")?;
        check(self.wound_tf_drive, 0.0, 1.0, "wound_tf_drive")?;
        check(self.contact_injury_drive, 0.0, 1.0, "contact_injury_drive")?;
        check(self.adp_agonist_drive, 0.0, 1.0, "adp_agonist_drive")?;
        check(self.tx_agonist_drive, 0.0, 1.0, "tx_agonist_drive")?;
        check(self.venous_stasis_drive, 0.0, 1.0, "venous_stasis_drive")?;
        check(self.disseminated_tf_drive, 0.0, 1.0, "disseminated_tf_drive")?;
        check(self.xa_inhibitor_occupancy, 0.0, 1.0, "xa_inhibitor_occupancy")?;
        check(
            self.thrombin_inhibitor_occupancy,
            0.0,
            1.0,
            "thrombin_inhibitor_occupancy",
        )?;
        check(self.heparin_effect, 0.0, 1.0, "heparin_effect")?;
        check(self.lytic_exposure, 0.0, 1.0, "lytic_exposure")?;
        check(
            self.initial_crosslinked_fibrin_g,
            0.0,
            5.0,
            "initial_crosslinked_fibrin_g",
        )?;
        check(self.initial_soft_fibrin_g, 0.0, 5.0, "initial_soft_fibrin_g")?;
        check(self.plasminogen_scale, 0.0, 2.0, "plasminogen_scale")?;
        check(
            self.embolisation_rate_scale,
            0.0,
            2.0,
            "embolisation_rate_scale",
        )?;
        check(
            self.transfused_platelets_1e9,
            0.0,
            600.0,
            "transfused_platelets_1e9",
        )?;
        check(
            self.transfused_fibrinogen_g,
            0.0,
            10.0,
            "transfused_fibrinogen_g",
        )?;
        if let Some(t) = self.lytic_start_min {
            if !t.is_finite() || !(0.0..=1440.0).contains(&t) {
                return Err("coagulation.lytic_start_min must be finite and within 0..=1440".into());
            }
        }
        Ok(())
    }
}

/// Live host physiology & drug-effect inputs passed from `living_body.rs`.
#[derive(Debug, Clone, Copy)]
pub struct CoagulationContext {
    pub is_male: bool,
    pub horizon_days: f64,
    pub hct_fraction: f64,
    /// Vitamin K antagonist inhibition fraction u_VK [0..=1] from warfarin target occupancy.
    pub warfarin_vk_inhibition: f64,
    /// Warfarin INR proxy already computed by `pk_barrier.rs` (passed through, never double-applied).
    pub warfarin_inr_proxy: Option<f64>,
    /// Clopidogrel P2Y12 inhibition fraction u_P2 [0..=1] (= active_metabolite target_occupancy / 100).
    pub clopidogrel_p2y12_inhibition: f64,
    /// Aspirin COX-1 thromboxane inhibition fraction u_COX [0..=1].
    pub aspirin_cox_inhibition: f64,
    /// Alteplase systemic lytic drive [0..=1].
    pub alteplase_drive: f64,
    /// Live host pathology drives [0..=1] (all strictly as-of current horizon).
    /// Penetrating haemorrhage as a fraction of the baseline blood volume.
    pub trauma_wound_drive: f64,
    pub trauma_blood_loss_ml: f64,
    pub sepsis_drive: f64,
    pub plaque_instability_drive: f64,
    pub cancer_burden_drive: f64,
}

#[derive(Debug, Clone)]
pub struct CoagulationOutput {
    // PT change after conditioning on the host hepatic boundary.
    pt_ratio: f64,
    relative: [f64; 4],
    pub(crate) course: Option<FactorCourse>,
    pub active: bool,
    pub circulating_platelets_1e9_l: f64,
    pub bound_platelets_total_1e9: f64,
    pub fibrinogen_g_l: f64,
    pub d_dimer_proxy_mg_l: f64,
    pub peak_thrombin_nm: f64,
    pub wound_seal_fraction: f64,
    pub venous_thrombus_index: f64,
    pub pulmonary_embolism_index: f64,
    pub fibrinogen_mass_residual_g: f64,
    pub platelet_count_residual_1e9: f64,
    pub json: Value,
}

// Normalised plasma activities in order VII, IX, X, II. Rounded turnover
// times from Burghaus et al., doi:10.3389/fphys.2014.00417 (Table 1C).
// Reduced systemic turnover coupled to the local assay below. No replication
// of a complete ex vivo coagulation network or prediction of bleeding risk.
const HALF_LIFE_H: [f64; 4] = [6., 24., 40., 60.];

#[derive(Clone, Copy)]
struct Factors {
    q: [f64; 4],
    // Prothrombin converted to thrombin, in baseline pool equivalents.
    converted: f64,
}

impl Factors {
    // dq/dh = k*synthesis - (k+consumption)*q. Integrate both q and
    // the consumption flux analytically, splitting on actual drive changes.
    fn advance(&mut self, hours: f64, synthesis: f64, consumption: f64) {
        if hours <= 0. || (synthesis == 1. && consumption == 0. && self.q == [1.; 4]) {
            return;
        }
        for (i, q) in self.q.iter_mut().enumerate() {
            let k = std::f64::consts::LN_2 / HALF_LIFE_H[i];
            let loss = k + consumption;
            let target = k * synthesis / loss;
            let decay = -(-loss * hours).exp_m1();
            if i == 3 {
                self.converted += consumption * (target * hours + (*q - target) * decay / loss);
            }
            *q += (target - *q) * decay;
        }
    }

    // Anchor the Hill response to the supplied steady-state blockade.
    // Only the fraction accumulated during the actual course can wash
    // out. Use a 35 h S-warfarin half-life and a sensitivity assumption
    // midway on the log scale between two human PCA synthesis slopes
    // (0.90, PMID 7924124 and 2.72, PMID 27763679). No INR target enters.
    fn residual(inhibition: f64, on: f64, off: f64) -> f64 {
        if off <= 0. || inhibition == 0. { return inhibition; }
        let k = std::f64::consts::LN_2 / 35.;
        let exposure = -(-k * on).exp_m1() * (-k * off).exp();
        let drive = inhibition * exposure.powf((0.90_f64 * 2.72).sqrt());
        drive / (1. - inhibition + drive)
    }

    fn at(hours: f64, input: &CoagulationInput, inhibition: f64, consumption: f64) -> Self {
        Self::from_anchor(hours, input, inhibition, consumption, [1.; 4], 0., &[])
    }

    fn from_anchor(
        hours: f64,
        input: &CoagulationInput,
        inhibition: f64,
        consumption: f64,
        initial: [f64; 4],
        delay_h: f64,
        changes: &[(f64, f64)],
    ) -> Self {
        let mut f = Self {
            q: initial,
            converted: 0.,
        };
        let stop = hours.min(input.vk_inhibition_stop_h.unwrap_or(hours));
        let on = (stop - delay_h).max(0.);
        let reserve = input.hepatic_synthetic_reserve;
        // Same maximal blockade as pk_barrier. The PK INR is a separate
        // steady-state comparator, never an input to this turnover law.
        // Split the same analytic turnover at antibiotic-response knots as
        // well as vitamin-K switches. Keep the original no-change arithmetic.
        let mut cursor = 0.;
        let mut edges = changes.iter().copied().peekable();
        let mut rate = consumption;
        let mut advance = |duration: f64, synthesis: f64| {
            if changes.is_empty() {
                f.advance(duration, synthesis, consumption);
                return;
            }
            let end = cursor + duration;
            while let Some(&(at, next)) = edges.peek() {
                if at >= end { break; }
                f.advance(at - cursor, synthesis, rate);
                rate = next;
                cursor = at;
                edges.next();
            }
            f.advance(end - cursor, synthesis, rate);
            cursor = end;
        };
        advance(delay_h, reserve);
        advance(on, reserve * (1. - 0.93 * inhibition));
        // Midpoint forcing with analytic turnover and II consumption.
        // Switch to one exact interval when blockade is below f64
        // resolution. No scheduled stop leaves the original path intact.
        let mut t = delay_h + on;
        while t < hours {
            let end = (t + 0.5).min(hours);
            let u = Self::residual(inhibition, on, (t - delay_h - on) + (end - t) * 0.5);
            let synthesis = 1. - 0.93 * u;
            if synthesis == 1. {
                advance(hours - t, reserve);
                break;
            }
            advance(end - t, reserve * synthesis);
            t = end;
        }
        f
    }

    fn inr(self) -> f64 {
        // Early TF-driven sequential activation has threshold product
        // VII * X * II * t^3. IX drives intrinsic amplification, not PT.
        let [vii, _, x, ii] = self.q;
        1. / (vii * x * ii).cbrt()
    }
}

// Analytic systemic microthrombosis in the host time domain. Over the
// interval the mean II-conversion flux controls deposition. Sequential
// substrate -> cross-linked fibrin -> D-equivalent -> clearance balances.
// Rates are illustrative, not diagnostic cut-offs. No soluble-fibrin D signal.
fn microfibrin(hours: f64, intensity: f64, sepsis: f64, plg: f64) -> [f64; 4] {
    let k = 0.5 * intensity;
    let lysis = 0.05 * plg / (1. + 1.8 * sepsis);
    let clear = 0.004 * 60.;
    let consumed = -(-k * hours).exp_m1();
    let transfer = |a: f64, b: f64| {
        let d = (a - b).abs();
        let span = if d == 0. { hours } else { -(-d * hours).exp_m1() / d };
        (-a.min(b) * hours).exp() * span
    };
    let cross = (k * transfer(k, lysis)).min(consumed);
    let lysed = consumed - cross;
    let d = (0.65 * k * lysis * (transfer(k, lysis) - transfer(lysis, clear))
        / (clear - k)).clamp(0., 0.65 * lysed);
    [cross, 0.35 * lysed, d, 0.65 * lysed - d]
}

use crate::bus_liver_coag_brain::hepatic_inr_from_factors;
use crate::conservation_bus::active::Outcome;
use crate::living_body::LivingDrugInput;

const US_H: f64 = 3_600_000_000.;

/// An endpoint boundary, not a second liver integrator. The active bus
/// supplies an already lagged composite activity, distinct from synthesis.
#[derive(Clone, Copy, Debug)]
pub(crate) struct HepaticSupply {
    pub(crate) platelets: f64,
    scar: f64,
    reserve: f64,
    activity: f64,
    floor: f64,
    bus_activity: f64,
}

impl HepaticSupply {
    pub(crate) fn new(scar: f64, bus: Option<&Outcome>) -> Self {
        // Retain the host's earlier 1 - irreversible scar assumption only
        // as an uncompensated sensitivity scenario. Cross-linking changes
        // over months vs hours for PT factors. Use today's slow boundary,
        // never the endpoint as an acute injury at the start of a run.
        // Overlapping absolute measures are ceilings on the SAME supply.
        let capacity = 1. - scar;
        let (reserve, activity, floor) = bus.map_or((1., 1., 1.), |b| {
            let s = b.snapshot.stocks;
            (
                s.hepatic_synthetic_reserve,
                s.clotting_factors_2_7_9_10_frac,
                b.factor_floor,
            )
        });
        Self {
            platelets: 250.,
            scar,
            reserve: capacity.min(reserve),
            activity: capacity.min(activity),
            floor: capacity.min(floor),
            bus_activity: activity,
        }
    }

    pub(crate) fn publish(
        self,
        out: &mut CoagulationOutput,
        dili: &mut Value,
        bus: Option<&Outcome>,
    ) {
        if bus.is_none() && self.scar == 0. {
            return;
        }
        let hepatic = hepatic_inr_from_factors(self.activity);
        dili["peak_inr"] = json!(hepatic_inr_from_factors(self.floor));
        dili["inr"] = json!(hepatic);
        // Drug and consumption modify the PT ratio relative to the same
        // hepatic background. No PK INR multiplier, even on replay.
        out.json["inr"] = json!(hepatic.map(|x| x * out.pt_ratio));
        for panel in [dili, &mut out.json] {
            panel["hepatic_inr"] = json!(hepatic);
            panel["hepatic_synthetic_reserve"] = json!(self.reserve);
            panel["clotting_factors_2_7_9_10_frac"] = json!(self.activity);
            if let Some(b) = bus {
                let h = b.snapshot.stocks;
                panel["ammonia_umol_l"] = json!(h.ammonia_plasma_umol / h.plasma_volume_l);
                panel["bilirubin_umol_l"] = json!(h.bilirubin_plasma_umol / h.plasma_volume_l);
            }
        }
        if self.scar > 0. {
            out.json["structural_sensitivity"] = json!({
                "source":"irreversible_cirrhosis_scar",
                "irreversible_fraction":self.scar,
                "compensated_hepatic_inr":hepatic_inr_from_factors(self.bus_activity),
                "uncompensated_hepatic_inr":hepatic,
                "applied":"uncompensated sensitivity, one common factor supply ceiling",
                "scope":"Illustrative scenarios. Fibrosis stage cannot identify functional loss, clinical INR or bleeding risk."
            });
        }
    }
}

/// Systemic factor protocol clock. A continuation samples the same exposure
/// from its anchor. A change of treatment starts from the actual factor
/// activities. These are *relative* stocks, before the host supply ceiling.
#[derive(Clone, Copy, Debug, serde::Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct FactorCourse {
    elapsed_us: u64,
    dose: f64,
    start_day: f64,
    reserve: f64,
    consumption: f64,
    inhibition: f64,
    stop_h: Option<f64>,
    initial: [f64; 4],
    current: [f64; 4],
    withdrawn: bool,
}

impl FactorCourse {
    pub(crate) fn validate(self, start_us: u64) -> Result<(), String> {
        if self.elapsed_us > start_us
            || !(0. ..=10.).contains(&self.dose)
            || !(0. ..=(start_us as f64 / (24. * US_H) + 3650.)).contains(&self.start_day)
            || !(0.05..=1.).contains(&self.reserve)
            || !(0. ..=0.018).contains(&self.consumption)
            || !(0. ..=0.96).contains(&self.inhibition)
            || self.stop_h.is_some_and(|h| {
                !h.is_finite() || h < 0. || h > (start_us as f64 / US_H + 3650. * 24.)
            })
            || (self.withdrawn && self.stop_h.is_none())
            || self
                .initial
                .iter()
                .chain(&self.current)
                .any(|q| !(0. ..=1.).contains(q) || *q == 0.)
        {
            return Err("invalid saved factor course".into());
        }
        Ok(())
    }
}

pub(crate) fn evaluate_with_reserve(
    input: &CoagulationInput,
    mut ctx: CoagulationContext,
    hepatic: HepaticSupply,
    prior: Option<FactorCourse>,
    drug: Option<&LivingDrugInput>,
    start_us: u64,
    dt_us: u64,
    treated: &[(u64, f64)],
) -> Result<CoagulationOutput, String> {
    // Prior clocks and activities are validated with the checkpoint.
    let end = start_us.checked_add(dt_us).ok_or("factor clock overflow")?;
    let (dose, start_day) = drug.map_or((0., 0.), |d| (d.dose_scale, d.start_day));
    let consumption = consumption_rate(input, ctx.sepsis_drive);
    let mut course = FactorCourse {
        elapsed_us: dt_us,
        dose,
        start_day,
        reserve: input.hepatic_synthetic_reserve,
        consumption,
        inhibition: ctx.warfarin_vk_inhibition.clamp(0., 0.96),
        stop_h: input.vk_inhibition_stop_h,
        initial: [1.; 4],
        current: [1.; 4],
        withdrawn: false,
    };
    if let Some(p) = prior {
        let stopped = dose == 0. && p.dose > 0.;
        if p.reserve == course.reserve
            && p.consumption == consumption
            && (stopped || (!p.withdrawn && dose == p.dose && p.start_day == start_day))
        {
            // Withdrawal preserves the original duration and lets residual
            // drug clear. Restarting begins from the latest factor levels.
            course.elapsed_us = p
                .elapsed_us
                .checked_add(dt_us)
                .ok_or("factor clock overflow")?;
            course.initial = p.initial;
            if stopped {
                course.withdrawn = true;
                course.dose = p.dose;
                course.start_day = p.start_day;
                course.inhibition = p.inhibition;
                let last = p.elapsed_us as f64 / US_H;
                let planned = p.stop_h.map(|t| if p.withdrawn { t } else {
                    (t - start_us.saturating_sub(p.elapsed_us) as f64 / US_H).max(0.)
                });
                course.stop_h = Some(last.min(planned.unwrap_or(last)));
            }
        } else {
            course.initial = p.current;
        }
    }
    // Zero-dose controls do not acquire a treatment clock. Plain assays
    // preserve their existing wire and local TF window.
    let timed = course.dose > 0. || course.reserve < 1. || consumption > 0. || prior.is_some();
    if !timed {
        return Ok(evaluate(input, ctx, hepatic, None, &[]));
    }
    let origin = end
        .checked_sub(course.elapsed_us)
        .ok_or("factor clock predates subject")?;
    let onset = (course.start_day * 24. * US_H).round() as u64;
    let delay_h = onset.saturating_sub(origin).min(course.elapsed_us) as f64 / US_H;
    ctx.horizon_days = course.elapsed_us as f64 / (24. * US_H);
    ctx.warfarin_vk_inhibition = course.inhibition;
    let mut protocol = input.clone();
    // A dated catalog course and its planned stop share a clock even if
    // the first prescription follows a healthy save. Withdrawal records
    // the stop in local elapsed hours, so keep that separate.
    protocol.vk_inhibition_stop_h = if course.dose > 0. && !course.withdrawn {
        course.stop_h.map(|t| (t - origin as f64 / US_H).max(0.))
    } else { course.stop_h };
    // Turnover is replayed from the unchanged course origin on each
    // continuation. Earlier antibiotic knots collapse to the left boundary.
    // The scalar DIC assay uses the time mean over that same window.
    let mut changes = Vec::new();
    if !treated.is_empty() && end > origin {
        let mut at = origin;
        let mut drive = ctx.sepsis_drive;
        let mut area = 0.;
        for &(edge, next) in treated {
            let t = edge.clamp(origin, end);
            area += drive * (t - at) as f64;
            changes.push(((t - origin) as f64 / US_H, consumption_rate(input, next)));
            drive = next;
            at = t;
        }
        ctx.sepsis_drive = (area + drive * (end - at) as f64) / (end - origin) as f64;
    }
    let mut out = evaluate(&protocol, ctx, hepatic, Some((course.initial, delay_h, consumption)), &changes);
    course.current = out.relative;
    out.course = Some(course);
    Ok(out)
}

fn consumption_rate(input: &CoagulationInput, sepsis: f64) -> f64 {
    let tf = 0.72 * sepsis.clamp(0., 1.);
    0.018 * tf * (1. - input.xa_inhibitor_occupancy.clamp(0., 1.))
        / (1. + 3.5 * input.heparin_effect.clamp(0., 1.))
}

pub fn evaluate_coagulation(
    input: &CoagulationInput,
    ctx: CoagulationContext,
) -> CoagulationOutput {
    evaluate(input, ctx, HepaticSupply::new(0., None), None, &[])
}

fn evaluate(
    input: &CoagulationInput,
    ctx: CoagulationContext,
    hepatic: HepaticSupply,
    anchor: Option<([f64; 4], f64, f64)>,
    changes: &[(f64, f64)],
) -> CoagulationOutput {
    let engaged = input.is_engaged()
        || ctx.sepsis_drive > 0.
        || ctx.warfarin_vk_inhibition > 0.
        || hepatic.activity < 1.
        || anchor.is_some();
    // Reference blood/plasma volumes (software convention matching trauma_biomech.rs 4300/5200 mL)
    let vb_l = if ctx.is_male { 5.20 } else { 4.30 };
    let hct = ctx.hct_fraction.clamp(0.15, 0.65);
    let vp_l = vb_l * (1.0 - hct);

    // Baseline healthy reference inventories (Biino 2013 PMID 23382888; Zhu 2022 PMID 35242978)
    // No invented sex multiplier on platelet count or fibrinogen concentration!
    let init_plt_conc = hepatic.platelets; // 10^9/L
    let init_fg_conc = 2.80_f64; // g/L

    if !engaged {
        let json = json!({
            "active": false,
            "inr": 1.0,
            "parameter_set": "mechanism_test_v1",
            "circulating_platelets_1e9_l": round3(init_plt_conc),
            "bound_platelets_total_1e9": 0.0,
            "fibrinogen_g_l": round3(init_fg_conc),
            "d_dimer_proxy_mg_l": 0.0,
            "peak_thrombin_nm": 0.0,
            "wound_seal_fraction": 0.0,
            "venous_thrombus_index": 0.0,
            "pulmonary_embolism_index": 0.0,
            "warfarin_inr_proxy": ctx.warfarin_inr_proxy,
            "mass_closure": {
                "fibrinogen_residual_g": 0.0,
                "platelet_residual_1e9": 0.0,
            },
            "pmids": COAGULATION_PMIDS,
            "role": "illustrative_mechanistic_coagulation_model",
            "scope": "Disabled/default baseline readout. Enable `coagulation.enabled = true` to run the 6-bed mass-conserving hemostasis/fibrinolysis cascade."
        });
        return CoagulationOutput {
            pt_ratio: 1.,
            relative: [1.; 4],
            course: None,
            active: false,
            circulating_platelets_1e9_l: init_plt_conc,
            bound_platelets_total_1e9: 0.0,
            fibrinogen_g_l: init_fg_conc,
            d_dimer_proxy_mg_l: 0.0,
            peak_thrombin_nm: 0.0,
            wound_seal_fraction: 0.0,
            venous_thrombus_index: 0.0,
            pulmonary_embolism_index: 0.0,
            fibrinogen_mass_residual_g: 0.0,
            platelet_count_residual_1e9: 0.0,
            json,
        };
    }

    // Antithrombotic & fibrinolytic drug controls in [0, 1]
    let u_p2 = ctx.clopidogrel_p2y12_inhibition.clamp(0.0, 1.0);
    let u_cox = ctx.aspirin_cox_inhibition.clamp(0.0, 1.0);
    let u_xa = input.xa_inhibitor_occupancy.clamp(0.0, 1.0);
    let u_iia = input.thrombin_inhibitor_occupancy.clamp(0.0, 1.0);
    let u_hep = input.heparin_effect.clamp(0.0, 1.0);
    let u_lytic_full = bounded_union(&[input.lytic_exposure, ctx.alteplase_drive]);

    // Host turnover and the acute local clotting assay use different
    // time domains. A one-minute sampling window must not truncate DIC.
    let hours = ctx.horizon_days.max(0.) * 24.;
    let consumption = consumption_rate(input, ctx.sepsis_drive);
    let u_vk = ctx.warfarin_vk_inhibition.clamp(0., 0.96);
    let mut factors = match anchor {
        Some((q, delay, initial_rate)) => Factors::from_anchor(hours, input, u_vk, initial_rate, q, delay, changes),
        None => Factors::at(hours, input, u_vk, consumption),
    };
    let relative = factors.q;
    let stop = input.vk_inhibition_stop_h.unwrap_or(hours).min(hours);
    let on = (stop - anchor.map_or(0., |(_, delay, _)| delay)).max(0.);
    let u_vk = if on == 0. && anchor.is_some_and(|(_, delay, _)| delay > 0.) {
        0.
    } else {
        Factors::residual(u_vk, on, hours - stop)
    };
    // A supplied factor stock has already undergone hepatic turnover.
    // Never use it as the target of another depletion ODE. A separate
    // explicit synthesis assay competes for the same capacity. Preserve
    // only additional inhibition and consumption relative to that assay.
    if hepatic.activity < 1. {
        let control = Factors::at(hours, input, 0., 0.);
        for (q, reference) in factors.q.iter_mut().zip(control.q) {
            if *q == reference {
                *q = reference.min(hepatic.activity);
            } else {
                *q *= reference.min(hepatic.activity) / reference;
            }
        }
        factors.converted *= control.q[3].min(hepatic.activity) / control.q[3];
    }
    let pt_ratio = if factors.q == [hepatic.activity; 4] {
        1.
    } else {
        hepatic.activity * factors.inr()
    };
    let [q_vii, relative_ix, q_x, q_ii] = factors.q;
    // Course anchors store relative availability. Apply the subject's
    // nominal activity once at the intrinsic assay boundary, never to PT
    // or to the stock restored and turned over on the next segment.
    let q_ix = input.inherited_ix.map_or(relative_ix, |ix| relative_ix * (ix.activity_pct / 100.));
    // Type I quantitative loss only. Illustrative half supply, with no
    // change to binding affinity or separate event-risk/heparin multiplier.
    let at_rel = if input.type_i_at_deficiency { 0.5 } else { 1.0 };

    // 6-bed drives via bounded union (Spec Section 2: never initiate large thrombin from mere cancer label alone)
    let wound_tf = bounded_union(&[input.wound_tf_drive, ctx.trauma_wound_drive]);
    let cor_tf = 0.65 * ctx.plaque_instability_drive;
    let cer_tf = 0.50 * ctx.plaque_instability_drive;
    // Only a separately imposed TF challenge belongs to the short assay.
    // The sustained septic drive is booked once, on the host clock below.
    let dic_tf = input.disseminated_tf_drive;
    // Venous prothrombotic drive requires explicit venous stasis or cancer + stasis/endothelial activation
    let ven_tf = bounded_union(&[
        input.venous_stasis_drive,
        0.48 * ctx.cancer_burden_drive * (0.25 + 0.75 * input.venous_stasis_drive),
    ]);
    let bed_tf = [wound_tf, cor_tf, cer_tf, dic_tf, ven_tf, 0.0];
    let bed_contact = [
        bounded_union(&[input.contact_injury_drive, 0.50 * ctx.trauma_wound_drive]),
        0.40 * ctx.plaque_instability_drive,
        0.30 * ctx.plaque_instability_drive,
        0.35 * dic_tf,
        0.25 * ven_tf,
        0.0,
    ];
    let bed_adhesion = [
        bounded_union(&[wound_tf, input.contact_injury_drive, input.adp_agonist_drive, input.tx_agonist_drive]),
        cor_tf,
        cer_tf,
        0.45 * dic_tf,
        0.40 * ven_tf,
        0.0,
    ];
    // Exposed blood fraction per bed (sum <= 1.0)
    let bed_blood_frac = [0.08, 0.04, 0.04, 0.30, 0.12, 0.10];

    // Initial inventories (with explicit external transfusions booked cleanly in ledger)
    let init_plt_total = init_plt_conc * vb_l;
    // Local site capacity proxy: at most one exposed volume's worth of
    // platelets, bounded by the wound bed. Do not give a small cut a fresh
    // whole-body platelet sink at each time step. Independent agonist
    // challenges and the disseminated, coronary and venous beds are separate.
    let site_capacity = init_plt_total * ctx.trauma_wound_drive.min(bed_blood_frac[0]);
    let independent_adhesion = bounded_union(&[
        input.wound_tf_drive, input.contact_injury_drive,
        input.adp_agonist_drive, input.tx_agonist_drive,
    ]);
    let mut p_rest = init_plt_total + input.transfused_platelets_1e9;
    let mut p_act = 0.0_f64;
    let mut p_bound = [0.0_f64; 6];
    let mut p_lost = 0.0_f64;

    let init_fg_total = init_fg_conc * vp_l;
    let mut fg = init_fg_total + input.transfused_fibrinogen_g;
    let mut f_soft = [0.0_f64; 6];
    let mut f_cross = [0.0_f64; 6];
    f_soft[0] = input.initial_soft_fibrin_g;
    f_cross[0] = input.initial_crosslinked_fibrin_g;
    let mut f_degraded = 0.0_f64;
    let mut d_eq = 0.0_f64;
    let mut d_cleared = 0.0_f64;
    let mut f_lost = 0.0_f64;

    let init_total_fg_equiv =
        fg + input.initial_soft_fibrin_g + input.initial_crosslinked_fibrin_g;
    let init_total_plt = p_rest;

    // Local enzymatic states (nM / normalized activities)
    let mut e_act = [0.0_f64; 6];
    let mut i_act = [0.0_f64; 6];
    let mut x_act = [0.0_f64; 6];
    let ii_ref = 1400.0_f64; // nM prothrombin reference
    let mut ii_conc = [ii_ref * q_ii; 6];
    let mut t_conc = [0.0_f64; 6];
    // Do not propagate a preformed fibrin challenge to unrelated beds
    // (especially venous and pulmonary clots). No genotype-to-VTE mapping.
    let mut pg_conc = if input.plg_challenge {
        let mut pg = [2000.0; 6];
        if input.initial_crosslinked_fibrin_g > 0.0 || input.initial_soft_fibrin_g > 0.0 {
            pg[0] *= input.plasminogen_scale;
        }
        pg
    } else {
        [2000.0 * input.plasminogen_scale; 6]
    };
    let mut pl_conc = [0.0_f64; 6];

    let total_min = input.elapsed_min;
    let any_active_drive = bed_tf.iter().any(|&v| v > 0.0)
        || bed_contact.iter().any(|&v| v > 0.0)
        || input.adp_agonist_drive > 0.0
        || input.tx_agonist_drive > 0.0
        || u_lytic_full > 0.0
        || input.initial_crosslinked_fibrin_g > 0.0
        || input.initial_soft_fibrin_g > 0.0
        || ctx.trauma_blood_loss_ml > 0.0;

    let mut peak_thrombin_nm = 0.0_f64;
    let mut cumulative_tagged_lysed_g = 0.0_f64;
    let mut tagged_cross_g = input.initial_crosslinked_fibrin_g;
    let mut lytic_applied = false;

    if any_active_drive && total_min > 0.0 {
        // Split at lytic_start_min ONLY when lytic exposure is actually active (> 0) and inside (0, total_min).
        // Never split on an inert zero-exposure schedule!
        let mut knots = vec![0.0_f64];
        if u_lytic_full > 0.0 {
            if let Some(ts) = input.lytic_start_min {
                if ts > 0.0 && ts < total_min {
                    knots.push(ts);
                }
            }
        }
        knots.push(total_min);

        let loss_frac_total = (ctx.trauma_blood_loss_ml / (vb_l * 1000.0)).clamp(0.0, 0.75);
        let loss_rate_per_min = if loss_frac_total > 0.0 {
            -(1.0 - loss_frac_total).ln() / total_min.max(1e-4)
        } else {
            0.0
        };

        // Absolute fixed integration step (0.10 min) with exact fractional final step per segment,
        // guaranteeing zero clock-dependent dt jumps across 120 -> 120.000001 min or across lytic knots!
        const DT_FIXED: f64 = 0.10;

        for seg in knots.windows(2) {
            let t0 = seg[0];
            let t1 = seg[1];
            let seg_len = t1 - t0;
            if seg_len <= 0.0 {
                continue;
            }
            let lytic_active_now = match input.lytic_start_min {
                None => u_lytic_full > 0.0,
                Some(ts) => t0 >= ts - 1e-12 && u_lytic_full > 0.0,
            };
            let u_lys_seg = if lytic_active_now {
                lytic_applied = true;
                u_lytic_full
            } else {
                0.0
            };

            let n_full = (seg_len / DT_FIXED).floor() as usize;
            let rem = seg_len - (n_full as f64) * DT_FIXED;
            let total_iters = n_full + usize::from(rem > 1e-12);

            for step_idx in 0..total_iters {
                let dt = if step_idx < n_full { DT_FIXED } else { rem };
                let mut total_p_act_req = 0.0_f64;
                let mut bed_p_act_req = [0.0_f64; 6];
                let mut total_p_bind_req = 0.0_f64;
                let mut bed_p_bind_req = [0.0_f64; 6];
                let mut total_fg_req = 0.0_f64;
                let mut bed_fg_req = [0.0_f64; 6];

                let at_eff = at_rel * (1.0 + 3.5 * u_hep);

                for j in 0..6 {
                    let a_cat = hill(p_act * bed_blood_frac[j] + p_bound[j], 18.0);
                    // Spec Section 2 equations (tau_E=1.2, tau_I=2.0, tau_X=1.5 min; k_AT=0.85)
                    let de = (bed_tf[j] * q_vii - e_act[j]) / 1.2;
                    let di = (q_ix * (1.0 - (1.0 - bed_contact[j]) * (1.0 - a_cat * hill(t_conc[j], 25.0))) - i_act[j]) / 2.0;
                    let dx = (q_x * (1.0 - (1.0 - e_act[j]) * (1.0 - i_act[j])) - (1.0 + 0.85 * at_eff) * x_act[j]) / 1.5;

                    e_act[j] = (e_act[j] + dt * de).clamp(0.0, 2.0);
                    i_act[j] = (i_act[j] + dt * di).clamp(0.0, 2.0);
                    x_act[j] = (x_act[j] + dt * dx).clamp(0.0, 2.0);

                    let xa_eff = x_act[j] * (1.0 - u_xa);
                    let a0 = 0.08;
                    let v_ii = (0.38 * ii_conc[j] * xa_eff * (a0 + (1.0 - a0) * a_cat)).min(ii_conc[j] / dt);
                    let dii = (ii_ref * q_ii - ii_conc[j]) / 18.0 - v_ii;
                    let dt_c = v_ii - 0.55 * at_eff * t_conc[j];
                    ii_conc[j] = (ii_conc[j] + dt * dii).clamp(0.0, ii_ref * 1.5);
                    t_conc[j] = (t_conc[j] + dt * dt_c).clamp(0.0, 800.0);

                    let te = t_conc[j] * (1.0 - u_iia);
                    if te > peak_thrombin_nm {
                        peak_thrombin_nm = te;
                    }

                    // Platelet activation & aggregation requests (with common donor scaling below!)
                    if !input.disable_platelet_binding {
                        let adp_j = if j == 0 { input.adp_agonist_drive } else { 0.0 };
                        let tx_j = if j == 0 { input.tx_agonist_drive } else { 0.0 };
                        let p_haz = 0.42
                            * (1.0
                                - (1.0 - hill(te, 18.0))
                                    * (1.0 - adp_j * (1.0 - u_p2))
                                    * (1.0 - tx_j * (1.0 - u_cox)));
                        let frac_act = -(-p_haz * bed_blood_frac[j] * dt).exp_m1();
                        bed_p_act_req[j] = p_rest * frac_act;
                        total_p_act_req += bed_p_act_req[j];

                        let bind_haz = 0.35
                            * bed_adhesion[j]
                            * (1.0 - 0.72 * u_p2)
                            * (1.0 - 0.45 * u_cox);
                        let frac_bind = -(-bind_haz * dt).exp_m1();
                        bed_p_bind_req[j] = p_act * frac_bind;
                        if j == 0 && ctx.trauma_wound_drive > 0.0 && bed_adhesion[0] > 0.0 {
                            let independent = bed_p_bind_req[0] * independent_adhesion / bed_adhesion[0];
                            let available = (site_capacity - p_bound[0]).max(0.0);
                            bed_p_bind_req[0] = bed_p_bind_req[0].min(independent + available);
                        }
                        total_p_bind_req += bed_p_bind_req[j];
                    }

                    // Soluble fibrinogen -> soft fibrin request
                    let fg_haz = 0.065 * bed_blood_frac[j] * hill(te, 14.0);
                    let fg_req = fg * (-(-fg_haz * dt).exp_m1());
                    bed_fg_req[j] = fg_req;
                    total_fg_req += fg_req;
                }

                // Commit platelet transfers transactionally with common donor scaling
                let act_scale = if total_p_act_req > p_rest && total_p_act_req > 0.0 {
                    p_rest / total_p_act_req
                } else {
                    1.0
                };
                let moved_act = (total_p_act_req * act_scale).min(p_rest);
                p_rest -= moved_act;
                p_act += moved_act;

                let bind_scale = if total_p_bind_req > p_act && total_p_bind_req > 0.0 {
                    p_act / total_p_bind_req
                } else {
                    1.0
                };
                for j in 0..6 {
                    let mb = (bed_p_bind_req[j] * bind_scale).min(p_act);
                    p_act -= mb;
                    p_bound[j] += mb;
                }

                // Commit soluble fibrinogen -> soft fibrin transactionally
                let fg_scale = if total_fg_req > fg && total_fg_req > 0.0 {
                    fg / total_fg_req
                } else {
                    1.0
                };
                for j in 0..6 {
                    let mf = (bed_fg_req[j] * fg_scale).min(fg);
                    fg -= mf;
                    f_soft[j] += mf;
                }

                // Cross-linking (soft -> cross) & Plasminogen/Plasmin fibrinolysis per bed
                let y_d = 0.65_f64; // equivalent fraction of cross-linked lysis reporting to D_eq
                let pai_rel = 1.0 + 1.8 * ctx.sepsis_drive; // sepsis PAI-1 early fibrinolysis suppression
                for j in 0..6 {
                    let te = t_conc[j] * (1.0 - u_iia);
                    let xl_frac = -(-0.18 * hill(te, 12.0) * dt).exp_m1();
                    let d_xl = (f_soft[j] * xl_frac).min(f_soft[j]);
                    f_soft[j] -= d_xl;
                    f_cross[j] += d_xl;

                    let fibrin_tot = f_soft[j] + f_cross[j];
                    let tpa_drive = if u_lys_seg > 0.0 {
                        0.0012 * hill(fibrin_tot, 0.20) + 1.65 * u_lys_seg
                    } else {
                        0.0012 * hill(fibrin_tot, 0.20)
                    };
                    let v_pg = 0.08 * pg_conc[j] * hill(tpa_drive, 0.35) * hill(fibrin_tot, 0.05)
                        / (1.0 + pai_rel);
                    let d_pg = (v_pg * dt).min(pg_conc[j]);
                    pg_conc[j] -= d_pg;
                    pl_conc[j] = (pl_conc[j] + d_pg - 0.12 * pl_conc[j] * dt).clamp(0.0, 2000.0);

                    let lys_rate = 0.045 * hill(pl_conc[j], 80.0);
                    let lys_frac = -(-lys_rate * dt).exp_m1();
                    let lys_soft = (f_soft[j] * lys_frac).min(f_soft[j]);
                    f_soft[j] -= lys_soft;
                    f_degraded += lys_soft;

                    let lys_cross = (f_cross[j] * lys_frac).min(f_cross[j]);
                    f_cross[j] -= lys_cross;
                    let to_d = y_d * lys_cross;
                    d_eq += to_d;
                    f_degraded += lys_cross - to_d;

                    if j == 0 && tagged_cross_g > 0.0 {
                        let d_tag = (tagged_cross_g * lys_frac).min(tagged_cross_g);
                        tagged_cross_g -= d_tag;
                        cumulative_tagged_lysed_g += d_tag;
                    }
                }

                // Venous -> Pulmonary embolisation (strict equal debit & credit!)
                if input.embolisation_rate_scale > 0.0 && f_cross[4] > 0.0 {
                    let k_emb = 0.008 * input.embolisation_rate_scale;
                    let d_emb = (f_cross[4] * (-(-k_emb * dt).exp_m1())).min(f_cross[4]);
                    f_cross[4] -= d_emb;
                    f_cross[5] += d_emb;
                }

                // First-order clearance of D_eq -> D_cleared
                let d_clr = (d_eq * (-(-0.004 * dt).exp_m1())).min(d_eq);
                d_eq -= d_clr;
                d_cleared += d_clr;

                // Committed circulating haemorrhage losses (penetrating + fracture compartment volume already
                // committed once by trauma_biomech.rs without local double-rescaling!)
                if loss_rate_per_min > 0.0 && !input.disable_platelet_binding {
                    let lf = -(-loss_rate_per_min * dt).exp_m1();
                    let dp_r = (p_rest * lf).min(p_rest);
                    let dp_a = (p_act * lf).min(p_act);
                    p_rest -= dp_r;
                    p_act -= dp_a;
                    p_lost += dp_r + dp_a;

                    let dfg = (fg * lf).min(fg);
                    fg -= dfg;
                    f_lost += dfg;
                }
            }
        }
    }

    if factors.converted > 0. && hours > 0. {
        let active = factors.converted * (1. - u_iia);
        let intensity = active / hours;
        // Perfused microfoci occupy a small fraction of the bed. Translate
        // generation to local concentration under the same AT decay as above.
        let clearance = 60. * 0.55 * at_rel * (1. + 3.5 * u_hep);
        let local_fraction = bed_blood_frac[3] * 0.05;
        let onset = -(-clearance * hours).exp_m1();
        let peak = ii_ref * consumption * (1. - u_iia) * onset / (local_fraction * clearance);
        peak_thrombin_nm = peak_thrombin_nm.max(peak);
        t_conc[3] += peak * q_ii;
        if !input.disable_platelet_binding {
            let capture = -(-active * (1. - 0.72 * u_p2) * (1. - 0.45 * u_cox)).exp_m1();
            let (rest, activated) = (capture * p_rest, capture * p_act);
            p_rest -= rest;
            p_act -= activated;
            p_bound[3] += rest + activated;
        }
        let plg = if input.plg_challenge { 1. } else { input.plasminogen_scale };
        let [cross, degraded, d, cleared] = microfibrin(hours, intensity, ctx.sepsis_drive, plg);
        f_cross[3] += fg * cross;
        f_degraded += fg * degraded;
        d_eq += fg * d;
        d_cleared += fg * cleared;
        fg *= 1. - (cross + degraded + d + cleared);
    }

    let bound_platelets_total_1e9: f64 = p_bound.iter().sum();
    let circulating_platelets_1e9_l = ((p_rest + p_act) / vb_l).max(0.0);
    let fibrinogen_g_l = (fg / vp_l).max(0.0);
    let d_dimer_proxy_mg_l = (1000.0 * d_eq / vp_l).max(0.0);

    let total_fg_equiv_end =
        fg + f_soft.iter().sum::<f64>() + f_cross.iter().sum::<f64>() + f_degraded + d_eq + d_cleared + f_lost;
    let fibrinogen_mass_residual_g = (total_fg_equiv_end - init_total_fg_equiv).abs();
    let total_plt_end = p_rest + p_act + bound_platelets_total_1e9 + p_lost;
    let platelet_count_residual_1e9 = (total_plt_end - init_total_plt).abs();

    let wound_seal_fraction = hill(f_cross[0], 0.15) * hill(p_bound[0], 8.0);
    let coronary_thrombus_index =
        bounded_union(&[hill(f_cross[1], 0.12), hill(p_bound[1], 6.0)]);
    let cerebral_thrombus_index =
        bounded_union(&[hill(f_cross[2], 0.12), hill(p_bound[2], 6.0)]);
    let venous_thrombus_index = hill(f_cross[4], 0.18);
    let pulmonary_embolism_index = hill(f_cross[5], 0.08);
    let tagged_lysis_fraction = if input.initial_crosslinked_fibrin_g > 0.0 {
        cumulative_tagged_lysed_g / (input.initial_crosslinked_fibrin_g + 0.05)
    } else {
        0.0
    };

    let beds_json: Vec<Value> = (0..6)
        .map(|j| {
            json!({
                "bed": BED_NAMES[j],
                "soft_fibrin_g": round6(f_soft[j]),
                "crosslinked_fibrin_g": round6(f_cross[j]),
                "bound_platelets_1e9": round4(p_bound[j]),
                "terminal_thrombin_nm": round3(t_conc[j]),
                "terminal_plasmin_nm": round3(pl_conc[j]),
            })
        })
        .collect();

    let mut json = json!({
        "active": true,
        "parameter_set": "mechanism_test_v1",
        "elapsed_min": round3(total_min),
        "inr": factors.inr(),
        "factor_kinetics": {
            "hours": hours,
            "hepatic_synthetic_reserve": input.hepatic_synthetic_reserve.min(hepatic.reserve),
            "vii": q_vii, "ix": q_ix, "x": q_x, "ii": q_ii,
            "thrombin_generated_nm_equiv": ii_ref * factors.converted,
            "role": "illustrative_systemic_turnover_and_pt_ratio"
        },
        "lytic_applied": lytic_applied,
        "circulating_platelets_1e9_l": round3(circulating_platelets_1e9_l),
        "resting_platelets_1e9": round4(p_rest),
        "activated_platelets_1e9": round4(p_act),
        "bound_platelets_total_1e9": round4(bound_platelets_total_1e9),
        "lost_platelets_1e9": round4(p_lost),
        "fibrinogen_g_l": round3(fibrinogen_g_l),
        "d_dimer_proxy_mg_l": round4(d_dimer_proxy_mg_l),
        "peak_thrombin_nm": round3(peak_thrombin_nm),
        "wound_seal_fraction": round4(wound_seal_fraction),
        "coronary_thrombus_index": round4(coronary_thrombus_index),
        "cerebral_thrombus_index": round4(cerebral_thrombus_index),
        "venous_thrombus_index": round4(venous_thrombus_index),
        "pulmonary_embolism_index": round4(pulmonary_embolism_index),
        "tagged_crosslinked_lysis_g": round6(cumulative_tagged_lysed_g),
        "tagged_lysis_fraction": round4(tagged_lysis_fraction),
        "warfarin_inr_proxy": ctx.warfarin_inr_proxy,
        "drug_effects_applied": {
            "u_vk": round4(u_vk),
            "u_p2y12": round4(u_p2),
            "u_cox": round4(u_cox),
            "u_xa": round4(u_xa),
            "u_iia": round4(u_iia),
            "u_hep": round4(u_hep),
            "u_lysis": round4(if lytic_applied { u_lytic_full } else { 0.0 }),
        },
        "drug_effects_scheduled": {
            "u_lysis": round4(u_lytic_full),
            "lytic_start_min": input.lytic_start_min,
        },
        "beds": beds_json,
        "mass_closure": {
            "fibrinogen_residual_g": fibrinogen_mass_residual_g,
            "platelet_residual_1e9": platelet_count_residual_1e9,
            "fg_g": round6(fg),
            "f_degraded_g": round6(f_degraded),
            "d_eq_g": round6(d_eq),
            "d_cleared_g": round6(d_cleared),
            "f_lost_g": round6(f_lost),
        },
        "pmids": COAGULATION_PMIDS,
        "role": "illustrative_mechanistic_coagulation_model",
        "scope": "6-bed mass-conserving hemostasis, platelet activation/aggregation, and plasmin fibrinolysis reduction. Indices (wound seal, thrombus/PE indices, D-dimer equivalent proxy) are illustrative mechanistic outputs, never clinical DIC diagnosis or patient thrombosis probability."
    });

    if let Some(ix) = input.inherited_ix {
        json["factor_ix_baseline_input"] = ix.attribution();
    }
    if input.type_i_at_deficiency {
        json["experimental_g3"] = json!({
            "SERPINC1": "heterozygous_type_i_deficiency",
            "antithrombin_activity_pct": 100.0 * at_rel,
            "scope": "Illustrative quantitative loss only. Excludes type II."
        });
    }
    if input.plg_challenge {
        json["experimental_g3"]["PLG"] = json!({
            "residual_01": input.plasminogen_scale,
            "tagged_crosslinked_lysis_g": round6(cumulative_tagged_lysed_g),
            "terminal_wound_plasmin_nm": round3(pl_conc[0]),
            "scope": "Preformed wound fibrin challenge only. No VTE prediction."
        });
    }
    CoagulationOutput {
        pt_ratio,
        relative,
        course: None,
        active: true,
        circulating_platelets_1e9_l,
        bound_platelets_total_1e9,
        fibrinogen_g_l,
        d_dimer_proxy_mg_l,
        peak_thrombin_nm,
        wound_seal_fraction,
        venous_thrombus_index,
        pulmonary_embolism_index,
        fibrinogen_mass_residual_g,
        platelet_count_residual_1e9,
        json,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn base_ctx(is_male: bool) -> CoagulationContext {
        CoagulationContext {
            is_male,
            horizon_days: 30.0,
            hct_fraction: if is_male { 0.45 } else { 0.40 },
            warfarin_vk_inhibition: 0.0,
            warfarin_inr_proxy: None,
            clopidogrel_p2y12_inhibition: 0.0,
            aspirin_cox_inhibition: 0.0,
            alteplase_drive: 0.0,
            trauma_wound_drive: 0.0,
            trauma_blood_loss_ml: 0.0,
            sepsis_drive: 0.0,
            plaque_instability_drive: 0.0,
            cancer_burden_drive: 0.0,
        }
    }

    #[test]
    fn factor_half_lives_alf_and_reversible_vk_blockade() {
        for male in [false, true] {
            let healthy = CoagulationInput { enabled: true, ..Default::default() };
            let alf = healthy.with_host_reserve(0.10);
            let mut prev = 1.;
            for h in [0., 1., 6., 12., 24., 48., 72., 720.] {
                let ctx = CoagulationContext { horizon_days: h / 24., ..base_ctx(male) };
                let rest = evaluate_coagulation(&healthy, ctx);
                assert_eq!(rest.json["inr"], 1.);
                let out = evaluate_coagulation(&alf, ctx);
                let values = &out.json["factor_kinetics"];
                for (field, half) in ["vii", "ix", "x", "ii"].iter().zip([6., 24., 40., 60.]) {
                    let exact = 0.10 + 0.90 * 2_f64.powf(-h / half);
                    assert!((values[*field].as_f64().unwrap() - exact).abs() < 1e-13);
                }
                let inr = out.json["inr"].as_f64().unwrap();
                assert!(inr >= prev && (h != 72. || inr > 3.));
                prev = inr;
                assert_eq!(out.peak_thrombin_nm, 0.); // no TF challenge
            }
            let mut on = 1.;
            let mut off = f64::INFINITY;
            for d in [1., 3., 5., 7.] {
                let ctx = CoagulationContext {
                    horizon_days: d, warfarin_vk_inhibition: 0.625, ..base_ctx(male)
                };
                let treated = evaluate_coagulation(&healthy, ctx).json["inr"].as_f64().unwrap();
                let wash = evaluate_coagulation(
                    &CoagulationInput { vk_inhibition_stop_h: Some(7. * 24.), ..healthy.clone() },
                    CoagulationContext { horizon_days: 7. + d, ..ctx },
                ).json["inr"].as_f64().unwrap();
                assert!(treated > on && wash < off && wash > 1.);
                on = treated;
                off = wash;
            }
            assert!(off < 1.1 && on > 2.);
        }
    }

    #[test]
    fn finite_warfarin_washout_preserves_turnover_and_consumption() {
        let on = 168.;
        let dose = 0.6235;
        let active = CoagulationInput { enabled: true, ..Default::default() };
        let stopped = CoagulationInput { vk_inhibition_stop_h: Some(on), ..active.clone() };
        for t in [0., 36., 72., 167.999, on] {
            assert_eq!(Factors::at(t, &stopped, dose, 0.).q, Factors::at(t, &active, dose, 0.).q);
        }
        let mut prior = Factors::at(on, &stopped, dose, 0.).inr();
        for hour in 1..=168 {
            let now = Factors::at(on + hour as f64, &stopped, dose, 0.).inr();
            assert!(now < prior && now > 1.);
            prior = now;
        }
        // Independent 1-minute forcing reference with concurrent consumption.
        let mut fine = Factors::at(on, &active, dose, 0.01);
        for minute in 1..=168*60 {
            let u = Factors::residual(dose, on, (minute as f64 - 0.5) / 60.);
            fine.advance(1./60., 1. - 0.93*u, 0.01);
            if [24*60, 65*60, 115*60, 168*60].contains(&minute) {
                let coarse = Factors::at(on + minute as f64 / 60., &stopped, dose, 0.01);
                for i in 0..4 { assert!((fine.q[i] - coarse.q[i]).abs() < 0.00005); }
                assert!((fine.converted - coarse.converted).abs() < 0.00005);
            }
        }
    }

    #[test]
    fn systemic_consumption_is_conservative_and_clocked() {
        for male in [false, true] {
            let x = CoagulationInput { enabled: true, ..Default::default() };
            let mut prior = (250., 0., 0.);
            for h in [6., 24., 48., 72.] {
                let out = evaluate_coagulation(&x, CoagulationContext {
                    horizon_days: h / 24., sepsis_drive: 0.85, ..base_ctx(male)
                });
                let generated = out.json["factor_kinetics"]["thrombin_generated_nm_equiv"]
                    .as_f64().unwrap();
                assert!(out.circulating_platelets_1e9_l < prior.0);
                assert!(out.d_dimer_proxy_mg_l > prior.1 && generated > prior.2);
                assert!(out.fibrinogen_mass_residual_g < 1e-11 && out.platelet_count_residual_1e9 < 1e-11);
                prior = (out.circulating_platelets_1e9_l, out.d_dimer_proxy_mg_l, generated);
            }
        }
        let x = CoagulationInput { hepatic_synthetic_reserve: 0.45, ..Default::default() };
        let direct = Factors::at(72., &x, 0.55, 0.014);
        for step in [1., 0.5, 0.25] {
            let mut f = Factors { q: [1.; 4], converted: 0. };
            for _ in 0..(72. / step) as usize {
                f.advance(step, 0.45 * (1. - 0.93 * 0.55), 0.014);
            }
            assert!((f.converted - direct.converted).abs() < 1e-13);
            for (a,b) in f.q.iter().zip(direct.q) {
                assert!((a - b).abs() < 1e-13);
            }
        }
    }

    #[test]
    fn plg_quantitative_challenge_is_local_to_preformed_fibrin() {
        for male in [false, true] {
            let mut input = CoagulationInput {
                enabled: true, elapsed_min: 60.0, initial_crosslinked_fibrin_g: 0.8,
                lytic_exposure: 1.0, venous_stasis_drive: 0.8,
                ..Default::default()
            };
            let reference = evaluate_coagulation(&input, base_ctx(male));
            input.bind_type_i_plg(0.0).unwrap();
            let absent = evaluate_coagulation(&input, base_ctx(male));
            assert!(reference.json["tagged_crosslinked_lysis_g"].as_f64().unwrap() > 0.0);
            assert_eq!(absent.json["tagged_crosslinked_lysis_g"], 0.0);
            assert_eq!(reference.venous_thrombus_index, absent.venous_thrombus_index);
            assert_eq!(reference.pulmonary_embolism_index, absent.pulmonary_embolism_index);
        }
    }

    #[test]
    fn c1_healthy_zero_tf_and_drug_only_clopidogrel_leave_count_unchanged() {
        for is_male in [false, true] {
            let h = evaluate_coagulation(
                &CoagulationInput {
                    enabled: true,
                    ..Default::default()
                },
                base_ctx(is_male),
            );
            assert_eq!(h.bound_platelets_total_1e9, 0.0);
            assert_eq!(h.d_dimer_proxy_mg_l, 0.0);
            assert_eq!(h.peak_thrombin_nm, 0.0);
            assert!((h.circulating_platelets_1e9_l - 250.0).abs() < 1e-9);
            assert!(h.fibrinogen_mass_residual_g < 1e-10);
            assert!(h.platelet_count_residual_1e9 < 1e-10);

            let clop_only = evaluate_coagulation(
                &CoagulationInput {
                    enabled: true,
                    ..Default::default()
                },
                CoagulationContext {
                    clopidogrel_p2y12_inhibition: 0.80,
                    ..base_ctx(is_male)
                },
            );
            assert!((clop_only.circulating_platelets_1e9_l - 250.0).abs() < 1e-9);
        }
    }

    #[test]
    fn c2_clopidogrel_cyp2c19_pm_vs_em_adp_aggregation() {
        let inp = CoagulationInput {
            enabled: true,
            elapsed_min: 30.0,
            adp_agonist_drive: 0.85,
            ..Default::default()
        };
        let pm = evaluate_coagulation(
            &inp,
            CoagulationContext {
                clopidogrel_p2y12_inhibition: 0.12,
                ..base_ctx(false)
            },
        );
        let em = evaluate_coagulation(
            &inp,
            CoagulationContext {
                clopidogrel_p2y12_inhibition: 0.78,
                ..base_ctx(false)
            },
        );
        assert!(
            pm.bound_platelets_total_1e9 > em.bound_platelets_total_1e9 * 2.5,
            "PM ({}) must have more residual aggregation than EM ({})",
            pm.bound_platelets_total_1e9,
            em.bound_platelets_total_1e9
        );
    }

    #[test]
    fn c3_alteplase_lyses_crosslinked_fibrin_with_identical_platelets_and_zero_soft_ddimer() {
        let xl_no_tpa = evaluate_coagulation(
            &CoagulationInput {
                enabled: true,
                elapsed_min: 60.0,
                initial_crosslinked_fibrin_g: 0.80,
                disable_platelet_binding: true,
                ..Default::default()
            },
            base_ctx(true),
        );
        let xl_tpa = evaluate_coagulation(
            &CoagulationInput {
                enabled: true,
                elapsed_min: 60.0,
                initial_crosslinked_fibrin_g: 0.80,
                lytic_exposure: 1.0,
                disable_platelet_binding: true,
                ..Default::default()
            },
            base_ctx(true),
        );
        assert!(xl_tpa.d_dimer_proxy_mg_l > xl_no_tpa.d_dimer_proxy_mg_l + 50.0);
        assert!((xl_tpa.circulating_platelets_1e9_l - xl_no_tpa.circulating_platelets_1e9_l).abs() < 1e-12);
        assert!(xl_tpa.fibrinogen_mass_residual_g < 1e-10);

        // Soft fibrin only -> exact 0.0 D-dimer proxy!
        let soft_only = evaluate_coagulation(
            &CoagulationInput {
                enabled: true,
                elapsed_min: 60.0,
                initial_soft_fibrin_g: 0.80,
                lytic_exposure: 1.0,
                disable_platelet_binding: true,
                ..Default::default()
            },
            base_ctx(true),
        );
        assert_eq!(soft_only.d_dimer_proxy_mg_l, 0.0);

        // Zero plasminogen -> zero induced lysis!
        let no_pg = evaluate_coagulation(
            &CoagulationInput {
                enabled: true,
                elapsed_min: 60.0,
                initial_crosslinked_fibrin_g: 0.80,
                lytic_exposure: 1.0,
                plasminogen_scale: 0.0,
                disable_platelet_binding: true,
                ..Default::default()
            },
            base_ctx(true),
        );
        assert_eq!(no_pg.d_dimer_proxy_mg_l, 0.0);
    }

    #[test]
    fn c4_venous_embolisation_toggle_and_mass_closure() {
        let no_ven = evaluate_coagulation(
            &CoagulationInput {
                enabled: true,
                elapsed_min: 120.0,
                wound_tf_drive: 0.7,
                disseminated_tf_drive: 0.6,
                venous_stasis_drive: 0.0,
                ..Default::default()
            },
            base_ctx(false),
        );
        assert_eq!(no_ven.pulmonary_embolism_index, 0.0);

        let with_ven = evaluate_coagulation(
            &CoagulationInput {
                enabled: true,
                elapsed_min: 120.0,
                venous_stasis_drive: 0.9,
                ..Default::default()
            },
            base_ctx(false),
        );
        let no_emb = evaluate_coagulation(
            &CoagulationInput {
                enabled: true,
                elapsed_min: 120.0,
                venous_stasis_drive: 0.9,
                embolisation_rate_scale: 0.0,
                ..Default::default()
            },
            base_ctx(false),
        );
        assert!(with_ven.pulmonary_embolism_index > 0.05);
        assert_eq!(no_emb.pulmonary_embolism_index, 0.0);
        assert!(with_ven.fibrinogen_mass_residual_g < 1e-10);
        assert!(with_ven.platelet_count_residual_1e9 < 1e-10);
    }
}
