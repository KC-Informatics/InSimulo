//! Illustrative pure-Rust surgical incision, penetrating trauma and cortical
//! Fracture Biomechanics Engine (Section E).
//!
//! Seeded host variation is deterministic. See docs/INJURY_REPAIR.md for scope.
//! Implements two clinically grounded mechanistic trauma & biomechanics tools on the living-body clock:
//!   1. Penetrating Trauma & Surgical Incision (`skin`, `chest_pleura`, `radial_artery`,
//!      `femoral_artery`, `carotid_artery`, `liver`, `spleen`):
//!      - Sex-specific circulating blood volume (`4300 mL` female_ref vs `5200 mL` male_ref; illustrative adult reference baseline)
//!      - Strictly mass-conserving acute haemorrhage ODE & ATLS Shock Classes I-IV (<15%, 15-30%,
//!        30-40%, >40% volume loss), MAP/HR/lactate/prerenal eGFR coupling, anatomically specific
//!        interventions (`tourniquet`, `pressure_suture`, `needle_decompression`, `fluids_blood`)
//!      - Tension pneumothorax (`chest_pleura`) intrapleural pressure surge, lung collapse,
//!        mediastinal shift -> venous return/CO drop & live PaO2/SaO2 hypoxaemia + needle decompression
//!      - 60-day phased cutaneous repair (haemostasis -> neutrophils/M1 -> M2/fibroblasts -> collagen)
//!   2. Contusion and skeletal injury (`soft_tissue`, `femur`, `tibia`, `ribs`, `head`):
//!      - Sex- and bone-specific cortical stress vs ultimate fracture threshold
//!      - Shaft repair, alignment, nonunion and open wound complications during fracture
//!        healing (haematoma -> soft callus -> hard woven-bone callus -> cortical remodeling)
//!      - Rib fracture & pulmonary contusion hypoxaemia coupling into live PaO2/SaO2
//!      - Cranial impact -> acute subdural haematoma & Monro-Kellie exponential ICP / CPP / consciousness
//!
//! Live NCBI PubMed XML-verified, ZERO-retraction references (explicit evidence types):
//! - Einhorn & Gerstenfeld 2015 Nat Rev Rheumatol (PMID 25266456; review): 4-phase fracture healing.
//! - Mutschler et al. 2014 Injury (PMID 25284231; review): ATLS hypovolaemic shock classification.
//! - Gurtner et al. 2008 Nature (PMID 18480812; review): cutaneous wound repair & regeneration.
//! - McRoberts, McKechnie & Leigh-Smith 2005 Emerg Med J (PMID 16046774; case report): tension pneumothorax.
//! - Stocchetti & Maas 2014 N Engl J Med (PMID 24869722; review): traumatic intracranial hypertension (ICP/CPP).
//! - Morgan, Unnikrisnan & Hussein 2018 Annu Rev Biomed Eng (PMID 29865872; review): cortical bone mechanics.
//!
//! Strict peer-review invariants enforced by design:
//! - Strict `as-of` causality: future interventions (`intervention_delay_min >= elapsed_min`) NEVER
//!   modify earlier physiological state.
//! - Strict continuity at 0: zero or infinitesimal (`1e-9`) depth / energy yields near-zero response.
//! - Strict conservation & irreversibility: blood loss cannot exceed circulating volume; fractures
//!   never instantaneously unite at Day 1.
//!
//! Scope: Illustrative mechanistic trauma & fracture biomechanics — numerical kinetic constants and
//! thresholds are illustrative model choices, NOT emergency triage, surgical planning, or dosing guidance.

#[path = "fracture_repair.rs"]
mod fracture_repair;
pub use fracture_repair::FractureContext;

use serde::Deserialize;
use serde_json::{json, Value};

pub const TRAUMA_BIOMECH_PMIDS: [&str; 6] = [
    "25266456", // Einhorn & Gerstenfeld 2015 Nat Rev Rheumatol (review — fracture healing)
    "25284231", // Mutschler et al. 2014 Injury (review — ATLS hypovolaemic shock)
    "18480812", // Gurtner et al. 2008 Nature (review — cutaneous wound repair)
    "16046774", // McRoberts, McKechnie & Leigh-Smith 2005 Emerg Med J (case report — tension pneumothorax)
    "24869722", // Stocchetti & Maas 2014 NEJM (review — traumatic intracranial hypertension)
    "29865872", // Morgan et al. 2018 Annu Rev Biomed Eng (review — bone mechanical properties)
];

fn default_length_mm() -> f64 {
    20.0
}
fn default_none_str() -> String {
    "none".to_owned()
}
fn round3(x: f64) -> f64 {
    (x * 1000.0).round() / 1000.0
}
fn round4(x: f64) -> f64 {
    (x * 10000.0).round() / 10000.0
}
fn smoothstep(t: f64) -> f64 {
    let u = t.clamp(0.0, 1.0);
    u * u * (3.0 - 2.0 * u)
}

#[derive(Debug, Clone, Deserialize, serde::Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct PenetratingInput {
    pub site: String,
    #[serde(default)]
    pub depth_mm: f64,
    #[serde(default = "default_length_mm")]
    pub length_mm: f64,
    #[serde(default)]
    pub intervention_delay_min: Option<f64>,
    #[serde(default = "default_none_str")]
    pub intervention: String,
    #[serde(default)]
    pub elapsed_minutes: Option<f64>,
}

#[derive(Debug, Clone, PartialEq, serde::Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BluntImpactInput {
    #[serde(default)]
    pub fracture_context: Option<FractureContext>,
    pub site: String,
    #[serde(default)]
    pub energy_joules: f64,
    #[serde(default)]
    pub immobilized: bool,
    #[serde(default)]
    pub intervention_delay_min: Option<f64>,
    #[serde(default)]
    pub elapsed_minutes: Option<f64>,
}

const FRACTURE_DAY_US: u64 = 86_400_000_000;
const MAX_FRACTURE_ELAPSED_US: u64 = 36_525 * FRACTURE_DAY_US;

fn cortical_threshold(site: &str, is_male: bool) -> (f64, f64) {
    match (site, is_male) {
        ("femur", true) => (155.0_f64, 380.0_f64),
        ("femur", false) => (135.0_f64, 290.0_f64),
        ("tibia", true) => (145.0_f64, 260.0_f64),
        ("tibia", false) => (128.0_f64, 200.0_f64),
        ("ribs", true) => (105.0_f64, 95.0_f64),
        ("ribs", false) => (92.0_f64, 75.0_f64),
        ("head", true) => (115.0_f64, 120.0_f64),
        ("head", false) => (104.0_f64, 100.0_f64),
        _ => (150.0, 300.0),
    }
}

use crate::genetic_profile::CorticalThreshold;

pub(crate) fn long_bone(b: &BluntImpactInput) -> bool {
    b.energy_joules > 0. && matches!(b.site.trim().to_ascii_lowercase().as_str(), "femur" | "tibia")
}

// Keep the load-to-stress calibration independent of bone strength.
// Only failure resistance changes, never the incident stress, background
// contusion drive, healing rate or a separate fracture hazard.
fn cortical_load(b: &BluntImpactInput, is_male: bool, inherited: Option<CorticalThreshold>) -> (f64, f64, f64) {
    let (reference, energy) = cortical_threshold(&b.site.trim().to_ascii_lowercase(), is_male);
    let stress = reference * (b.energy_joules.clamp(0., 2000.) / energy).sqrt();
    let strength = reference * inherited.filter(|_| long_bone(b)).map_or(1., |c| c.multiplier);
    (stress, strength, stress / reference)
}

pub(crate) fn is_fractured(b: &BluntImpactInput, is_male: bool, inherited: Option<CorticalThreshold>) -> bool {
    let site = b.site.trim().to_ascii_lowercase();
    let energy = b.energy_joules.clamp(0.0, 2000.0);
    if energy <= 0.0 || site == "soft_tissue" {
        return false;
    }
    let (stress, strength, _) = cortical_load(b, is_male, inherited);
    stress >= strength
}

/// Saved fracture-healing course persisted across `LifeCheckpoint` restarts.
/// Owns fracture identity, onset host modifiers, and exact elapsed clock (`elapsed_us`).
#[derive(Debug, Clone, PartialEq, serde::Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct FractureHistory {
    pub(crate) impact: BluntImpactInput,
    pub(crate) elapsed_us: u64,
    #[serde(default)]
    pub(crate) smoker_at_entry: bool,
    #[serde(default)]
    pub(crate) glycaemic_burden: f64,
}

impl FractureHistory {
    pub(crate) fn new(
        b: &BluntImpactInput,
        elapsed_us: u64,
        smoker_at_entry: bool,
        glycaemic_burden: f64,
    ) -> Self {
        let mut impact = b.clone();
        impact.site = impact.site.trim().to_ascii_lowercase();
        impact.elapsed_minutes = None;
        if let Some(ctx) = impact.fracture_context.as_mut() {
            ctx.smoker_at_entry = false;
            ctx.glycaemic_burden = 0.0;
        }
        Self {
            impact,
            elapsed_us,
            smoker_at_entry,
            glycaemic_burden,
        }
    }

    pub(crate) fn matches_request(&self, incoming: &BluntImpactInput) -> bool {
        let a_site = self.impact.site.trim().to_ascii_lowercase();
        let b_site = incoming.site.trim().to_ascii_lowercase();
        a_site == b_site
            && self.impact.energy_joules == incoming.energy_joules
            && self.impact.immobilized == incoming.immobilized
            && self.impact.intervention_delay_min == incoming.intervention_delay_min
            && self
                .impact
                .fracture_context
                .unwrap_or_default()
                .identity_eq(incoming.fracture_context.unwrap_or_default())
    }

    pub(crate) fn validate(&self, is_male: bool, inherited: Option<CorticalThreshold>) -> Result<(), String> {
        if self.impact.elapsed_minutes.is_some() {
            return Err(
                "checkpoint.fracture_history.impact.elapsed_minutes must be omitted".into(),
            );
        }
        TraumaBiomechInput {
            haemorrhage: None,
            penetrating: None,
            blunt_impact: Some(self.impact.clone()),
        }
        .validate()?;
        if !is_fractured(&self.impact, is_male, inherited) {
            return Err(
                "checkpoint.fracture_history does not meet fracture threshold for subject".into(),
            );
        }
        if self.elapsed_us > MAX_FRACTURE_ELAPSED_US {
            return Err("checkpoint.fracture_history.elapsed_us exceeds supported range".into());
        }
        if !self.glycaemic_burden.is_finite() || !(0.0..=1.0).contains(&self.glycaemic_burden) {
            return Err(
                "checkpoint.fracture_history.glycaemic_burden must be finite and within 0..=1"
                    .into(),
            );
        }
        Ok(())
    }

    pub(crate) fn advance(&self, dt_us: u64) -> Result<Self, String> {
        let elapsed_us = self
            .elapsed_us
            .checked_add(dt_us)
            .ok_or_else(|| "fracture healing clock overflow".to_string())?;
        if elapsed_us > MAX_FRACTURE_ELAPSED_US {
            return Err("fracture healing clock exceeds supported range".into());
        }
        Ok(Self {
            impact: self.impact.clone(),
            elapsed_us,
            smoker_at_entry: self.smoker_at_entry,
            glycaemic_burden: self.glycaemic_burden,
        })
    }
}

pub mod exchange;
#[cfg(test)]
mod host_tests;

/// Controlled volume-loss protocol, independent of a wound geometry.
/// The absolute course clock is the time since haemorrhage onset.
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Haemorrhage {
    pub whole_blood_loss_ml: f64,
    pub bleed_duration_min: f64,
    #[serde(default)]
    pub crystalloid_ml: f64,
    #[serde(default, alias = "prbc_ml")]
    pub packed_rbc_ml: f64,
    #[serde(default)]
    pub resuscitation_start_min: f64,
    #[serde(default = "infusion_time")]
    pub infusion_duration_min: f64,
    pub elapsed_minutes: Option<f64>,
    #[serde(default = "trauma_dt")]
    pub max_step_min: f64,
}
fn infusion_time() -> f64 {
    30.
}
fn trauma_dt() -> f64 {
    1.
}

#[derive(Debug, Clone, Copy, Default)]
struct BleedState {
    lost: f64,
    cells_lost: f64,
    crystals: f64,
    packed: f64,
    // Net isotonic fluid displaced from blood into interstitium,
    // negative during endogenous transcapillary refill.
    tissue: f64,
    reflex: f64,
    lactate_excess: f64,
    steps: usize,
}

#[derive(Clone, Copy)]
struct ReferenceBlood {
    blood: f64,
    cells: f64,
    pulse: f64,
    output: f64,
    dissolved: f64,
    bound: f64,
    baseline_content: f64,
}
#[derive(Debug)]
struct Perfusion {
    blood: f64,
    cells: f64,
    hct: f64,
    map: f64,
    pulse: f64,
    sbp: f64,
    output: f64,
    resistance: f64,
    delivery: f64,
    delivery_ratio: f64,
    reflex_target: f64,
}
// Binary fixed-point mL transfers ensure exported component sums close
// at the mL scale even when adding a litre-scale bolus and a tiny loss.
fn volume_ml(x: f64) -> f64 {
    (x * 268435456.).round() / 268435456.
}
const PACKED_HCT: f64 = 3. / 5.;
// Quantize the bag once in *five* equal subvolumes. Three cell parts
// and two carrier parts are exactly representable on the same binary
// grid. Rounding the derived RBC amount separately broke the stated
// fraction on fractional infusion clocks. All bounds fit in 53 bits.
fn packed_ml(x: f64) -> f64 {
    let scale = (1u64 << 32) as f64;
    5. * (x * scale / 5.).round() / scale
}
impl ReferenceBlood {
    fn new(male: bool, pao2: f64) -> Self {
        let blood = if male { 5200. } else { 4300. };
        let hct = if male { 0.44 } else { 0.40 };
        let pulse = if male { 66. } else { 72. };
        // At fixed arterial PO2 oxygen content is affine in haematocrit.
        let dissolved = crate::gen::oxygen::blood_o2_content(pao2, 0.);
        let bound = crate::gen::oxygen::blood_o2_content(pao2, 1.) - dissolved;
        Self {
            blood,
            cells: volume_ml(blood * hct),
            pulse,
            output: pulse * if male { 0.076 } else { 0.064 },
            dissolved,
            bound,
            baseline_content: dissolved + bound * hct,
        }
    }
}
impl BleedState {
    fn cells(self, r: ReferenceBlood) -> f64 {
        r.cells + PACKED_HCT * self.packed - self.cells_lost
    }
    fn blood(self, r: ReferenceBlood) -> f64 {
        r.blood + self.packed + self.crystals - self.lost - self.tissue
    }
    fn perfusion(self, r: ReferenceBlood) -> Perfusion {
        let blood = self.blood(r);
        let cells = self.cells(r);
        let hct = cells / blood;
        // Venous filling and the stressed-volume fraction both decline
        // with volume. The reflex recruits HR and SVR until the finite
        // compensatory reserve is spent (28346013, 26950588).
        let deficit = 1. - blood / r.blood;
        let sv = if deficit >= 0. {
            (1. - deficit) * (1. - deficit / 0.70)
        } else {
            1. + 0.25 * (-deficit) / (0.25 - deficit)
        };
        let needed = (1. / sv.sqrt() - 1.).max(0.);
        let reflex_target = needed / (1. + (needed / 0.44).powi(4)).sqrt().sqrt();
        let pulse = r.pulse * (1. + 1.25 * self.reflex);
        let output = r.output * sv * (pulse / r.pulse);
        let resistance = (90. - 4.) / r.output * (1. + 0.75 * self.reflex);
        let map = 4. + output * resistance;
        let sbp = map + (2. / 3.) * 42. * sv;
        let content = r.dissolved + r.bound * hct;
        let base = r.baseline_content;
        let delivery = 1000. * output * content;
        let delivery_ratio = (output / r.output) * (content / base);
        Perfusion {
            blood,
            cells,
            hct,
            map,
            sbp,
            pulse,
            output,
            resistance,
            delivery,
            delivery_ratio,
            reflex_target,
        }
    }
    fn report(self, r: ReferenceBlood, time: f64) -> Value {
        let p = self.perfusion(r);
        let red_in = self.packed * PACKED_HCT;
        let plasma = p.blood - p.cells;
        let plasma_lost = self.lost - self.cells_lost;
        let plasma_in = self.crystals + self.packed - red_in;
        let pct = 100. * self.lost / r.blood;
        json!({"elapsed_minutes":time,"steps":self.steps,"atls_class":classify_atls(pct),"gross_loss_pct":pct,
            "blood_volume_ml":p.blood,"rbc_volume_ml":p.cells,"plasma_volume_ml":plasma,
            "blood_volume_baseline_ml":r.blood,"rbc_baseline_ml":r.cells,"plasma_baseline_ml":r.blood-r.cells,
            "whole_blood_loss_ml":self.lost,"rbc_lost_ml":self.cells_lost,"plasma_lost_ml":plasma_lost,
            "crystalloid_infused_ml":self.crystals,"packed_rbc_infused_ml":self.packed,
            "rbc_in_ml":red_in,"plasma_in_ml":plasma_in,"packed_hct":PACKED_HCT,
            "net_transfer_to_interstitium_ml":self.tissue,
            "hct_fraction":p.hct,"hb_g_dl":p.hct*100.*crate::gen::oxygen::O2_PER_ML_RBC/1.34,
            "map_mmhg":p.map,"systolic_mmhg":p.sbp,"heart_rate_bpm":p.pulse,
            "shock_index":p.pulse/p.sbp,"cardiac_output_l_min":p.output,"svr_mmhg_min_l":p.resistance,
            "oxygen_delivery_ml_min":p.delivery,"relative_oxygen_delivery":p.delivery_ratio,
            "lactate_mmol_l":1.+self.lactate_excess,
            "balance":{"blood_ml":r.blood+self.packed+self.crystals-self.lost-self.tissue-p.blood,
                "rbc_ml":r.cells+red_in-self.cells_lost-p.cells,
                "plasma_ml":r.blood-r.cells+plasma_in-plasma_lost-self.tissue-plasma},
            "evidence_status":"illustrative","evidence_pmids":["25284231","28346013","31365489","2910162"]})
    }
}
impl Haemorrhage {
    fn validate(self) -> Result<(), String> {
        if self.whole_blood_loss_ml > 3000. {
            return Err("whole_blood_loss_ml exceeds the 3000 mL acute haemorrhage model limit".into());
        }
        if !self.whole_blood_loss_ml.is_finite() || self.whole_blood_loss_ml < 0.
            || !(0.1..=1440.).contains(&self.bleed_duration_min)
            || !(0.0..=4000.).contains(&self.crystalloid_ml)
            || !(0.0..=3000.).contains(&self.packed_rbc_ml)
            || !(0.0..=1440.).contains(&self.resuscitation_start_min)
            || !(0.1..=1440.).contains(&self.infusion_duration_min)
            || !(0.0625..=2.).contains(&self.max_step_min)
            || self
                .elapsed_minutes
                .is_some_and(|t| !(0.0..=1440.).contains(&t))
        {
            return Err("invalid acute haemorrhage course volume, timing or step".into());
        }
        Ok(())
    }
    // One schedule for the local observation and the external boundary.
    fn amounts(self, t: f64) -> (f64, f64, f64) {
        let f = ((t - self.resuscitation_start_min) / self.infusion_duration_min).clamp(0., 1.);
        (
            volume_ml(self.whole_blood_loss_ml * (t / self.bleed_duration_min).min(1.)),
            volume_ml(self.crystalloid_ml * f),
            packed_ml(self.packed_rbc_ml * f),
        )
    }

    fn simulate(self, r: ReferenceBlood, until: f64) -> BleedState {
        let mut s = BleedState::default();
        let mut t = 0.;
        let start = self.resuscitation_start_min;
        let end = start + self.infusion_duration_min;
        while t < until {
            let mut next = (t + self.max_step_min).min(until);
            for boundary in [start, end, self.bleed_duration_min] {
                if t < boundary {
                    next = next.min(boundary);
                }
            }
            let dt = next - t;
            let (lost, crystals, packed) = self.amounts(next);
            // Midpoint mixing. A scheduled withdrawal samples the current
            // RBC fraction, including concurrent infusion and dilution.
            let mut mid = s;
            mid.crystals = 0.5 * (s.crystals + crystals);
            mid.packed = 0.5 * (s.packed + packed);
            let fraction = mid.cells(r) / mid.blood(r);
            let cells_lost = s.cells_lost + volume_ml((lost - s.lost) * fraction);
            mid.lost = 0.5 * (lost + s.lost);
            mid.cells_lost = 0.5 * (s.cells_lost + cells_lost);
            // Two-space extracellular distribution. Crystalloid redistributes
            // while colloid-poor interstitial fluid refills depleted plasma.
            // The total transfer is signed; no mass disappears (31365489).
            let target = 0.75 * mid.crystals - 0.12 * mid.lost;
            let tissue = volume_ml(s.tissue + (target - s.tissue) * -(-dt / 30.).exp_m1());
            mid.tissue = 0.5 * (s.tissue + tissue);
            let p = mid.perfusion(r);
            let reflex = s.reflex + (p.reflex_target - s.reflex) * -(-dt / 1.5).exp_m1();
            let delivery =
                p.delivery_ratio * (1. + 0.625 * (reflex - s.reflex) / (1. + 1.25 * s.reflex));
            // Anaerobic load and recovery use perfusion, not the class label.
            let oxygen_debt = (1. - delivery / 0.75).max(0.);
            let clearance = (0.25 + 0.75 * delivery) / 30.;
            let production = 0.30 * oxygen_debt;
            let lactate_excess = s.lactate_excess
                + (production / clearance - s.lactate_excess) * -(-clearance * dt).exp_m1();
            s = BleedState {
                lost,
                crystals,
                packed,
                tissue,
                cells_lost,
                reflex,
                lactate_excess,
                steps: s.steps + 1,
            };
            t = next;
        }
        s
    }
}

#[derive(Debug, Clone, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TraumaBiomechInput {
    #[serde(default)]
    pub haemorrhage: Option<Haemorrhage>,
    #[serde(default)]
    pub penetrating: Option<PenetratingInput>,
    #[serde(default)]
    pub blunt_impact: Option<BluntImpactInput>,
}

const PENETRATING_SITES: &[&str] = &[
    "skin",
    "chest_pleura",
    "radial_artery",
    "femoral_artery",
    "carotid_artery",
    "liver",
    "spleen",
];

const PENETRATING_INTERVENTIONS: &[&str] = &[
    "none",
    "pressure_suture",
    "tourniquet",
    "needle_decompression",
    "fluids_blood",
];

const BLUNT_SITES: &[&str] = &["femur", "tibia", "ribs", "head", "soft_tissue"];

impl TraumaBiomechInput {
    pub fn validate(&self) -> Result<(), String> {
        if let Some(protocol) = self.haemorrhage {
            protocol.validate()?;
            if self.penetrating.is_some() || self.blunt_impact.is_some() {
                return Err("explicit trauma haemorrhage and anatomical loss cannot be combined".into());
            }
        }
        if let Some(ref p) = self.penetrating {
            let site = p.site.trim().to_ascii_lowercase();
            if !PENETRATING_SITES.contains(&site.as_str()) {
                return Err(format!(
                    "unknown trauma.penetrating.site '{}' (expected one of {:?})",
                    p.site, PENETRATING_SITES
                ));
            }
            if !p.depth_mm.is_finite() || !(0.0..=150.0).contains(&p.depth_mm) {
                return Err("trauma.penetrating.depth_mm must be within 0..=150".into());
            }
            if !p.length_mm.is_finite() || !(0.0..=300.0).contains(&p.length_mm) {
                return Err("trauma.penetrating.length_mm must be within 0..=300".into());
            }
            if let Some(d) = p.intervention_delay_min {
                if !d.is_finite() || !(0.0..=10080.0).contains(&d) {
                    return Err("trauma.penetrating.intervention_delay_min must be within 0..=10080".into());
                }
            }
            let iv = p.intervention.trim().to_ascii_lowercase();
            if !PENETRATING_INTERVENTIONS.contains(&iv.as_str()) {
                return Err(format!(
                    "unknown trauma.penetrating.intervention '{}' (expected one of {:?})",
                    p.intervention, PENETRATING_INTERVENTIONS
                ));
            }
            if let Some(em) = p.elapsed_minutes {
                if !em.is_finite() || !(0.0..=5_256_000.0).contains(&em) {
                    return Err("trauma.penetrating.elapsed_minutes must be within 0..=5256000".into());
                }
            }
        }
        if let Some(ref b) = self.blunt_impact {
            let site = b.site.trim().to_ascii_lowercase();
            if let Some(c) = b.fracture_context {
                c.validate(&site)?;
            }
            if !BLUNT_SITES.contains(&site.as_str()) {
                return Err(format!(
                    "unknown trauma.blunt_impact.site '{}' (expected one of {:?})",
                    b.site, BLUNT_SITES
                ));
            }
            if !b.energy_joules.is_finite() || !(0.0..=2000.0).contains(&b.energy_joules) {
                return Err("trauma.blunt_impact.energy_joules must be within 0..=2000".into());
            }
            if let Some(d) = b.intervention_delay_min {
                if !d.is_finite() || !(0.0..=10080.0).contains(&d) {
                    return Err("trauma.blunt_impact.intervention_delay_min must be within 0..=10080".into());
                }
            }
            if let Some(em) = b.elapsed_minutes {
                if !em.is_finite() || !(0.0..=5_256_000.0).contains(&em) {
                    return Err("trauma.blunt_impact.elapsed_minutes must be within 0..=5256000".into());
                }
            }
        }
        Ok(())
    }
}

#[derive(Debug, Clone)]
pub struct TraumaBiomechOutput {
    // Relative microseconds and whole-blood L/h from the existing acute course.
    pub(crate) loss_intervals: Vec<(u64,u64,f64)>,
    pub json: Value,
    pub skin_impact_visual: Option<Value>,
    pub patient_deceased: bool,
    pub time_of_death_min: Option<f64>,
    pub lethal_cause: Option<&'static str>,
    pub blunt_cutaneous_damage: f64,
    pub skin_vascular_leakiness: f64,
    pub skin_bm_integrity_drop: f64,
    pub skin_edema_01: f64,
    pub skin_fibrin_clot_01: f64,
    pub skin_platelet_plug_01: f64,
    pub skin_neutrophil_drive_01: f64,
    pub pao2_drop_mmhg: f64,
    pub egfr_drop_ml_min: f64,
    pub hct_delta: f64,
    pub trauma_icp_mmhg: f64,
}

fn cutaneous_repair_json(wound_scale: f64, repair_days: f64) -> Value {
    // 60-day phased cutaneous repair strictly as-of repair_days (Gurtner 2008 Nature PMID 18480812)
    let neut = wound_scale * (repair_days / 1.2).min(1.0) * (-(repair_days - 1.5).max(0.0) / 2.2).exp();
    let m1 = wound_scale * smoothstep(repair_days / 2.0) * (-(repair_days - 3.0).max(0.0) / 3.5).exp();
    let m2 = wound_scale * smoothstep((repair_days - 2.0) / 4.0) * (-(repair_days - 7.0).max(0.0) / 8.0).exp();
    let fib = wound_scale * smoothstep((repair_days - 3.0) / 6.0) * (-(repair_days - 14.0).max(0.0) / 28.0).exp();
    // Cutaneous tensile strength recovers gradually over 60 days toward ~80% of intact skin
    let repair_progress = 1.0 - (-repair_days / 22.0).exp();
    let tensile_frac = (1.0 - wound_scale * (1.0 - 0.80 * repair_progress)).clamp(0.0, 1.0);
    let repair_phase = if wound_scale < 1e-4 {
        "intact"
    } else if repair_days < 1.0 {
        "haemostasis"
    } else if repair_days < 4.0 {
        "inflammatory_neutrophil_m1"
    } else if repair_days < 14.0 {
        "proliferative_m2_fibroblast"
    } else {
        "remodeling_collagen_maturation"
    };
    json!({
        "phase": repair_phase,
        "neutrophil_activity": round4(neut.clamp(0.0, 1.0)),
        "m1_macrophage_activity": round4(m1.clamp(0.0, 1.0)),
        "m2_macrophage_activity": round4(m2.clamp(0.0, 1.0)),
        "fibroblast_activity": round4(fib.clamp(0.0, 1.0)),
        "collagen_tensile_strength_fraction": round4(tensile_frac),
    })
}

fn classify_atls(loss_pct: f64) -> &'static str {
    if loss_pct < 0.5 {
        "none"
    } else if loss_pct < 15.0 {
        "class_i"
    } else if loss_pct < 30.0 {
        "class_ii"
    } else if loss_pct < 40.0 {
        "class_iii"
    } else {
        "class_iv"
    }
}

/// Evaluate Section E Clinical Penetrating Trauma & Cortical Fracture Biomechanics.
/// Strictly neutral (`active: false`, 0 deltas) when both sub-inputs are omitted or zero.
pub fn evaluate_trauma_biomech(
    input: &TraumaBiomechInput,
    is_male: bool,
    horizon_days: f64,
    baseline_pao2_mmhg: f64,
) -> TraumaBiomechOutput {
    evaluate_trauma_biomech_with_coag(
        input,
        is_male,
        horizon_days,
        baseline_pao2_mmhg,
        0.0,
        0.0,
        false,
    )
}

/// Evaluate Section E Clinical Trauma & Fracture Biomechanics with continuous sub-second
/// real-time resolution and optional coagulation/antiplatelet impairment coupling.
/// When `anticoag_impairment_01 == 0.0`, `antiplatelet_impairment_01 == 0.0`, and
/// `emit_visual_when_inactive == false`, all legacy fields remain 100% bit-exact.
#[allow(clippy::too_many_arguments)]
pub fn evaluate_trauma_biomech_with_coag(
    input: &TraumaBiomechInput,
    is_male: bool,
    horizon_days: f64,
    baseline_pao2_mmhg: f64,
    anticoag_impairment_01: f64,
    antiplatelet_impairment_01: f64,
    emit_visual_when_inactive: bool,
) -> TraumaBiomechOutput {
    evaluate_individual(input, is_male, horizon_days, baseline_pao2_mmhg,
        anticoag_impairment_01, antiplatelet_impairment_01, emit_visual_when_inactive, None)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn evaluate_individual(
    input: &TraumaBiomechInput,
    is_male: bool,
    horizon_days: f64,
    baseline_pao2_mmhg: f64,
    anticoag_impairment_01: f64,
    antiplatelet_impairment_01: f64,
    emit_visual_when_inactive: bool,
    inherited: Option<CorticalThreshold>,
) -> TraumaBiomechOutput {
    let anticoag = anticoag_impairment_01.clamp(0.0, 1.0);
    let antiplt = antiplatelet_impairment_01.clamp(0.0, 1.0);
    let clot_tau_mult = 1.0 + 2.8 * anticoag + 0.6 * antiplt;
    let bleed_anticoag_mult = 1.0 + 0.75 * anticoag + 0.25 * antiplt;

    // Illustrative adult reference circulating blood volumes (~4.3 L female_ref vs ~5.2 L male_ref)
    let total_blood_vol_ml = if is_male { 5200.0_f64 } else { 4300.0_f64 };
    let max_total_loss_ml = 0.75 * total_blood_vol_ml;
    let mut pao2_drop_mmhg = 0.0_f64;
    let mut egfr_drop_ml_min = 0.0_f64;
    let mut hct_delta = 0.0_f64;
    let mut effective_map_mmhg = 90.0_f64;
    let mut loss_intervals = Vec::new();
    let mut pen_cum_loss_ml = 0.0_f64;
    let mut pen_resus_ml = 0.0_f64;
    let mut pen_pleural_air = 0.0_f64;
    let mut pen_inst_bleed_rate_ml_min = 0.0_f64;
    let mut pen_elapsed_min_opt: Option<f64> = None;
    let mut pen_injury_sev = 0.0_f64;
    let mut pen_wound_scale = 0.0_f64;
    let mut pen_death_min: Option<f64> = None;

    // ========================================================================
    // TOOL 1 — PENETRATING TRAUMA / SURGICAL INCISION
    // ========================================================================
    let mut pen_json = if let Some(ref p) = input.penetrating {
        let site = p.site.trim().to_ascii_lowercase();
        let depth = p.depth_mm.clamp(0.0, 150.0);
        let length = p.length_mm.clamp(0.0, 300.0);
        let elapsed_min = p
            .elapsed_minutes
            .unwrap_or_else(|| (horizon_days * 1440.0).max(0.0))
            .clamp(0.0, 5_256_000.0);
        let elapsed_days = elapsed_min / 1440.0;
        let iv = p.intervention.trim().to_ascii_lowercase();
        let iv_requested = iv != "none";
        let delay_min = p
            .intervention_delay_min
            .unwrap_or(if iv_requested { 0.0 } else { 1.0e9 });
        // Integrate up to 24 h (1440 min) acute haemodynamic window so late interventions up to 24 h
        // actually propagate; `intervention_applied_as_of` is set strictly when a treated substep (`dt > 1e-12`) executes.
        let acute_min = elapsed_min.min(1440.0);

        let active = depth > 0.0 && length > 0.0;
        if !active {
            json!({
                "active": false,
                "site": site,
                "depth_mm": round3(depth),
                "length_mm": round3(length),
                "elapsed_minutes": round3(elapsed_min),
                "acute_integration_window_min": round3(acute_min),
                "blood_volume_baseline_ml": total_blood_vol_ml,
                "cumulative_blood_loss_ml": 0.0,
                "net_volume_deficit_ml": 0.0,
                "blood_loss_pct": 0.0,
                "atls_shock_class": "none",
                "map_mmhg": 90.0,
                "heart_rate_bpm": 70.0,
                "lactate_mmol_l": 1.0,
                "egfr_drop_ml_min": 0.0,
                "intervention": iv,
                "intervention_applied_as_of": false,
                "tension_pneumothorax": {
                    "active": false,
                    "intrapleural_pressure_cmh2o": -5.0,
                    "ipsilateral_lung_collapse_fraction": 0.0,
                    "mediastinal_shift_index": 0.0,
                    "venous_return_factor": 1.0,
                    "pao2_drop_mmhg": 0.0,
                },
                "cutaneous_repair": {
                    "phase": "intact",
                    "neutrophil_activity": 0.0,
                    "m1_macrophage_activity": 0.0,
                    "m2_macrophage_activity": 0.0,
                    "fibroblast_activity": 0.0,
                    "collagen_tensile_strength_fraction": 1.0,
                },
            })
        } else {
            // Smooth continuous length & anatomical-depth penetration factors (zero step cliff at depth/length -> 0)
            let len_scale = (length / 20.0).clamp(0.0, 4.0);
            let pleura_aperture = (length / 5.0).clamp(0.0, 1.0);
            let skin_severity = (depth / 5.0).clamp(0.0, 1.0) * (length / 40.0).clamp(0.0, 2.5);
            let deep_breach = match site.as_str() {
                "skin" => 0.0,
                "radial_artery" => smoothstep((depth - 2.0) / 4.0),
                "carotid_artery" => smoothstep((depth - 8.0) / 8.0),
                "femoral_artery" => smoothstep((depth - 10.0) / 10.0),
                "chest_pleura" => smoothstep((depth - 18.0) / 6.0),
                "liver" | "spleen" => smoothstep((depth - 15.0) / 12.0),
                _ => 0.0,
            };

            let deep_bleed_rate_ml_min = match site.as_str() {
                "skin" => 0.0,
                "chest_pleura" => 8.0,
                "radial_artery" => 45.0,
                "liver" => 65.0,
                "spleen" => 80.0,
                "femoral_artery" => 140.0,
                "carotid_artery" => 180.0,
                _ => 0.0,
            };

            // Anatomical specificity of haemostatic interventions:
            // - tourniquet: extremity arteries only (radial, femoral)
            // - pressure_suture: compressible / surgical source control across arterial, solid organ & skin
            let haemostatic_bleed_mult = match (iv.as_str(), site.as_str()) {
                ("tourniquet", "radial_artery" | "femoral_artery") => 0.04,
                ("tourniquet", "skin") => 0.25,
                ("pressure_suture", "skin" | "radial_artery" | "femoral_artery" | "carotid_artery" | "liver" | "spleen") => 0.06,
                ("pressure_suture", "chest_pleura") => 0.30,
                // Crystalloid/blood resuscitation restores intravascular volume via `resus_ml`
                // without directly clamping vascular source bleeding.
                ("fluids_blood", _) => 1.0,
                _ => 1.0,
            };
            let has_resuscitation = iv == "fluids_blood";
            let has_needle_decomp = iv == "needle_decompression" && site == "chest_pleura";
            let iv_has_site_effect = haemostatic_bleed_mult < 1.0 || has_resuscitation || has_needle_decomp;

            let full_steps = acute_min.floor() as usize;
            let rem_dt = acute_min - (full_steps as f64);

            let mut cum_loss_ml = 0.0_f64;
            let mut resus_ml = 0.0_f64;
            let mut pleural_air_index = 0.0_f64; // 0 = intact (-5 cmH2O), 1 = full tension (+22 cmH2O)
            let mut map = 90.0_f64;
            let mut pen_treated_substep_ran = false;
            let mut local_pen_death: Option<f64> = None;

            let mut step_acute = |t_m: f64,
                              dt: f64,
                              iv_on: bool,
                              cum_loss: &mut f64,
                              resus: &mut f64,
                              p_air: &mut f64,
                              cur_map: &mut f64,
                              treated_ran: &mut bool,
                              death_min: &mut Option<f64>| {
                if dt <= 1e-12 {
                    return;
                }
                if iv_on && iv_has_site_effect {
                    *treated_ran = true;
                }
                // Capillary skin ooze clots naturally over ~8 min (prolonged under anticoagulation)
                let skin_ooze = 1.4 * skin_severity * (-t_m / (8.0 * clot_tau_mult)).exp();
                let bleed_mult = if iv_on { haemostatic_bleed_mult } else { 1.0 };
                let pressure_drive = (*cur_map / 90.0).clamp(0.18, 1.0);
                // Natural clot slowing for low-pressure/minor bleeds, and post-control
                // haemostasis sealing once a tourniquet or surgical suture controls the vessel.
                let clot_slow = if deep_breach < 0.05 {
                    (-t_m / (12.0 * clot_tau_mult)).exp()
                } else if iv_on && haemostatic_bleed_mult < 0.1 {
                    (-(t_m - delay_min).max(0.0) / (15.0 * clot_tau_mult)).exp()
                } else {
                    1.0
                };
                let raw_bleed =
                    (skin_ooze + deep_bleed_rate_ml_min * deep_breach * len_scale * clot_slow)
                        * bleed_mult
                        * bleed_anticoag_mult
                        * pressure_drive;

                // Strict blood volume conservation: cumulative loss cannot exceed 75% of circulating volume
                let net_vol_avail = (max_total_loss_ml - *cum_loss).max(0.0);
                let d_loss = (raw_bleed * dt).min(net_vol_avail);
                if d_loss > 0. {
                    let us = |minutes: f64| (minutes * 60_000_000.).round() as u64;
                    // Use the original rate on partial minutes. Stop at the
                    // actual depletion time, including an off-grid cap.
                    let start = us(t_m);
                    let stop = us(t_m + d_loss / raw_bleed);
                    if stop > start {
                        loss_intervals.push((start, stop, raw_bleed * 0.06));
                    }
                }
                *cum_loss += d_loss;

                if iv_on && has_resuscitation {
                    let deficit_now = (*cum_loss - *resus).max(0.0);
                    let target_replace = (0.85 * *cum_loss - *resus).max(0.0);
                    let d_resus = (42.0 * dt).min(deficit_now).min(target_replace);
                    *resus += d_resus;
                }

                // Tension pneumothorax one-way pleural valve physics (McRoberts, McKechnie & Leigh-Smith 2005 PMID 16046774)
                // Scaled continuously by `pleura_aperture` so `length -> 0` yields zero air entry!
                if site == "chest_pleura" && deep_breach > 0.0 && pleura_aperture > 0.0 {
                    let air_in = 0.055 * deep_breach * pleura_aperture * (1.0 - *p_air);
                    let air_vent = if iv_on && has_needle_decomp { 0.45 * *p_air } else { 0.0 };
                    *p_air = (*p_air + dt * (air_in - air_vent)).clamp(0.0, 1.0);
                }

                let net_def_frac = ((*cum_loss - *resus).max(0.0) / total_blood_vol_ml).clamp(0.0, 0.75);
                let tension_co_drop = 0.62 * (*p_air).powf(1.25);
                // ATLS Class I (<15%) preserves MAP via vasoconstriction; Class II-IV progressively drops MAP
                let haemo_map_drop = if net_def_frac <= 0.12 {
                    12.0 * net_def_frac
                } else {
                    1.44 + 105.0 * (net_def_frac - 0.12).powf(1.12)
                };
                *cur_map = (90.0 - haemo_map_drop - 52.0 * tension_co_drop).clamp(24.0, 92.0);
                // Unresuscitated catastrophic exsanguination / Class IV shock arrest threshold
                if death_min.is_none() && net_def_frac >= 0.45 && *cur_map < 30.0 {
                    *death_min = Some(t_m + dt);
                }
            };

            let mut advance_acute = |t_start: f64,
                                 dt: f64,
                                 cum_loss: &mut f64,
                                 resus: &mut f64,
                                 p_air: &mut f64,
                                 cur_map: &mut f64,
                                 treated_ran: &mut bool,
                                 death_min: &mut Option<f64>| {
                if dt <= 1e-12 {
                    return;
                }
                if iv_requested && delay_min > t_start && delay_min < t_start + dt {
                    let dt1 = delay_min - t_start;
                    let dt2 = (t_start + dt) - delay_min;
                    if dt1 > 1e-12 {
                        step_acute(t_start, dt1, false, cum_loss, resus, p_air, cur_map, treated_ran, death_min);
                    }
                    if dt2 > 1e-12 {
                        step_acute(delay_min, dt2, true, cum_loss, resus, p_air, cur_map, treated_ran, death_min);
                    }
                } else {
                    let iv_on = iv_requested && t_start >= delay_min;
                    step_acute(t_start, dt, iv_on, cum_loss, resus, p_air, cur_map, treated_ran, death_min);
                }
            };

            for m in 0..full_steps {
                advance_acute(
                    m as f64,
                    1.0,
                    &mut cum_loss_ml,
                    &mut resus_ml,
                    &mut pleural_air_index,
                    &mut map,
                    &mut pen_treated_substep_ran,
                    &mut local_pen_death,
                );
            }
            if rem_dt > 1e-12 {
                advance_acute(
                    full_steps as f64,
                    rem_dt,
                    &mut cum_loss_ml,
                    &mut resus_ml,
                    &mut pleural_air_index,
                    &mut map,
                    &mut pen_treated_substep_ran,
                    &mut local_pen_death,
                );
            }
            pen_death_min = local_pen_death;

            pen_cum_loss_ml = cum_loss_ml;
            pen_resus_ml = resus_ml;
            pen_pleural_air = pleural_air_index;
            pen_elapsed_min_opt = Some(elapsed_min);
            pen_injury_sev = (skin_severity.clamp(0.0, 1.0) * 0.65 + deep_breach * 0.65).clamp(0.0, 1.0);
            {
                let iv_on_now = iv_requested && elapsed_min >= delay_min;
                let bleed_mult_now = if iv_on_now { haemostatic_bleed_mult } else { 1.0 };
                let pressure_now = (map / 90.0).clamp(0.18, 1.0);
                let ooze_now = 1.4 * skin_severity * (-elapsed_min / (8.0 * clot_tau_mult)).exp();
                let clot_now = if deep_breach < 0.05 {
                    (-elapsed_min / (12.0 * clot_tau_mult)).exp()
                } else {
                    // Deep vascular breaches still partially slow over hours unless uncontrolled
                    (-elapsed_min / (240.0 * clot_tau_mult)).exp()
                };
                let avail_scale = if cum_loss_ml >= max_total_loss_ml - 1e-9 { 0.0 } else { 1.0 };
                pen_inst_bleed_rate_ml_min = ((ooze_now
                    + deep_bleed_rate_ml_min * deep_breach * len_scale * clot_now)
                    * bleed_mult_now
                    * bleed_anticoag_mult
                    * pressure_now
                    * avail_scale)
                    .max(0.0);
            }

            let net_deficit_ml = (cum_loss_ml - resus_ml).max(0.0);
            let loss_pct = 100.0 * cum_loss_ml / total_blood_vol_ml;
            let net_def_pct = 100.0 * net_deficit_ml / total_blood_vol_ml;
            let atls_class = classify_atls(loss_pct);

            let hr_bpm = (70.0 + 1.75 * net_def_pct + 32.0 * pleural_air_index).clamp(70.0, 155.0);
            let lactate = (1.0 + 6.8 * ((78.0 - map).max(0.0) / 48.0).powf(1.30)).clamp(1.0, 14.0);
            let pen_egfr_drop = (62.0 * ((78.0 - map).max(0.0) / 48.0).powf(1.20)).clamp(0.0, 72.0);

            // Tension pneumothorax metrics
            let p_pleura_cmh2o = -5.0 + 27.0 * pleural_air_index;
            let collapse_frac = (0.94 * pleural_air_index.powf(0.95)).clamp(0.0, 0.95);
            let mediastinal_shift = (pleural_air_index.powf(1.15)).clamp(0.0, 1.0);
            let venous_return = (1.0 - 0.65 * mediastinal_shift).clamp(0.30, 1.0);
            let ptx_pao2_drop = (48.0 * collapse_frac.powf(1.15)).clamp(0.0, 52.0);

            pao2_drop_mmhg += ptx_pao2_drop;
            egfr_drop_ml_min += pen_egfr_drop;
            // Acute haemodilution when crystalloid/balanced resuscitation replaces blood loss
            if resus_ml > 0.0 {
                hct_delta -= (0.09 * (resus_ml / total_blood_vol_ml)).clamp(0.0, 0.08);
            }
            effective_map_mmhg = effective_map_mmhg.min(map);

            // 60-day phased cutaneous repair strictly as-of elapsed_days (frozen at death if deceased!)
            let wound_scale = skin_severity.clamp(0.0, 1.0);
            pen_wound_scale = wound_scale;
            let repair_days = pen_death_min.map_or(elapsed_days, |tod| (tod / 1440.0).min(elapsed_days));
            let cutaneous_repair = cutaneous_repair_json(wound_scale, repair_days);

            json!({
                "active": true,
                "site": site,
                "depth_mm": round3(depth),
                "length_mm": round3(length),
                "elapsed_minutes": round3(elapsed_min),
                "acute_integration_window_min": round3(acute_min),
                "blood_volume_baseline_ml": total_blood_vol_ml,
                "deep_structure_breach_fraction": round4(deep_breach),
                "cumulative_blood_loss_ml": round3(cum_loss_ml),
                "resuscitation_volume_ml": round3(resus_ml),
                "net_volume_deficit_ml": round3(net_deficit_ml),
                "blood_loss_pct": round3(loss_pct),
                "net_volume_deficit_pct": round3(net_def_pct),
                "atls_shock_class": atls_class,
                "map_mmhg": round3(map),
                "heart_rate_bpm": round3(if pen_death_min.is_some() { 0.0 } else { hr_bpm }),
                "lactate_mmol_l": round3(lactate),
                "egfr_drop_ml_min": round3(pen_egfr_drop),
                "intervention": iv,
                "intervention_delay_min": if iv_requested { Some(round3(delay_min)) } else { None },
                "intervention_applied_as_of": pen_treated_substep_ran,
                "tension_pneumothorax": {
                    "active": site == "chest_pleura" && (deep_breach * pleura_aperture) > 1e-4,
                    "intrapleural_pressure_cmh2o": round3(p_pleura_cmh2o),
                    "ipsilateral_lung_collapse_fraction": round4(collapse_frac),
                    "mediastinal_shift_index": round4(mediastinal_shift),
                    "venous_return_factor": round4(venous_return),
                    "pao2_drop_mmhg": round3(ptx_pao2_drop),
                },
                "cutaneous_repair": cutaneous_repair,
            })
        }
    } else {
        json!({
            "active": false,
            "site": Value::Null,
            "atls_shock_class": "none",
            "cumulative_blood_loss_ml": 0.0,
            "blood_loss_pct": 0.0,
            "map_mmhg": 90.0,
            "heart_rate_bpm": 70.0,
            "lactate_mmol_l": 1.0,
        })
    };

    // ========================================================================
    // TOOL 2 — BLUNT-FORCE IMPACT & CORTICAL FRACTURE BIOMECHANICS
    // ========================================================================
    let mut trauma_icp_mmhg = 10.0_f64;
    let mut femur_bleed_total_ml = 0.0_f64;
    let mut blunt_inst_bleed_rate_ml_min = 0.0_f64;
    let mut blunt_elapsed_min_opt: Option<f64> = None;
    let mut blunt_injury_sev = 0.0_f64;
    let mut cranial_death_min: Option<f64> = None;
    let mut combined_shock_death_min: Option<f64> = None;
    let blunt_json = if let Some(ref b) = input.blunt_impact {
        let site = b.site.trim().to_ascii_lowercase();
        let energy = b.energy_joules.clamp(0.0, 2000.0);
        let elapsed_min = b
            .elapsed_minutes
            .unwrap_or_else(|| (horizon_days * 1440.0).max(0.0))
            .clamp(0.0, 5_256_000.0);
        let elapsed_days = elapsed_min / 1440.0;
        let iv_requested = b.intervention_delay_min.is_some();
        let delay_min = b.intervention_delay_min.unwrap_or(1.0e9);
        let acute_min = elapsed_min.min(1440.0);

        if energy <= 0.0 {
            json!({
                "active": false,
                "site": site,
                "energy_joules": 0.0,
                "elapsed_minutes": round3(elapsed_min),
                "acute_integration_window_min": round3(acute_min),
                "elapsed_days": round3(elapsed_days),
                "peak_cortical_stress_mpa": 0.0,
                "cortical_fracture_threshold_mpa": 0.0,
                "fractured": false,
                "non_weight_bearing_lockout": false,
                "healing_phase": "intact",
                "union_fraction": 1.0,
                "callus_stiffness_fraction": 1.0,
                "fracture_compartment_blood_loss_ml": 0.0,
                "cranial_tbi": {
                    "active": false,
                    "sdh_volume_ml": 0.0,
                    "icp_mmhg": 10.0,
                    "cpp_mmhg": round3((effective_map_mmhg - 10.0).max(0.0)),
                    "consciousness_state": "alert",
                },
                "thoracic_contusion": {
                    "active": false,
                    "rib_fractures_estimated": 0,
                    "pulmonary_contusion_index": 0.0,
                    "pao2_drop_mmhg": 0.0,
                },
            })
        } else {
            // Sex- and site-specific cortical fracture threshold & energy-to-stress calibration
            // (qualitative bone mechanics context: Morgan et al. 2018 PMID 29865872; numerical
            // impact-energy-to-stress factors are illustrative reference-geometry model choices).
            let (peak_stress_mpa, threshold_mpa, stress_ratio) = cortical_load(b, is_male, inherited);
            let skeletal=site!="soft_tissue";
            let fractured = skeletal && peak_stress_mpa >= threshold_mpa;

            // Long-bone phases (Einhorn & Gerstenfeld 2015 PMID 25266456).
            // The legacy curve below only applies outside the shaft model.
            // Strictly causal as-of elapsed_days (frozen at death if already deceased!).
            let is_long_bone = matches!(site.as_str(), "femur" | "tibia");
            let fracture_heal_days = pen_death_min.map_or(elapsed_days, |tod| (tod / 1440.0).min(elapsed_days));
            let repair = (fractured && is_long_bone).then(|| fracture_repair::evaluate(b, fracture_heal_days));
            let (healing_phase, union_frac, callus_stiff, nwb_lockout, nonunion_risk, femur_bleed_ml) =
                if !fractured {
                    ("intact_contusion", 1.0, 1.0, false, 0.0, 0.0)
                } else {
                    let rate_mult = if b.immobilized { 1.0 } else { 0.55 };
                    let eff_d = fracture_heal_days * rate_mult;
                    let phase = if eff_d < 7.0 {
                        "phase_1_haematoma_inflammation"
                    } else if eff_d < 21.0 {
                        "phase_2_soft_fibrocartilage_callus"
                    } else if eff_d < 56.0 {
                        "phase_3_hard_woven_bone_callus"
                    } else {
                        "phase_4_cortical_remodeling"
                    };
                    // Piecewise smooth biological union curve across 0 -> 7 -> 21 -> 56 -> 84+ d
                    let union = if eff_d < 7.0 {
                        0.05 * (eff_d / 7.0)
                    } else if eff_d < 21.0 {
                        0.05 + 0.23 * ((eff_d - 7.0) / 14.0)
                    } else if eff_d < 56.0 {
                        0.28 + 0.52 * ((eff_d - 21.0) / 35.0)
                    } else {
                        (0.80 + 0.18 * (1.0 - (-(eff_d - 56.0) / 35.0).exp())).clamp(0.80, 0.98)
                    };
                    let stiff = (union.powf(1.15)).clamp(0.0, 0.98);
                    let lockout = is_long_bone && (!b.immobilized || union < 0.72);
                    let nu_risk = if b.immobilized { 0.05 } else { 0.38 };
                    // Closed femur shaft fracture can sequester ~500-1100 mL into the thigh compartment,
                    // strictly bounded inside ONE shared circulating volume (`pen + femur <= 75% V_blood`)!
                    let raw_seq_ml = if site == "femur" {
                        (550.0 + 300.0 * (stress_ratio - 1.0).clamp(0.0, 1.5)).min(1150.0)
                            * (1.0 - (-elapsed_min / 45.0).exp())
                    } else {
                        0.0
                    };
                    let headroom_ml = (max_total_loss_ml - pen_cum_loss_ml).max(0.0);
                    let seq_ml = raw_seq_ml.min(headroom_ml);
                    if let Some(r) = &repair {
                        (r.phase, r.bridge, r.stiffness, r.restricted, r.risk, seq_ml)
                    } else {
                        (phase, union, stiff, lockout, nu_risk, seq_ml)
                    }
                };

            femur_bleed_total_ml = femur_bleed_ml;
            blunt_elapsed_min_opt = Some(elapsed_min);
            blunt_injury_sev = (stress_ratio / 1.4).clamp(0.0, 1.0);
            {
                let femur_rate = if fractured && site == "femur" {
                    let peak_ml = (550.0 + 300.0 * (stress_ratio - 1.0).clamp(0.0, 1.5)).min(1150.0);
                    (peak_ml / 45.0) * (-elapsed_min / (45.0 * clot_tau_mult)).exp() * bleed_anticoag_mult
                } else {
                    0.0
                };
                let contusion_ooze = 1.25
                    * blunt_injury_sev
                    * bleed_anticoag_mult
                    * (-elapsed_min / (6.0 * clot_tau_mult)).exp();
                blunt_inst_bleed_rate_ml_min = (femur_rate + contusion_ooze).max(0.0);
            }
            if femur_bleed_ml > 0.0 {
                // Couple femur compartment loss into ONE unified circulating deficit, MAP & prerenal eGFR!
                let combined_gross_ml = (pen_cum_loss_ml + femur_bleed_ml).min(max_total_loss_ml);
                let combined_net_ml = (combined_gross_ml - pen_resus_ml).max(0.0);
                let net_def_frac = (combined_net_ml / total_blood_vol_ml).clamp(0.0, 0.75);
                let tension_co_drop = 0.62 * pen_pleural_air.powf(1.25);
                let haemo_map_drop = if net_def_frac <= 0.12 {
                    12.0 * net_def_frac
                } else {
                    1.44 + 105.0 * (net_def_frac - 0.12).powf(1.12)
                };
                let combined_map = (90.0 - haemo_map_drop - 52.0 * tension_co_drop).clamp(24.0, 92.0);
                effective_map_mmhg = combined_map;
                if pen_death_min.is_none() && net_def_frac >= 0.45 && combined_map < 30.0 {
                    combined_shock_death_min = Some(pen_elapsed_min_opt.unwrap_or(elapsed_min).min(1440.0));
                }
                // Continuous unified prerenal eGFR drop across pen_cum_loss_ml = 0 -> 1e-9 -> severe shock
                // (never switches formula on `pen_cum_loss_ml > 0.0`, and smoothly relieves compartment drop with resuscitation).
                let map_egfr_drop = (62.0 * ((78.0 - combined_map).max(0.0) / 48.0).powf(1.20)).clamp(0.0, 72.0);
                let f_def_pct = 100.0 * femur_bleed_ml / total_blood_vol_ml;
                let resus_scale = (combined_net_ml / combined_gross_ml.max(1e-9)).clamp(0.0, 1.0);
                let compartment_egfr_drop =
                    ((18.0 * ((f_def_pct - 12.0).max(0.0) / 15.0)).clamp(0.0, 22.0) * resus_scale).clamp(0.0, 22.0);
                let unified_egfr_drop = map_egfr_drop.max(compartment_egfr_drop);
                egfr_drop_ml_min = unified_egfr_drop;
                if let Some(pobj) = pen_json.as_object_mut() {
                    if pobj.get("active").and_then(|v| v.as_bool()) == Some(true) {
                        pobj.insert("map_mmhg".into(), json!(round3(combined_map)));
                        pobj.insert("egfr_drop_ml_min".into(), json!(round3(unified_egfr_drop)));
                    }
                }
            }

            // Thoracic blunt impact: rib fractures + pulmonary contusion -> live PaO2 drop
            let (rib_count, contusion_idx, rib_pao2_drop) = if site == "ribs" {
                let ribs = if fractured {
                    (1.0 + 5.0 * (stress_ratio - 1.0)).floor().clamp(1.0, 8.0) as u32
                } else {
                    0
                };
                // Smooth pulmonary contusion scaling continuously from energy -> 0
                let cont = (0.85 * (energy / (energy + 140.0))).clamp(0.0, 0.92);
                let drop = (32.0 * cont.powf(1.20)).clamp(0.0, 34.0);
                pao2_drop_mmhg += drop;
                (ribs, cont, drop)
            } else {
                (0, 0.0, 0.0)
            };

            // Cranial blunt impact -> Acute SDH + Monro-Kellie ICP / CPP (Stocchetti & Maas 2014 NEJM PMID 24869722)
            // Only cranial evacuation executes an acute blunt intervention; non-cranial sites always report `false`.
            let mut blunt_treated_substep_ran = false;
            let (sdh_vol_ml, icp, cpp, consciousness) = if site == "head" {
                let full_steps = acute_min.floor() as usize;
                let rem_dt = acute_min - (full_steps as f64);
                // Smooth concussion & vascular-tear SDH target volume (continuous at energy -> 0)
                let concussion_idx = (energy / (energy + 60.0)).clamp(0.0, 1.0);
                let target_sdh_ml = (105.0 * smoothstep((energy - 25.0) / 220.0)).clamp(0.0, 105.0);
                let mut vol = 0.0_f64;
                let mut local_cranial_death: Option<f64> = None;
                let map_for_cpp = effective_map_mmhg;
                let advance_sdh = |t_start: f64, dt: f64, cur_vol: &mut f64, treated_ran: &mut bool, death_min: &mut Option<f64>| {
                    if dt <= 1e-12 {
                        return;
                    }
                    let step_sdh = |t_seg_end: f64, s_dt: f64, iv_on: bool, v: &mut f64, ran: &mut bool, dm: &mut Option<f64>| {
                        if s_dt <= 1e-12 {
                            return;
                        }
                        if iv_on {
                            *ran = true;
                        }
                        let expand = if iv_on { 0.0 } else { 0.032 * (target_sdh_ml - *v).max(0.0) };
                        let evac = if iv_on { 0.14 * *v } else { 0.0 };
                        *v = (*v + s_dt * (expand - evac)).clamp(0.0, 110.0);
                        // Catastrophic intracranial herniation arrest threshold (ICP >= 60 or CPP < 20 mmHg)
                        if dm.is_none() {
                            let icp_now = (10.0 * (0.022 * *v).exp()).clamp(10.0, 75.0);
                            let cpp_now = (map_for_cpp - icp_now).max(0.0);
                            if icp_now >= 60.0 || cpp_now < 20.0 {
                                *dm = Some(t_seg_end);
                            }
                        }
                    };
                    if iv_requested && delay_min > t_start && delay_min < t_start + dt {
                        let dt1 = delay_min - t_start;
                        let dt2 = (t_start + dt) - delay_min;
                        if dt1 > 1e-12 {
                            step_sdh(delay_min, dt1, false, cur_vol, treated_ran, death_min);
                        }
                        if dt2 > 1e-12 {
                            step_sdh(t_start + dt, dt2, true, cur_vol, treated_ran, death_min);
                        }
                    } else {
                        let iv_on = iv_requested && t_start >= delay_min;
                        step_sdh(t_start + dt, dt, iv_on, cur_vol, treated_ran, death_min);
                    }
                };
                for m in 0..full_steps {
                    advance_sdh(m as f64, 1.0, &mut vol, &mut blunt_treated_substep_ran, &mut local_cranial_death);
                }
                if rem_dt > 1e-12 {
                    advance_sdh(full_steps as f64, rem_dt, &mut vol, &mut blunt_treated_substep_ran, &mut local_cranial_death);
                }
                cranial_death_min = local_cranial_death;
                // Monro-Kellie exponential intracranial pressure-volume curve: ICP = 10 * exp(0.022 * V_sdh)
                let icp_val = (10.0 * (0.022 * vol).exp()).clamp(10.0, 75.0);
                let cpp_val = (effective_map_mmhg - icp_val).max(0.0);
                let state = if icp_val >= 45.0 || cpp_val < 35.0 {
                    "coma"
                } else if icp_val >= 30.0 || cpp_val < 50.0 {
                    "stupor"
                } else if icp_val >= 18.0 || concussion_idx >= 0.35 {
                    "confused"
                } else {
                    "alert"
                };
                trauma_icp_mmhg = icp_val;
                (vol, icp_val, cpp_val, state)
            } else {
                (0.0, 10.0, (effective_map_mmhg - 10.0).max(0.0), "alert")
            };

            json!({
                "active": true,
                "site": site,
                "energy_joules": round3(energy),
                "elapsed_minutes": round3(elapsed_min),
                "acute_integration_window_min": round3(acute_min),
                "elapsed_days": round3(elapsed_days),
                "immobilized": b.immobilized,
                "intervention_delay_min": if iv_requested { Some(round3(delay_min)) } else { None },
                "intervention_applied_as_of": blunt_treated_substep_ran,
                "skeletal_site_resolved": skeletal,
                "peak_cortical_stress_mpa": if skeletal {Some(round3(peak_stress_mpa))} else {None},
                "cortical_fracture_threshold_mpa": if skeletal {Some(round3(threshold_mpa))} else {None},
                "fractured": fractured,
                "non_weight_bearing_lockout": nwb_lockout,
                "healing_phase": healing_phase,
                "repair": repair.map(|r| r.report),
                "union_fraction": round4(union_frac),
                "callus_stiffness_fraction": round4(callus_stiff),
                "nonunion_risk_index": round4(nonunion_risk),
                "fracture_compartment_blood_loss_ml": round3(femur_bleed_ml),
                "cranial_tbi": {
                    "active": site == "head",
                    "sdh_volume_ml": round3(sdh_vol_ml),
                    "icp_mmhg": round3(icp),
                    "cpp_mmhg": round3(cpp),
                    "consciousness_state": consciousness,
                },
                "thoracic_contusion": {
                    "active": site == "ribs",
                    "rib_fractures_estimated": rib_count,
                    "pulmonary_contusion_index": round4(contusion_idx),
                    "pao2_drop_mmhg": round3(rib_pao2_drop),
                },
            })
        }
    } else {
        json!({
            "active": false,
            "site": Value::Null,
            "fractured": false,
            "non_weight_bearing_lockout": false,
            "healing_phase": "intact",
            "union_fraction": 1.0,
            "fracture_compartment_blood_loss_ml": 0.0,
            "cranial_tbi": {
                "active": false,
                "sdh_volume_ml": 0.0,
                "icp_mmhg": 10.0,
                "cpp_mmhg": round3((effective_map_mmhg - 10.0).max(0.0)),
                "consciousness_state": "alert",
            },
        })
    };

    let total_gross_blood_loss_ml = (pen_cum_loss_ml + femur_bleed_total_ml).min(max_total_loss_ml);
    let total_net_volume_deficit_ml = (total_gross_blood_loss_ml - pen_resus_ml).max(0.0);

    let pen_active = pen_json["active"].as_bool().unwrap_or(false);
    let blunt_active = blunt_json["active"].as_bool().unwrap_or(false);
    let any_active = pen_active || blunt_active;
    let projected_pao2 = (baseline_pao2_mmhg - pao2_drop_mmhg).clamp(15.0, 500.0);

    // Resolve earliest causal lethal-trauma event (unresuscitated Class IV exsanguination or cerebral herniation)
    let shock_death = pen_death_min.or(combined_shock_death_min);
    let (time_of_death_min, lethal_cause): (Option<f64>, Option<&'static str>) =
        match (shock_death, cranial_death_min) {
            (Some(ts), Some(tc)) if tc < ts => (Some(tc), Some("cerebral_herniation_icp")),
            (Some(ts), _) => (Some(ts), Some("exsanguination_class_iv_shock")),
            (None, Some(tc)) => (Some(tc), Some("cerebral_herniation_icp")),
            (None, None) => (None, None),
        };
    let patient_deceased = time_of_death_min.is_some();

    // If death occurred from cranial/combined shock while penetrating wound was also present,
    // freeze cutaneous repair and heart rate cleanly at `time_of_death_min`.
    if let Some(tod_min) = time_of_death_min {
        if pen_active {
            if let Some(pobj) = pen_json.as_object_mut() {
                pobj.insert("heart_rate_bpm".into(), json!(0.0));
                if let Some(p_el_min) = pen_elapsed_min_opt {
                    let frozen_days = (tod_min.min(p_el_min)) / 1440.0;
                    pobj.insert("cutaneous_repair".into(), cutaneous_repair_json(pen_wound_scale, frozen_days));
                }
            }
        }
    }

    // Continuous sub-second real-time haemostasis, oedema, ecchymosis & wound closure telemetry
    // (0.0 s -> 0.25 s -> 1 s -> 60 s -> 10 min -> 2 hr -> 24 hr -> 7 d -> 28 d; frozen at death if deceased!).
    let mut blunt_cutaneous_damage = 0.0_f64;
    let mut skin_vascular_leakiness = 0.0_f64;
    let mut skin_bm_integrity_drop = 0.0_f64;
    let mut skin_edema_01 = 0.0_f64;
    let mut skin_fibrin_clot_01 = 0.0_f64;
    let mut skin_platelet_plug_01 = 0.0_f64;
    let mut skin_neutrophil_drive_01 = 0.0_f64;

    let skin_impact_visual = if any_active || emit_visual_when_inactive {
        let vis_elapsed_min = pen_elapsed_min_opt
            .or(blunt_elapsed_min_opt)
            .unwrap_or_else(|| (horizon_days * 1440.0).max(0.0))
            .max(0.0);
        let vis_sec = vis_elapsed_min * 60.0;
        let vis_heal_min = time_of_death_min.map_or(vis_elapsed_min, |tod| vis_elapsed_min.min(tod));
        let vis_heal_sec = vis_heal_min * 60.0;
        let vis_days = vis_heal_sec / 86_400.0;
        let injury_sev = pen_injury_sev.max(blunt_injury_sev).clamp(0.0, 1.0);
        if !any_active {
            Some(json!({
                "active": false,
                "patient_deceased": false,
                "phase_label": "intact",
                "elapsed_seconds": round4(vis_sec),
                "bleeding_rate_ml_min": 0.0,
                "platelet_plug_01": 0.0,
                "clot_fraction_01": 0.0,
                "nociceptive_hr_surge_bpm": 0.0,
                "edema_01": 0.0,
                "bruise_hemoglobin_age_01": 0.0,
                "wound_closure_01": 1.0,
                "anticoagulation_impairment_01": round4(anticoag),
            }))
        } else {
            let phase_label = if patient_deceased {
                "post_mortem_arrest"
            } else if vis_heal_sec < 60.0 {
                "immediate_impact_primary_haemostasis"
            } else if vis_heal_sec < 1800.0 {
                "secondary_haemostasis_fibrin_clot"
            } else if vis_heal_sec < 86_400.0 {
                "early_inflammatory_ecchymosis"
            } else if vis_heal_sec < 604_800.0 {
                "macrophage_granulation_bruise_resolution"
            } else {
                "proliferative_remodeling_maturation"
            };
            let platelet_plug = (1.0 - (-vis_heal_sec / (35.0 * (1.0 + 1.2 * antiplt))).exp()).clamp(0.0, 1.0);
            let clot_frac = ((1.0 - (-vis_heal_sec / (240.0 * clot_tau_mult)).exp())
                * (0.25 + 0.75 * platelet_plug))
                .clamp(0.0, 1.0);
            let ext_bleed_now = if patient_deceased { 0.0 } else { pen_inst_bleed_rate_ml_min.max(0.0) };
            let int_bleed_now = if patient_deceased { 0.0 } else { blunt_inst_bleed_rate_ml_min.max(0.0) };
            let bleed_rate = (ext_bleed_now + int_bleed_now).max(0.0);
            let hr_surge = if patient_deceased {
                0.0
            } else {
                ((22.0 * injury_sev).clamp(0.0, 28.0)
                    * (1.0 - (-vis_heal_sec / 6.0).exp())
                    * (-vis_heal_sec / 1800.0).exp())
                    .max(0.0)
            };
            let edema = (0.85
                * injury_sev
                * (1.0 - (-vis_heal_sec / 900.0).exp())
                * (-vis_days / 5.0).exp())
                .clamp(0.0, 1.0);
            let bruise_age = (1.0 - (-vis_days / 3.2).exp()).clamp(0.0, 1.0);
            let wound_closure = if pen_active {
                ((0.08 * clot_frac) + 0.92 * (1.0 - (-vis_days / 9.5).exp())).clamp(0.0, 1.0)
            } else {
                // Closed ecchymosis has no epithelial defect to close.
                1.0
            };
            let blunt_raw_min = blunt_elapsed_min_opt.unwrap_or(0.0);
            let blunt_days = time_of_death_min.map_or(blunt_raw_min, |tod| blunt_raw_min.min(tod)) / 1440.0;
            let open_fracture = blunt_json["repair"]["open_fracture"].as_bool().unwrap_or(false);
            let infection = blunt_json["repair"]["inflammation_01"].as_f64().unwrap_or(0.0);
            let open_defect = if open_fracture {
                ((-blunt_days / 14.0).exp() * 0.85 + 0.35 * infection).min(1.0)
            } else { 0.0 };
            // Relative presentation drives for the sampled dermal volume, not
            // additional systemic blood losses or an estimate of wound size.
            let pigment = smoothstep(blunt_days / 4.0);
            let fade = 1.0 - smoothstep((blunt_days-10.0)/11.0);
            if blunt_active {
                blunt_cutaneous_damage = blunt_injury_sev * (-blunt_days / 8.5).exp() * fade;
            }
            let pooled = blunt_cutaneous_damage * (1.0-(-blunt_days*86400.0/12.0).exp())
                * (1.0-0.8*pigment);
            let clearance = blunt_cutaneous_damage * smoothstep(blunt_days / 2.5);
            skin_vascular_leakiness = (0.75
                * injury_sev
                * (0.45 + 0.55 * (1.0 - (-vis_heal_sec / 600.0).exp()))
                * (-vis_days / 5.5).exp())
                .clamp(0.0, 0.95);
            // A capillary leak need not disrupt the epidermal basement membrane.
            skin_bm_integrity_drop = (0.55 * pen_injury_sev.max(open_defect) * (-vis_days / 7.0).exp()).clamp(0.0, 0.70);
            skin_edema_01 = edema;
            skin_platelet_plug_01 = (injury_sev * platelet_plug * (-vis_days / 4.0).exp()).clamp(0.0, 1.0);
            skin_fibrin_clot_01 = (injury_sev * clot_frac * (-vis_days / 6.0).exp()).clamp(0.0, 1.0);
            skin_neutrophil_drive_01 = (injury_sev
                * (1.0 - (-vis_heal_sec / 1800.0).exp())
                * (-vis_days / 3.5).exp())
                .clamp(0.0, 1.0);
            Some(json!({
                "active": true,
                "patient_deceased": patient_deceased,
                "phase_label": phase_label,
                "skin_phenotype": if pen_active && blunt_active {"mixed"} else if pen_active {"incision"}
                    else if open_fracture {"open_fracture_wound"} else {"closed_contusion"},
                "contusion_01": round4(blunt_cutaneous_damage),
                "extravascular_rbc_01": round4(pooled),
                "haem_clearance_01": round4(clearance),
                "open_defect_01": round4(open_defect),
                "surface_intact": (!pen_active || wound_closure >= 0.99995) && open_defect < 0.00005,
                "external_bleeding_ml_min": round4(ext_bleed_now),
                "internal_bleeding_ml_min": round4(int_bleed_now),
                "elapsed_seconds": round4(vis_sec),
                "bleeding_rate_ml_min": round4(bleed_rate),
                "platelet_plug_01": round4(platelet_plug),
                "clot_fraction_01": round4(clot_frac),
                "nociceptive_hr_surge_bpm": round3(hr_surge),
                "edema_01": round4(edema),
                "bruise_hemoglobin_age_01": round4(bruise_age),
                "wound_closure_01": round4(wound_closure.min(1.0 - open_defect)),
                "anticoagulation_impairment_01": round4(anticoag),
            }))
        }
    } else {
        None
    };

    let mut json = json!({
        "active": any_active,
        "patient_deceased": patient_deceased,
        "time_of_death_min": time_of_death_min.map(round3),
        "lethal_cause": lethal_cause,
        "penetrating": pen_json,
        "blunt_impact": blunt_json,
        "blood_volume_baseline_ml": total_blood_vol_ml,
        "total_gross_blood_loss_ml": round3(total_gross_blood_loss_ml),
        "total_resuscitation_volume_ml": round3(pen_resus_ml),
        "total_net_volume_deficit_ml": round3(total_net_volume_deficit_ml),
        "combined_map_mmhg": round3(effective_map_mmhg),
        "coupled_pao2_drop_mmhg": round3(pao2_drop_mmhg),
        "projected_post_trauma_pao2_mmhg": round3(projected_pao2),
        "coupled_egfr_drop_ml_min": round3(egfr_drop_ml_min),
        "pmids": TRAUMA_BIOMECH_PMIDS,
        "role": "illustrative_mechanistic_trauma_biomechanics_model",
        "scope": "Illustrative pure-Rust clinical penetrating trauma, tension pneumothorax, ATLS haemorrhagic shock, cortical fracture repair (bridging, alignment and open wound complications), and Monro-Kellie ICP/CPP model. Zero ragdoll physics; numerical kinetic constants and thresholds are illustrative model choices, never emergency triage or clinical treatment guidance.",
    });
    if let Some(c) = inherited.filter(|_| input.blunt_impact.as_ref().is_some_and(long_bone)) {
        json["blunt_impact"]["cortical_threshold_input"] = c.attribution();
    }
    if let (Some(ref vis), Some(obj)) = (&skin_impact_visual, json.as_object_mut()) {
        obj.insert("skin_impact_visual".into(), vis.clone());
    }

    if let Some(protocol) = input.haemorrhage {
        let time = protocol.elapsed_minutes.unwrap_or(horizon_days * 1440.).min(1440.);
        let blood = ReferenceBlood::new(is_male, baseline_pao2_mmhg);
        let state = protocol.simulate(blood, time);
        let p = state.perfusion(blood);
        if state.lost + state.crystals + state.packed > 0. {
            hct_delta = p.hct - blood.cells / blood.blood;
            // Pressure-dependent filtration below the renal reserve range.
            egfr_drop_ml_min = 105. * (1. - p.map / 75.).max(0.);
            json["active"] = json!(true);
            json["combined_map_mmhg"] = json!(p.map);
            json["total_gross_blood_loss_ml"] = json!(state.lost);
            json["total_resuscitation_volume_ml"] = json!(state.crystals + state.packed);
            json["total_net_volume_deficit_ml"] = json!((blood.blood - p.blood).max(0.));
            json["coupled_egfr_drop_ml_min"] = json!(egfr_drop_ml_min);
        }
        json["haemorrhage"] = state.report(blood, time);
    }

    TraumaBiomechOutput {
        loss_intervals,
        json,
        skin_impact_visual,
        patient_deceased,
        time_of_death_min,
        lethal_cause,
        blunt_cutaneous_damage,
        skin_vascular_leakiness,
        skin_bm_integrity_drop,
        skin_edema_01,
        skin_fibrin_clot_01,
        skin_platelet_plug_01,
        skin_neutrophil_drive_01,
        pao2_drop_mmhg,
        egfr_drop_ml_min,
        hct_delta,
        trauma_icp_mmhg,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn healthy_trauma_default_is_exact_zero() {
        let out = evaluate_trauma_biomech(&TraumaBiomechInput::default(), true, 30.0, 95.0);
        assert_eq!(out.json["active"], false);
        assert_eq!(out.pao2_drop_mmhg, 0.0);
        assert_eq!(out.egfr_drop_ml_min, 0.0);
        assert_eq!(out.hct_delta, 0.0);
        assert_eq!(out.trauma_icp_mmhg, 10.0);
    }

    #[test]
    fn penetrating_causality_continuity_and_blood_conservation() {
        // Strict continuity near 0: depth = 1e-9 mm yields ~0 loss and ~1.0 tensile strength
        let tiny = evaluate_trauma_biomech(
            &TraumaBiomechInput {
                haemorrhage: None,
                penetrating: Some(PenetratingInput {
                    site: "femoral_artery".into(),
                    depth_mm: 1e-9,
                    length_mm: 20.0,
                    intervention_delay_min: None,
                    intervention: "none".into(),
                    elapsed_minutes: Some(30.0),
                }),
                blunt_impact: None,
            },
            false,
            1.0,
            95.0,
        );
        assert!(tiny.json["penetrating"]["cumulative_blood_loss_ml"].as_f64().unwrap() < 1e-5);
        assert!(tiny.json["penetrating"]["cutaneous_repair"]["collagen_tensile_strength_fraction"].as_f64().unwrap() > 0.9999);

        // Strict as-of causality: future tourniquet at 45 min MUST NOT alter 20 min state
        let make_fem = |iv: &str, delay: Option<f64>| {
            evaluate_trauma_biomech(
                &TraumaBiomechInput {
                    haemorrhage: None,
                    penetrating: Some(PenetratingInput {
                        site: "femoral_artery".into(),
                        depth_mm: 35.0,
                        length_mm: 30.0,
                        intervention_delay_min: delay,
                        intervention: iv.into(),
                        elapsed_minutes: Some(20.0),
                    }),
                    blunt_impact: None,
                },
                false,
                1.0,
                95.0,
            )
        };
        let none_20 = make_fem("none", None);
        let fut_45 = make_fem("tourniquet", Some(45.0));
        let end_20 = make_fem("tourniquet", Some(20.0));
        let early_2 = make_fem("tourniquet", Some(2.0));
        assert_eq!(
            fut_45.json["penetrating"]["cumulative_blood_loss_ml"],
            none_20.json["penetrating"]["cumulative_blood_loss_ml"]
        );
        assert_eq!(
            end_20.json["penetrating"]["cumulative_blood_loss_ml"],
            none_20.json["penetrating"]["cumulative_blood_loss_ml"]
        );
        assert_eq!(fut_45.json["penetrating"]["intervention_applied_as_of"], false);
        assert!(
            early_2.json["penetrating"]["cumulative_blood_loss_ml"].as_f64().unwrap()
                < none_20.json["penetrating"]["cumulative_blood_loss_ml"].as_f64().unwrap() * 0.35
        );

        // Strict blood conservation at extreme carotid bleed over 360 min
        let ext = evaluate_trauma_biomech(
            &TraumaBiomechInput {
                haemorrhage: None,
                penetrating: Some(PenetratingInput {
                    site: "carotid_artery".into(),
                    depth_mm: 80.0,
                    length_mm: 100.0,
                    intervention_delay_min: None,
                    intervention: "none".into(),
                    elapsed_minutes: Some(360.0),
                }),
                blunt_impact: None,
            },
            false,
            1.0,
            95.0,
        );
        let loss = ext.json["penetrating"]["cumulative_blood_loss_ml"].as_f64().unwrap();
        assert!(loss <= 4300.0 * 0.75 + 1e-6 && loss > 2000.0, "blood conservation violated: {loss}");
        assert_eq!(ext.json["penetrating"]["atls_shock_class"], "class_iv");
    }

    #[test]
    fn tension_pneumothorax_and_needle_decompression_rescue() {
        let unt = evaluate_trauma_biomech(
            &TraumaBiomechInput {
                haemorrhage: None,
                penetrating: Some(PenetratingInput {
                    site: "chest_pleura".into(),
                    depth_mm: 40.0,
                    length_mm: 25.0,
                    intervention_delay_min: None,
                    intervention: "none".into(),
                    elapsed_minutes: Some(45.0),
                }),
                blunt_impact: None,
            },
            true,
            1.0,
            95.0,
        );
        let tx = evaluate_trauma_biomech(
            &TraumaBiomechInput {
                haemorrhage: None,
                penetrating: Some(PenetratingInput {
                    site: "chest_pleura".into(),
                    depth_mm: 40.0,
                    length_mm: 25.0,
                    intervention_delay_min: Some(15.0),
                    intervention: "needle_decompression".into(),
                    elapsed_minutes: Some(45.0),
                }),
                blunt_impact: None,
            },
            true,
            1.0,
            95.0,
        );
        assert_eq!(unt.json["penetrating"]["tension_pneumothorax"]["active"], true);
        assert!(unt.json["penetrating"]["tension_pneumothorax"]["intrapleural_pressure_cmh2o"].as_f64().unwrap() > 15.0);
        assert!(unt.pao2_drop_mmhg > 30.0);
        assert!(tx.json["penetrating"]["tension_pneumothorax"]["intrapleural_pressure_cmh2o"].as_f64().unwrap() < 0.0);
        assert!(tx.pao2_drop_mmhg < 5.0);
    }

    #[test]
    fn femur_fracture_threshold_12wk_4phase_healing_and_cranial_icp_cpp() {
        // Sub-threshold vs supra-threshold femur + 12-week 4-phase healing (no Day-1 union!)
        let sub = evaluate_trauma_biomech(
            &TraumaBiomechInput {
                haemorrhage: None,
                penetrating: None,
                blunt_impact: Some(BluntImpactInput {
                    fracture_context: None,
                    site: "femur".into(),
                    energy_joules: 150.0,
                    immobilized: true,
                    intervention_delay_min: None,
                    elapsed_minutes: None,
                }),
            },
            true,
            1.0,
            95.0,
        );
        assert_eq!(sub.json["blunt_impact"]["fractured"], false);
        assert_eq!(sub.json["blunt_impact"]["non_weight_bearing_lockout"], false);

        let phases: Vec<(f64, String, f64, bool)> = [1.0, 14.0, 35.0, 84.0]
            .into_iter()
            .map(|d| {
                let r = evaluate_trauma_biomech(
                    &TraumaBiomechInput {
                        haemorrhage: None,
                        penetrating: None,
                        blunt_impact: Some(BluntImpactInput {
                            fracture_context: None,
                            site: "femur".into(),
                            energy_joules: 600.0,
                            immobilized: true,
                            intervention_delay_min: None,
                            elapsed_minutes: None,
                        }),
                    },
                    true,
                    d,
                    95.0,
                );
                (
                    d,
                    r.json["blunt_impact"]["healing_phase"].as_str().unwrap().to_owned(),
                    r.json["blunt_impact"]["union_fraction"].as_f64().unwrap(),
                    r.json["blunt_impact"]["non_weight_bearing_lockout"].as_bool().unwrap(),
                )
            })
            .collect();
        assert_eq!(phases[0].1, "phase_1_haematoma_inflammation");
        assert!(phases[0].2 < 0.05 && phases[0].3, "Day 1 must NOT show instant union!");
        assert_eq!(phases[1].1, "phase_2_soft_fibrocartilage_callus");
        assert_eq!(phases[2].1, "phase_3_hard_woven_bone_callus");
        assert_eq!(phases[3].1, "phase_4_cortical_remodeling");
        assert!(phases[3].2 > 0.85 && !phases[3].3, "Day 84 immobilized femur should achieve cortical remodeling");

        // Cranial Monro-Kellie ICP surge & surgical evacuation causality
        let tbi_unt = evaluate_trauma_biomech(
            &TraumaBiomechInput {
                haemorrhage: None,
                penetrating: None,
                blunt_impact: Some(BluntImpactInput {
                    fracture_context: None,
                    site: "head".into(),
                    energy_joules: 350.0,
                    immobilized: false,
                    intervention_delay_min: None,
                    elapsed_minutes: Some(90.0),
                }),
            },
            true,
            1.0,
            95.0,
        );
        let tbi_fut = evaluate_trauma_biomech(
            &TraumaBiomechInput {
                haemorrhage: None,
                penetrating: None,
                blunt_impact: Some(BluntImpactInput {
                    fracture_context: None,
                    site: "head".into(),
                    energy_joules: 350.0,
                    immobilized: false,
                    intervention_delay_min: Some(120.0),
                    elapsed_minutes: Some(90.0),
                }),
            },
            true,
            1.0,
            95.0,
        );
        let tbi_evac = evaluate_trauma_biomech(
            &TraumaBiomechInput {
                haemorrhage: None,
                penetrating: None,
                blunt_impact: Some(BluntImpactInput {
                    fracture_context: None,
                    site: "head".into(),
                    energy_joules: 350.0,
                    immobilized: false,
                    intervention_delay_min: Some(25.0),
                    elapsed_minutes: Some(90.0),
                }),
            },
            true,
            1.0,
            95.0,
        );
        assert_eq!(tbi_unt.trauma_icp_mmhg, tbi_fut.trauma_icp_mmhg, "future cranial evacuation must not alter 90-min ICP");
        assert!(tbi_unt.trauma_icp_mmhg > 35.0, "severe SDH must spike Monro-Kellie ICP");
        assert!(tbi_evac.trauma_icp_mmhg < 15.0, "early evacuation must relieve ICP");
    }

    #[test]
    fn fractional_intervention_delay_is_exact_and_continuous() {
        let eval = |delay: Option<f64>| {
            evaluate_trauma_biomech(
                &TraumaBiomechInput {
                    haemorrhage: None,
                    penetrating: Some(PenetratingInput {
                        site: "femoral_artery".into(),
                        depth_mm: 35.0,
                        length_mm: 30.0,
                        intervention_delay_min: delay,
                        intervention: if delay.is_some() { "tourniquet" } else { "none" }.into(),
                        elapsed_minutes: Some(12.0),
                    }),
                    blunt_impact: None,
                },
                false,
                1.0,
                95.0,
            )
            .json["penetrating"]["cumulative_blood_loss_ml"]
                .as_f64()
                .unwrap()
        };
        let none_loss = eval(None);
        let at_end = eval(Some(12.0));
        let half_min_before = eval(Some(11.5));
        let tiny_before = eval(Some(11.999));
        assert_eq!(none_loss, at_end);
        assert!(half_min_before < none_loss - 10.0, "11.5 min tourniquet must act during [11.5, 12.0]");
        assert!((tiny_before - none_loss).abs() < 1.0, "11.999 min delay must approach none continuously");
    }

    #[test]
    fn peer_trauma_e_shared_blood_conservation_1440m_window_and_pleura_length_continuity() {
        for is_male in [false, true] {
            let v_base = if is_male { 5200.0 } else { 4300.0 };
            let combo = evaluate_trauma_biomech(
                &TraumaBiomechInput {
                    haemorrhage: None,
                    penetrating: Some(PenetratingInput {
                        site: "liver".into(),
                        depth_mm: 55.0,
                        length_mm: 40.0,
                        intervention_delay_min: None,
                        intervention: "none".into(),
                        elapsed_minutes: Some(120.0),
                    }),
                    blunt_impact: Some(BluntImpactInput {
                        fracture_context: None,
                        site: "femur".into(),
                        energy_joules: 600.0,
                        immobilized: false,
                        intervention_delay_min: None,
                        elapsed_minutes: Some(120.0),
                    }),
                },
                is_male,
                1.0,
                95.0,
            );
            let tot = combo.json["total_gross_blood_loss_ml"].as_f64().unwrap();
            assert!(tot <= 0.75 * v_base + 1e-3, "total loss {tot} exceeded 75% of {v_base}");
            assert_eq!(combo.json["penetrating"]["map_mmhg"], combo.json["combined_map_mmhg"]);

            // Extended 1440-min window: intervention_applied_as_of == true guarantees treated integration
            let pen500_unt = evaluate_trauma_biomech(
                &TraumaBiomechInput {
                    haemorrhage: None,
                    penetrating: Some(PenetratingInput {
                        site: "liver".into(),
                        depth_mm: 40.0,
                        length_mm: 25.0,
                        intervention_delay_min: None,
                        intervention: "none".into(),
                        elapsed_minutes: Some(500.0),
                    }),
                    blunt_impact: None,
                },
                is_male,
                1.0,
                95.0,
            );
            let pen500_fl = evaluate_trauma_biomech(
                &TraumaBiomechInput {
                    haemorrhage: None,
                    penetrating: Some(PenetratingInput {
                        site: "liver".into(),
                        depth_mm: 40.0,
                        length_mm: 25.0,
                        intervention_delay_min: Some(361.0),
                        intervention: "fluids_blood".into(),
                        elapsed_minutes: Some(500.0),
                    }),
                    blunt_impact: None,
                },
                is_male,
                1.0,
                95.0,
            );
            assert_eq!(pen500_fl.json["penetrating"]["intervention_applied_as_of"], true);
            assert!(
                pen500_fl.json["penetrating"]["map_mmhg"].as_f64().unwrap()
                    > pen500_unt.json["penetrating"]["map_mmhg"].as_f64().unwrap() + 5.0
            );

            // Zero/near-zero chest_pleura length continuity (no tension PTX cliff at 1e-9 mm!)
            let ptx_eps = evaluate_trauma_biomech(
                &TraumaBiomechInput {
                    haemorrhage: None,
                    penetrating: Some(PenetratingInput {
                        site: "chest_pleura".into(),
                        depth_mm: 40.0,
                        length_mm: 1e-9,
                        intervention_delay_min: None,
                        intervention: "none".into(),
                        elapsed_minutes: Some(45.0),
                    }),
                    blunt_impact: None,
                },
                is_male,
                1.0,
                95.0,
            );
            assert_eq!(ptx_eps.json["penetrating"]["tension_pneumothorax"]["active"], false);
            assert_eq!(ptx_eps.json["penetrating"]["tension_pneumothorax"]["intrapleural_pressure_cmh2o"], -5.0);
            assert_eq!(ptx_eps.json["penetrating"]["map_mmhg"], 90.0);
            assert!(ptx_eps.pao2_drop_mmhg < 1e-6, "pao2 drop at 1e-9 mm={}", ptx_eps.pao2_drop_mmhg);
            assert_eq!(ptx_eps.json["coupled_pao2_drop_mmhg"], 0.0);

            // PEER_TRAUMA_E_R2 #1: Continuous combined eGFR across femur + chest_pleura length 0 -> 1e-9 mm
            let fem_only = evaluate_trauma_biomech(
                &TraumaBiomechInput {
                    haemorrhage: None,
                    penetrating: None,
                    blunt_impact: Some(BluntImpactInput {
                        fracture_context: None,
                        site: "femur".into(),
                        energy_joules: 600.0,
                        immobilized: false,
                        intervention_delay_min: None,
                        elapsed_minutes: Some(120.0),
                    }),
                },
                is_male,
                1.0,
                95.0,
            );
            let fem_plus_eps = evaluate_trauma_biomech(
                &TraumaBiomechInput {
                    haemorrhage: None,
                    penetrating: Some(PenetratingInput {
                        site: "chest_pleura".into(),
                        depth_mm: 40.0,
                        length_mm: 1e-9,
                        intervention_delay_min: None,
                        intervention: "none".into(),
                        elapsed_minutes: Some(120.0),
                    }),
                    blunt_impact: Some(BluntImpactInput {
                        fracture_context: None,
                        site: "femur".into(),
                        energy_joules: 600.0,
                        immobilized: false,
                        intervention_delay_min: None,
                        elapsed_minutes: Some(120.0),
                    }),
                },
                is_male,
                1.0,
                95.0,
            );
            assert!(
                (fem_plus_eps.egfr_drop_ml_min - fem_only.egfr_drop_ml_min).abs() < 1e-4,
                "eGFR discontinuity on femur + 1e-9mm chest: only={} vs plus_eps={}",
                fem_only.egfr_drop_ml_min,
                fem_plus_eps.egfr_drop_ml_min
            );
            let map_only = fem_only.json["combined_map_mmhg"].as_f64().unwrap();
            let map_plus_eps = fem_plus_eps.json["combined_map_mmhg"].as_f64().unwrap();
            assert!(
                (map_plus_eps - map_only).abs() < 1e-4,
                "MAP discontinuity on femur + 1e-9mm chest: only={} vs plus_eps={}",
                map_only,
                map_plus_eps
            );

            // PEER_TRAUMA_E_R2 #2: intervention_applied_as_of == false on non-cranial blunt & sub-1e-12 remainder
            for non_cranial in ["femur", "tibia", "ribs"] {
                let nc = evaluate_trauma_biomech(
                    &TraumaBiomechInput {
                        haemorrhage: None,
                        penetrating: None,
                        blunt_impact: Some(BluntImpactInput {
                            fracture_context: None,
                            site: non_cranial.into(),
                            energy_joules: 450.0,
                            immobilized: true,
                            intervention_delay_min: Some(721.0),
                            elapsed_minutes: Some(1000.0),
                        }),
                    },
                    is_male,
                    1.0,
                    95.0,
                );
                assert_eq!(
                    nc.json["blunt_impact"]["intervention_applied_as_of"], false,
                    "non-cranial {non_cranial} must never report intervention_applied_as_of=true"
                );
            }
            let pen_eps_rem = evaluate_trauma_biomech(
                &TraumaBiomechInput {
                    haemorrhage: None,
                    penetrating: Some(PenetratingInput {
                        site: "femoral_artery".into(),
                        depth_mm: 35.0,
                        length_mm: 25.0,
                        intervention_delay_min: Some(60.0),
                        intervention: "tourniquet".into(),
                        elapsed_minutes: Some(60.0000000000005),
                    }),
                    blunt_impact: None,
                },
                is_male,
                1.0,
                95.0,
            );
            assert_eq!(pen_eps_rem.json["penetrating"]["intervention_applied_as_of"], false);
            let head_eps_rem = evaluate_trauma_biomech(
                &TraumaBiomechInput {
                    haemorrhage: None,
                    penetrating: None,
                    blunt_impact: Some(BluntImpactInput {
                        fracture_context: None,
                        site: "head".into(),
                        energy_joules: 350.0,
                        immobilized: false,
                        intervention_delay_min: Some(60.0),
                        elapsed_minutes: Some(60.0000000000005),
                    }),
                },
                is_male,
                1.0,
                95.0,
            );
            assert_eq!(head_eps_rem.json["blunt_impact"]["intervention_applied_as_of"], false);
        }
    }

    #[test]
    fn realtime_subsecond_progression_and_anticoagulation_delay() {
        let times_sec = [0.0_f64, 0.25, 1.0, 10.0, 60.0, 600.0, 3600.0, 86_400.0, 604_800.0, 2_419_200.0];
        let inp = TraumaBiomechInput {
            haemorrhage: None,
            penetrating: Some(PenetratingInput {
                site: "skin".into(),
                depth_mm: 4.0,
                length_mm: 40.0,
                intervention_delay_min: None,
                intervention: "none".into(),
                elapsed_minutes: None,
            }),
            blunt_impact: None,
        };
        for is_male in [false, true] {
            let mut prev_clot = -1.0_f64;
            let mut prev_bruise = -1.0_f64;
            let mut prev_closure = -1.0_f64;
            let mut prev_bleed = f64::INFINITY;
            for &s in &times_sec {
                let out = evaluate_trauma_biomech_with_coag(&inp, is_male, s / 86_400.0, 95.0, 0.0, 0.0, true);
                let vis = out.skin_impact_visual.as_ref().expect("skin_impact_visual present");
                assert_eq!(vis["active"], true);
                let clot = vis["clot_fraction_01"].as_f64().unwrap();
                let bruise = vis["bruise_hemoglobin_age_01"].as_f64().unwrap();
                let closure = vis["wound_closure_01"].as_f64().unwrap();
                let bleed = vis["bleeding_rate_ml_min"].as_f64().unwrap();
                assert!(clot >= prev_clot - 1e-9, "clot non-monotonic at {s}s");
                assert!(bruise >= prev_bruise - 1e-9, "bruise non-monotonic at {s}s");
                assert!(closure >= prev_closure - 1e-9, "closure non-monotonic at {s}s");
                assert!(bleed <= prev_bleed + 1e-9, "bleeding rate non-decreasing at {s}s");
                prev_clot = clot;
                prev_bruise = bruise;
                prev_closure = closure;
                prev_bleed = bleed;
            }
            // Sub-second 0.25 s strictly progresses beyond 0.0 s (no 1-day or 1-week floor!)
            let t0 = evaluate_trauma_biomech_with_coag(&inp, is_male, 0.0, 95.0, 0.0, 0.0, true);
            let t025 = evaluate_trauma_biomech_with_coag(&inp, is_male, 0.25 / 86_400.0, 95.0, 0.0, 0.0, true);
            assert!(
                t025.skin_impact_visual.as_ref().unwrap()["platelet_plug_01"].as_f64().unwrap()
                    > t0.skin_impact_visual.as_ref().unwrap()["platelet_plug_01"].as_f64().unwrap()
            );

            // Anticoagulation (warfarin) delays clot formation & elevates bleeding at t = 60 s & 600 s
            for &s in &[60.0_f64, 600.0] {
                let norm = evaluate_trauma_biomech_with_coag(&inp, is_male, s / 86_400.0, 95.0, 0.0, 0.0, true);
                let warf = evaluate_trauma_biomech_with_coag(&inp, is_male, s / 86_400.0, 95.0, 0.70, 0.0, true);
                let vn = norm.skin_impact_visual.as_ref().unwrap();
                let vw = warf.skin_impact_visual.as_ref().unwrap();
                assert!(vw["clot_fraction_01"].as_f64().unwrap() < vn["clot_fraction_01"].as_f64().unwrap());
                assert!(vw["bleeding_rate_ml_min"].as_f64().unwrap() > vn["bleeding_rate_ml_min"].as_f64().unwrap());
                assert!(
                    warf.json["penetrating"]["cumulative_blood_loss_ml"].as_f64().unwrap()
                        > norm.json["penetrating"]["cumulative_blood_loss_ml"].as_f64().unwrap()
                );
            }
        }
    }

    #[test]
    fn lethal_exsanguination_and_herniation_kill_patient_and_freeze_post_mortem_healing() {
        for is_male in [false, true] {
            // 1. Unresuscitated carotid exsanguination kills & freezes Day 3 vs Day 30 healing
            let carotid = |mins: f64| {
                evaluate_trauma_biomech_with_coag(
                    &TraumaBiomechInput {
                        haemorrhage: None,
                        penetrating: Some(PenetratingInput {
                            site: "carotid_artery".into(),
                            depth_mm: 40.0,
                            length_mm: 60.0,
                            intervention_delay_min: None,
                            intervention: "none".into(),
                            elapsed_minutes: Some(mins),
                        }),
                        blunt_impact: None,
                    },
                    is_male,
                    mins / 1440.0,
                    95.0,
                    0.0,
                    0.0,
                    true,
                )
            };
            let early = carotid(5.0);
            assert!(!early.patient_deceased, "5 min carotid bleed not yet fatal");
            let d3 = carotid(3.0 * 1440.0);
            let d30 = carotid(30.0 * 1440.0);
            assert!(d3.patient_deceased && d30.patient_deceased);
            assert_eq!(d3.lethal_cause, Some("exsanguination_class_iv_shock"));
            assert_eq!(d3.time_of_death_min, d30.time_of_death_min);
            assert_eq!(d3.json["penetrating"]["heart_rate_bpm"], 0.0);
            assert_eq!(
                d3.skin_impact_visual.as_ref().unwrap()["wound_closure_01"],
                d30.skin_impact_visual.as_ref().unwrap()["wound_closure_01"],
                "corpse wound closure must stay frozen from Day 3 to Day 30"
            );
            assert!(
                d30.skin_impact_visual.as_ref().unwrap()["wound_closure_01"].as_f64().unwrap() < 0.25,
                "corpse must never heal to closed wound"
            );
            assert_eq!(d30.skin_impact_visual.as_ref().unwrap()["bleeding_rate_ml_min"], 0.0);
            assert_eq!(d30.skin_impact_visual.as_ref().unwrap()["phase_label"], "post_mortem_arrest");
            assert_eq!(
                d3.json["penetrating"]["cutaneous_repair"],
                d30.json["penetrating"]["cutaneous_repair"]
            );

            // 2. Prompt pressure_suture saves life and allows normal Day 30 healing
            let saved = evaluate_trauma_biomech_with_coag(
                &TraumaBiomechInput {
                    haemorrhage: None,
                    penetrating: Some(PenetratingInput {
                        site: "carotid_artery".into(),
                        depth_mm: 40.0,
                        length_mm: 60.0,
                        intervention_delay_min: Some(4.0),
                        intervention: "pressure_suture".into(),
                        elapsed_minutes: Some(30.0 * 1440.0),
                    }),
                    blunt_impact: None,
                },
                is_male,
                30.0,
                95.0,
                0.0,
                0.0,
                true,
            );
            assert!(!saved.patient_deceased);
            assert!(saved.skin_impact_visual.as_ref().unwrap()["wound_closure_01"].as_f64().unwrap() > 0.90);

            // 3. Uncontrolled cranial SDH herniation (350 J head) kills & freezes post-mortem bruise/repair
            let head = |mins: f64| {
                evaluate_trauma_biomech_with_coag(
                    &TraumaBiomechInput {
                        haemorrhage: None,
                        penetrating: None,
                        blunt_impact: Some(BluntImpactInput {
                            fracture_context: None,
                            site: "head".into(),
                            energy_joules: 350.0,
                            immobilized: false,
                            intervention_delay_min: None,
                            elapsed_minutes: Some(mins),
                        }),
                    },
                    is_male,
                    mins / 1440.0,
                    95.0,
                    0.0,
                    0.0,
                    true,
                )
            };
            let h20 = head(20.0);
            assert!(!h20.patient_deceased, "20 min head SDH before herniation must be alive");
            let h3d = head(3.0 * 1440.0);
            let h21d = head(21.0 * 1440.0);
            assert!(h3d.patient_deceased && h21d.patient_deceased);
            assert_eq!(h3d.lethal_cause, Some("cerebral_herniation_icp"));
            assert_eq!(h3d.time_of_death_min, h21d.time_of_death_min);
            assert_eq!(
                h3d.skin_impact_visual.as_ref().unwrap()["bruise_hemoglobin_age_01"],
                h21d.skin_impact_visual.as_ref().unwrap()["bruise_hemoglobin_age_01"],
                "post-mortem bruise age must freeze at death"
            );

            // 4. Combined carotid exsanguination + femur fracture freezes fracture union at death
            let combo90 = evaluate_trauma_biomech_with_coag(
                &TraumaBiomechInput {
                    haemorrhage: None,
                    penetrating: Some(PenetratingInput {
                        site: "carotid_artery".into(),
                        depth_mm: 40.0,
                        length_mm: 60.0,
                        intervention_delay_min: None,
                        intervention: "none".into(),
                        elapsed_minutes: Some(90.0 * 1440.0),
                    }),
                    blunt_impact: Some(BluntImpactInput {
                        fracture_context: None,
                        site: "femur".into(),
                        energy_joules: 500.0,
                        immobilized: true,
                        intervention_delay_min: None,
                        elapsed_minutes: Some(90.0 * 1440.0),
                    }),
                },
                is_male,
                90.0,
                95.0,
                0.0,
                0.0,
                true,
            );
            assert!(combo90.patient_deceased);
            assert!(
                combo90.json["blunt_impact"]["union_fraction"].as_f64().unwrap() < 0.01,
                "fracture on deceased patient must NOT unite over 90 days"
            );
        }
    }
}

#[cfg(test)]
mod volume_course_tests {
    use super::*;
    #[test]
    fn fixed_volume_transfer_balance_and_timing() {
        let mut q = Haemorrhage {
            whole_blood_loss_ml: 2500.,
            bleed_duration_min: 30.,
            crystalloid_ml: 0.,
            packed_rbc_ml: 0.,
            resuscitation_start_min: 30.,
            infusion_duration_min: 30.,
            elapsed_minutes: Some(60.),
            max_step_min: 1.,
        };
        for male in [false, true] {
            let r = ReferenceBlood::new(male, 95.);
            for (loss, crystals, packed) in [
                (0., 0., 0.),
                (500., 0., 0.),
                (1000., 0., 0.),
                (1500., 0., 0.),
                (1800., 0., 0.),
                (2500., 0., 0.),
                (2500., 1500., 0.),
                (2500., 0., 1500.),
                (2500., 700., 800.),
            ] {
                q.whole_blood_loss_ml = loss;
                q.crystalloid_ml = crystals;
                q.packed_rbc_ml = packed;
                let s = q.simulate(r, 60.);
                let p = s.perfusion(r);
                let z = s.report(r, 60.);
                for v in z["balance"].as_object().unwrap().values() {
                    assert_eq!(v.as_f64(), Some(0.));
                }
                println!("haemorrhage {male} {loss} {crystals} {packed} MAP {:.3} Hct {:.3} DO2 {:.3} Lactate {:.3} SI {:.3}",p.map,p.hct,p.delivery,1.+s.lactate_excess,p.pulse/p.sbp);
            }
        }
        let blood = ReferenceBlood::new(true, 95.);
        let mut timings = Vec::new();
        for _ in 0..5 {
            let now = std::time::Instant::now();
            for i in 0..500 {
                q.whole_blood_loss_ml = 2000. + i as f64;
                std::hint::black_box(q.simulate(blood, 60.));
            }
            timings.push(now.elapsed().as_secs_f64() * 2000.);
        }
        println!("haemorrhage 60m kernel us/course {timings:?}");
    }
}
