//! Pure-Rust, first-principles Brain & Neurophysiology Engine (Section C Track).
//!
//! Models five coupled CNS physiology & neurodegeneration cascades on the continuous living-body
//! clock (days 0..=3,650, zero RNG, zero external runtime APIs, zero curve-fitting):
//!   1. Alzheimer's Amyloid-Tau-Glymphatic Cascade (APP/BACE1/PSEN1/APOE/MAPT/TREM2/AQP4 + lecanemab)
//!   2. Parkinson's Mitophagy & Substantia Nigra Dopaminergic Loss (SNCA/PRKN/PINK1/LRRK2/DRD2/SLC6A3 + levodopa LAT1)
//!   3. Multiple Sclerosis Immune Demyelination & Axonal Conduction Slowing (MBP/IFNG/neuroinflammation;
//!      note: TREM2 acts in the Alzheimer's microglial clearance cascade only, not MS)
//!   4. Acute Stroke NMDA Excitotoxicity, CLDN5 BBB Breakdown/Oedema & Alteplase Thrombolysis Window
//!   5. Brain Energy (Hypoglycaemia / Live Hypoxaemia ATP & Consciousness) & Circadian (BMAL1/CLOCK/PER/CRY) Coupling
//!
//! Live NCBI PubMed XML-verified mixed clinical, observational, experimental and review evidence:
//! - Jack et al. 2013 Lancet Neurol (PMID 23332364, review/clinical synthesis): Alzheimer's dynamic biomarker cascade.
//! - Iliff et al. 2012 Sci Transl Med (PMID 22896675, mouse experimental): AQP4 glymphatic CSF clearance of A-beta.
//! - Jonsson et al. 2013 NEJM (PMID 23150908, human genetics): TREM2 loss-of-function variant in Alzheimer's.
//! - van Dyck et al. 2023 NEJM (PMID 36449413, human clinical trial): CLARITY-AD lecanemab clears plaque & slows decline ~27%.
//! - Poewe et al. 2017 Nat Rev Dis Primers (PMID 28332488, review): Parkinson's SNc dopaminergic degeneration.
//! - Kageyama et al. 2000 Brain Res (PMID 11011012, mouse endothelial cells, experimental): 4F2hc/LAT1 active BBB L-DOPA transport.
//! - Fahn et al. 2004 NEJM (PMID 15590952, human clinical trial): ELLDOPA symptomatic motor rescue without reversing SNc loss.
//! - Filippi et al. 2018 Nat Rev Dis Primers (PMID 30410033, review): MS immune demyelination & axonal loss.
//! - Nitta et al. 2003 J Cell Biol (PMID 12743111, mouse knockout study, experimental): Claudin-5 (CLDN5) tight-junction BBB integrity.
//! - NINDS rt-PA Stroke Study Group 1995 NEJM (PMID 7477192, human trial) & Hacke et al. 2008 NEJM (PMID 18815396, ECASS-III 3-4.5 h trial):
//!   Thrombolysis window context (smooth illustrative salvage taper and haemorrhagic hazard ramp across 3-6 h).
//! - Sigel & Ernst 2018 (PMID 29716746, review): Diazepam GABA-A receptor modulation.
//!
//! Finite-dose effect sites for lecanemab, levodopa, diazepam and fluoxetine
//! share disposition with pk_barrier. Alteplase retains a vascular treatment
//! window and is not a parenchymal receptor exposure.
//! NOT clinical diagnosis, staging, neurological prognosis, or dosing guidance.

use serde::Deserialize;
#[cfg(test)]
use serde_json::Value;
use std::f64::consts::PI;

pub const NEURO_PMIDS: [&str; 12] = [
    "23332364", // Jack et al. 2013 Lancet Neurol (AD biomarker cascade)
    "22896675", // Iliff et al. 2012 Sci Transl Med (AQP4 glymphatic clearance)
    "23150908", // Jonsson et al. 2013 NEJM (TREM2 AD risk)
    "36449413", // van Dyck et al. 2023 NEJM (CLARITY-AD lecanemab)
    "28332488", // Poewe et al. 2017 Nat Rev Dis Primers (Parkinson's)
    "11011012", // Kageyama et al. 2000 Brain Res (mouse endothelial LAT1 L-DOPA BBB transport, experimental)
    "15590952", // Fahn et al. 2004 NEJM (ELLDOPA levodopa, human clinical trial)
    "30410033", // Filippi et al. 2018 Nat Rev Dis Primers (Multiple Sclerosis, review)
    "12743111", // Nitta et al. 2003 J Cell Biol (Claudin-5 CLDN5 BBB, mouse knockout experimental)
    "7477192",  // NINDS 1995 NEJM (alteplase stroke)
    "18815396", // Hacke et al. 2008 NEJM (ECASS-III 3-4.5 h alteplase)
    "29716746", // Sigel & Ernst 2018 (Diazepam GABA-A)
];

/// Neuro-specific genes accepted in `LivingBodyRequest.genes` without mutating `research_graph.json`.
pub const NEURO_NATIVE_GENES: [&str; 5] = ["TREM2", "AQP4", "LRRK2", "MBP", "CLDN5"];

fn default_one() -> f64 {
    1.0
}
fn default_circadian_hour() -> f64 {
    8.0
}
fn round3(x: f64) -> f64 {
    (x * 1000.0).round() / 1000.0
}
fn round4(x: f64) -> f64 {
    (x * 10000.0).round() / 10000.0
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NeuroInput {
    #[serde(default)]
    pub regional: crate::brain_regional::Input,
    #[serde(default)]
    pub preset: Option<String>,
    #[serde(default)]
    pub apoe4_copies: u8,
    #[serde(default = "default_one")]
    pub aqp4_glymphatic_scale: f64,
    #[serde(default = "default_one")]
    pub trem2_microglia_scale: f64,
    #[serde(default = "default_one")]
    pub cldn5_bbb_integrity: f64,
    #[serde(default)]
    pub lrrk2_gain: f64,
    #[serde(default)]
    pub ms_autoimmune_drive: f64,
    #[serde(default)]
    pub blood_glucose_mmol_l: Option<f64>,
    #[serde(default)]
    pub alteplase_delay_hours: Option<f64>,
    #[serde(default = "default_circadian_hour")]
    pub circadian_hour: f64,
}

impl Default for NeuroInput {
    fn default() -> Self {
        Self {
            regional: Default::default(),
            preset: None,
            apoe4_copies: 0,
            aqp4_glymphatic_scale: 1.0,
            trem2_microglia_scale: 1.0,
            cldn5_bbb_integrity: 1.0,
            lrrk2_gain: 0.0,
            ms_autoimmune_drive: 0.0,
            blood_glucose_mmol_l: None,
            alteplase_delay_hours: None,
            circadian_hour: 8.0,
        }
    }
}

impl NeuroInput {
    pub fn validate(&self) -> Result<(), String> {
        self.regional.validate()?;
        if let Some(ref p) = self.preset {
            let norm = p.trim().to_ascii_lowercase();
            if !matches!(
                norm.as_str(),
                "" | "healthy"
                    | "alzheimers"
                    | "parkinsons"
                    | "multiple_sclerosis"
                    | "circadian_disruption"
                    | "hypoglycaemia"
                    | "hypoglycemia"
            ) {
                return Err(format!("unknown neuro.preset '{p}'"));
            }
        }
        if self.apoe4_copies > 2 {
            return Err("neuro.apoe4_copies must be 0, 1, or 2".into());
        }
        if !self.aqp4_glymphatic_scale.is_finite()
            || !(0.1..=2.0).contains(&self.aqp4_glymphatic_scale)
        {
            return Err("neuro.aqp4_glymphatic_scale must be within 0.1..=2.0".into());
        }
        if !self.trem2_microglia_scale.is_finite()
            || !(0.1..=2.0).contains(&self.trem2_microglia_scale)
        {
            return Err("neuro.trem2_microglia_scale must be within 0.1..=2.0".into());
        }
        if !self.cldn5_bbb_integrity.is_finite()
            || !(0.1..=1.5).contains(&self.cldn5_bbb_integrity)
        {
            return Err("neuro.cldn5_bbb_integrity must be within 0.1..=1.5".into());
        }
        if !self.lrrk2_gain.is_finite() || !(0.0..=3.0).contains(&self.lrrk2_gain) {
            return Err("neuro.lrrk2_gain must be within 0..=3.0".into());
        }
        if !self.ms_autoimmune_drive.is_finite() || !(0.0..=2.0).contains(&self.ms_autoimmune_drive)
        {
            return Err("neuro.ms_autoimmune_drive must be within 0..=2.0".into());
        }
        if let Some(g) = self.blood_glucose_mmol_l {
            if !g.is_finite() || !(0.5..=25.0).contains(&g) {
                return Err("neuro.blood_glucose_mmol_l must be within 0.5..=25.0".into());
            }
        }
        if let Some(h) = self.alteplase_delay_hours {
            if !h.is_finite() || !(0.25..=24.0).contains(&h) {
                return Err("neuro.alteplase_delay_hours must be within 0.25..=24.0".into());
            }
        }
        if !self.circadian_hour.is_finite() || !(0.0..=24.0).contains(&self.circadian_hour) {
            return Err("neuro.circadian_hour must be within 0..=24".into());
        }
        Ok(())
    }
}

/// Summary of stroke events passed from `living_body.rs` for acute stroke excitotoxicity & alteplase window.
#[derive(Debug, Clone, Copy)]
pub struct StrokeNeuroContext {
    pub has_stroke: bool,
    pub stroke_count: usize,
    pub first_reperfusion_delay_hours: f64,
    pub glial_scar_fraction: f64,
    pub viable_neuron_fraction: f64,
    pub bbb_permeability: f64,
}

/// Causal effective reperfusion delay from intravascular `alteplase` (rt-PA)
/// (context: NINDS 1995 PMID 7477192; ECASS-III Hacke et al. 2008 PMID 18815396, 3-4.5 h trial).
///
/// Strict physical causality:
/// - An intervention given at `tx_h` can NEVER retroactively shorten an earlier spontaneous
///   reperfusion (`raw_delay_hours <= tx_h` returns `raw_delay_hours` unchanged!).
/// - Any treatment-driven recanalization occurs strictly at or after `tx_h` (`tx_h <= effective <= raw_delay_hours`).
/// - Penumbral salvage efficacy tapers smoothly (`C1` smoothstep) across `1.5..=6.0 h` (no artificial
///   discontinuous cliff at `4.51 h`; ECASS-III evaluated the 3-4.5 h clinical trial interval).
pub fn alteplase_effective_reperfusion_hours(
    raw_delay_hours: f64,
    has_alteplase: bool,
    alteplase_delay_override: Option<f64>,
) -> f64 {
    if !has_alteplase {
        return raw_delay_hours;
    }
    let tx_h = alteplase_delay_override.unwrap_or(raw_delay_hours);
    // Causality guard: if spontaneous reperfusion already occurred at/before treatment time, leave untouched
    if raw_delay_hours <= tx_h {
        return raw_delay_hours;
    }
    // Smooth illustrative penumbral salvage efficacy tapering across 1.5..6.0 h (0.0 beyond 6.0 h)
    let efficacy = if tx_h <= 1.5 {
        0.95
    } else if tx_h >= 6.0 {
        0.0
    } else {
        let u = ((tx_h - 1.5) / 4.5).clamp(0.0, 1.0);
        let smooth = u * u * (3.0 - 2.0 * u);
        0.95 * (1.0 - smooth)
    };
    let effective = tx_h + (raw_delay_hours - tx_h) * (1.0 - efficacy);
    effective.clamp(tx_h, raw_delay_hours)
}

fn alertness(cerebral_atp_fraction: f64) -> &'static str {
    if cerebral_atp_fraction >= 0.85 {
        "alert"
    } else if cerebral_atp_fraction >= 0.65 {
        "confused"
    } else if cerebral_atp_fraction >= 0.45 {
        "stupor"
    } else {
        "coma"
    }
}

impl BrainNeuroOutput {
    // Never backdate a terminal gas or blood draw through neural history.
    pub(crate) fn observe_perfusion(&mut self, sample: crate::cerebral_autoreg::Sample) {
        let flow = sample.project();
        let energy = &mut self.report.energy_and_circadian;
        energy.arterial_pao2_mmhg = round3(sample.po2);
        energy.blood_glucose_mmol_l = round3(sample.glucose);
        energy.cerebral_atp_fraction = round4(flow.cerebral_atp_fraction);
        energy.consciousness_state = alertness(flow.cerebral_atp_fraction);
        self.report.stroke_neurovascular.icp_mmhg = round3(flow.icp_mmhg);
        self.report.cerebral_autoreg = Some(flow);
    }

    pub(crate) fn finish_perfusion(&mut self, oxygen: f64) {
        if let Some(flow) = &mut self.report.cerebral_autoreg {
            flow.cmro2_ml_min = oxygen;
            flow.ketone_ox_o2_ml_min = oxygen * flow.ketone_share;
            flow.glucose_ox_o2_ml_min = oxygen - flow.ketone_ox_o2_ml_min;
            self.cerebral_atp_fraction = flow.cerebral_atp_fraction;
        }
    }
}

#[derive(Debug, Clone)]
pub struct BrainNeuroOutput {
    pub(crate) report: Report,
    pub hippocampal_atrophy_fraction: f64,
    pub snc_dopaminergic_neuron_fraction: f64,
    pub myelin_integrity: f64,
    pub cerebral_oedema_index: f64,
    pub cerebral_atp_fraction: f64,
    pub(crate) slow: SlowMemory,
    pub(crate) regional_signals: crate::brain_regional::Signals,
}

/// Keep unrounded state numeric until a caller actually exports a checkpoint.
/// The saved representation still uses the exact round-trip decimal strings.
#[derive(Clone, Debug, PartialEq, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct SlowMemory {
    pub(crate) anchor_us: u64,
    #[serde(deserialize_with = "read_stocks")]
    anchor: [f64; 7],
    #[serde(deserialize_with = "read_stocks")]
    end: [f64; 7],
    drivers: String,
    #[serde(skip)]
    pending: Option<([f64; 15], u64)>,
    #[serde(default)]
    pub(crate) exposure: Option<crate::pk_barrier::BrainExposure>,
}

fn read_stocks<'de, D: serde::Deserializer<'de>>(d: D) -> Result<[f64; 7], D::Error> {
    let raw = <[String; 7]>::deserialize(d)?;
    let mut out = [0.; 7];
    for (value, s) in out.iter_mut().zip(raw) {
        *value = s.parse().map_err(serde::de::Error::custom)?;
    }
    Ok(out)
}

impl serde::Serialize for SlowMemory {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        use serde::ser::SerializeStruct;
        let mut s = serializer.serialize_struct("SlowMemory", 4 + usize::from(self.exposure.is_some()))?;
        s.serialize_field("anchor_us", &self.anchor_us)?;
        s.serialize_field("anchor", &self.anchor.map(|v| v.to_string()))?;
        s.serialize_field("end", &self.end.map(|v| v.to_string()))?;
        s.serialize_field("drivers", &self.driver_stamp())?;
        if let Some(pk) = &self.exposure {
            s.serialize_field("exposure", pk)?;
        }
        s.end()
    }
}

impl SlowMemory {
    fn driver_stamp(&self) -> std::borrow::Cow<'_, str> {
        match &self.pending {
            Some((biology, end)) => {
                let pk = self.exposure.as_ref().map(|e| e.fingerprint(*end)).unwrap_or_default();
                format!("{biology:?}|{pk}").into()
            }
            None => self.drivers.as_str().into(),
        }
    }
    pub(crate) fn validate(&self, now: u64) -> Result<(), String> {
        let valid = |x: [f64; 7]| x.iter().all(|v| (0.0..=1.0).contains(v))
            && x[2] <= 0.45 && x[4] >= 0.18 && x[5] >= 0.18 && x[5] <= x[6] && x[6] >= 0.35;
        let stamp = self.driver_stamp();
        if let Some(pk) = &self.exposure {
            pk.validate(now)?;
            if stamp.rsplit_once('|').is_none_or(|(_, saved)| saved != pk.fingerprint(now)) {
                return Err("regional PK fingerprint mismatch".into());
            }
        } else if stamp.rsplit_once('|').is_some_and(|(_, pk)| !pk.is_empty()) {
            return Err("missing regional PK checkpoint".into());
        }
        if self.anchor_us > now || now-self.anchor_us > 5*86_400_000_000 ||
           stamp.len() > 2048 || !valid(self.anchor) || !valid(self.end) {
            return Err("invalid regional disease checkpoint".into());
        }
        Ok(())
    }
}

/// Simulate all five coupled Brain & Neurophysiology cascades along `days` (0..=3,650 d).
#[allow(clippy::too_many_arguments)]
pub(crate) fn simulate_exposure(
    input: &NeuroInput,
    days: &[f64],
    all_drug_ids: &[&str],
    exposure: &crate::pk_barrier::BrainExposure,
    pao2_mmhg: f64,
    chronic_glucose_mmol_l: f64,
    stroke_ctx: &StrokeNeuroContext,
    x: &impl Fn(&str) -> f64,
) -> BrainNeuroOutput {
    simulate_from_checkpoint(None, 0, input, days, all_drug_ids, exposure, pao2_mmhg,
        chronic_glucose_mmol_l, stroke_ctx, x)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn simulate_from_checkpoint(
    checkpoint: Option<&crate::brain_regional::Checkpoint>,
    start_us: u64,
    input: &NeuroInput,
    days: &[f64],
    all_drug_ids: &[&str],
    exposure: &crate::pk_barrier::BrainExposure,
    pao2_mmhg: f64,
    chronic_glucose_mmol_l: f64,
    stroke_ctx: &StrokeNeuroContext,
    x: &impl Fn(&str) -> f64,
) -> BrainNeuroOutput {
    let preset = input
        .preset
        .as_deref()
        .unwrap_or("")
        .trim()
        .to_ascii_lowercase();

    const DAY: u64 = 86_400_000_000;
    // The prescription, solver anchors and network share one absolute clock.
    // Series indices and acute stroke onsets remain local to this request.
    let end_us = start_us + (days.last().copied().unwrap_or(0.) * DAY as f64).round() as u64;
    let endpoint = end_us as f64 / DAY as f64;
    // Reuse the PK owner's typed endpoint values; midpoint exposures stay live.
    let saved_pk = exposure.checkpoint();
    let sites = saved_pk.as_ref().map(|pk| pk.snapshot(endpoint)).unwrap_or_default();
    let effect = |id: &str| sites.get(id).map_or(0., |site| site.response_01);
    let has_lecanemab = effect("lecanemab") > 0.;
    let motor_response = effect("levodopa");
    let has_levodopa = motor_response>0.0;
    let has_alteplase = all_drug_ids.contains(&"alteplase");

    // ------------------------------------------------------------------------
    // 5. BRAIN ENERGY & CIRCADIAN COUPLING (computed first so BMAL1 feeds AQP4 glymphatic clearance!)
    // ------------------------------------------------------------------------
    let glucose_mm = input.blood_glucose_mmol_l.unwrap_or(
        if preset == "hypoglycaemia" || preset == "hypoglycemia" {
            2.0
        } else {
            chronic_glucose_mmol_l
        },
    );
    let bmal1_fc = x("BMAL1") + if preset == "circadian_disruption" { -2.0 } else { 0.0 };
    let clock_fc = x("CLOCK") + if preset == "circadian_disruption" { -1.2 } else { 0.0 };
    let per_cry_fc = 0.25 * (x("PER1") + x("PER2") + x("CRY1") + x("CRY2"));

    // Positive BMAL1:CLOCK obligate heterodimer sustains circadian amplitude; loss collapses oscillator & sleep glymphatic flow
    let bmal1_scale = 2.0_f64.powf(bmal1_fc.clamp(-3.0, 2.0));
    let clock_scale = 2.0_f64.powf(clock_fc.clamp(-3.0, 2.0));
    let feedback_balance = (1.0 - 0.15 * per_cry_fc.abs().min(3.0)).clamp(0.55, 1.0);
    let circadian_amplitude = if bmal1_fc.abs() < 1e-6 && clock_fc.abs() < 1e-6 && per_cry_fc.abs() < 1e-6 {
        1.0
    } else {
        (bmal1_scale.min(1.0).powf(0.85) * clock_scale.min(1.0).powf(0.55) * feedback_balance)
            .clamp(0.15, 1.0)
    };
    let phase_rad = 2.0 * PI * (input.circadian_hour / 24.0);
    // Cortisol peaks ~08:00 (~420 nmol/L), nadir ~00:00 (~90 nmol/L)
    let cortisol_nmol_l = 255.0 + 165.0 * circadian_amplitude * (phase_rad - 2.0 * PI * (8.0 / 24.0)).cos();
    // Melatonin peaks ~02:00 (~65 pg/mL), daytime nadir (~4 pg/mL)
    let mel_wave = ((phase_rad - 2.0 * PI * (2.0 / 24.0)).cos()).max(0.0).powf(2.0);
    let melatonin_pg_ml = 4.0 + 61.0 * circadian_amplitude * mel_wave;

    // Glymphatic clearance combines AQP4 expression + sleep/circadian amplitude (Iliff 2012 PMID 22896675)
    let aqp4_gene_scale = 2.0_f64.powf(x("AQP4").clamp(-3.0, 2.0));
    let aqp4_eff = (input.aqp4_glymphatic_scale * aqp4_gene_scale).clamp(0.10, 2.0);
    let circadian_glymphatic = (0.42 + 0.58 * circadian_amplitude).clamp(0.42, 1.0);
    let glymphatic_clearance_factor = if (aqp4_eff - 1.0).abs() < 1e-6 && (circadian_glymphatic - 1.0).abs() < 1e-6 {
        1.0
    } else {
        (aqp4_eff * circadian_glymphatic).clamp(0.10, 2.0)
    };

    // Cerebral ATP from live arterial PaO2 (lungs/DLCO) & blood glucose
    let glucose_supply = if glucose_mm >= 3.5 {
        1.0
    } else {
        (glucose_mm / 3.5).powf(1.6).clamp(0.10, 1.0)
    };
    let o2_supply = if pao2_mmhg >= 60.0 {
        1.0
    } else {
        ((pao2_mmhg - 22.0).max(0.0) / 38.0).powf(1.3).clamp(0.15, 1.0)
    };
    let cerebral_atp_fraction = (glucose_supply * o2_supply).clamp(0.10, 1.0);
    let consciousness_state = alertness(cerebral_atp_fraction);

    // ------------------------------------------------------------------------
    // 1. ALZHEIMER'S AMYLOID-TAU-GLYMPHATIC CASCADE (Jack 2013; Iliff 2012; Jonsson 2013; van Dyck 2023)
    // ------------------------------------------------------------------------
    let apoe_copies = input.apoe4_copies.max(if preset == "alzheimers" { 1 } else { 0 });
    let app_drive = (x("APP").max(0.0) * 0.45 + x("BACE1").max(0.0) * 0.35 + x("PSEN1").max(0.0) * 0.45)
        + if preset == "alzheimers" { 0.85 } else { 0.0 };
    let apoe_gene_risk = x("APOE").max(0.0) * 0.25;
    let mapt_drive = (1.0 + 0.50 * x("MAPT").max(0.0)).clamp(1.0, 2.5);
    let trem2_eff = (input.trem2_microglia_scale * 2.0_f64.powf(x("TREM2").clamp(-3.0, 2.0))).clamp(0.10, 2.0);
    let apoe4_clear = match apoe_copies {
        0 => 1.0,
        1 => 0.62,
        _ => 0.36,
    };

    let ad_triggered = preset == "alzheimers"
        || apoe_copies > 0
        || app_drive > 0.05
        || apoe_gene_risk > 0.05
        || trem2_eff < 0.85
        || glymphatic_clearance_factor < 0.85
        || x("MAPT") > 0.25;

    let mut ab_plaque = 0.0_f64; // 0..1 (x 120 Centiloids)
    let mut tau_burden = 0.0_f64; // 0..1
    let mut hippo_atrophy = 0.0_f64; // 0..0.45 (strictly monotonic non-decreasing!)

    let mut ab_onset_day: Option<f64> = None;
    let mut tau_onset_day: Option<f64> = None;
    let mut atrophy_onset_day: Option<f64> = None;

    // ------------------------------------------------------------------------
    // 2. PARKINSON'S MITOPHAGY & SNc DOPAMINERGIC LOSS (Poewe 2017; Kageyama 2000; Fahn 2004)
    // ------------------------------------------------------------------------
    let snca_drive = x("SNCA").max(0.0) + if preset == "parkinsons" { 1.4 } else { 0.0 };
    let mitophagy_loss = (-x("PRKN")).max(0.0) * 0.55 + (-x("PINK1")).max(0.0) * 0.55
        + if preset == "parkinsons" { 0.65 } else { 0.0 };
    let lrrk2_drive = input.lrrk2_gain + x("LRRK2").max(0.0) * 0.50;
    let pd_triggered = preset == "parkinsons" || snca_drive > 0.10 || mitophagy_loss > 0.10 || lrrk2_drive > 0.05;

    let mut alpha_syn = 0.0_f64;
    let mut snc_viable = 1.0_f64; // Strictly monotonically non-increasing (d/dt <= 0)!

    // ------------------------------------------------------------------------
    // 3. MULTIPLE SCLEROSIS IMMUNE DEMYELINATION (Filippi 2018)
    // ------------------------------------------------------------------------
    let mbp_loss = (-x("MBP")).max(0.0);
    let neuro_infl_genes = (0.4 * x("IFNG").max(0.0) + 0.3 * x("IL6").max(0.0) + 0.3 * x("TNF").max(0.0)).min(2.0);
    let ms_drive = input.ms_autoimmune_drive
        + if preset == "multiple_sclerosis" { 1.0 } else { 0.0 }
        + 0.45 * mbp_loss;
    let ms_triggered = ms_drive > 0.02;

    let mut myelin_integrity = 1.0_f64;
    let mut axonal_integrity = 1.0_f64; // Strictly non-increasing!

    // Integrate AD, PD, MS along `days` with 5-day deterministic substeps
    let biology = [app_drive, apoe_gene_risk, mapt_drive, trem2_eff,
        apoe4_clear, glymphatic_clearance_factor, snca_drive, mitophagy_loss, lrrk2_drive,
        ms_drive, mbp_loss, neuro_infl_genes,
        ad_triggered as u8 as f64, pd_triggered as u8 as f64, ms_triggered as u8 as f64];
    let continuing = checkpoint.is_some_and(|cp|
        format!("{biology:?}|{}", exposure.fingerprint(start_us)) == cp.slow.driver_stamp());
    let mut anchor_us = start_us;
    let mut anchor = [ab_plaque, tau_burden, hippo_atrophy, alpha_syn, snc_viable, myelin_integrity, axonal_integrity];
    if let Some(cp) = checkpoint {
        let prev = &cp.slow;
        let end = prev.end;
        [ab_plaque, tau_burden, hippo_atrophy, alpha_syn, snc_viable, myelin_integrity, axonal_integrity] = end;
        // Compare the *prefix*, never the longer horizon's dose count.
        if continuing {
            anchor_us = prev.anchor_us;
            anchor = prev.anchor;
        } else {
            anchor = end;
        }
    }

    let mut ab_series = Vec::with_capacity(days.len());
    let mut tau_series = Vec::with_capacity(days.len());
    let mut atrophy_series = Vec::with_capacity(days.len());
    let mut snc_series = Vec::with_capacity(days.len());
    let mut myelin_series = Vec::with_capacity(days.len());
    let mut next_idx = 0usize;

    let mut record = |cur_us: u64, idx: &mut usize, ab: f64, tau: f64, atr: f64, snc: f64, mye: f64| {
        while *idx < days.len() && cur_us >= (days[*idx] * DAY as f64).round() as u64 {
            ab_series.push(round3(120.0 * ab));
            tau_series.push(round3(18.0 + 82.0 * tau));
            atrophy_series.push(round4(atr));
            snc_series.push(round4(snc));
            myelin_series.push(round4(mye));
            *idx += 1;
        }
    };
    record(0, &mut next_idx, ab_plaque, tau_burden, hippo_atrophy, snc_viable, myelin_integrity);
    let mut cursor = start_us;
    if !ad_triggered && !pd_triggered && !ms_triggered {
        // No slow disease ODE is active. Preserve the exact integration
        // anchor for future forks, including incomplete five-day periods.
        record(end_us - start_us,&mut next_idx,ab_plaque,tau_burden,
            hippo_atrophy,snc_viable,myelin_integrity);
        while anchor_us<end_us && anchor_us<30*DAY {
            let mut next=anchor_us+5*DAY;
            for mark in [1,7,14,30]{
                if mark*DAY>anchor_us{next=next.min(mark*DAY);break;}
            }
            if next>end_us {break;}
            anchor_us=next;
        }
        anchor_us+=(end_us-anchor_us)/(5*DAY)*(5*DAY);
        cursor=end_us;
    }
    let onset = exposure.onset_us("lecanemab");
    let (ab_prod_rate, ab_clear_endog) = if ad_triggered {
        let clearance_eff = (glymphatic_clearance_factor * trem2_eff.powf(0.65) * apoe4_clear).clamp(0.08, 2.0);
        let ab_prod_rate = 0.00055 * (0.45 + app_drive + apoe_gene_risk + (1.0 - clearance_eff).max(0.0) * 1.15);
        let ab_clear_endog = 0.00028 * clearance_eff;
        (ab_prod_rate, ab_clear_endog)
    } else {
        (0., 0.)
    };
    let agg_rate = 0.00045 * (0.35 + 0.55 * snca_drive + 0.45 * mitophagy_loss + 0.35 * lrrk2_drive);
    while cursor < end_us {
        // Preserve Builder 4's nominal 1/7/14/30-day grid then five-day
        // steps. Intermediate observations never move integration boundaries.
        let mut boundary = anchor_us + 5*DAY;
        for mark in [1, 7, 14, 30] {
            if mark*DAY > anchor_us {
                boundary = boundary.min(mark*DAY);
                break;
            }
        }
        // Never apply midpoint exposure to the portion before first infusion.
        // An observation before this boundary leaves the same untreated prefix.
        if ad_triggered {
            if let Some(first) = onset.filter(|&us| us > anchor_us) {
                boundary = boundary.min(first);
            }
        }
        let observation = days.get(next_idx).map_or(end_us, |d| start_us + (d*DAY as f64).round() as u64);
        cursor = boundary.min(observation.max(cursor+1)).min(end_us);
        let t = anchor_us as f64 / DAY as f64;
        let h = (cursor-anchor_us) as f64 / DAY as f64;
        [ab_plaque, tau_burden, hippo_atrophy, alpha_syn, snc_viable, myelin_integrity, axonal_integrity] = anchor;

        // (1) AD step
        if ad_triggered {
            // Lecanemab crosses BBB at low mAb fraction (~0.002) yet actively clears fibrillar A-beta plaques
            // (CLARITY-AD van Dyck 2023 PMID 36449413: strong plaque clearance + ~27% slowing of decline, NOT reversal)
            let ab_clear_lecanemab = if saved_pk.is_some() {
                0.00145 * exposure.effect("lecanemab", t + 0.5 * h)
            } else { 0. };
            let dab = ab_prod_rate * (1.0 - ab_plaque) - (ab_clear_endog + ab_clear_lecanemab) * ab_plaque;
            ab_plaque = (ab_plaque + h * dab).clamp(0.0, 1.0);

            // Tau hyperphosphorylation gated by amyloid plaque burden (Jack 2013 lag!)
            let amyloid_gate = (ab_plaque - 0.16).max(0.0) / 0.84;
            let dtau = 0.00068 * mapt_drive * amyloid_gate.powf(1.25) * (1.0 - tau_burden)
                - 0.00004 * tau_burden;
            tau_burden = (tau_burden + h * dtau).clamp(0.0, 1.0);

            // Irreversible hippocampal atrophy lags tau (strictly non-decreasing: d/dt >= 0!)
            let tau_gate = (tau_burden - 0.12).max(0.0) / 0.88;
            let datr = (0.00026 * tau_gate.powf(1.15) * (0.45 - hippo_atrophy).max(0.0)).max(0.0);
            hippo_atrophy = (hippo_atrophy + h * datr).clamp(0.0, 0.45);

            if ab_onset_day.is_none() && ab_plaque >= 0.20 {
                ab_onset_day = Some(t + h);
            }
            if tau_onset_day.is_none() && tau_burden >= 0.15 {
                tau_onset_day = Some(t + h);
            }
            if atrophy_onset_day.is_none() && hippo_atrophy >= 0.04 {
                atrophy_onset_day = Some(t + h);
            }
        }

        // (2) PD step (strictly irreversible SNc loss; levodopa does NOT alter d(snc_viable)/dt!)
        if pd_triggered {
            alpha_syn = (alpha_syn + h * agg_rate * (1.0 - alpha_syn)).clamp(0.0, 1.0);
            let loss_rate = 0.00038 * (0.30 + alpha_syn + 0.35 * mitophagy_loss) * snc_viable;
            snc_viable = (snc_viable - h * loss_rate).clamp(0.18, 1.0);
        }

        // (3) MS step (relapsing-remitting immune demyelination + partial remyelination + irreversible axonal floor)
        if ms_triggered {
            let relapse_wave = 0.35 + 0.65 * (PI * (t / 180.0)).sin().powi(2);
            let immune_attack = 0.0014 * ms_drive * (1.0 + 0.40 * neuro_infl_genes) * relapse_wave;
            let remyelination = 0.00065 * (1.0 - 0.35 * mbp_loss.min(2.0)).clamp(0.25, 1.0)
                * (axonal_integrity - myelin_integrity).max(0.0);
            let dmye = remyelination - immune_attack * myelin_integrity;
            myelin_integrity = (myelin_integrity + h * dmye).clamp(0.18, 1.0);

            let demyel_exposure = (0.90 - myelin_integrity).max(0.0);
            let dax = (0.00018 * ms_drive * demyel_exposure * axonal_integrity).max(0.0);
            axonal_integrity = (axonal_integrity - h * dax).clamp(0.35, 1.0);
            myelin_integrity = myelin_integrity.min(axonal_integrity);
        }

        if cursor == boundary {
            anchor_us = cursor;
            anchor = [ab_plaque, tau_burden, hippo_atrophy, alpha_syn, snc_viable, myelin_integrity, axonal_integrity];
        }
        record(cursor - start_us, &mut next_idx, ab_plaque, tau_burden, hippo_atrophy, snc_viable, myelin_integrity);
    }

    // AD derived clinical biomarkers (Jack 2013)
    let csf_abeta42_pg_ml = (1100.0 - 620.0 * ab_plaque.powf(0.65)).clamp(380.0, 1100.0);
    let amyloid_plaque_centiloid = 120.0 * ab_plaque;
    let p_tau_pg_ml = 18.0 + 82.0 * tau_burden;
    let fdg_pet_suvr = (1.0 - 0.32 * tau_burden - 0.18 * hippo_atrophy).clamp(0.55, 1.0);

    // PD synaptic dopamine & symptomatic motor score (ELLDOPA Fahn 2004 PMID 15590952)
    let drd2_mod = (1.0 + 0.15 * x("DRD2").tanh()).clamp(0.70, 1.30);
    let dat_mod = (1.0 - 0.12 * x("SLC6A3").tanh()).clamp(0.75, 1.25);
    let striatal_dopamine_endogenous = (snc_viable * drd2_mod * dat_mod).clamp(0.10, 1.0);
    // Levodopa enters via LAT1 (Kp,uu = 0.42) and replenishes synaptic dopamine symptomatically WITHOUT regrowing SNc neurons
    let levodopa_boost = if has_levodopa && snc_viable < 0.99 {
        0.58 * motor_response * (1.0 - striatal_dopamine_endogenous) * (0.45 + 0.55 * snc_viable)
    } else {
        0.0
    };
    let striatal_dopamine_effective = (striatal_dopamine_endogenous + levodopa_boost).clamp(0.10, 1.0);
    let updrs_motor_proxy = (100.0 * (1.0 - striatal_dopamine_effective).max(0.0)).clamp(0.0, 100.0);

    // MS saltatory white-matter conduction velocity (Filippi 2018 PMID 30410033)
    let structural_velocity_m_s = if !ms_triggered && myelin_integrity == 1.0 {
        60.0
    } else {
        (60.0 * (0.20 + 0.80 * myelin_integrity.powf(1.4)) * (0.45 + 0.55 * axonal_integrity))
            .clamp(8.0, 60.0)
    };
    // ATP-dependent propagation reserve (qualitative white-matter evidence,
    // PMIDs 27292539 and 17725512, animal preparations). This reversible
    // energy penalty is not extra demyelination or a connectivity estimate.
    let propagation_reserve = cerebral_atp_fraction.sqrt();
    let conduction_velocity_m_s = structural_velocity_m_s * propagation_reserve;


    // ------------------------------------------------------------------------
    // 4. ACUTE STROKE EXCITOTOXICITY, CLDN5 BBB BREAKDOWN, OEDEMA & ALTEPLASE WINDOW
    // ------------------------------------------------------------------------
    let nmda_density = (1.0 + 0.35 * (0.5 * x("GRIN1") + 0.5 * x("GRIN2B")).tanh()).clamp(0.50, 1.80);
    let cldn5_base = (input.cldn5_bbb_integrity * 2.0_f64.powf(x("CLDN5").clamp(-3.0, 1.0))).clamp(0.10, 1.50);
    let tx_delay_h = input
        .alteplase_delay_hours
        .unwrap_or(stroke_ctx.first_reperfusion_delay_hours);

    let (nmda_excitotoxicity, cldn5_integrity, cerebral_oedema, icp_mmhg, hemorrhage_risk, alteplase_status) =
        if !stroke_ctx.has_stroke {
            (0.0, cldn5_base.min(1.0), 0.0, 10.0, 0.0, "none")
        } else {
            let acute_bbb = stroke_ctx.bbb_permeability.clamp(0.0, 1.0);
            let excit = ((0.65 * acute_bbb + 0.75 * stroke_ctx.glial_scar_fraction) * nmda_density).clamp(0.0, 1.0);
            // Acute BBB breakdown dominates CLDN5 loss during days 1-14; chronic gliotic scar leaves minor residual leak
            let cldn5 = (cldn5_base * (1.0 - 0.78 * acute_bbb - 0.18 * stroke_ctx.glial_scar_fraction))
                .clamp(0.12, 1.0);
            // Separate acute swelling from permanent chronic glial scar:
            // Acute vasogenic/cytotoxic oedema peaks with acute_bbb (days 2-10) and resolves toward 0 by days 30-365!
            let cldn5_acute_deficit =
                (1.0 - (cldn5_base * (1.0 - 0.82 * acute_bbb)).clamp(0.12, 1.0)).max(0.0);
            let oedema = (0.88 * acute_bbb * (0.65 + 0.65 * cldn5_acute_deficit) * aqp4_eff.min(1.4)
                + 0.18 * (1.0 - cldn5_base.min(1.0)).max(0.0) * stroke_ctx.glial_scar_fraction)
                .clamp(0.0, 1.0);
            let icp = (10.0 + 24.0 * oedema).clamp(10.0, 40.0);
            let infarct_bbb_vuln = (0.55 * acute_bbb + 0.45 * stroke_ctx.glial_scar_fraction + (1.0 - cldn5_base.min(1.0)).max(0.0))
                .clamp(0.0, 1.0);
            let base_ich = (0.02 + 0.08 * infarct_bbb_vuln).clamp(0.01, 0.15);
            let (ich, status) = if !has_alteplase {
                (base_ich, "untreated")
            } else {
                // Smooth C1 ramp of haemorrhagic transformation hazard across 3.0..8.0 h (no jump at 4.51 h)
                let u_ich = ((tx_delay_h - 3.0) / 5.0).clamp(0.0, 1.0);
                let ramp = u_ich * u_ich * (3.0 - 2.0 * u_ich);
                let late_tail = ((tx_delay_h - 8.0).max(0.0) / 10.0).clamp(0.0, 0.25);
                let ich_val = (base_ich + 0.045 + (0.20 + 0.14 * infarct_bbb_vuln) * ramp + late_tail)
                    .clamp(0.02, 0.75);
                let st = if tx_delay_h <= 4.5 {
                    "early_window_salvage"
                } else {
                    "late_window_hemorrhage_hazard"
                };
                (ich_val, st)
            };
            (excit, cldn5, oedema, icp, ich, status)
        };

    // GABA-A & Serotonin pharmacodynamic markers (diazepam & fluoxetine)
    let gaba_a_tone = (1.0 + 0.35 * x("GABRA1").tanh() + 0.45 * effect("diazepam")).clamp(0.3, 2.0);
    let serotonin_synaptic_tone =
        (1.0 - 0.30 * x("SLC6A4").tanh() + 0.55 * effect("fluoxetine")).clamp(0.3, 2.0);

    let report = Report {
        alzheimers: Alzheimers {
            active: ad_triggered,
            amyloid_plaque_centiloid: round3(amyloid_plaque_centiloid),
            apoe4_copies: apoe_copies,
            biomarker_onset_days: BiomarkerOnsetDays {
                amyloid_plaque_day: ab_onset_day.map(|d| d.round()),
                atrophy_day: atrophy_onset_day.map(|d| d.round()),
                tau_day: tau_onset_day.map(|d| d.round()),
            },
            csf_abeta42_pg_ml: round3(csf_abeta42_pg_ml),
            fdg_pet_suvr: round4(fdg_pet_suvr),
            hippocampal_atrophy_fraction: round4(hippo_atrophy),
            lecanemab_active: has_lecanemab,
            p_tau_pg_ml: round3(p_tau_pg_ml),
            pmids: &["23332364", "22896675", "23150908", "36449413"],
            series: AlzheimersSeries {
                amyloid_plaque_centiloid: ab_series,
                hippocampal_atrophy_fraction: atrophy_series,
                p_tau_pg_ml: tau_series,
            },
        },
        cerebral_autoreg: None,
        cerebral_exchange: None,
        effect_sites: sites,
        energy_and_circadian: EnergyAndCircadian {
            aqp4_glymphatic_efficiency: round4(aqp4_eff),
            arterial_pao2_mmhg: round3(pao2_mmhg),
            blood_glucose_mmol_l: round3(glucose_mm),
            cerebral_atp_fraction: round4(cerebral_atp_fraction),
            circadian_amplitude: round4(circadian_amplitude),
            circadian_hour: round3(input.circadian_hour),
            consciousness_state,
            cortisol_nmol_l: round3(cortisol_nmol_l),
            gaba_a_tone: round3(gaba_a_tone),
            glymphatic_clearance_factor: round4(glymphatic_clearance_factor),
            melatonin_pg_ml: round3(melatonin_pg_ml),
            pmids: &["22896675", "29716746"],
            serotonin_synaptic_tone: round3(serotonin_synaptic_tone),
        },
        multiple_sclerosis: MultipleSclerosis {
            active: ms_triggered,
            axonal_integrity: round4(axonal_integrity),
            conduction_velocity_m_s: round3(conduction_velocity_m_s),
            energy_coupling_evidence:
                "illustrative, animal white matter PMID 27292539 and 17725512",
            myelin_integrity: round4(myelin_integrity),
            pmids: &["30410033"],
            propagation_reserve_01: propagation_reserve,
            series: MultipleSclerosisSeries {
                myelin_integrity: myelin_series,
            },
            structural_velocity_m_s: round3(structural_velocity_m_s),
            velocity_scope: "legacy fast motor proxy; central tract speed is regional.velocity_m_s",
        },
        parkinsons: Parkinsons {
            active: pd_triggered,
            alpha_synuclein_load: round4(alpha_syn),
            levodopa_active: has_levodopa,
            pmids: &["28332488", "11011012", "15590952"],
            series: ParkinsonsSeries {
                snc_dopaminergic_neuron_fraction: snc_series,
            },
            snc_dopaminergic_neuron_fraction: round4(snc_viable),
            striatal_dopamine_effective: round4(striatal_dopamine_effective),
            striatal_dopamine_endogenous: round4(striatal_dopamine_endogenous),
            updrs_motor_proxy: round3(updrs_motor_proxy),
        },
        pharmacodynamics_mode:
            "finite_course_unbound_brain_effect_site_alteplase_separate_vascular_window",
        pmids: &NEURO_PMIDS,
        regional: None,
        role: "illustrative_mechanistic_neurophysiology_model",
        stroke_neurovascular: StrokeNeurovascular {
            alteplase_active: has_alteplase,
            alteplase_delay_hours: if has_alteplase {
                Some(round3(tx_delay_h))
            } else {
                None
            },
            alteplase_window_status: alteplase_status,
            cerebral_oedema_index: round4(cerebral_oedema),
            chronic_glial_scar_fraction: round4(stroke_ctx.glial_scar_fraction),
            cldn5_junction_integrity: round4(cldn5_integrity),
            has_stroke: stroke_ctx.has_stroke,
            hemorrhagic_transformation_risk: round4(hemorrhage_risk),
            icp_mmhg: round3(icp_mmhg),
            late_window_hemorrhage_hazard: alteplase_status == "late_window_hemorrhage_hazard",
            nmda_excitotoxicity_index: round4(nmda_excitotoxicity),
            pmids: &["12743111", "7477192", "18815396"],
            stroke_count: stroke_ctx.stroke_count,
        },
    };

    BrainNeuroOutput {
        report,
        hippocampal_atrophy_fraction: hippo_atrophy,
        snc_dopaminergic_neuron_fraction: snc_viable,
        myelin_integrity,
        cerebral_oedema_index: cerebral_oedema,
        cerebral_atp_fraction,
        slow: SlowMemory {
            exposure: saved_pk,
            anchor_us, anchor, drivers: String::new(), pending: Some((biology, end_us)),
            end: [ab_plaque, tau_burden, hippo_atrophy, alpha_syn, snc_viable, myelin_integrity, axonal_integrity],
        },
        regional_signals: crate::brain_regional::Signals {
            continuing,
            // Keep the legacy motor-speed proxy separate. Central callosal
            // tracts use a population reference, not the peripheral 60 m/s.
            velocity: (7.5 * myelin_integrity.powf(1.4) * axonal_integrity * propagation_reserve).max(2.5),
            glucose: glucose_mm,
            dopamine: striatal_dopamine_effective,
            gaba: gaba_a_tone,
            nmda: nmda_density,
            ad: tau_burden,
        },
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Preserve the independent JSON-level assertions on the actual wire form.
    struct Sample {
        json: Value,
        output: BrainNeuroOutput,
    }
    impl std::ops::Deref for Sample {
        type Target = BrainNeuroOutput;
        fn deref(&self) -> &Self::Target { &self.output }
    }

    fn simulate_brain_neuro(input: &NeuroInput, days: &[f64], ids: &[&str], pao2: f64,
        glucose: f64, stroke: &StrokeNeuroContext, x: &impl Fn(&str)->f64) -> Sample {
        let drugs: Vec<_> = ids.iter().map(|id|crate::living_body::LivingDrugInput {
            id:id.to_string(),dose_scale:1.0,start_day:0.0,dose_count:None,infusion_minutes:0.
        }).collect();
        let phys = crate::pk_barrier::ClosedLoopClinicalState::evaluate(false,1.,0.,60.,0.,110.,1.,1.);
        let exposure = crate::pk_barrier::brain_exposure(&drugs,*days.last().unwrap(),&phys,
            &Default::default(),stroke.bbb_permeability,1.,Default::default()).unwrap();
        let output = simulate_exposure(input,days,ids,&exposure,pao2,glucose,stroke,x);
        Sample { json: serde_json::to_value(&output.report).unwrap(), output }
    }

    fn zero_gene(_: &str) -> f64 {
        0.0
    }

    fn year10_days() -> Vec<f64> {
        (0..=40).map(|i| (i as f64) * 91.25).collect()
    }

    fn no_stroke() -> StrokeNeuroContext {
        StrokeNeuroContext {
            has_stroke: false,
            stroke_count: 0,
            first_reperfusion_delay_hours: 0.0,
            glial_scar_fraction: 0.0,
            viable_neuron_fraction: 1.0,
            bbb_permeability: 0.0,
        }
    }

    #[test]
    fn timing_brain_report_and_solver() {
        use std::{hint::black_box, time::Instant};
        let days = year10_days();
        let no_pk = crate::pk_barrier::BrainExposure::default();
        for preset in [None, Some("alzheimers"), Some("parkinsons"), Some("multiple_sclerosis")] {
            let input = NeuroInput {
                preset: preset.map(str::to_owned),
                ..Default::default()
            };
            let solve = || simulate_exposure(
                black_box(&input), &days, &[], &no_pk, 95., 5., &no_stroke(), &zero_gene,
            );
            let expected = solve().report;
            let wire = serde_json::to_vec(&expected).unwrap();
            assert_eq!(serde_json::to_vec(&serde_json::to_value(&expected).unwrap()).unwrap(), wire);
            let mut buf = Vec::with_capacity(wire.len());
            let n = 300;
            let start = Instant::now();
            for _ in 0..n {
                black_box(solve());
            }
            let ns = start.elapsed().as_nanos() / n;
            let start = Instant::now();
            for _ in 0..n {
                buf.clear();
                serde_json::to_writer(&mut buf, black_box(&expected)).unwrap();
                black_box(&buf);
            }
            let ser_ns = start.elapsed().as_nanos() / n;
            assert_eq!(buf, wire);
            eprintln!("NEURO_NATIVE {:?} solve_ns={} write_ns={} bytes={}", preset, ns, ser_ns, wire.len());
        }
    }

    #[test]
    fn direct_typed_report_matches_checkpoint_route() {
        let input = NeuroInput::default();
        let phys = crate::pk_barrier::ClosedLoopClinicalState::evaluate(false,1.,0.,60.,0.,110.,1.,1.);
        let days = year10_days();
        let direct = evaluate_typed(&input, &days, &[], &phys, &Default::default(),
            Default::default(), 5., &no_stroke(), &zero_gene).unwrap();
        let host = simulate_brain_neuro(&input, &days, &[], phys.pao2_mmhg, 5., &no_stroke(), &zero_gene);
        assert_eq!(serde_json::to_vec(&direct).unwrap(), serde_json::to_vec(&host.report).unwrap());
        let wire = serde_json::to_string(&host.slow).unwrap();
        let saved: SlowMemory = serde_json::from_str(&wire).unwrap();
        assert_eq!(wire, serde_json::to_string(&saved).unwrap());
        assert!(evaluate_typed(&input, &[2., 1.], &[], &phys, &Default::default(),
            Default::default(), 5., &no_stroke(), &zero_gene).is_err());
    }

    #[test]
    fn healthy_neuro_baseline_is_exact() {
        let out = simulate_brain_neuro(
            &NeuroInput::default(),
            &year10_days(),
            &[],
            95.0,
            5.0,
            &no_stroke(),
            &zero_gene,
        );
        assert_eq!(out.hippocampal_atrophy_fraction, 0.0);
        assert_eq!(out.snc_dopaminergic_neuron_fraction, 1.0);
        assert_eq!(out.myelin_integrity, 1.0);
        assert_eq!(out.cerebral_oedema_index, 0.0);
        assert_eq!(out.cerebral_atp_fraction, 1.0);
        assert_eq!(out.json["energy_and_circadian"]["consciousness_state"], "alert");
        assert_eq!(out.json["multiple_sclerosis"]["conduction_velocity_m_s"], 60.0);
    }

    #[test]
    fn alzheimers_jack_ordering_monotonic_atrophy_and_lecanemab_slowing_without_reversal() {
        let days = year10_days();
        let ad_inp = NeuroInput {
            preset: Some("alzheimers".into()),
            apoe4_copies: 2,
            ..NeuroInput::default()
        };
        let unt = simulate_brain_neuro(&ad_inp, &days, &[], 95.0, 5.0, &no_stroke(), &zero_gene);
        let lec = simulate_brain_neuro(&ad_inp, &days, &["lecanemab"], 95.0, 5.0, &no_stroke(), &zero_gene);

        // Jack 2013 biomarker ordering: amyloid onset < tau onset < atrophy onset
        let d_ab = unt.json["alzheimers"]["biomarker_onset_days"]["amyloid_plaque_day"].as_f64().unwrap();
        let d_tau = unt.json["alzheimers"]["biomarker_onset_days"]["tau_day"].as_f64().unwrap();
        let d_atr = unt.json["alzheimers"]["biomarker_onset_days"]["atrophy_day"].as_f64().unwrap();
        assert!(d_ab < d_tau && d_tau < d_atr, "Jack ordering violated: ab={d_ab}, tau={d_tau}, atr={d_atr}");

        // Strictly monotonic non-decreasing atrophy (zero fake neuron regrowth)
        for run in [&unt, &lec] {
            let s = run.json["alzheimers"]["series"]["hippocampal_atrophy_fraction"].as_array().unwrap();
            for w in s.windows(2) {
                assert!(w[1].as_f64().unwrap() >= w[0].as_f64().unwrap() - 1e-9);
            }
        }

        // Lecanemab clears amyloid plaque substantially & slows atrophy progression without reversing it
        let ab_u = unt.json["alzheimers"]["amyloid_plaque_centiloid"].as_f64().unwrap();
        let ab_l = lec.json["alzheimers"]["amyloid_plaque_centiloid"].as_f64().unwrap();
        assert!(ab_l < ab_u * 0.65, "lecanemab must clear amyloid plaque ({ab_l} vs {ab_u})");
        assert!(lec.hippocampal_atrophy_fraction < unt.hippocampal_atrophy_fraction);
        assert!(lec.hippocampal_atrophy_fraction > 0.0, "lecanemab slows but does not cure/reverse atrophy");
    }

    #[test]
    fn parkinsons_levodopa_rescues_motor_without_reversing_snc_neuron_loss() {
        let days = year10_days();
        let pd_inp = NeuroInput {
            preset: Some("parkinsons".into()),
            ..NeuroInput::default()
        };
        let unt = simulate_brain_neuro(&pd_inp, &days, &[], 95.0, 5.0, &no_stroke(), &zero_gene);
        let ldopa = simulate_brain_neuro(&pd_inp, &days, &["levodopa"], 95.0, 5.0, &no_stroke(), &zero_gene);
        // ELLDOPA negative control: exact same underlying SNc neuron loss!
        assert_eq!(unt.snc_dopaminergic_neuron_fraction, ldopa.snc_dopaminergic_neuron_fraction);
        assert!(unt.snc_dopaminergic_neuron_fraction < 0.55);
        // Yet levodopa strongly improves motor score!
        let m_u = unt.json["parkinsons"]["updrs_motor_proxy"].as_f64().unwrap();
        let m_l = ldopa.json["parkinsons"]["updrs_motor_proxy"].as_f64().unwrap();
        assert!(m_l < m_u - 15.0, "levodopa must rescue motor score ({m_l} vs {m_u})");
    }

    #[test]
    fn ms_demyelination_slows_conduction_velocity_and_caps_remyelination_by_axonal_floor() {
        let days = year10_days();
        let ms_inp = NeuroInput {
            preset: Some("multiple_sclerosis".into()),
            ..NeuroInput::default()
        };
        let out = simulate_brain_neuro(&ms_inp, &days, &[], 95.0, 5.0, &no_stroke(), &zero_gene);
        let cv = out.json["multiple_sclerosis"]["conduction_velocity_m_s"].as_f64().unwrap();
        assert!(cv < 42.0, "MS demyelination must slow white-matter conduction velocity, got {cv}");
        assert!(out.myelin_integrity <= out.json["multiple_sclerosis"]["axonal_integrity"].as_f64().unwrap() + 1e-6);
    }

    #[test]
    fn stroke_alteplase_early_salvage_vs_late_hemorrhage_and_energy_circadian_coupling() {
        // Strict chronology: early alteplase salvages delayed stroke without preceding treatment time
        let eff_early = alteplase_effective_reperfusion_hours(3.0, true, Some(1.5));
        assert!(
            eff_early >= 1.5 && eff_early < 1.8,
            "1.5 h alteplase on 3.0 h stroke must recanalize at/after 1.5 h (got {eff_early})"
        );
        // Causal negative control: 4.0 h alteplase MUST NOT retroactively shorten 1.0 h spontaneous reperfusion
        assert_eq!(alteplase_effective_reperfusion_hours(1.0, true, Some(4.0)), 1.0);
        assert_eq!(alteplase_effective_reperfusion_hours(1.5, true, Some(1.5)), 1.5);
        assert_eq!(alteplase_effective_reperfusion_hours(8.0, true, Some(8.0)), 8.0);
        // Smooth ECASS-III transition across 4.5 h (no discontinuous cliff at 4.51 h)
        let f_449 = alteplase_effective_reperfusion_hours(8.0, true, Some(4.49));
        let f_451 = alteplase_effective_reperfusion_hours(8.0, true, Some(4.51));
        assert!((f_451 - f_449).abs() < 0.05, "no discontinuous jump at 4.51 h ({f_449} vs {f_451})");

        let st_early = StrokeNeuroContext {
            has_stroke: true,
            stroke_count: 1,
            first_reperfusion_delay_hours: 1.5,
            glial_scar_fraction: 0.08,
            viable_neuron_fraction: 0.92,
            bbb_permeability: 0.15,
        };
        let st_late = StrokeNeuroContext {
            has_stroke: true,
            stroke_count: 1,
            first_reperfusion_delay_hours: 8.0,
            glial_scar_fraction: 0.34,
            viable_neuron_fraction: 0.66,
            bbb_permeability: 0.55,
        };
        let st_chronic = StrokeNeuroContext {
            has_stroke: true,
            stroke_count: 1,
            first_reperfusion_delay_hours: 1.5,
            glial_scar_fraction: 0.20,
            viable_neuron_fraction: 0.80,
            bbb_permeability: 0.0,
        };
        let early = simulate_brain_neuro(&NeuroInput::default(), &[0.0, 30.0], &["alteplase"], 95.0, 5.0, &st_early, &zero_gene);
        let late = simulate_brain_neuro(&NeuroInput::default(), &[0.0, 30.0], &["alteplase"], 95.0, 5.0, &st_late, &zero_gene);
        let chronic = simulate_brain_neuro(&NeuroInput::default(), &[0.0, 365.0], &["alteplase"], 95.0, 5.0, &st_chronic, &zero_gene);
        assert_eq!(early.json["stroke_neurovascular"]["alteplase_window_status"], "early_window_salvage");
        assert_eq!(late.json["stroke_neurovascular"]["alteplase_window_status"], "late_window_hemorrhage_hazard");
        assert!(
            late.json["stroke_neurovascular"]["hemorrhagic_transformation_risk"].as_f64().unwrap()
                > early.json["stroke_neurovascular"]["hemorrhagic_transformation_risk"].as_f64().unwrap() * 2.5
        );
        // Acute oedema separates from chronic scar: resolved BBB (day 365) must have lower oedema & ICP than acute phase!
        assert!(
            chronic.cerebral_oedema_index < early.cerebral_oedema_index,
            "chronic resolved-BBB oedema ({}) must be strictly below acute oedema ({})",
            chronic.cerebral_oedema_index,
            early.cerebral_oedema_index
        );
        assert_eq!(chronic.json["stroke_neurovascular"]["icp_mmhg"], 10.0);

        // Hypoglycaemia + hypoxaemia ATP & consciousness drop
        let hypo_g = simulate_brain_neuro(
            &NeuroInput { blood_glucose_mmol_l: Some(1.7), ..NeuroInput::default() },
            &[0.0, 1.0],
            &[],
            95.0,
            5.0,
            &no_stroke(),
            &zero_gene,
        );
        assert_eq!(hypo_g.json["energy_and_circadian"]["consciousness_state"], "coma");
        let hypo_o2 = simulate_brain_neuro(&NeuroInput::default(), &[0.0, 1.0], &[], 44.0, 5.0, &no_stroke(), &zero_gene);
        assert!(matches!(
            hypo_o2.json["energy_and_circadian"]["consciousness_state"].as_str().unwrap(),
            "stupor" | "coma"
        ));

        // BMAL1 circadian loss reduces glymphatic clearance & accelerates A-beta accumulation
        let bmal1_loss = |g: &str| if g == "BMAL1" { -2.0 } else { 0.0 };
        let normal_c = simulate_brain_neuro(&NeuroInput::default(), &year10_days(), &[], 95.0, 5.0, &no_stroke(), &zero_gene);
        let bad_c = simulate_brain_neuro(&NeuroInput::default(), &year10_days(), &[], 95.0, 5.0, &no_stroke(), &bmal1_loss);
        assert!(
            bad_c.json["energy_and_circadian"]["glymphatic_clearance_factor"].as_f64().unwrap()
                < normal_c.json["energy_and_circadian"]["glymphatic_clearance_factor"].as_f64().unwrap() - 0.3
        );
        assert!(
            bad_c.json["alzheimers"]["amyloid_plaque_centiloid"].as_f64().unwrap()
                > normal_c.json["alzheimers"]["amyloid_plaque_centiloid"].as_f64().unwrap() + 10.0
        );
    }
}

// Lexicographic field order preserves the canonical response wire format.
#[derive(Debug, Clone, serde::Serialize)]
struct BiomarkerOnsetDays {
    amyloid_plaque_day: Option<f64>,
    atrophy_day: Option<f64>,
    tau_day: Option<f64>,
}

#[derive(Debug, Clone, serde::Serialize)]
struct AlzheimersSeries {
    pub(crate) amyloid_plaque_centiloid: Vec<f64>,
    pub(crate) hippocampal_atrophy_fraction: Vec<f64>,
    p_tau_pg_ml: Vec<f64>,
}

#[derive(Debug, Clone, serde::Serialize)]
pub(crate) struct Alzheimers {
    pub(crate) active: bool,
    pub(crate) amyloid_plaque_centiloid: f64,
    apoe4_copies: u8,
    biomarker_onset_days: BiomarkerOnsetDays,
    csf_abeta42_pg_ml: f64,
    fdg_pet_suvr: f64,
    pub(crate) hippocampal_atrophy_fraction: f64,
    lecanemab_active: bool,
    p_tau_pg_ml: f64,
    pmids: &'static [&'static str; 4],
    series: AlzheimersSeries,
}

#[derive(Debug, Clone, serde::Serialize)]
struct EnergyAndCircadian {
    aqp4_glymphatic_efficiency: f64,
    arterial_pao2_mmhg: f64,
    blood_glucose_mmol_l: f64,
    cerebral_atp_fraction: f64,
    circadian_amplitude: f64,
    circadian_hour: f64,
    consciousness_state: &'static str,
    cortisol_nmol_l: f64,
    gaba_a_tone: f64,
    glymphatic_clearance_factor: f64,
    melatonin_pg_ml: f64,
    pmids: &'static [&'static str; 2],
    serotonin_synaptic_tone: f64,
}

#[derive(Debug, Clone, serde::Serialize)]
struct MultipleSclerosisSeries {
    myelin_integrity: Vec<f64>,
}

#[derive(Debug, Clone, serde::Serialize)]
struct MultipleSclerosis {
    pub(crate) active: bool,
    axonal_integrity: f64,
    conduction_velocity_m_s: f64,
    energy_coupling_evidence: &'static str,
    myelin_integrity: f64,
    pmids: &'static [&'static str; 1],
    propagation_reserve_01: f64,
    series: MultipleSclerosisSeries,
    structural_velocity_m_s: f64,
    velocity_scope: &'static str,
}

#[derive(Debug, Clone, serde::Serialize)]
struct ParkinsonsSeries {
    snc_dopaminergic_neuron_fraction: Vec<f64>,
}

#[derive(Debug, Clone, serde::Serialize)]
pub(crate) struct Parkinsons {
    pub(crate) active: bool,
    alpha_synuclein_load: f64,
    levodopa_active: bool,
    pmids: &'static [&'static str; 3],
    series: ParkinsonsSeries,
    snc_dopaminergic_neuron_fraction: f64,
    striatal_dopamine_effective: f64,
    striatal_dopamine_endogenous: f64,
    pub(crate) updrs_motor_proxy: f64,
}

#[derive(Debug, Clone, serde::Serialize)]
struct StrokeNeurovascular {
    alteplase_active: bool,
    alteplase_delay_hours: Option<f64>,
    alteplase_window_status: &'static str,
    cerebral_oedema_index: f64,
    chronic_glial_scar_fraction: f64,
    cldn5_junction_integrity: f64,
    has_stroke: bool,
    hemorrhagic_transformation_risk: f64,
    icp_mmhg: f64,
    late_window_hemorrhage_hazard: bool,
    nmda_excitotoxicity_index: f64,
    pmids: &'static [&'static str; 3],
    stroke_count: usize,
}

#[derive(Debug, Clone, serde::Serialize)]
pub struct BrainNeuroReport {
    pub(crate) alzheimers: Alzheimers,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) cerebral_autoreg: Option<crate::cerebral_autoreg::Report>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) cerebral_exchange: Option<crate::brain_regional::CerebralExchange>,
    effect_sites: std::collections::BTreeMap<String, crate::pk_barrier::EffectSite>,
    energy_and_circadian: EnergyAndCircadian,
    multiple_sclerosis: MultipleSclerosis,
    pub(crate) parkinsons: Parkinsons,
    pharmacodynamics_mode: &'static str,
    pmids: &'static [&'static str; 12],
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) regional: Option<crate::brain_regional::Observation>,
    role: &'static str,
    stroke_neurovascular: StrokeNeurovascular,
}

// Keep the existing wire::Section alias. The regional solver assigns the
// exchange ledger after the slow and regional trajectories have been coupled.
pub(crate) type Report = BrainNeuroReport;

/// Direct, validated, single-interval endpoint for native integrations.
/// Returns the typed slow report without an intermediate JSON document.
/// Regional network and cerebral exchange require the whole-body pump.
#[allow(clippy::too_many_arguments)]
pub fn evaluate_typed(
    input: &NeuroInput,
    days: &[f64],
    drugs: &[crate::living_body::LivingDrugInput],
    phys: &crate::pk_barrier::ClosedLoopClinicalState,
    pgx: &crate::pk_barrier::PharmacogenomicsInput,
    gut: crate::pk_barrier::GutFirstPassInput,
    glucose_mmol_l: f64,
    stroke: &StrokeNeuroContext,
    x: &impl Fn(&str) -> f64,
) -> Result<BrainNeuroReport, String> {
    input.validate()?;
    if days.is_empty() || days.iter().any(|d| !(0.0..=3650.).contains(d))
        || days.windows(2).any(|w| w[0] > w[1])
    {
        return Err("invalid brain observation grid".into());
    }
    let end = days[days.len()-1];
    let exposure = crate::pk_barrier::brain_exposure(
        drugs, end, phys, pgx, stroke.bbb_permeability, 1., gut,
    )?;
    let ids: Vec<_> = drugs.iter()
        .filter(|d| crate::living_body::effective_drug_scale_at(d, end) > 0.)
        .map(|d| d.id.as_str()).collect();
    Ok(simulate_exposure(input, days, &ids, &exposure, phys.pao2_mmhg,
        glucose_mmol_l, stroke, x).report)
}
